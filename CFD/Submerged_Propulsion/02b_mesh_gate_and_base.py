"""Create SUB310 single-phase submerged base checkpoint & run mesh/buoyancy gate check."""
from __future__ import annotations
import os
from pathlib import Path as _Path
_REPO_ROOT = _Path(__file__).resolve().parents[2]

import json
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

FLUENT_EXE = Path(os.environ.get("FLUENT_EXE", "fluent"))
SUB_DIR = Path(_REPO_ROOT / "CFD" / "Submerged_Propulsion")


def stage_udf(case_dir: Path, params: dict, thrust_per_prop: float, t_start_flow: float = 0.0,
              ramp_time: float = 0.20, enable_mom: int = 1, robot_zone_id: int = 7,
              state_key: str = "WALL310_CAD_neutral") -> str:
    s = params["states"][state_key]
    I = s["fluent_sdof_inertia"]
    thr = s["thruster_rel_cg_m"]
    BG_m = [v * 1e-3 for v in s["BG_mm"]]
    # Use exact displaced volume matching neutral state (M = rho * V_sub)
    V_sub_m3 = s["mass_kg"] / 1000.0
    src = (SUB_DIR / "sub310_udf_template.c").read_text(encoding="utf-8")
    repls = {
        "__RB_MASS__": f"{s['mass_kg']:.12f}",
        "__RB_IXX__": f"{I['IXX']:.10e}",
        "__RB_IYY__": f"{I['IYY']:.10e}",
        "__RB_IZZ__": f"{I['IZZ']:.10e}",
        "__RB_IXY__": f"{I['IXY']:.10e}",
        "__RB_IXZ__": f"{I['IXZ']:.10e}",
        "__RB_IYZ__": f"{I['IYZ']:.10e}",
        "__V_SUB_M3__": f"{V_sub_m3:.12e}",
        "__BG_X_M__": f"{BG_m[0]:.10e}",
        "__BG_Y_M__": f"{BG_m[1]:.10e}",
        "__BG_Z_M__": f"{BG_m[2]:.10e}",
        "__THR_X_L__": f"{thr['x_L']:.7f}",
        "__THR_X_R__": f"{thr['x_R']:.7f}",
        "__THR_Y__": f"{thr['y']:.7f}",
        "__DISK_Z_MIN__": f"{thr['disk_z_min']:.6f}",
        "__DISK_Z_MAX__": f"{thr['disk_z_max']:.6f}",
        "__ROBOT_ZONE_ID__": str(robot_zone_id),
        "__THRUST_PER_PROP__": f"{thrust_per_prop:.6f}",
        "__T_START_FLOW__": f"{t_start_flow:.6f}",
        "__RAMP_TIME__": f"{ramp_time:.6f}",
        "__ENABLE_MOM_SOURCE__": str(enable_mom),
    }
    for k, v in repls.items():
        src = src.replace(k, v)
    out = case_dir / "sub310_udf.c"
    out.write_text(src, encoding="utf-8")
    return out.name


def kill_tree(pid: int) -> None:
    subprocess.run(["taskkill", "/F", "/T", "/PID", str(pid)], capture_output=True)


def run_fluent_guarded(work_dir: Path, jou_path: Path, timeout_s: int = 1800, stall_s: int = 360) -> tuple[int, Path | None, str]:
    before = set(work_dir.glob("fluent-*.trn"))
    log_path = work_dir / f"{jou_path.stem}.log"
    cmd = [str(FLUENT_EXE), "3ddp", "-g", "-t8", "-wait", "-i", jou_path.name]
    t0 = time.time()
    last_growth = t0
    last_trn_size = -1
    last_log_size = -1
    trn_path = None
    with log_path.open("wb") as log_f:
        proc = subprocess.Popen(cmd, cwd=str(work_dir), stdout=log_f, stderr=subprocess.STDOUT)
        while proc.poll() is None:
            time.sleep(5)
            now = time.time()
            if trn_path is None:
                new_trns = sorted(set(work_dir.glob("fluent-*.trn")) - before, key=lambda p: p.stat().st_mtime)
                if new_trns:
                    trn_path = new_trns[-1]
            grew = False
            if trn_path is not None and trn_path.exists():
                sz = trn_path.stat().st_size
                if sz != last_trn_size:
                    last_trn_size = sz
                    grew = True
            if log_path.exists():
                lsz = log_path.stat().st_size
                if lsz != last_log_size:
                    last_log_size = lsz
                    grew = True
            if grew:
                last_growth = now
            if now - t0 > timeout_s:
                kill_tree(proc.pid)
                raise TimeoutError(f"Fluent timed out after {timeout_s}s on {jou_path.name}")
            if now - last_growth > stall_s:
                kill_tree(proc.pid)
                raise TimeoutError(f"Fluent stalled (no log/transcript growth for {stall_s}s) on {jou_path.name}")
    log_txt = log_path.read_text(errors="replace") if log_path.exists() else ""
    trn_txt = trn_path.read_text(errors="replace") if (trn_path and trn_path.exists()) else log_txt
    return proc.returncode, trn_path, trn_txt


def main():
    params = json.loads((SUB_DIR / "sub310_params.json").read_text(encoding="utf-8"))
    V_hex = params["geometry_sources"]["v2_sym_hex_CFD_submerged"]["V_cm3"]
    W_target_N = V_hex * 1e-6 * 1000.0 * 9.81

    lib_dir = SUB_DIR / "libudf_sub310"
    if lib_dir.exists():
        shutil.rmtree(lib_dir)

    udf_name = stage_udf(SUB_DIR, params, thrust_per_prop=0.0, t_start_flow=0.0, enable_mom=0, robot_zone_id=7)

    # First read mesh, set single-phase water + k-omega SST + operating density=0, compile UDF, init hydrostatic, check F_y
    jou = SUB_DIR / "mesh_gate_sub.jou"
    lines = [
        "/file/read-case tank_robot_overset.msh",
        "/mesh/check",
        "/define/boundary-conditions/zone-type overset-boundary overset",
        "/define/overset-interfaces/create robot-interface tank-fluid () robot-fluid () no",
        "/define/overset-interfaces/options/verbosity 2",
        "/define/models/unsteady-1st-order yes",
        "/define/models/viscous/kw-sst yes",
        "/define/operating-conditions/gravity yes 0 -9.81 0",
        "/define/operating-conditions/operating-density? yes 1000",
        "/define/materials/copy fluid water-liquid",
        "/define/materials/change-create water-liquid water-liquid yes constant 1000 no no no no no no",
        "/define/boundary-conditions/set/fluid tank-fluid robot-fluid () material yes water-liquid q",
        "/define/user-defined/use-built-in-compiler? yes",
        f'/define/user-defined/compiled-functions compile libudf_sub310 yes {udf_name} "" ""',
        "/define/user-defined/compiled-functions load libudf_sub310",
        '/define/user-defined/function-hooks/initialization init_hydrostatic::libudf_sub310 ""',
        '/define/user-defined/function-hooks/adjust update_thruster_disk::libudf_sub310 ""',
        "/solve/set/discretization-scheme/pressure 14",
        "/solve/initialize/initialize-flow",
        "/solve/patch tank-fluid robot-fluid () omega 10.0",
        "/solve/patch tank-fluid robot-fluid () k 1e-5",
        "/define/dynamic-mesh/dynamic-mesh? yes no yes no no",
        "/define/dynamic-mesh/controls/smoothing? no",
        "/define/dynamic-mesh/controls/six-dof-parameters/x-component-of-gravity 0",
        "/define/dynamic-mesh/controls/six-dof-parameters/y-component-of-gravity -9.81",
        "/define/dynamic-mesh/controls/six-dof-parameters/z-component-of-gravity 0",
        "/define/dynamic-mesh/controls/six-dof-parameters/motion-history? yes",
        "/define/dynamic-mesh/controls/six-dof-parameters/motion-history-file-name base_check",
        "/define/dynamic-mesh/zones/create robot-wall rigid-body robot_sub_6dof::libudf_sub310 no yes no no 0.0 -0.50 0.0 0 0 0 1 0 0 0 0 0 0 robot-fluid constant 0 no no",
        "/define/dynamic-mesh/zones/create robot-fluid rigid-body robot_sub_6dof::libudf_sub310 yes yes no 0.0 -0.50 0.0 0 0 0 1 0 0 0 0 0 0",
        "/report/forces/wall-forces no robot-wall () 0 1 0 no",
        "/report/forces/wall-moments no robot-wall () 0 -0.50 0 1 0 0 no",
        "/file/write-case-data sub310_base.cas.h5",
        "/exit yes",
    ]
    jou.write_text("\n".join(lines) + "\n", encoding="ascii")
    print("Running mesh_gate_sub.jou in Fluent 2022 R1...", flush=True)
    rc, trn, txt = run_fluent_guarded(SUB_DIR, jou, timeout_s=600, stall_s=240)
    print(f"Fluent rc={rc}, transcript={trn}", flush=True)

    # Parse orphan count, zone IDs, and step-0 buoyancy force
    orphans = re.findall(r"orphan[^\n]*", txt, re.I)
    # Parse Forces block specifically (avoid matching Moments line)
    fy_matches = re.findall(
        r"Forces\s+Zone\s+Pressure.*?\nrobot-wall\s+\([^)]+\)\s+\([^)]+\)\s+\(([-\d.eE+]+)\s+([-\d.eE+]+)\s+([-\d.eE+]+)\)",
        txt, re.S,
    )
    if not fy_matches:
        fy_matches = re.findall(
            r"Forces\s*-\s*Direction Vector.*?\nrobot-wall\s+([-\d.eE+]+)\s+([-\d.eE+]+)\s+([-\d.eE+]+)",
            txt, re.S,
        )
        fy0 = float(fy_matches[-1][2]) if fy_matches else None
    else:
        fy0 = float(fy_matches[-1][1])
    err_pct = abs(fy0 - W_target_N) / W_target_N * 100.0 if fy0 is not None else None
    gate = {
        "rc": rc,
        "transcript": str(trn) if trn else None,
        "target_buoyancy_N": W_target_N,
        "step0_Fy_N": fy0,
        "rel_error_pct": err_pct,
        "orphan_lines": orphans[-10:],
        "base_exists": (SUB_DIR / "sub310_base.cas.h5").exists(),
    }
    (SUB_DIR / "mesh_gate_report.json").write_text(json.dumps(gate, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(gate, indent=2))


if __name__ == "__main__":
    main()
