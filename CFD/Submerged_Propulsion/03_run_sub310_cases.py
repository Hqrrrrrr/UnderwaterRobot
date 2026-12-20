"""Segmented guarded Fluent 2022 R1 runner for SUB310 submerged 6DOF cases."""
from __future__ import annotations
import os
from pathlib import Path as _Path
_REPO_ROOT = _Path(__file__).resolve().parents[2]

import argparse
import importlib.util
import json
import re
import shutil
import time
from pathlib import Path

SUB_DIR = Path(_REPO_ROOT / "CFD" / "Submerged_Propulsion")

spec = importlib.util.spec_from_file_location("mg", SUB_DIR / "02b_mesh_gate_and_base.py")
mg = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mg)


def stitch_motion(case_dir: Path, n_segs: int) -> Path:
    rows = []
    for s in range(1, n_segs + 1):
        candidates = sorted(case_dir.glob(f"seg_{s:02d}*.6dof"))
        if not candidates:
            continue
        for ln in candidates[-1].read_text(encoding="utf-8", errors="replace").splitlines():
            ln = ln.strip()
            if ln and not ln.startswith("#"):
                toks = ln.split()
                if len(toks) == 7:
                    try:
                        vals = [float(x) for x in toks]
                        rows.append(vals)
                    except ValueError:
                        pass
    # Deduplicate by time keeping last
    by_t = {}
    for r in rows:
        by_t[round(r[0], 6)] = r
    ordered = [by_t[k] for k in sorted(by_t)]
    out = case_dir / "combined_motion.6dof"
    lines = ["# t_s cg_x cg_y cg_z th_x_deg th_y_deg th_z_deg"]
    for r in ordered:
        lines.append(" ".join(f"{x:.8g}" for x in r))
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out


def parse_last_flow_time(txt: str) -> float | None:
    ms = re.findall(r"Flow time\s*=\s*([-\d.eE+]+)s", txt)
    return float(ms[-1]) if ms else None


def run_segment(case_dir: Path, jpath: Path, prefix: str, out_cas: str, steps: int, timeout_s: int = 3600, stall_s: int = 420) -> dict:
    t0 = time.time()
    rc, trn, txt = mg.run_fluent_guarded(case_dir, jpath, timeout_s=timeout_s, stall_s=stall_s)
    elapsed = time.time() - t0
    ok = (rc == 0) and (case_dir / out_cas).exists()
    t_last = parse_last_flow_time(txt)
    if not ok:
        raise RuntimeError(f"Segment {prefix} failed (rc={rc}, out_exists={(case_dir/out_cas).exists()}, trn={trn})")
    return {
        "segment": prefix,
        "rc": rc,
        "elapsed_s": round(elapsed, 1),
        "s_per_step": round(elapsed / max(steps, 1), 2),
        "last_flow_time_s": t_last,
        "transcript": trn.name if trn else None,
        "out_cas": out_cas,
    }


def write_first_seg_journal(case_dir: Path, prefix: str, in_cas: str, out_cas: str,
                            steps: int, dt: float, max_iter: int, udf_file: str,
                            enable_mom: bool, init_euler_axis_angle: tuple[float, float, float, float] | None = None) -> Path:
    lines = [
        "/define/user-defined/use-built-in-compiler? yes",
        f'/define/user-defined/compiled-functions compile libudf_sub310 yes {udf_file} "" ""',
        f"/file/read-case-data {in_cas}",
    ]
    if init_euler_axis_angle is not None:
        # Update orientation via recreate rigid-body zones only for initial disturbance cases
        ax, ay, az, ang_rad = init_euler_axis_angle
        lines.extend([
            "/define/dynamic-mesh/zones/delete robot-wall",
            "/define/dynamic-mesh/zones/delete robot-fluid",
            f"/define/dynamic-mesh/zones/create robot-wall rigid-body robot_sub_6dof::libudf_sub310 no yes no no 0.0 -0.50 0.0 {ax:.6f} {ay:.6f} {az:.6f} {ang_rad:.8f} 0 0 0 0 0 0 robot-fluid constant 0 no no",
            f"/define/dynamic-mesh/zones/create robot-fluid rigid-body robot_sub_6dof::libudf_sub310 yes yes no 0.0 -0.50 0.0 {ax:.6f} {ay:.6f} {az:.6f} {ang_rad:.8f} 0 0 0 0 0 0",
        ])
    lines.extend([
        '/define/user-defined/function-hooks/adjust update_thruster_disk::libudf_sub310 ""',
        '/define/user-defined/function-hooks/execute-at-end log_thruster_sub::libudf_sub310 ""',
    ])
    if enable_mom:
        lines.append(
            '/define/boundary-conditions/set/fluid robot-fluid () sources? yes source-terms '
            '0 '
            '1 no yes "thruster_xmom::libudf_sub310" '
            '1 no yes "thruster_ymom::libudf_sub310" '
            '1 no yes "thruster_zmom::libudf_sub310" '
            '0 0 q'
        )
    lines.extend([
        f"/define/dynamic-mesh/controls/six-dof-parameters/motion-history-file-name {prefix}",
        f"/solve/set/time-step {dt}",
        "/report/forces/wall-moments no robot-wall () 0 -0.50 0 1 0 0 no",
        "/report/forces/wall-forces no robot-wall () 0 0 1 no",
    ])
    for _ in range(steps):
        lines.extend((
            f"/solve/dual-time-iterate 1 {max_iter}",
            "/report/forces/wall-moments no robot-wall () 0 -0.50 0 1 0 0 no",
            "/report/forces/wall-forces no robot-wall () 0 0 1 no",
        ))
    lines.extend([f"/file/write-case-data {out_cas}", "/exit yes"])
    jpath = case_dir / f"{prefix}.jou"
    jpath.write_text("\n".join(lines) + "\n", encoding="ascii")
    return jpath


def write_cont_seg_journal(case_dir: Path, prefix: str, in_cas: str, out_cas: str,
                           steps: int, dt: float, max_iter: int) -> Path:
    lines = [
        f"/file/read-case-data {in_cas}",
        f"/define/dynamic-mesh/controls/six-dof-parameters/motion-history-file-name {prefix}",
        f"/solve/set/time-step {dt}",
    ]
    for _ in range(steps):
        lines.extend((
            f"/solve/dual-time-iterate 1 {max_iter}",
            "/report/forces/wall-moments no robot-wall () 0 -0.50 0 1 0 0 no",
            "/report/forces/wall-forces no robot-wall () 0 0 1 no",
        ))
    lines.extend([f"/file/write-case-data {out_cas}", "/exit yes"])
    jpath = case_dir / f"{prefix}.jou"
    jpath.write_text("\n".join(lines) + "\n", encoding="ascii")
    return jpath


def run_case(name: str, thrust_per_prop: float, dt: float, total_time: float, seg_steps: int,
             max_iter: int = 18, enable_mom: bool = True,
             init_axis_angle: tuple[float, float, float, float] | None = None,
             resume_only: bool = True) -> None:
    params = json.loads((SUB_DIR / "sub310_params.json").read_text(encoding="utf-8"))
    case_dir = SUB_DIR / name
    case_dir.mkdir(parents=True, exist_ok=True)
    for fn in ("sub310_base.cas.h5", "sub310_base.dat.h5"):
        dst = case_dir / fn
        if not dst.exists():
            shutil.copyfile(SUB_DIR / fn, dst)

    udf_file = mg.stage_udf(case_dir, params, thrust_per_prop=thrust_per_prop, t_start_flow=0.0,
                            ramp_time=0.20, enable_mom=1 if enable_mom else 0, robot_zone_id=7)

    n_segs = int(round(total_time / (dt * seg_steps)))
    prog_path = case_dir / "progress_summary.json"
    if prog_path.exists() and resume_only:
        progress = json.loads(prog_path.read_text(encoding="utf-8"))
    else:
        progress = {"case": name, "thrust_per_prop_N": thrust_per_prop, "dt_s": dt,
                    "total_time_s": total_time, "enable_mom": enable_mom, "segments": []}

    done_segs = {s["segment"] for s in progress["segments"] if (case_dir / s["out_cas"]).exists()}
    in_cas = "sub310_base.cas.h5"
    for s in range(1, n_segs + 1):
        prefix = f"seg_{s:02d}"
        out_cas = f"step_{s * seg_steps:04d}.cas.h5"
        if prefix in done_segs and (case_dir / out_cas).exists():
            in_cas = out_cas
            continue
        if s == 1:
            jpath = write_first_seg_journal(case_dir, prefix, in_cas, out_cas, seg_steps, dt, max_iter, udf_file, enable_mom, init_axis_angle)
        else:
            jpath = write_cont_seg_journal(case_dir, prefix, in_cas, out_cas, seg_steps, dt, max_iter)
        res = run_segment(case_dir, jpath, prefix, out_cas, seg_steps)
        progress["segments"].append(res)
        stitch_motion(case_dir, s)
        prog_path.write_text(json.dumps(progress, indent=2) + "\n", encoding="utf-8")
        print(f"[{name} {prefix}] DONE in {res['elapsed_s']}s ({res['s_per_step']} s/step), t_flow={res['last_flow_time_s']}", flush=True)
        in_cas = out_cas


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("case", choices=(
        "smoke_2step", "SUB_A_0N", "SUB_B_0p15N", "SUB_B_extend10s",
        "SUB_C_0p05N", "SUB_D_0p10N", "SUB_E_0p20N",
        "SUB_DIST_P5", "SUB_DIST_M5", "SUB_DIST_RL5", "SUB_DIST_RR5",
    ))
    args = ap.parse_args()
    import math
    deg5 = math.radians(5.0)
    if args.case == "smoke_2step":
        run_case("smoke_2step", 0.15, 0.005, 0.01, 2, enable_mom=True, resume_only=False)
    elif args.case == "SUB_A_0N":
        run_case("SUB_A_0N", 0.0, 0.005, 5.0, 100, enable_mom=False)
    elif args.case == "SUB_B_0p15N":
        run_case("SUB_B_0p15N", 0.15, 0.005, 5.0, 100, enable_mom=True)
    elif args.case == "SUB_B_extend10s":
        run_case("SUB_B_0p15N", 0.15, 0.005, 10.0, 100, enable_mom=True, resume_only=True)
    elif args.case == "SUB_C_0p05N":
        run_case("SUB_C_0p05N", 0.05, 0.01, 5.0, 50, max_iter=12, enable_mom=True)
    elif args.case == "SUB_D_0p10N":
        run_case("SUB_D_0p10N", 0.10, 0.01, 5.0, 50, max_iter=12, enable_mom=True)
    elif args.case == "SUB_E_0p20N":
        run_case("SUB_E_0p20N", 0.20, 0.01, 5.0, 50, max_iter=12, enable_mom=True)
    elif args.case == "SUB_DIST_P5":
        # +5 deg bow-up => theta_x = -5 deg
        run_case("SUB_DIST_P5", 0.0, 0.01, 5.0, 50, max_iter=12, enable_mom=False, init_axis_angle=(-1.0, 0.0, 0.0, deg5))
    elif args.case == "SUB_DIST_M5":
        run_case("SUB_DIST_M5", 0.0, 0.01, 5.0, 50, max_iter=12, enable_mom=False, init_axis_angle=(1.0, 0.0, 0.0, deg5))
    elif args.case == "SUB_DIST_RL5":
        run_case("SUB_DIST_RL5", 0.0, 0.01, 5.0, 50, max_iter=12, enable_mom=False, init_axis_angle=(0.0, 0.0, 1.0, deg5))
    elif args.case == "SUB_DIST_RR5":
        run_case("SUB_DIST_RR5", 0.0, 0.01, 5.0, 50, max_iter=12, enable_mom=False, init_axis_angle=(0.0, 0.0, -1.0, deg5))


if __name__ == "__main__":
    main()
