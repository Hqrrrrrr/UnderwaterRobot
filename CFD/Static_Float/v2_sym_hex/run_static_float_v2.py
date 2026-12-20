"""Segmented guarded static-float equilibration & extended undamped 6DOF convergence check (0 -> 3.80 s) on v2_sym_hex."""
import os
from pathlib import Path as _Path
_REPO_ROOT = _Path(__file__).resolve().parents[3]
import json
import shutil
import sys
from pathlib import Path

BASE_DIR = Path(_REPO_ROOT / "CFD" / "Surface_Propulsion")
V2_DIR = BASE_DIR / "v2_sym_hex"
sys.path.insert(0, str(BASE_DIR))
from run_prop310_case import run_segment, stitch_motion


def main():
    # Copy pure static-float UDF (zero thrust ever!)
    shutil.copyfile(BASE_DIR / "prop310_udf.c", V2_DIR / "prop310_udf.c")
    # Remove any old libudf_prop310 so seg_01 compiles cleanly
    lib_dir = V2_DIR / "libudf_prop310"
    if lib_dir.exists():
        shutil.rmtree(lib_dir)

    # Seg 01: 0 -> 0.80 s (160 steps) damped 3DOF settling
    j1 = V2_DIR / "seg_01.jou"
    lines1 = [
        "/file/read-case tank_robot_overset.msh",
        "/mesh/check",
        "/define/boundary-conditions/zone-type overset-boundary overset",
        "/define/overset-interfaces/create robot-interface tank-fluid () robot-fluid () no",
        "/define/overset-interfaces/options/verbosity 2",
        "/define/models/unsteady-1st-order yes",
        "/define/models/viscous/kw-sst yes",
        "/define/operating-conditions/gravity yes 0 -9.81 0",
        "/define/operating-conditions/operating-density? yes 0",
        "/define/models/multiphase/model vof",
        "/define/models/multiphase/volume-fraction-parameters implicit 1e-6",
        "/define/models/multiphase/body-force-formulation yes",
        "/define/materials/copy fluid water-liquid",
        "/define/materials/change-create water-liquid water-liquid yes constant 1000 no no no no no no",
        "/define/phases/set-domain-properties/phase-domains/phase-2 material yes water-liquid",
        "/define/user-defined/use-built-in-compiler? yes",
        '/define/user-defined/compiled-functions compile libudf_prop310 yes prop310_udf.c "" ""',
        "/define/user-defined/compiled-functions load libudf_prop310",
        '/define/user-defined/function-hooks/initialization still_water::libudf_prop310 ""',
        '/define/user-defined/function-hooks/adjust monitor_thruster_vof::libudf_prop310 ""',
        "/solve/set/discretization-scheme/pressure 14",
        "/solve/initialize/initialize-flow",
        "/solve/patch mixture tank-fluid robot-fluid () omega 10.0",
        "/solve/patch mixture tank-fluid robot-fluid () k 1e-5",
        "/define/dynamic-mesh/dynamic-mesh? yes no yes no no",
        "/define/dynamic-mesh/controls/smoothing? no",
        "/define/dynamic-mesh/controls/six-dof-parameters/x-component-of-gravity 0",
        "/define/dynamic-mesh/controls/six-dof-parameters/y-component-of-gravity -9.81",
        "/define/dynamic-mesh/controls/six-dof-parameters/z-component-of-gravity 0",
        "/define/dynamic-mesh/controls/six-dof-parameters/motion-history? yes",
        "/define/dynamic-mesh/controls/six-dof-parameters/motion-history-file-name seg_01",
        "/define/dynamic-mesh/zones/create robot-wall rigid-body robot_static_stage::libudf_prop310 no yes no no 0.0 -0.030726622 0.0 0 0 0 1 0 0 0 0 0 0 robot-fluid constant 0 no no",
        "/define/dynamic-mesh/zones/create robot-fluid rigid-body robot_static_stage::libudf_prop310 yes yes no 0.0 -0.030726622 0.0 0 0 0 1 0 0 0 0 0 0",
        "/solve/set/time-step 0.005",
        "/report/forces/wall-forces no robot-wall () 0 1 0 no",
    ]
    for _ in range(160):
        lines1.extend((
            "/solve/dual-time-iterate 1 20",
            "/report/forces/wall-moments no robot-wall () 0 0 0 1 0 0 no",
            "/report/forces/wall-forces no robot-wall () 0 1 0 no",
        ))
    lines1.extend(["/file/write-case-data static_0p80s.cas.h5", "/exit yes"])
    j1.write_text("\n".join(lines1) + "\n", encoding="ascii")

    res1 = run_segment(V2_DIR, j1, "seg_01", "static_0p80s.cas.h5", 160)
    print(f"[v2 seg_01 0->0.80s] DONE in {res1['elapsed_s']}s ({res1['s_per_step']} s/step)", flush=True)

    # Seg 02..04: 3 x 200 steps (0.80 -> 3.80 s) pure undamped 6DOF free float (zero thrust!)
    in_cas = "static_0p80s.cas.h5"
    progress = [res1]
    for s, out_cas in [(2, "static_1p80s.cas.h5"), (3, "static_2p80s.cas.h5"), (4, "static_float_verified.cas.h5")]:
        prefix = f"seg_{s:02d}"
        jpath = V2_DIR / f"{prefix}.jou"
        lines = [
            f"/file/read-case-data {in_cas}",
            f"/define/dynamic-mesh/controls/six-dof-parameters/motion-history-file-name {prefix}",
            "/solve/set/time-step 0.005",
        ]
        for _ in range(200):
            lines.extend((
                "/solve/dual-time-iterate 1 20",
                "/report/forces/wall-moments no robot-wall () 0 0 0 1 0 0 no",
                "/report/forces/wall-forces no robot-wall () 0 1 0 no",
            ))
        lines.extend([f"/file/write-case-data {out_cas}", "/exit yes"])
        jpath.write_text("\n".join(lines) + "\n", encoding="ascii")
        res = run_segment(V2_DIR, jpath, prefix, out_cas, 200)
        progress.append(res)
        stitch_motion(V2_DIR, s, 0.0)
        (V2_DIR / "static_progress.json").write_text(json.dumps(progress, indent=2), encoding="utf-8")
        print(f"[v2 {prefix}] DONE in {res['elapsed_s']}s ({res['s_per_step']} s/step), t_flow={res['last_flow_time_s']:.3f}s", flush=True)
        in_cas = out_cas


if __name__ == "__main__":
    main()
