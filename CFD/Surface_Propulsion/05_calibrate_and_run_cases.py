"""Seamless static-float -> propulsion runner with momentum-source conservation & calibration."""
from __future__ import annotations

import argparse
import json
import shutil
from pathlib import Path

from run_prop310_case import BASE_DIR, run_segment, stitch_motion


def read_static_eq_time() -> float:
    dof = BASE_DIR / "v2_sym_hex" / "combined_motion.6dof"
    last_t = None
    for ln in dof.read_text(encoding="utf-8").splitlines():
        ln = ln.strip()
        if ln and not ln.startswith("#"):
            toks = ln.split()
            if len(toks) == 7:
                last_t = float(toks[0])
    assert last_t is not None, "No valid rows in v2_sym_hex/combined_motion.6dof"
    return last_t


def stage_case_udf(case_dir: Path, thrust_per_prop: float, t_start_flow: float,
                   enable_mom: int = 1, corr_factor: float = 1.0) -> str:
    src = (BASE_DIR / "prop310_propulsion_template.c").read_text(encoding="utf-8")
    src = src.replace("#define THRUST_PER_PROP 0.150000", f"#define THRUST_PER_PROP {thrust_per_prop:.6f}")
    src = src.replace("#define T_START_FLOW    1.200000", f"#define T_START_FLOW    {t_start_flow:.6f}")
    src = src.replace("#define ENABLE_MOM_SOURCE 1", f"#define ENABLE_MOM_SOURCE {enable_mom}")
    src = src.replace("#define THRUST_CORR_FACTOR 1.000000", f"#define THRUST_CORR_FACTOR {corr_factor:.6f}")
    udf_path = case_dir / "prop310_case_udf.c"
    udf_path.write_text(src, encoding="utf-8")
    return udf_path.name


def write_first_seg_journal(case_dir: Path, prefix: str, in_cas: str, out_cas: str,
                            steps: int, dt: float, max_iter: int, udf_file: str) -> Path:
    lines = [
        "/define/user-defined/use-built-in-compiler? yes",
        f'/define/user-defined/compiled-functions compile libudf_prop310 yes {udf_file} "" ""',
        f"/file/read-case-data {in_cas}",
        '/define/user-defined/function-hooks/adjust monitor_thruster_vof::libudf_prop310 ""',
        '/define/user-defined/function-hooks/execute-at-end log_thruster_vof::libudf_prop310 ""',
        '/define/boundary-conditions/set/fluid robot-fluid () mixture sources? yes source-terms 1 no yes "thruster_xmom::libudf_prop310" 1 no yes "thruster_ymom::libudf_prop310" 1 no yes "thruster_zmom::libudf_prop310" 0 0 q',
        f"/define/dynamic-mesh/controls/six-dof-parameters/motion-history-file-name {prefix}",
        f"/solve/set/time-step {dt}",
        "/report/forces/wall-moments no robot-wall () 0 0 0 1 0 0 no",
        "/report/forces/wall-forces no robot-wall () 0 0 1 no",
    ]
    for _ in range(steps):
        lines.extend((
            f"/solve/dual-time-iterate 1 {max_iter}",
            "/report/forces/wall-moments no robot-wall () 0 0 0 1 0 0 no",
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
        "/report/forces/wall-moments no robot-wall () 0 0 0 1 0 0 no",
        "/report/forces/wall-forces no robot-wall () 0 0 1 no",
    ]
    for _ in range(steps):
        lines.extend((
            f"/solve/dual-time-iterate 1 {max_iter}",
            "/report/forces/wall-moments no robot-wall () 0 0 0 1 0 0 no",
            "/report/forces/wall-forces no robot-wall () 0 0 1 no",
        ))
    lines.extend([f"/file/write-case-data {out_cas}", "/exit yes"])
    jpath = case_dir / f"{prefix}.jou"
    jpath.write_text("\n".join(lines) + "\n", encoding="ascii")
    return jpath


def run_case(name: str, thrust_per_prop: float, dt: float, total_time: float,
             seg_steps: int, max_iter: int = 20, enable_mom: int = 1, corr_factor: float = 1.0) -> None:
    case_dir = BASE_DIR / name
    case_dir.mkdir(parents=True, exist_ok=True)
    for fn, src_fn in (("static_float_eq.cas.h5", "static_float_verified.cas.h5"),
                       ("static_float_eq.dat.h5", "static_float_verified.dat.h5")):
        dst = case_dir / fn
        if not dst.exists():
            shutil.copyfile(BASE_DIR / "v2_sym_hex" / src_fn, dst)

    t_start_flow = read_static_eq_time()
    udf_file = stage_case_udf(case_dir, thrust_per_prop, t_start_flow, enable_mom, corr_factor)
    n_segs = int(round(total_time / (dt * seg_steps)))
    progress = {"case": name, "thrust_per_prop_N": thrust_per_prop, "dt_s": dt,
                "t_start_flow": t_start_flow, "enable_mom": enable_mom, "corr_factor": corr_factor, "segments": []}

    in_cas = "static_float_eq.cas.h5"
    for s in range(1, n_segs + 1):
        prefix = f"seg_{s:02d}"
        out_cas = f"step_{s * seg_steps:04d}.cas.h5"
        if s == 1:
            jpath = write_first_seg_journal(case_dir, prefix, in_cas, out_cas, seg_steps, dt, max_iter, udf_file)
        else:
            jpath = write_cont_seg_journal(case_dir, prefix, in_cas, out_cas, seg_steps, dt, max_iter)
        res = run_segment(case_dir, jpath, prefix, out_cas, seg_steps)
        progress["segments"].append(res)
        stitch_motion(case_dir, s, t_start_flow)
        (case_dir / "progress_summary.json").write_text(json.dumps(progress, indent=2) + "\n", encoding="utf-8")
        print(f"[{name} {prefix}] DONE in {res['elapsed_s']}s ({res['s_per_step']} s/step), t_flow={res['last_flow_time_s']:.3f}s", flush=True)
        in_cas = out_cas


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("case", choices=("calib_on", "calib_off", "case_C_0p15N", "case_C_0p15N_dt0p0025", "case_A_0p05N", "case_B_0p10N", "case_D_0p20N"))
    parser.add_argument("--corr", type=float, default=1.0)
    args = parser.parse_args()
    if args.case == "calib_on":
        run_case("calib_on", 0.15, 0.005, 0.05, 10, enable_mom=1, corr_factor=1.0)
    elif args.case == "calib_off":
        run_case("calib_off", 0.15, 0.005, 0.05, 10, enable_mom=0, corr_factor=1.0)
    elif args.case == "case_C_0p15N":
        run_case("case_C_0p15N", 0.15, 0.005, 5.0, 100, corr_factor=args.corr)
    elif args.case == "case_C_0p15N_dt0p0025":
        run_case("case_C_0p15N_dt0p0025", 0.15, 0.0025, 1.0, 100, corr_factor=args.corr)
    elif args.case == "case_A_0p05N":
        run_case("case_A_0p05N", 0.05, 0.005, 5.0, 100, corr_factor=args.corr)
    elif args.case == "case_B_0p10N":
        run_case("case_B_0p10N", 0.10, 0.005, 5.0, 100, corr_factor=args.corr)
    elif args.case == "case_D_0p20N":
        run_case("case_D_0p20N", 0.20, 0.005, 5.0, 100, corr_factor=args.corr)
