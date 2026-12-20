"""Unified-window timestep convergence audit for PROP310 dt=0.005s vs dt=0.0025s."""
from __future__ import annotations
import os
from pathlib import Path as _Path
_REPO_ROOT = _Path(__file__).resolve().parents[3]

import json
from pathlib import Path
import numpy as np

PROP_DIR = Path(_REPO_ROOT / "CFD" / "Surface_Propulsion")
OUT_DIR = Path(_REPO_ROOT / "CFD" / "Static_Float" / "verify_scripts")


def load_case(name: str):
    cdir = PROP_DIR / name
    arr = np.loadtxt(cdir / "combined_motion.6dof", comments="#")
    t = arr[:, 0]
    cg = arr[:, 1:4]
    th = arr[:, 4:7]
    vof_path = cdir / "thruster_vof_log.csv"
    vof = np.loadtxt(vof_path, delimiter=",") if vof_path.exists() else None
    return t, cg, th, vof


def main():
    t1, cg1, th1, vof1 = load_case("case_C_0p15N")
    t2, cg2, th2, vof2 = load_case("case_C_0p15N_dt0p0025")

    # Compare initial conditions and ramp start
    init_diff_cg_mm = float(np.linalg.norm(cg1[0] - cg2[0]) * 1000.0)
    init_diff_th_deg = float(np.max(np.abs(th1[0] - th2[0])))

    # Evaluate on unified time grid [0.05, 0.25, 0.50, 0.75, 1.00] s
    # Use central finite difference over ±0.02s window for apples-to-apples velocity
    def vel_window(t, z, t_eval, hw=0.02):
        za = np.interp(t_eval - hw, t, z)
        zb = np.interp(t_eval + hw, t, z)
        return (zb - za) / (2.0 * hw)

    rows = []
    for te in [0.10, 0.20, 0.40, 0.60, 0.80, 0.98]:
        dz1 = float(np.interp(te, t1, cg1[:, 2] - cg1[0, 2]))
        dz2 = float(np.interp(te, t2, cg2[:, 2] - cg2[0, 2]))
        vz1 = float(vel_window(t1, cg1[:, 2], te))
        vz2 = float(vel_window(t2, cg2[:, 2], te))
        p1 = float(np.interp(te, t1, -th1[:, 0]))
        p2 = float(np.interp(te, t2, -th2[:, 0]))
        rows.append({
            "t_s": te,
            "dz_005_m": dz1, "dz_0025_m": dz2,
            "dz_rel_diff_pct": (dz2 - dz1) / max(abs(dz1), 1e-6) * 100.0,
            "vz_005_mps": vz1, "vz_0025_mps": vz2,
            "vz_rel_diff_pct": (vz2 - vz1) / max(abs(vz1), 1e-6) * 100.0,
            "pitch_005_deg": p1, "pitch_0025_deg": p2,
            "pitch_diff_deg": p2 - p1,
        })

    # Check thrust integral over [0, 1.0] s
    imp1 = float(np.trapezoid(vof1[:, 5] + vof1[:, 6], vof1[:, 0] - 3.80)) if vof1 is not None else None
    imp2 = float(np.trapezoid(vof2[:, 5] + vof2[:, 6], vof2[:, 0] - 3.80)) if vof2 is not None else None

    out = {
        "init_diff_cg_mm": init_diff_cg_mm,
        "init_diff_th_deg": init_diff_th_deg,
        "t1_range": [float(t1[0]), float(t1[-1]), len(t1)],
        "t2_range": [float(t2[0]), float(t2[-1]), len(t2)],
        "vof_impulse_dt005_Ns": imp1,
        "vof_impulse_dt0025_Ns": imp2,
        "unified_window_comparison": rows,
    }
    (OUT_DIR / "dt_convergence_audit.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
