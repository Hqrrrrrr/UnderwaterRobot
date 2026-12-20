"""Verify static-float convergence over 0 -> 3.80 s (last 1.0 s window) on v2_sym_hex and compare vs v1 & FLOAT310."""
import os
from pathlib import Path as _Path
_REPO_ROOT = _Path(__file__).resolve().parents[3]
import json
from pathlib import Path
import h5py
import numpy as np

BASE_DIR = Path(_REPO_ROOT / "CFD" / "Surface_Propulsion")
V2_DIR = BASE_DIR / "v2_sym_hex"
M_KG = 0.654320240645
G_ACC = 9.81


def main():
    rows = []
    for ln in (V2_DIR / "combined_motion.6dof").read_text(encoding="utf-8").splitlines():
        ln = ln.strip()
        if ln and not ln.startswith("#"):
            toks = ln.split()
            if len(toks) == 7:
                rows.append([float(x) for x in toks])
    arr = np.array(rows)
    t = arr[:, 0]
    last_1s = arr[t >= t[-1] - 1.0]

    pitch = -arr[:, 4]  # +bow-up
    yaw = arr[:, 5]
    roll = arr[:, 6]
    dt = np.diff(t)
    dpitch_dt = np.diff(pitch) / dt
    droll_dt = np.diff(roll) / dt
    dyaw_dt = np.diff(yaw) / dt
    mask_1s = t[1:] >= t[-1] - 1.0

    with h5py.File(V2_DIR / "static_float_verified.dat.h5", "r") as h5:
        vof_water = h5["results/1/phase-3/cells/SV_VOF/1"][:]
        p_cells = h5["results/1/phase-1/cells/SV_P/1"][:]
        u_cells = h5["results/1/phase-1/cells/SV_U/1"][:]
        v_cells = h5["results/1/phase-1/cells/SV_V/1"][:]
        w_cells = h5["results/1/phase-1/cells/SV_W/1"][:]
        vmag = np.sqrt(u_cells**2 + v_cells**2 + w_cells**2)

    n_bg = 66 * 52 * 184
    bg_vof = vof_water[:n_bg].reshape((66, 52, 184))
    bg_vmag = vmag[:n_bg].reshape((66, 52, 184))

    report = {
        "final_time_s": float(t[-1]),
        "final_pose": {
            "cg_m": arr[-1, 1:4].tolist(),
            "pitch_bow_up_deg": float(pitch[-1]),
            "roll_deg": float(roll[-1]),
            "yaw_deg": float(yaw[-1]),
        },
        "last_1s_convergence": {
            "pitch_p2p_deg": float(np.ptp(-last_1s[:, 4])),
            "roll_p2p_deg": float(np.ptp(last_1s[:, 6])),
            "yaw_p2p_deg": float(np.ptp(last_1s[:, 5])),
            "heave_p2p_mm": float(np.ptp(last_1s[:, 2]) * 1000.0),
            "mean_abs_dpitch_dt_degps": float(np.mean(np.abs(dpitch_dt[mask_1s]))),
            "mean_abs_droll_dt_degps": float(np.mean(np.abs(droll_dt[mask_1s]))),
            "mean_abs_dyaw_dt_degps": float(np.mean(np.abs(dyaw_dt[mask_1s]))),
            "max_abs_dx_mm": float(np.max(np.abs(last_1s[:, 1])) * 1000.0),
            "max_abs_dz_mm": float(np.max(np.abs(last_1s[:, 3])) * 1000.0),
        },
        "field_check": {
            "top_layer_max_water_vof": float(bg_vof[:, -1, :].max()),
            "top_layer_max_vmag_mps": float(bg_vmag[:, -1, :].max()),
            "far_field_max_vmag_mps": float(bg_vmag[-1, :, -1].max()),
            "p_min_Pa": float(np.min(p_cells)),
            "p_max_Pa": float(np.max(p_cells)),
        },
        "comparison": {
            "FLOAT310_hydrostatic": {"pitch_deg": 0.1635, "roll_deg": 0.040},
            "v1_cartesian_1p20s": {"pitch_deg": 2.7995, "roll_deg": 0.7497},
            "v2_sym_hex_final": {"pitch_deg": float(pitch[-1]), "roll_deg": float(roll[-1])},
        },
    }
    (V2_DIR / "static_convergence_report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
