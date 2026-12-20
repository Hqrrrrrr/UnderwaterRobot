"""Independent discrete-geometry hydrostatics & mesh-refinement pitch bias decomposition."""
from __future__ import annotations
import os
from pathlib import Path as _Path
_REPO_ROOT = _Path(__file__).resolve().parents[3]

import json
import sys
from pathlib import Path

import numpy as np
from scipy.ndimage import label

PROP_DIR = Path(_REPO_ROOT / "CFD" / "Surface_Propulsion")
OUT_DIR = Path(_REPO_ROOT / "CFD" / "Static_Float" / "verify_scripts")

sys.path.insert(0, str(PROP_DIR))
import importlib.util
spec = importlib.util.spec_from_file_location("bco", PROP_DIR / "02_build_cartesian_overset.py")
bco = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bco)


def build_hex_solid_grid(vol_xyz: np.ndarray, rb: dict, h_core_m: float, mode: str = "exact"):
    x_pos = bco.grid_axis((0.0, 0.085, h_core_m), (0.085, 0.145, 0.010))
    x = np.concatenate([-x_pos[::-1][:-1], x_pos])
    y_bot = bco.grid_axis((-0.105, -0.062, 0.009), (-0.062, -0.025, h_core_m))
    y_wl = bco.grid_axis((-0.025, 0.0, h_core_m), (0.0, 0.025, h_core_m))
    y_top = bco.grid_axis((0.025, 0.075, 0.009))
    y = np.concatenate([y_bot[:-1], y_wl, y_top[1:]])
    z = bco.grid_axis((-0.205, -0.135, 0.010), (-0.135, 0.115, h_core_m), (0.115, 0.175, 0.010))

    offset_mm = np.array(rb["fluent_translation_offset_mm"])
    dx, dy, dz = np.diff(x), np.diff(y), np.diff(z)
    vols = dx[:, None, None] * dy[None, :, None] * dz[None, None, :]

    def overlap_weights_1d(edges_m, origin_mm, n_vox, h_mm=0.25):
        edges_mm = edges_m * 1000.0
        a = edges_mm[:-1, None]
        b = edges_mm[1:, None]
        v0 = origin_mm + np.arange(n_vox)[None, :] * h_mm
        v1 = v0 + h_mm
        return (np.maximum(0.0, np.minimum(b, v1) - np.maximum(a, v0)) / (b - a)).astype(np.float32)

    wx = overlap_weights_1d(x + offset_mm[0] / 1000.0, -84.0, 672)
    wy = overlap_weights_1d(y + offset_mm[1] / 1000.0, -38.0, 288)
    wz = overlap_weights_1d(z + offset_mm[2] / 1000.0, -246.0, 1000)

    tmp1 = np.tensordot(vol_xyz.astype(np.float32), wz, axes=([2], [1]))
    tmp2 = np.tensordot(wy, tmp1, axes=([1], [1]))
    occ = np.tensordot(wx, tmp2, axes=([1], [1]))

    best_thr, best_diff = 0.50, 1e9
    for thr in np.linspace(0.40, 0.60, 41):
        blk = occ >= thr
        fld, _ = label(~blk)
        act = (fld == fld[0, 0, 0])
        disp_cm3 = float(vols[~act].sum() * 1e6)
        diff = abs(disp_cm3 - rb["float310_ref"]["V_cm3"])
        if diff < best_diff:
            best_diff = diff
            best_thr = float(thr)

    blocked = occ >= best_thr
    fld, _ = label(~blocked)
    active = (fld == fld[0, 0, 0])
    solid = ~active

    cx = 0.5 * (x[:-1] + x[1:]) * 1000.0 + offset_mm[0]
    cy = 0.5 * (y[:-1] + y[1:]) * 1000.0 + offset_mm[1]
    cz = 0.5 * (z[:-1] + z[1:]) * 1000.0 + offset_mm[2]
    GX, GY, GZ = np.meshgrid(cx, cy, cz, indexing="ij")
    pts_mm = np.column_stack([GX[solid], GY[solid], GZ[solid]])
    v_cm3 = vols[solid] * 1e6
    dy_mm = np.broadcast_to(dy[None, :, None] * 1000.0, solid.shape)[solid]
    return int(active.sum()), int(solid.sum()), best_thr, pts_mm, v_cm3, dy_mm


def solve_floating_equilibrium(pts_mm: np.ndarray, v_cm3: np.ndarray, dy_mm: np.ndarray, M_g: float, G_mm: np.ndarray):
    """Solve 3-equation floating equilibrium (pitch, roll, waterline y) on discrete hex cells."""
    V_tot = float(v_cm3.sum())
    B_sub = (pts_mm * v_cm3[:, None]).sum(axis=0) / V_tot

    def rot(a, b):
        ca, sa = np.cos(a), np.sin(a)
        cb, sb = np.cos(b), np.sin(b)
        return np.array([[cb, -sb, 0], [sb, cb, 0], [0, 0, 1]]) @ np.array([[1, 0, 0], [0, ca, sa], [0, -sa, ca]])

    def residual(q):
        a, b, h = q
        R = rot(a, b)
        yw = pts_mm @ R[1]
        # smooth linear overlap over cell vertical thickness
        frac = np.clip((h - yw) / np.maximum(dy_mm, 0.5) + 0.5, 0.0, 1.0)
        vw = v_cm3 * frac
        buoy = float(vw.sum())
        Bw = (vw @ pts_mm) / max(buoy, 1e-6)
        u = R @ (Bw - G_mm)
        return np.array([u[2], u[0], buoy - M_g]), Bw, buoy, R

    q = np.array([0.02, 0.0, 22.7])
    for _ in range(15):
        f, Bw, buoy, R = residual(q)
        if np.max(np.abs(f)) < 1e-5:
            break
        D = np.array([0.0005, 0.0005, 0.02])
        J = np.column_stack([(residual(q + v)[0] - f) / d for v, d in zip(np.diag(D), D)])
        q -= np.linalg.solve(J, f)

    f, Bw, buoy, R = residual(q)
    # Submerged pitch equilibrium (pure BG)
    BG_sub = B_sub - G_mm
    sub_pitch_deg = float(np.degrees(np.arctan2(BG_sub[2], BG_sub[1])))
    # Waterplane area & moments of inertia near waterline
    yw = pts_mm @ R[1]
    wl_mask = np.abs(yw - q[2]) <= 0.5 * np.maximum(dy_mm, 0.5)
    a_wp_cm2 = float((v_cm3[wl_mask] / (np.maximum(dy_mm[wl_mask], 0.5) / 10.0)).sum()) if wl_mask.any() else 0.0
    if wl_mask.any():
        aw = v_cm3[wl_mask] / (np.maximum(dy_mm[wl_mask], 0.5) / 10.0)
        pw = (pts_mm[wl_mask] - Bw) @ R.T
        I_L_cm4 = float((aw * (pw[:, 2] / 10.0) ** 2).sum())
        I_T_cm4 = float((aw * (pw[:, 0] / 10.0) ** 2).sum())
    else:
        I_L_cm4, I_T_cm4 = 0.0, 0.0

    return {
        "V_sub_cm3": V_tot,
        "B_sub_mm": B_sub.tolist(),
        "submerged_pitch_eq_deg": sub_pitch_deg,
        "float_level_mm": float(q[2]),
        "float_pitch_bow_up_deg": float(np.degrees(q[0])),
        "float_roll_deg": float(np.degrees(q[1])),
        "B_float_mm": Bw.tolist(),
        "buoyancy_residual_g": float(buoy - M_g),
        "A_wp_cm2": a_wp_cm2,
        "I_L_cm4": I_L_cm4,
        "I_T_cm4": I_T_cm4,
    }


def main():
    rb = json.loads((PROP_DIR / "rigid_body_params.json").read_text(encoding="utf-8"))
    vol_xyz = bco.build_combined_voxel_grid()
    M_g = rb["mass_g"]
    G_mm = np.array(rb["cg_empty_mm"])

    results = {
        "CAD_FLOAT310_reference": {
            "V_sub_cm3": rb["float310_ref"]["V_cm3"],
            "float_level_mm": rb["float310_ref"]["level_mm"],
            "float_pitch_bow_up_deg": rb["float310_ref"]["pitch_deg"],
            "float_roll_deg": rb["float310_ref"]["roll_deg"],
            "B_float_mm": rb["float310_ref"]["B_mm"],
        },
        "hex_mesh_refinement": {},
    }

    for label_name, h_m in [("coarse_3p5mm", 0.0035), ("medium_2p5mm_v2", 0.0025), ("fine_1p8mm", 0.0018)]:
        n_fl, n_sol, thr, pts, v_cm3, dy_mm = build_hex_solid_grid(vol_xyz, rb, h_m)
        eq = solve_floating_equilibrium(pts, v_cm3, dy_mm, M_g, G_mm)
        eq["n_fluid_cells"] = n_fl
        eq["n_solid_cells"] = n_sol
        eq["h_core_mm"] = h_m * 1000.0
        eq["occ_threshold"] = thr
        results["hex_mesh_refinement"][label_name] = eq
        print(
            f"[{label_name}] cells={n_fl}, V={eq['V_sub_cm3']:.3f} cm^3, "
            f"B_sub_Z={eq['B_sub_mm'][2]:.3f} mm, float_pitch={eq['float_pitch_bow_up_deg']:+.3f} deg, "
            f"float_roll={eq['float_roll_deg']:+.4f} deg, sub_pitch={eq['submerged_pitch_eq_deg']:+.2f} deg",
            flush=True,
        )

    out_path = OUT_DIR / "discrete_hydrostatics_report.json"
    out_path.write_text(json.dumps(results, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
