"""Compute exact neutral-buoyancy state, CG(L), inertia tensor I(L), and hydrostatics for SUB310."""
from __future__ import annotations
import os
from pathlib import Path as _Path
_REPO_ROOT = _Path(__file__).resolve().parents[2]

import json
import sys
from pathlib import Path

import numpy as np
from scipy.ndimage import label

PROP310_DIR = Path(_REPO_ROOT / "CFD" / "Surface_Propulsion")
V2_DIR = PROP310_DIR / "v2_sym_hex"
OUT_DIR = Path(_REPO_ROOT / "CFD" / "Submerged_Propulsion")
MAT18_PATH = Path(_REPO_ROOT / "Data" / "CAD_Mass_Ballast" / "MAT18_mass.json")
FLOAT310_DIR = Path(_REPO_ROOT / "Data" / "CAD_Mass_Ballast")
WALL310_TRIM = Path(_REPO_ROOT / "Data" / "CAD_Mass_Ballast" / "WALL310_trim.json")

RHO_WATER = 1000.0  # kg/m^3
G_ACC = 9.81        # m/s^2
SYRINGE_R_MM = 11.0 # ID = 22.0 mm -> r = 11.0 mm
SYRINGE_A2_CM2_PER_MM = 2.0 * np.pi * (SYRINGE_R_MM ** 2) / 1000.0  # mL/mm = cm^3/mm = g/mm (at rho=1000)
SYRINGE_X_MM = 20.3
SYRINGE_Y_MM = -12.3
SYRINGE_Z_FRONT_MM = -62.7
STROKE_MAX_MM = 50.5


def parallel_axis_shift(I_at_cg: np.ndarray, m: float, r: np.ndarray) -> np.ndarray:
    """Shift inertia tensor from CG to another point separated by vector r = p_from - p_to.

    Using SolidWorks / Fluent positive product-of-inertia convention:
      I_ii = int (r^2 - x_i^2) dm
      P_ij = +int (x_i x_j) dm  -> off-diagonal entry is -P_ij in standard tensor or +P_ij in Fluent SDOF_IXY.
    Here we keep input/output in Fluent SDOF convention:
      diag = [Ixx, Iyy, Izz]
      off-diag [i, j] = P_ij = +int x_i x_j dm.
    Under shift r = (dx, dy, dz) from old CG to new point:
      I_ii' = I_ii + m * (|r|^2 - r_i^2)
      P_ij' = P_ij + m * r_i * r_j
    """
    r2 = float(np.dot(r, r))
    out = I_at_cg.copy()
    for i in range(3):
        out[i, i] += m * (r2 - r[i] * r[i])
        for j in range(3):
            if i != j:
                out[i, j] += m * r[i] * r[j]
    return out


def compute_v2_hex_geometry(rb: dict) -> dict:
    """Recompute exact v2_sym_hex displaced volume and fully submerged center of buoyancy."""
    sys.path.insert(0, str(PROP310_DIR))
    import importlib.util
    spec = importlib.util.spec_from_file_location("bco", PROP310_DIR / "02_build_cartesian_overset.py")
    bco = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(bco)

    vol_xyz = bco.build_combined_voxel_grid()

    x_pos = bco.grid_axis((0.0, 0.085, 0.0025), (0.085, 0.145, 0.010))
    x = np.concatenate([-x_pos[::-1][:-1], x_pos])
    y_bot = bco.grid_axis((-0.105, -0.062, 0.009), (-0.062, -0.025, 0.0025))
    y_wl = bco.grid_axis((-0.025, 0.0, 0.0025), (0.0, 0.025, 0.0025))
    y_top = bco.grid_axis((0.025, 0.075, 0.009))
    y = np.concatenate([y_bot[:-1], y_wl, y_top[1:]])
    z = bco.grid_axis((-0.205, -0.135, 0.010), (-0.135, 0.115, 0.0025), (0.115, 0.175, 0.010))

    offset_mm = np.array(rb["fluent_translation_offset_mm"])
    dx_m, dy_m, dz_m = np.diff(x), np.diff(y), np.diff(z)
    cell_vols = dx_m[:, None, None] * dy_m[None, :, None] * dz_m[None, None, :]

    def overlap_weights_1d(edges_m, origin_mm, n_vox, h_mm=0.25):
        edges_mm = edges_m * 1000.0
        a = edges_mm[:-1, None]
        b = edges_mm[1:, None]
        v0 = origin_mm + np.arange(n_vox)[None, :] * h_mm
        v1 = v0 + h_mm
        ov = np.maximum(0.0, np.minimum(b, v1) - np.maximum(a, v0))
        return (ov / (b - a)).astype(np.float32)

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
        disp_cm3 = float(cell_vols[~act].sum() * 1e6)
        diff = abs(disp_cm3 - rb["float310_ref"]["V_cm3"])
        if diff < best_diff:
            best_diff = diff
            best_thr = float(thr)

    blocked = occ >= best_thr
    fluid, count = label(~blocked)
    active = (fluid == fluid[0, 0, 0])
    solid = ~active
    solid_vols = cell_vols[solid]
    V_cm3 = float(solid_vols.sum() * 1e6)

    cx = 0.5 * (x[:-1] + x[1:]) * 1000.0 + offset_mm[0]
    cy = 0.5 * (y[:-1] + y[1:]) * 1000.0 + offset_mm[1]
    cz = 0.5 * (z[:-1] + z[1:]) * 1000.0 + offset_mm[2]
    GX, GY, GZ = np.meshgrid(cx, cy, cz, indexing="ij")
    B_mm = np.array([
        float((GX[solid] * solid_vols).sum() / solid_vols.sum()),
        float((GY[solid] * solid_vols).sum() / solid_vols.sum()),
        float((GZ[solid] * solid_vols).sum() / solid_vols.sum()),
    ])
    return {
        "threshold": best_thr,
        "n_fluid_cells": int(active.sum()),
        "n_solid_cells": int(solid.sum()),
        "V_cm3": V_cm3,
        "B_mm": B_mm.tolist(),
    }


def compute_state(L_mm: float, rb: dict, mat18: dict, B_mm: np.ndarray, V_cm3: float) -> dict:
    """Compute exact M, G, full 3x3 inertia tensor (Fluent SDOF conv.), and submerged hydrostatics at stroke L_mm."""
    parts = list(mat18["parts"].values())
    m_nut = parts[6]["mass_g"] * 1e-3      # T6x2_hex_brass_nut_e13_H8-3
    r_nut_cad = np.array(parts[6]["cg_mm"]) * 1e-3
    m_rod = parts[8]["mass_g"] * 1e-3      # 一体推杆-1
    r_rod_cad = np.array(parts[8]["cg_mm"]) * 1e-3

    m_empty = rb["mass_kg"]
    G_cad = np.array(rb["cg_cad_mm"]) * 1e-3
    I_cad_cg = np.array(rb["I_cad_cg_kgm2"], dtype=float)

    dz_move = (38.8 - L_mm) * 1e-3
    r_nut_new = r_nut_cad + np.array([0.0, 0.0, dz_move])
    r_rod_new = r_rod_cad + np.array([0.0, 0.0, dz_move])

    # Internal water cylinders (2x symmetric barrels)
    V_w_mL = L_mm * SYRINGE_A2_CM2_PER_MM
    m_w_tot = V_w_mL * 1e-3  # kg (at 1000 kg/m^3)
    m_w_each = 0.5 * m_w_tot
    r_cyl = SYRINGE_R_MM * 1e-3
    L_m = L_mm * 1e-3
    z_wc = (SYRINGE_Z_FRONT_MM - 0.5 * L_mm) * 1e-3
    r_wL = np.array([-SYRINGE_X_MM * 1e-3, SYRINGE_Y_MM * 1e-3, z_wc])
    r_wR = np.array([+SYRINGE_X_MM * 1e-3, SYRINGE_Y_MM * 1e-3, z_wc])

    m_tot = m_empty + m_w_tot
    G_new = (
        m_empty * G_cad
        + m_nut * (r_nut_new - r_nut_cad)
        + m_rod * (r_rod_new - r_rod_cad)
        + m_w_each * (r_wL + r_wR)
    ) / m_tot

    # Exact inertia about G_new using parallel-axis theorem
    # Start from I_cad about G_new
    I_new = parallel_axis_shift(I_cad_cg, m_empty, G_cad - G_new)
    # Remove moving-part translational contributions at CAD pose, add at new pose
    I_new -= parallel_axis_shift(np.zeros((3, 3)), m_nut, r_nut_cad - G_new)
    I_new += parallel_axis_shift(np.zeros((3, 3)), m_nut, r_nut_new - G_new)
    I_new -= parallel_axis_shift(np.zeros((3, 3)), m_rod, r_rod_cad - G_new)
    I_new += parallel_axis_shift(np.zeros((3, 3)), m_rod, r_rod_new - G_new)

    # Add two water cylinders (self inertia + parallel axis)
    I_cyl_self = np.diag([
        m_w_each * (3.0 * r_cyl ** 2 + L_m ** 2) / 12.0,
        m_w_each * (3.0 * r_cyl ** 2 + L_m ** 2) / 12.0,
        m_w_each * (0.5 * r_cyl ** 2),
    ])
    I_new += parallel_axis_shift(I_cyl_self, m_w_each, r_wL - G_new)
    I_new += parallel_axis_shift(I_cyl_self, m_w_each, r_wR - G_new)

    B_m = B_mm * 1e-3
    BG = B_m - G_new  # meters
    pitch_eq_deg = float(np.degrees(np.arctan2(BG[2], BG[1])))  # +bow-up when B is forward of G (BG_z > 0)
    roll_eq_deg = float(np.degrees(np.arctan2(-BG[0], BG[1])))
    K_pitch = float(m_tot * G_ACC * BG[1])  # N*m/rad
    K_roll = float(m_tot * G_ACC * BG[1])   # N*m/rad

    # Thruster lever arms relative to G_new (using solidworks thruster centerline X=±58.0, Y=-7.0 mm)
    thr_dy_m = (-7.0e-3) - G_new[1]
    thr_dx_L_m = (-58.0e-3) - G_new[0]
    thr_dx_R_m = (+58.0e-3) - G_new[0]
    # Disk z relative to G_empty was [-0.0980, -0.0880] m -> absolute SW Z of disk = G_empty_z + [-0.0980, -0.0880]
    G_empty_z = rb["cg_empty_mm"][2] * 1e-3
    disk_z_min = G_empty_z - 0.0980 - G_new[2]
    disk_z_max = G_empty_z - 0.0880 - G_new[2]

    # Surplus buoyancy (positive = floats up)
    surplus_g = V_cm3 - m_tot * 1000.0

    return {
        "L_mm": float(L_mm),
        "water_mL": float(V_w_mL),
        "mass_kg": float(m_tot),
        "mass_g": float(m_tot * 1000.0),
        "surplus_buoyancy_g": float(surplus_g),
        "surplus_buoyancy_N": float(surplus_g * 1e-3 * G_ACC),
        "cg_sw_mm": (G_new * 1000.0).tolist(),
        "B_sw_mm": B_mm.tolist(),
        "BG_mm": (BG * 1000.0).tolist(),
        "pitch_eq_deg": pitch_eq_deg,
        "roll_eq_deg": roll_eq_deg,
        "K_pitch_Nm_per_rad": K_pitch,
        "K_pitch_mNm_per_deg": float(K_pitch * np.pi / 180.0 * 1000.0),
        "K_roll_Nm_per_rad": K_roll,
        "I_cg_kgm2": I_new.tolist(),
        "fluent_sdof_inertia": {
            "IXX": float(I_new[0, 0]),
            "IYY": float(I_new[1, 1]),
            "IZZ": float(I_new[2, 2]),
            "IXY": float(I_new[0, 1]),
            "IXZ": float(I_new[0, 2]),
            "IYZ": float(I_new[1, 2]),
        },
        "thruster_rel_cg_m": {
            "x_L": float(thr_dx_L_m),
            "x_R": float(thr_dx_R_m),
            "y": float(thr_dy_m),
            "disk_z_min": float(disk_z_min),
            "disk_z_max": float(disk_z_max),
            "disk_r": 0.0120,
        },
    }


def main():
    rb = json.loads((PROP310_DIR / "rigid_body_params.json").read_text(encoding="utf-8"))
    mat18 = json.loads(MAT18_PATH.read_text(encoding="utf-8"))
    wall_trim = json.loads(WALL310_TRIM.read_text(encoding="utf-8"))
    parts = list(mat18["parts"].values())

    # 1. Fully submerged FLOAT310 CAD V & B (from FLOAT310/solve.py lines 5-7)
    V_f310 = 502.0117
    mom_f310 = V_f310 * np.array([0.0029, -2.7745, -103.7338])
    for i in [0, 1, 13, 15]:
        V_f310 += parts[i]["volume"]
        mom_f310 += parts[i]["volume"] * np.array(parts[i]["cg_mm"])
    B_f310 = mom_f310 / V_f310

    # 2. WALL310 CAD V & B (from WALL310/verify.py)
    V_w310 = 674.839834392117
    B_w310 = np.array(wall_trim[0]["B"])

    # 3. v2_sym_hex CFD discrete geometry
    hex_geom = compute_v2_hex_geometry(rb)
    V_hex = hex_geom["V_cm3"]
    B_hex = np.array(hex_geom["B_mm"])

    m_empty_g = rb["mass_g"]
    L_f310 = (V_f310 - m_empty_g) / SYRINGE_A2_CM2_PER_MM
    L_w310 = (V_w310 - m_empty_g) / SYRINGE_A2_CM2_PER_MM
    L_hex = (V_hex - m_empty_g) / SYRINGE_A2_CM2_PER_MM

    out = {
        "constants": {
            "rho_water_kgm3": RHO_WATER,
            "gravity_mps2": G_ACC,
            "syringe_ID_mm": 22.0,
            "dual_syringe_mL_per_mm": float(SYRINGE_A2_CM2_PER_MM),
            "stroke_max_mm": STROKE_MAX_MM,
            "max_water_mL": float(STROKE_MAX_MM * SYRINGE_A2_CM2_PER_MM),
            "empty_mass_g": float(m_empty_g),
            "moving_parts_mass_g": float((parts[6]["mass_g"] + parts[8]["mass_g"])),
        },
        "geometry_sources": {
            "WALL310_CAD_submerged": {"V_cm3": float(V_w310), "B_mm": B_w310.tolist(), "water_neutral_mL": float(V_w310 - m_empty_g), "L_neutral_mm": float(L_w310)},
            "FLOAT310_CAD_submerged": {"V_cm3": float(V_f310), "B_mm": B_f310.tolist(), "water_neutral_mL": float(V_f310 - m_empty_g), "L_neutral_mm": float(L_f310)},
            "v2_sym_hex_CFD_submerged": hex_geom | {"water_neutral_mL": float(V_hex - m_empty_g), "L_neutral_mm": float(L_hex)},
        },
        "states": {
            "WALL310_CAD_empty_L0": compute_state(0.0, rb, mat18, B_w310, V_w310),
            "WALL310_CAD_neutral": compute_state(L_w310, rb, mat18, B_w310, V_w310),
            "FLOAT310_CAD_neutral": compute_state(L_f310, rb, mat18, B_f310, V_f310),
            "CFD_hex_neutral": compute_state(L_hex, rb, mat18, B_hex, V_hex),
            "WALL310_CAD_full_L50p5": compute_state(STROKE_MAX_MM, rb, mat18, B_w310, V_w310),
        },
    }

    # Check exact shift from v2_sym_hex mesh frame to SUB310 frame (CG_sub at (0, -0.50, 0) m)
    G_empty_sw_mm = np.array(rb["cg_empty_mm"])
    G_cfd_sub_sw_mm = np.array(out["states"]["CFD_hex_neutral"]["cg_sw_mm"])
    # In v2_sym_hex mesh, CG_empty is at (0, -0.03072662205272833, 0) m
    cg_empty_v2_m = np.array(rb["cg_fluent_init_m"])
    dG_m = (G_cfd_sub_sw_mm - G_empty_sw_mm) * 1e-3
    # Position of G_cfd_sub in original v2_sym_hex mesh frame:
    G_sub_in_v2_m = cg_empty_v2_m + dG_m
    # Shift to add to v2_sym_hex robot_component.msh vertices so G_sub lands at (0, -0.50, 0) m:
    target_cg_m = np.array([0.0, -0.50, 0.0])
    out["mesh_shift_from_v2_to_sub310_m"] = (target_cg_m - G_sub_in_v2_m).tolist()
    out["G_sub_target_m"] = target_cg_m.tolist()
    out["dG_from_empty_to_sub_mm"] = (G_cfd_sub_sw_mm - G_empty_sw_mm).tolist()

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out_path = OUT_DIR / "sub310_params.json"
    out_path.write_text(json.dumps(out, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    print("=== SUB310 Neutral Buoyancy Comparison ===")
    for k, v in out["geometry_sources"].items():
        print(f"  {k:26s}: V={v['V_cm3']:.4f} cm^3, B={np.round(v['B_mm'],4)} mm, water={v['water_neutral_mL']:.4f} mL, L={v['L_neutral_mm']:.4f} mm")
    for k in ("WALL310_CAD_neutral", "FLOAT310_CAD_neutral", "CFD_hex_neutral"):
        s = out["states"][k]
        print(f"  [{k}] M={s['mass_g']:.4f} g, G={np.round(s['cg_sw_mm'],4)} mm, BG={np.round(s['BG_mm'],4)} mm, pitch_eq={s['pitch_eq_deg']:+.4f} deg, K_p={s['K_pitch_mNm_per_deg']:.4f} mN·m/deg, thr_y={s['thruster_rel_cg_m']['y']*1000:+.4f} mm")
    print(f"  Saved: {out_path}")


if __name__ == "__main__":
    main()
