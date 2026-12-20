"""Independent post-processing audit for PROP310_START HDF5 fields, overset cells, Euler angles, and moments."""
from __future__ import annotations
import os
from pathlib import Path as _Path
_REPO_ROOT = _Path(__file__).resolve().parents[3]

import json
import re
from pathlib import Path

import h5py
import numpy as np
from scipy.spatial.transform import Rotation

PROP_DIR = Path(_REPO_ROOT / "CFD" / "Surface_Propulsion")
V2_DIR = PROP_DIR / "v2_sym_hex"
OUT_DIR = Path(_REPO_ROOT / "CFD" / "Static_Float" / "verify_scripts")


def grid_axis(*segments):
    strips = [np.linspace(start, end, int(np.ceil((end - start) / dx)) + 1) for start, end, dx in segments]
    return np.concatenate([row[:-1] for row in strips[:-1]] + [strips[-1]])


def v2_bg_axes():
    x_pos = grid_axis((0.0, 0.16, 0.011), (0.16, 0.34, 0.024), (0.34, 0.75, 0.045))
    x = np.concatenate([-x_pos[::-1][:-1], x_pos])
    lower = grid_axis((-0.50, -0.14, 0.040), (-0.14, -0.025, 0.011))
    water = grid_axis((-0.025, 0.0, 0.0025), (0.0, 0.025, 0.0025))
    upper = grid_axis((0.025, 0.10, 0.011), (0.10, 0.25, 0.035))
    y = np.concatenate([lower[:-1], water, upper[1:]])
    z = grid_axis((-0.80, -0.25, 0.045), (-0.25, 0.25, 0.011), (0.25, 2.80, 0.024), (2.80, 3.60, 0.045))
    return x, y, z


def compute_true_cell_centroids_from_cas(cas_path: Path):
    """Reconstruct exact cell centroids for zone 1 (tank-fluid) from Fluent HDF5 .cas.h5 face-to-node connectivity."""
    with h5py.File(cas_path, "r") as h5:
        nodes = h5["meshes/1/nodes/coords/1"][:]  # (N_nodes, 3), 0-indexed internally
        # Find cell zone ranges
        cell_zones = {}
        cz_grp = h5["meshes/1/cells/zoneTopology"]
        z_ids = cz_grp["id"][:]
        z_min = cz_grp["minId"][:]
        z_max = cz_grp["maxId"][:]
        for zid, mn, mx in zip(z_ids, z_min, z_max):
            cell_zones[int(zid)] = (int(mn), int(mx))

        # Inspect dataset keys for faces
        face_grp = h5["meshes/1/faces"]
        c0_all = face_grp["c0/1"][:]
        c1_all = face_grp["c1/1"][:]
        nnodes_all = face_grp["nodes/1/nnodes"][:]
        nodes_flat = face_grp["nodes/1/nodes"][:]

    # Build centroids for tank-fluid (zone with minId == 1, maxId == 631488)
    # Find matching zone
    bg_zid = min(cell_zones, key=lambda k: cell_zones[k][0])
    c_min, c_max = cell_zones[bg_zid]
    n_bg = c_max - c_min + 1
    assert c_min == 1

    # Compute face centroids using vectorized add.at
    with h5py.File(cas_path, "r") as h5:
        fz_grp = h5["meshes/1/faces/zoneTopology"]
        f_types = fz_grp["faceType"][:]
        f_min = fz_grp["minId"][:]
        f_max = fz_grp["maxId"][:]
        f_ztypes = fz_grp["zoneType"][:]
        # Map global face index -> c0, c1 (c1 only exists for interior faces, length matches c1/1)
        # In Fluent HDF5, c0/1 has all faces in order of minId; c1/1 has interior faces (zoneType==2) in order, or let's inspect directly!
        n_c0 = len(c0_all)
        n_c1 = len(c1_all)

    face_ids = np.repeat(np.arange(len(nnodes_all)), nnodes_all)
    f_pts = nodes[nodes_flat - 1]
    f_sum = np.zeros((len(nnodes_all), 3), dtype=np.float64)
    np.add.at(f_sum, face_ids, f_pts)
    f_cen = f_sum / nnodes_all[:, None]

    # Accumulate face centroids using c0 (always matches all faces) and c1 (first n_c1 faces where c1 != 0)
    c_sum = np.zeros((n_bg, 3), dtype=np.float64)
    c_cnt = np.zeros(n_bg, dtype=np.int32)
    m0 = (c0_all >= 1) & (c0_all <= n_bg)
    np.add.at(c_sum, c0_all[m0] - 1, f_cen[m0])
    np.add.at(c_cnt, c0_all[m0] - 1, 1)
    # Build interior face mask from zoneTopology (zoneType == 2 is interior)
    interior_mask = np.zeros(n_c0, dtype=bool)
    for zt, mn, mx in zip(f_ztypes, f_min, f_max):
        if int(zt) == 2:
            interior_mask[int(mn) - 1 : int(mx)] = True
    if int(interior_mask.sum()) == n_c1:
        f_cen_int = f_cen[interior_mask]
    else:
        f_cen_int = f_cen[:n_c1]
    m1 = (c1_all >= 1) & (c1_all <= n_bg)
    np.add.at(c_sum, c1_all[m1] - 1, f_cen_int[m1])
    np.add.at(c_cnt, c1_all[m1] - 1, 1)
    centroids = c_sum / np.maximum(c_cnt, 1)[:, None]
    return cell_zones, centroids, c_cnt


def audit_euler_conventions():
    """Compare C UDF update_pose_from_dt vs SciPy 'xyz' (extrinsic) vs 'XYZ' (intrinsic)."""
    test_angles_deg = [
        (-3.48, -0.02, 0.09),
        (-1.68, 0.03, 0.09),
        (-5.0, 2.0, 5.0),
    ]
    res = []
    for th_deg in test_angles_deg:
        th = np.radians(th_deg)
        cx, sx = np.cos(th[0]), np.sin(th[0])
        cy, sy = np.cos(th[1]), np.sin(th[1])
        cz, sz = np.cos(th[2]), np.sin(th[2])
        # Exact matrix from prop310_propulsion_template.c lines 71-79
        R_c = np.array([
            [cy * cz, -cy * sz, sy],
            [sx * sy * cz + cx * sz, -sx * sy * sz + cx * cz, -sx * cy],
            [-cx * sy * cz + sx * sz, cx * sy * sz + sx * cz, cx * cy],
        ])
        R_xyz_ext = Rotation.from_euler("xyz", th_deg, degrees=True).as_matrix()
        R_XYZ_int = Rotation.from_euler("XYZ", th_deg, degrees=True).as_matrix()
        res.append({
            "theta_deg": list(th_deg),
            "max_diff_vs_scipy_xyz_extrinsic": float(np.max(np.abs(R_c - R_xyz_ext))),
            "max_diff_vs_scipy_XYZ_intrinsic": float(np.max(np.abs(R_c - R_XYZ_int))),
        })
    return res


def audit_v2_static_log():
    trn = V2_DIR / "fluent-20261218-212958-27936.trn"
    txt = trn.read_text(errors="replace")
    fy_matches = re.findall(
        r"robot-wall\s+\([^)]+\)\s+\([^)]+\)\s+\(([-\d.eE+]+)\s+([-\d.eE+]+)\s+([-\d.eE+]+)\)",
        txt,
    )
    last_fy = [float(x[1]) for x in fy_matches[-5:]] if fy_matches else []
    rev_matches = re.findall(r"Reversed flow on\s+(\d+)\s+faces of pressure-outlet", txt)
    rev_vals = [int(v) for v in rev_matches]
    return {
        "final_5_Fy_N": last_fy,
        "final_Fy_N": last_fy[-1] if last_fy else None,
        "weight_Mg_N": 0.654320240645 * 9.81,
        "rel_error_pct": abs(last_fy[-1] - 0.654320240645 * 9.81) / (0.654320240645 * 9.81) * 100.0 if last_fy else None,
        "reversed_flow_count_msgs": len(rev_vals),
        "reversed_flow_min_max_last": [min(rev_vals), max(rev_vals), rev_vals[-1]] if rev_vals else [],
    }


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    cas_path = V2_DIR / "static_float_verified.cas.h5"
    dat_path = V2_DIR / "static_float_verified.dat.h5"

    # 1. Inspect HDF5 structure & check cell ordering vs reshape(66, 52, 184)
    cell_zones, true_cen, c_cnt = compute_true_cell_centroids_from_cas(cas_path)
    axes = v2_bg_axes()
    xc = 0.5 * (axes[0][1:] + axes[0][:-1])
    yc = 0.5 * (axes[1][1:] + axes[1][:-1])
    zc = 0.5 * (axes[2][1:] + axes[2][:-1])
    GX, GY, GZ = np.meshgrid(xc, yc, zc, indexing="ij")
    assumed_cen = np.column_stack([GX.ravel(), GY.ravel(), GZ.ravel()])

    diffs = np.linalg.norm(true_cen - assumed_cen, axis=1)
    max_diff_m = float(diffs.max())
    mean_diff_m = float(diffs.mean())
    frac_exact = float(np.mean(diffs < 1e-6))

    # Also check datasets in dat.h5 for overset cell type / partitioning
    with h5py.File(dat_path, "r") as h5:
        p1_keys = list(h5["results/1/phase-1/cells"].keys())
        p3_keys = list(h5["results/1/phase-3/cells"].keys()) if "phase-3" in h5["results/1"] else []
        n_vof = int(h5["results/1/phase-3/cells/SV_VOF/1"].shape[0]) if "SV_VOF" in p3_keys else 0
        # Check if SV_WALL_DIST or overset cell marker exists
        # In Fluent HDF5, results/1/phase-1/cells/SV_OVERSET_* or C_STATUS
        overset_keys = [k for k in p1_keys if "OVER" in k.upper() or "STATUS" in k.upper() or "MARK" in k.upper() or "IBLANK" in k.upper()]
        # Check exact VOF water height sanity in far-field (z > 2.5 m)
        vof_bg = h5["results/1/phase-3/cells/SV_VOF/1"][:len(true_cen)]
        far_m = (true_cen[:, 2] > 2.5)
        y_far_air = true_cen[far_m & (vof_bg < 0.1), 1]
        y_far_wat = true_cen[far_m & (vof_bg > 0.9), 1]
        # Waterline check: true_cen[vof < 0.1] should be ABOVE y=0, vof > 0.9 BELOW y=0
        vof_y_ok = bool((y_far_air.min() > -0.01) and (y_far_wat.max() < 0.01)) if len(y_far_air) and len(y_far_wat) else False

        # Compare reshape assumption on water fraction field
        vof_assumed = vof_bg.reshape((len(xc), len(yc), len(zc)))
        assumed_air_ymin = float(GY[vof_assumed < 0.1].min())
        assumed_wat_ymax = float(GY[vof_assumed > 0.9].max())

    # 2. Check Euler angles
    euler_audit = audit_euler_conventions()

    # 3. Check final static-float vertical force & reversed flow
    log_audit = audit_v2_static_log()

    report = {
        "cell_zones_in_cas_h5": cell_zones,
        "reshape_ordering_audit": {
            "n_bg_cells": int(len(true_cen)),
            "assumed_shape": [len(xc), len(yc), len(zc)],
            "max_centroid_error_m": max_diff_m,
            "mean_centroid_error_m": mean_diff_m,
            "fraction_matching_within_1um": frac_exact,
            "ordering_is_EXACT_C_order": bool(max_diff_m < 1e-5),
            "true_farfield_air_ymin_m": float(y_far_air.min()) if len(y_far_air) else None,
            "true_farfield_water_ymax_m": float(y_far_wat.max()) if len(y_far_wat) else None,
            "assumed_air_ymin_m": assumed_air_ymin,
            "assumed_water_ymax_m": assumed_wat_ymax,
            "true_vof_y_sanity_ok": vof_y_ok,
        },
        "dat_h5_keys": {
            "phase_1_cells": p1_keys,
            "phase_3_cells": p3_keys,
            "overset_marker_keys": overset_keys,
            "total_vof_cells": n_vof,
        },
        "euler_convention_audit": euler_audit,
        "v2_static_float_log_audit": log_audit,
    }
    out_path = OUT_DIR / "postprocess_audit.json"
    out_path.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
