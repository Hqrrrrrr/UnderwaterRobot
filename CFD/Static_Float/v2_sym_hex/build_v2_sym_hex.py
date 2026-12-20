"""Build exact sub-voxel symmetric Cartesian hex Overset mesh (v2_sym_hex) to resolve static-float pitch/roll bias."""
import os
from pathlib import Path as _Path
_REPO_ROOT = _Path(__file__).resolve().parents[3]
import json
import shutil
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import label

BASE_DIR = Path(_REPO_ROOT / "CFD" / "Surface_Propulsion")
OUT_DIR = BASE_DIR / "v2_sym_hex"
FLOAT310_DIR = Path(_REPO_ROOT / "Data" / "CAD_Mass_Ballast")

sys.path.insert(0, str(BASE_DIR))
import importlib.util
spec = importlib.util.spec_from_file_location("bco", BASE_DIR / "02_build_cartesian_overset.py")
bco = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bco)


def build_v2_component_hex(vol_xyz, params):
    # Exact symmetric X-grid around X = 0 (2.5 mm core in [-0.085, +0.085] m)
    x_pos = bco.grid_axis((0.0, 0.085, 0.0025), (0.085, 0.145, 0.010))
    x = np.concatenate([-x_pos[::-1][:-1], x_pos])

    y_bot = bco.grid_axis((-0.105, -0.062, 0.009), (-0.062, -0.025, 0.0025))
    y_wl = bco.grid_axis((-0.025, 0.0, 0.0025), (0.0, 0.025, 0.0025))
    y_top = bco.grid_axis((0.025, 0.075, 0.009))
    y = np.concatenate([y_bot[:-1], y_wl, y_top[1:]])

    z = bco.grid_axis((-0.205, -0.135, 0.010), (-0.135, 0.115, 0.0025), (0.115, 0.175, 0.010))
    print(f"v2 Component grid shape: {(len(x)-1, len(y)-1, len(z)-1)}")

    offset_mm = np.array(params["fluent_translation_offset_mm"])
    dx_m, dy_m, dz_m = np.diff(x), np.diff(y), np.diff(z)
    cell_vols = dx_m[:, None, None] * dy_m[None, :, None] * dz_m[None, None, :]

    # Exact sub-voxel integration: compute fraction of 0.25 mm voxels covered by each cell along X, Y, Z separately!
    # Voxel i in [0..N-1] spans [origin + i*0.25, origin + (i+1)*0.25] mm.
    # For each cell [a_mm, b_mm], compute exact overlap weights with all 0.25 mm voxels (via 1D overlap matrix)!
    def overlap_weights_1d(edges_m, origin_mm, n_vox, h_mm=0.25):
        edges_mm = edges_m * 1000.0
        a = edges_mm[:-1, None]
        b = edges_mm[1:, None]
        v0 = origin_mm + np.arange(n_vox)[None, :] * h_mm
        v1 = v0 + h_mm
        ov = np.maximum(0.0, np.minimum(b, v1) - np.maximum(a, v0))
        # Normalize by cell width in mm
        w = ov / (b - a)
        return w.astype(np.float32)

    wx = overlap_weights_1d(x + offset_mm[0] / 1000.0, -84.0, 672)   # (nx, 672)
    wy = overlap_weights_1d(y + offset_mm[1] / 1000.0, -38.0, 288)   # (ny, 288)
    wz = overlap_weights_1d(z + offset_mm[2] / 1000.0, -246.0, 1000) # (nz, 1000)

    # Exact 3D integral: occ[i,j,k] = sum_{p,q,r} wx[i,p] wy[j,q] wz[k,r] vol_xyz[p,q,r]
    # Contract sequentially for speed & exactness (zero sampling bias!)
    tmp1 = np.tensordot(vol_xyz.astype(np.float32), wz, axes=([2], [1]))  # (672, 288, nz)
    tmp2 = np.tensordot(wy, tmp1, axes=([1], [1]))                      # (ny, 672, nz)
    occ = np.tensordot(wx, tmp2, axes=([1], [1]))                       # (nx, ny, nz)

    # Tune threshold around 0.50 to match FLOAT310 volume 675.291 cm^3
    best_thr, best_diff = 0.50, 1e9
    for thr in np.linspace(0.40, 0.60, 41):
        blk = occ >= thr
        fld, _ = label(~blk)
        act = (fld == fld[0, 0, 0])
        disp_cm3 = float(cell_vols[~act].sum() * 1e6)
        diff = abs(disp_cm3 - params["float310_ref"]["V_cm3"])
        if diff < best_diff:
            best_diff = diff
            best_thr = float(thr)

    blocked = occ >= best_thr
    fluid, count = label(~blocked)
    active = (fluid == fluid[0, 0, 0])
    displacement_cm3 = float(cell_vols[~active].sum() * 1e6)

    cx = 0.5 * (x[:-1] + x[1:]) * 1000.0 + offset_mm[0]
    cy = 0.5 * (y[:-1] + y[1:]) * 1000.0 + offset_mm[1]
    cz = 0.5 * (z[:-1] + z[1:]) * 1000.0 + offset_mm[2]
    GX, GY, GZ = np.meshgrid(cx, cy, cz, indexing="ij")
    solid_vols = cell_vols[~active]
    B_hex_mm = np.array([
        float((GX[~active] * solid_vols).sum() / solid_vols.sum()),
        float((GY[~active] * solid_vols).sum() / solid_vols.sum()),
        float((GZ[~active] * solid_vols).sum() / solid_vols.sum()),
    ])
    B_ref_mm = np.array(params["float310_ref"]["B_mm"])
    print(f"v2 Exact-SubVoxel Hex (thr={best_thr:.3f}, regions={count}): V_hex={displacement_cm3:.3f} cm^3 vs ref={params['float310_ref']['V_cm3']:.3f} cm^3")
    print(f"v2 B_hex={np.round(B_hex_mm, 4)} mm vs ref={np.round(B_ref_mm, 4)} mm (diff={np.round(B_hex_mm - B_ref_mm, 4)} mm)")

    # Plot duct check
    ix_thr = int(np.argmin(np.abs(cx - (-58.0))))
    iy_thr = int(np.argmin(np.abs(cy - (-7.0))))
    fig, axes_p = plt.subplots(1, 2, figsize=(12, 4))
    axes_p[0].imshow(active[ix_thr, :, :], origin="lower", cmap="Blues", aspect="equal")
    axes_p[0].set_title(f"v2 Hex Fluid at X={cx[ix_thr]:.1f}mm")
    axes_p[1].imshow(active[:, iy_thr, :].T, origin="lower", cmap="Blues", aspect="equal")
    axes_p[1].set_title(f"v2 Hex Fluid at Y={cy[iy_thr]:.1f}mm")
    fig.tight_layout()
    fig.savefig(OUT_DIR / "geom_v2_duct_check.png", dpi=150)
    plt.close(fig)

    points = np.stack(np.meshgrid(x, y, z, indexing="ij"), axis=-1).reshape((-1, 3))
    indexes = np.arange(len(points)).reshape((len(x), len(y), len(z)))
    cells = np.stack((indexes[:-1, :-1, :-1], indexes[1:, :-1, :-1],
                      indexes[1:, 1:, :-1], indexes[:-1, 1:, :-1],
                      indexes[:-1, :-1, 1:], indexes[1:, :-1, 1:],
                      indexes[1:, 1:, 1:], indexes[:-1, 1:, 1:]), axis=-1)[active]
    indexed, mapped = np.unique(cells, return_inverse=True)
    points, cells = points[indexed], mapped.reshape((-1, 8))

    low, high = np.array([x[0], y[0], z[0]]), np.array([x[-1], y[-1], z[-1]])
    def on_box(face_pts):
        on_low = np.all(np.isclose(face_pts, low, rtol=0.0, atol=1e-7), axis=1)
        on_high = np.all(np.isclose(face_pts, high, rtol=0.0, atol=1e-7), axis=1)
        return np.any(on_low | on_high, axis=1)

    def boundary(face_pts):
        outside = on_box(face_pts)
        return (("wall", "overset-boundary", 3, outside),
                ("wall", "robot-wall", 3, ~outside))

    local_faces = [[0, 1, 2, 3], [4, 5, 6, 7], [0, 1, 5, 4],
                   [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]]
    bco.fluent_mesh(OUT_DIR / "robot_component.msh", points, cells, local_faces, 4, "robot-fluid", boundary)


def build_v2_background_hex():
    # ~480k-530k hexes, symmetric in X, waterline-aligned 2.5 mm Y-planes in [-0.025, 0.025] m
    x_pos = bco.grid_axis((0.0, 0.16, 0.011), (0.16, 0.34, 0.024), (0.34, 0.75, 0.045))
    x = np.concatenate([-x_pos[::-1][:-1], x_pos])
    lower = bco.grid_axis((-0.50, -0.14, 0.040), (-0.14, -0.025, 0.011))
    water = bco.grid_axis((-0.025, 0.0, 0.0025), (0.0, 0.025, 0.0025))
    upper = bco.grid_axis((0.025, 0.10, 0.011), (0.10, 0.25, 0.035))
    y = np.concatenate([lower[:-1], water, upper[1:]])
    z = bco.grid_axis((-0.80, -0.25, 0.045), (-0.25, 0.25, 0.011), (0.25, 2.80, 0.024), (2.80, 3.60, 0.045))

    shape = (len(x) - 1, len(y) - 1, len(z) - 1)
    print(f"v2 Background grid shape: {shape}, cells={int(np.prod(shape))}")

    points = np.stack(np.meshgrid(x, y, z, indexing="ij"), axis=-1).reshape((-1, 3))
    ids = np.arange(len(points)).reshape((len(x), len(y), len(z)))
    cells = np.stack((ids[:-1, :-1, :-1], ids[1:, :-1, :-1],
                      ids[1:, 1:, :-1], ids[:-1, 1:, :-1],
                      ids[:-1, :-1, 1:], ids[1:, :-1, 1:],
                      ids[1:, 1:, 1:], ids[:-1, 1:, 1:]), axis=-1).reshape((-1, 8))

    def boundary(face_points):
        atmosphere = np.all(np.abs(face_points[:, :, 1] - y[-1]) < 1.e-8, axis=1)
        return ("pressure-outlet", "atmosphere", 5, atmosphere), ("wall", "tank-wall", 3, ~atmosphere)

    bco.fluent_mesh(OUT_DIR / "tank_background.msh", points, cells,
                    [[0, 1, 2, 3], [4, 5, 6, 7], [0, 1, 5, 4],
                     [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]],
                    4, "tank-fluid", boundary)


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    params = json.loads((BASE_DIR / "rigid_body_params.json").read_text(encoding="utf-8"))
    vol_xyz = bco.build_combined_voxel_grid()
    build_v2_component_hex(vol_xyz, params)
    build_v2_background_hex()

    sys.path.insert(0, _REPO_ROOT / "local_external" / "static_float_v1123")
    import combine_meshes
    shutil.copyfile(OUT_DIR / "robot_component.msh", OUT_DIR / "robot_component_pose.msh")
    combine_meshes.HERE = OUT_DIR
    combine_meshes.combine()
    print("V2 SYM HEX OVERSET MESH COMPLETE")


if __name__ == "__main__":
    main()
