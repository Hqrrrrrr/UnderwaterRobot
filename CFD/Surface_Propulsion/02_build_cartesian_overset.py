"""Build waterline-aligned pure Cartesian hexahedral Overset component & background meshes."""
import os
from pathlib import Path as _Path
_REPO_ROOT = _Path(__file__).resolve().parents[2]
import json
import shutil
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import label

OUT_DIR = Path(_REPO_ROOT / "CFD" / "Surface_Propulsion")
FLOAT310_DIR = Path(_REPO_ROOT / "Data" / "CAD_Mass_Ballast")


def raster_triangles_to_grid(bin_path, grid, h=0.25):
    """Exact parity-ray rasterizer matching plug.cs grid (Z=1000, X=672, Y=288, origin [-84, -38, -246] mm)."""
    X, Y, Z = 672, 288, 1000
    N = X * Y * Z
    t = np.fromfile(bin_path, dtype=np.float64).reshape(-1, 9)
    w = np.zeros(N, dtype=np.int16)
    for row in t:
        x, y0, z, x1, y1, z1, x2, y2, z2 = row
        b, c = x1 - x, z1 - z
        d, e = x2 - x, z2 - z
        det = b * e - c * d
        if abs(det) < 1e-12:
            continue
        k_min = max(0, int((z + 246.0 + min(0.0, c, e)) / h))
        k_max = min(Z - 1, int((z + 246.0 + max(0.0, c, e)) / h))
        j_min = max(0, int((x + 84.0 + min(0.0, b, d)) / h))
        j_max = min(X - 1, int((x + 84.0 + max(0.0, b, d)) / h))
        sgn = np.int16(1 if det > 0 else -1)
        for k in range(k_min, k_max + 1):
            dz = (k + 0.500039) * h - 246.0 - z
            for j in range(j_min, j_max + 1):
                dx = (j + 0.500013) * h - 84.0 - x
                u = (dx * e - dz * d) / det
                v = (b * dz - c * dx) / det
                if u < 0.0 or v < 0.0 or u + v > 1.0:
                    continue
                yv = y0 + u * (y1 - y0) + v * (y2 - y0)
                iy = int(np.ceil((yv + 38.0) / h - 0.500021))
                if 0 <= iy < Y:
                    w[(k * X + j) * Y + iy] += sgn
    w3 = w.reshape((Z, X, Y))
    acc = np.cumsum(w3, axis=2)
    grid[acc != 0] = 1


def grid_axis(*segments):
    strips = [np.linspace(start, end, int(np.ceil((end - start) / dx)) + 1)
              for start, end, dx in segments]
    return np.concatenate([row[:-1] for row in strips[:-1]] + [strips[-1]])


def fluent_mesh(path, points, cells, local_faces, cell_type, fluid_name, boundary):
    faces_per_cell = len(local_faces)
    face_count = len(local_faces[0])
    faces = cells[:, local_faces].reshape((-1, face_count))
    owners = np.repeat(np.arange(1, len(cells) + 1), faces_per_cell)
    coordinates = points[faces]
    normals = np.cross(coordinates[:, 1] - coordinates[:, 0],
                       coordinates[:, 2] - coordinates[:, 0])
    toward_owner = points[cells].mean(axis=1)[owners - 1] - coordinates.mean(axis=1)
    flip = (normals * toward_owner).sum(axis=1) < 0
    faces[flip] = faces[flip, ::-1]

    keys = np.sort(faces, axis=1)
    ordered = np.lexsort(keys.T[::-1])
    pairs = np.all(keys[ordered[1:]] == keys[ordered[:-1]], axis=1)
    if np.any(pairs[1:] & pairs[:-1]):
        raise ValueError("Non-manifold mesh face shared by more than two cells")
    first = ordered[:-1][pairs]
    second = ordered[1:][pairs]
    interior = np.column_stack((faces[first] + 1, owners[first], owners[second]))
    unique = np.ones(len(faces), dtype=bool)
    unique[first] = False
    unique[second] = False
    exterior = faces[unique]
    exterior_rows = np.column_stack((exterior + 1, owners[unique], np.zeros(len(exterior), dtype=int)))
    zones = [("interior", "interior-" + fluid_name, 2, interior)]
    for kind, name, boundary_type, mask in boundary(points[exterior]):
        if not np.any(mask):
            raise ValueError(f"Empty boundary {name}")
        zones.append((kind, name, boundary_type, exterior_rows[mask]))
    if sum(len(zone[3]) for zone in zones[1:]) != len(exterior):
        raise ValueError("Some exterior faces were left unassigned")

    with path.open("w", encoding="ascii", newline="\n") as stream:
        stream.write(f'(0 "{fluid_name} in SI units")\n(2 3)\n')
        stream.write(f"(10 (0 1 {len(points):x} 0 3))\n")
        stream.write(f"(10 (1 1 {len(points):x} 1 3)(\n")
        np.savetxt(stream, points, fmt="%.11g")
        stream.write("))\n")
        stream.write(f"(12 (0 1 {len(cells):x} 0))\n")
        stream.write(f"(12 (2 1 {len(cells):x} 1 {cell_type}))\n")
        stream.write(f"(13 (0 1 {sum(len(zone[3]) for zone in zones):x} 0))\n")
        start = 1
        for zone_id, (kind, name, boundary_type, rows) in enumerate(zones, 3):
            end = start + len(rows) - 1
            stream.write(f"(13 ({zone_id:x} {start:x} {end:x} {boundary_type:x} {face_count})(\n")
            np.savetxt(stream, rows, fmt="%x")
            stream.write("))\n")
            start = end + 1
        stream.write(f"(45 (2 fluid {fluid_name})())\n")
        for zone_id, (kind, name, _, _) in enumerate(zones, 3):
            stream.write(f"(45 ({zone_id} {kind} {name})())\n")
    print(f"{path.name}: {len(points)} nodes, {len(cells)} cells, {[(name, len(rows)) for _, name, _, rows in zones]}", flush=True)


def build_combined_voxel_grid():
    raw_grid = np.fromfile(OUT_DIR / "geom_build" / "grid", dtype=np.uint8).reshape((1000, 672, 288))
    solid = ((raw_grid == 1) | (raw_grid == 2)).astype(np.uint8)
    thr_grid = np.zeros_like(solid)
    raster_triangles_to_grid(FLOAT310_DIR / "13.bin", thr_grid, h=0.25)
    raster_triangles_to_grid(FLOAT310_DIR / "15.bin", thr_grid, h=0.25)
    combined = np.maximum(solid, thr_grid)
    # Return as (X=672, Y=288, Z=1000) boolean
    return np.transpose(combined, (1, 2, 0)) > 0


def build_component_hex(vol_xyz, params):
    # Fluent SI meter axes (waterline Y=0, initial CG=(0, -0.0307266, 0))
    # Robot bounds in Fluent m: X[-0.081, 0.081], Y[-0.057, 0.011], Z[-0.133, 0.111]
    x = grid_axis((-0.145, -0.085, 0.009), (-0.085, 0.085, 0.0025), (0.085, 0.145, 0.009))
    y_bot = grid_axis((-0.105, -0.062, 0.008), (-0.062, -0.025, 0.0025))
    y_wl = grid_axis((-0.025, 0.0, 0.0025), (0.0, 0.025, 0.0025))
    y_top = grid_axis((0.025, 0.075, 0.008))
    y = np.concatenate([y_bot[:-1], y_wl, y_top[1:]])
    z = grid_axis((-0.205, -0.135, 0.009), (-0.135, 0.115, 0.0025), (0.115, 0.175, 0.009))

    print(f"Component grid shape: {(len(x)-1, len(y)-1, len(z)-1)}, total box hexes={(len(x)-1)*(len(y)-1)*(len(z)-1)}")

    # Map cell centers from Fluent meters -> CAD mm -> 0.25 mm voxel indices
    offset_mm = np.array(params["fluent_translation_offset_mm"])
    cx = 0.5 * (x[:-1] + x[1:]) * 1000.0 + offset_mm[0]
    cy = 0.5 * (y[:-1] + y[1:]) * 1000.0 + offset_mm[1]
    cz = 0.5 * (z[:-1] + z[1:]) * 1000.0 + offset_mm[2]

    # Sample 3x3x3 sub-points inside each cell's core or direct nearest voxel + majority check
    # Since core cell is 2.5 mm and voxel is 0.25 mm (10x10x10 voxels), sample 5x5x5 points per cell
    dx_m, dy_m, dz_m = np.diff(x), np.diff(y), np.diff(z)
    cell_vols = dx_m[:, None, None] * dy_m[None, :, None] * dz_m[None, None, :]

    # Vectorized occupancy fraction on 3x3x3 subgrid in each cell
    occ = np.zeros((len(cx), len(cy), len(cz)), dtype=np.float32)
    subs = (-0.33, 0.0, 0.33)
    for sx in subs:
        ix = np.floor((cx[:, None, None] + sx * dx_m[:, None, None] * 1000.0 + 84.0) / 0.25).astype(int)
        mx = (ix >= 0) & (ix < 672)
        ix_c = np.clip(ix, 0, 671)
        for sy in subs:
            iy = np.floor((cy[None, :, None] + sy * dy_m[None, :, None] * 1000.0 + 38.0) / 0.25).astype(int)
            my = (iy >= 0) & (iy < 288)
            iy_c = np.clip(iy, 0, 287)
            for sz in subs:
                iz = np.floor((cz[None, None, :] + sz * dz_m[None, None, :] * 1000.0 + 246.0) / 0.25).astype(int)
                mz = (iz >= 0) & (iz < 1000)
                iz_c = np.clip(iz, 0, 999)
                occ += np.where(mx & my & mz, vol_xyz[ix_c, iy_c, iz_c], False)
    occ /= 27.0

    # Tune threshold around 0.50 to match FLOAT310 volume 675.291 cm^3 closely
    best_thr, best_diff = 0.50, 1e9
    for thr in np.linspace(0.35, 0.65, 31):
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

    # Compute center of buoyancy B of the Cartesian solid in CAD mm
    GX, GY, GZ = np.meshgrid(cx, cy, cz, indexing="ij")
    solid_vols = cell_vols[~active]
    B_hex_mm = np.array([
        float((GX[~active] * solid_vols).sum() / solid_vols.sum()),
        float((GY[~active] * solid_vols).sum() / solid_vols.sum()),
        float((GZ[~active] * solid_vols).sum() / solid_vols.sum()),
    ])
    B_ref_mm = np.array(params["float310_ref"]["B_mm"])
    B_diff = float(np.linalg.norm(B_hex_mm - B_ref_mm))
    print(f"Cartesian Hex (thr={best_thr:.2f}, regions={count}): V_hex={displacement_cm3:.3f} cm^3 vs ref={params['float310_ref']['V_cm3']:.3f} cm^3 (diff={displacement_cm3-params['float310_ref']['V_cm3']:+.3f} cm^3)")
    print(f"B_hex={np.round(B_hex_mm, 3)} mm vs ref={np.round(B_ref_mm, 3)} mm (diff={B_diff:.3f} mm)")

    # Verify thruster duct pass-through at X = -58 mm and Y = -7 mm (CAD)
    ix_thr = int(np.argmin(np.abs(cx - (-58.0))))
    iy_thr = int(np.argmin(np.abs(cy - (-7.0))))
    fig, axes_p = plt.subplots(1, 2, figsize=(12, 4))
    axes_p[0].imshow(active[ix_thr, :, :], origin="lower", cmap="Blues", aspect="equal")
    axes_p[0].set_title(f"Hex Active Fluid at X={cx[ix_thr]:.1f}mm (Thruster Duct Open)")
    axes_p[1].imshow(active[:, iy_thr, :].T, origin="lower", cmap="Blues", aspect="equal")
    axes_p[1].set_title(f"Hex Active Fluid at Y={cy[iy_thr]:.1f}mm (Both Ducts Open)")
    fig.tight_layout()
    fig.savefig(OUT_DIR / "geom_hex_duct_check.png", dpi=150)
    plt.close(fig)

    # Check open fluid line along thruster axis (-58, -7) inside Z in [-200, -145] mm
    z_duct_mask = (cz >= -195.0) & (cz <= -150.0)
    open_frac = float(active[ix_thr, iy_thr, z_duct_mask].mean())
    print(f"Thruster centerline open-fluid fraction (Z in [-195, -150] mm): {open_frac*100:.1f}%")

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
    fluent_mesh(OUT_DIR / "robot_component.msh", points, cells, local_faces, 4, "robot-fluid", boundary)


def build_background_hex():
    x = grid_axis((-0.75, -0.32, 0.040), (-0.32, -0.16, 0.020), (-0.16, 0.16, 0.010), (0.16, 0.32, 0.020), (0.32, 0.75, 0.040))
    lower = grid_axis((-0.50, -0.14, 0.035), (-0.14, -0.025, 0.010))
    water = grid_axis((-0.025, 0.0, 0.0025), (0.0, 0.025, 0.0025))
    upper = grid_axis((0.025, 0.10, 0.010), (0.10, 0.25, 0.030))
    y = np.concatenate([lower[:-1], water, upper[1:]])
    z = grid_axis((-0.80, -0.25, 0.040), (-0.25, 0.25, 0.010), (0.25, 2.80, 0.020), (2.80, 3.60, 0.040))

    shape = (len(x) - 1, len(y) - 1, len(z) - 1)
    print(f"Background grid shape: {shape}, cells={int(np.prod(shape))}")

    points = np.stack(np.meshgrid(x, y, z, indexing="ij"), axis=-1).reshape((-1, 3))
    ids = np.arange(len(points)).reshape((len(x), len(y), len(z)))
    cells = np.stack((ids[:-1, :-1, :-1], ids[1:, :-1, :-1],
                      ids[1:, 1:, :-1], ids[:-1, 1:, :-1],
                      ids[:-1, :-1, 1:], ids[1:, :-1, 1:],
                      ids[1:, 1:, 1:], ids[:-1, 1:, 1:]), axis=-1).reshape((-1, 8))

    def boundary(face_points):
        atmosphere = np.all(np.abs(face_points[:, :, 1] - y[-1]) < 1.e-8, axis=1)
        return ("pressure-outlet", "atmosphere", 5, atmosphere), ("wall", "tank-wall", 3, ~atmosphere)

    fluent_mesh(OUT_DIR / "tank_background.msh", points, cells,
                [[0, 1, 2, 3], [4, 5, 6, 7], [0, 1, 5, 4],
                 [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]],
                4, "tank-fluid", boundary)


def combine_overset():
    import sys
    sys.path.insert(0, _REPO_ROOT / "local_external" / "static_float_v1123")
    import combine_meshes
    shutil.copyfile(OUT_DIR / "robot_component.msh", OUT_DIR / "robot_component_pose.msh")
    combine_meshes.HERE = OUT_DIR
    combine_meshes.combine()


def main():
    params = json.loads((OUT_DIR / "rigid_body_params.json").read_text(encoding="utf-8"))
    vol_xyz = build_combined_voxel_grid()
    build_component_hex(vol_xyz, params)
    build_background_hex()
    combine_overset()
    print("CARTESIAN HEX OVERSET MESH COMPLETE")


if __name__ == "__main__":
    main()
