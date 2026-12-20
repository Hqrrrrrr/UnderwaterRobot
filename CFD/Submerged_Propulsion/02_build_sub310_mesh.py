"""Build deep submerged Overset hex mesh for SUB310 (robot CG at Y = -0.50 m, single-phase water)."""
from __future__ import annotations
import os
from pathlib import Path as _Path
_REPO_ROOT = _Path(__file__).resolve().parents[2]

import json
import re
import shutil
import sys
from pathlib import Path

import numpy as np

PROP310_DIR = Path(_REPO_ROOT / "CFD" / "Surface_Propulsion")
V2_DIR = PROP310_DIR / "v2_sym_hex"
OUT_DIR = Path(_REPO_ROOT / "CFD" / "Submerged_Propulsion")

sys.path.insert(0, str(PROP310_DIR))
import importlib.util
spec = importlib.util.spec_from_file_location("bco", PROP310_DIR / "02_build_cartesian_overset.py")
bco = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bco)


def shift_fluent_msh_nodes(src_msh: Path, dst_msh: Path, shift_xyz: np.ndarray) -> int:
    """Shift all 3D node coordinates in an ASCII Fluent .msh file by shift_xyz (meters)."""
    text = src_msh.read_text(encoding="ascii")
    out_lines = []
    in_nodes = False
    n_shifted = 0
    for line in text.splitlines():
        s = line.strip()
        if s.startswith("(10 (") and not s.startswith("(10 (0 "):
            in_nodes = True
            out_lines.append(line)
            continue
        if in_nodes:
            if s.startswith("))") or s == ")":
                in_nodes = False
                out_lines.append(line)
                continue
            toks = s.split()
            if len(toks) == 3:
                try:
                    x, y, z = float(toks[0]), float(toks[1]), float(toks[2])
                    out_lines.append(f"{x + shift_xyz[0]:.10g} {y + shift_xyz[1]:.10g} {z + shift_xyz[2]:.10g}")
                    n_shifted += 1
                    continue
                except ValueError:
                    pass
        out_lines.append(line)
    dst_msh.write_text("\n".join(out_lines) + "\n", encoding="ascii")
    return n_shifted


def build_sub_background_hex():
    """Deep submerged single-phase tank: X in [-0.80, 0.80], Y in [-1.20, 0.00], Z in [-0.80, 4.60] m."""
    x_pos = bco.grid_axis((0.0, 0.16, 0.012), (0.16, 0.36, 0.028), (0.36, 0.80, 0.055))
    x = np.concatenate([-x_pos[::-1][:-1], x_pos])

    y_bot = bco.grid_axis((-1.20, -0.70, 0.055), (-0.70, -0.58, 0.018))
    y_core = bco.grid_axis((-0.58, -0.42, 0.012))
    y_top = bco.grid_axis((-0.42, -0.25, 0.020), (-0.25, 0.00, 0.042))
    y = np.concatenate([y_bot[:-1], y_core, y_top[1:]])

    z = bco.grid_axis(
        (-0.80, -0.25, 0.055),
        (-0.25, 0.25, 0.012),
        (0.25, 3.60, 0.028),
        (3.60, 4.60, 0.055),
    )

    shape = (len(x) - 1, len(y) - 1, len(z) - 1)
    n_cells = int(np.prod(shape))
    print(f"SUB310 Background grid shape: {shape}, cells={n_cells}")

    points = np.stack(np.meshgrid(x, y, z, indexing="ij"), axis=-1).reshape((-1, 3))
    ids = np.arange(len(points)).reshape((len(x), len(y), len(z)))
    cells = np.stack((
        ids[:-1, :-1, :-1], ids[1:, :-1, :-1],
        ids[1:, 1:, :-1], ids[:-1, 1:, :-1],
        ids[:-1, :-1, 1:], ids[1:, :-1, 1:],
        ids[1:, 1:, 1:], ids[:-1, 1:, 1:],
    ), axis=-1).reshape((-1, 8))

    def boundary(face_points):
        top = np.all(np.abs(face_points[:, :, 1] - y[-1]) < 1.e-8, axis=1)
        return ("pressure-outlet", "top-pressure", 5, top), ("wall", "tank-wall", 3, ~top)

    bco.fluent_mesh(
        OUT_DIR / "tank_background.msh",
        points, cells,
        [[0, 1, 2, 3], [4, 5, 6, 7], [0, 1, 5, 4],
         [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]],
        4, "tank-fluid", boundary,
    )
    return shape, n_cells


def main():
    params = json.loads((OUT_DIR / "sub310_params.json").read_text(encoding="utf-8"))
    shift = np.array(params["mesh_shift_from_v2_to_sub310_m"], dtype=float)
    print(f"Shifting v2 robot_component.msh by {np.round(shift, 6)} m -> CG_sub = (0, -0.50, 0) m")

    n_nodes = shift_fluent_msh_nodes(
        V2_DIR / "robot_component.msh",
        OUT_DIR / "robot_component.msh",
        shift,
    )
    print(f"Shifted {n_nodes} nodes in robot_component.msh")
    shutil.copyfile(OUT_DIR / "robot_component.msh", OUT_DIR / "robot_component_pose.msh")

    build_sub_background_hex()

    sys.path.insert(0, _REPO_ROOT / "local_external" / "static_float_v1123")
    import combine_meshes
    combine_meshes.HERE = OUT_DIR
    combine_meshes.combine()
    print("SUB310 OVERSET MESH COMPLETE -> tank_robot_overset.msh")


if __name__ == "__main__":
    main()
