"""Post-process PROP310 Fluent 2022 R1 results: CSVs, plots, flow-field slices, 3-views, and 3 MP4 animations."""
from __future__ import annotations
import os
from pathlib import Path as _Path
_REPO_ROOT = _Path(__file__).resolve().parents[2]

import json
import re
import subprocess
from pathlib import Path

import h5py
import imageio_ffmpeg
import matplotlib
matplotlib.use("Agg")
from matplotlib.collections import PolyCollection
from matplotlib.colors import LinearSegmentedColormap
from matplotlib import font_manager
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.spatial.transform import Rotation
import trimesh

BASE_DIR = Path(_REPO_ROOT / "CFD" / "Surface_Propulsion")
V2_DIR = BASE_DIR / "v2_sym_hex"
STL_PATH = BASE_DIR / "robot_cfd_hull.stl"

INK = "#133046"
TEAL = "#007f91"
ORANGE = "#d97706"
BLUE = "#2563eb"
RED = "#dc2626"
MUTED = "#466476"

M_KG = 0.654320240645
G_ACC = 9.81
THR_Y_M = 0.0010099  # thruster centerline Y above CG_empty (m)

# Background grid axes from v2_sym_hex/build_v2_sym_hex.py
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


def parse_case_forces(case_dir: Path, n_steps: int) -> tuple[np.ndarray, np.ndarray]:
    """Parse per-step wall-forces (Fx,Fy,Fz) and wall-moments about origin (Mx,My,Mz) from seg_*.trn."""
    forces = []
    moments = []
    for trn in sorted(case_dir.glob("fluent-*.trn"), key=lambda p: p.stat().st_mtime):
        txt = trn.read_text(errors="replace")
        # Each step has: initial report before step 1, then 1 report per step
        # Moment lines: robot-wall (mx my mz) ... -> match "Forces" and "Moments" blocks
        f_matches = re.findall(
            r"Forces\s+Zone\s+Pressure.*?\nrobot-wall\s+\([^)]+\)\s+\([^)]+\)\s+\(([-\d.eE+]+)\s+([-\d.eE+]+)\s+([-\d.eE+]+)\)",
            txt, re.S
        )
        m_matches = re.findall(
            r"Moments\s+Zone\s+Pressure.*?\nrobot-wall\s+\([^)]+\)\s+\([^)]+\)\s+\(([-\d.eE+]+)\s+([-\d.eE+]+)\s+([-\d.eE+]+)\)",
            txt, re.S
        )
        if len(f_matches) >= 100:
            forces.extend([[float(a), float(b), float(c)] for a, b, c in f_matches[-100:]])
        elif f_matches:
            forces.extend([[float(a), float(b), float(c)] for a, b, c in f_matches[1:]])
        if len(m_matches) >= 100:
            moments.extend([[float(a), float(b), float(c)] for a, b, c in m_matches[-100:]])
        elif m_matches:
            moments.extend([[float(a), float(b), float(c)] for a, b, c in m_matches[1:]])
    f_arr = np.array(forces[:n_steps]) if len(forces) >= n_steps else np.zeros((n_steps, 3))
    m_arr = np.array(moments[:n_steps]) if len(moments) >= n_steps else np.zeros((n_steps, 3))
    return f_arr, m_arr


def load_case_series(case_name: str, thrust_per_prop: float):
    cdir = BASE_DIR / case_name
    arr = np.loadtxt(cdir / "combined_motion.6dof", comments="#")
    t = arr[:, 0]
    cg = arr[:, 1:4]
    th = arr[:, 4:7]
    vel = np.column_stack([np.gradient(cg[:, i], t) for i in range(3)])
    acc = np.column_stack([np.gradient(vel[:, i], t) for i in range(3)])
    pitch = -th[:, 0]  # +bow-up
    yaw = th[:, 1]
    roll = th[:, 2]

    # Thruster VOF log
    vof_path = cdir / "thruster_vof_log.csv"
    if vof_path.exists():
        vof_raw = np.loadtxt(vof_path, delimiter=",")
        t_vof = vof_raw[:, 0] - 3.80
        alpha_L = np.interp(t, t_vof, vof_raw[:, 1])
        alpha_R = np.interp(t, t_vof, vof_raw[:, 2])
        T_tot = np.interp(t, t_vof, vof_raw[:, 5] + vof_raw[:, 6])
    else:
        alpha_L = np.ones_like(t)
        alpha_R = np.ones_like(t)
        phase = np.clip(t / 0.20, 0.0, 1.0)
        T_tot = 2.0 * thrust_per_prop * phase * phase * (3.0 - 2.0 * phase)

    f_wall, m_wall_orig = parse_case_forces(cdir, len(t))
    # Moment about instantaneous CG: M_CG = M_origin - CG x F_wall
    m_cg = m_wall_orig - np.cross(cg, f_wall)
    # Direct thrust pitching moment about CG (+X = bow-down in right-hand rule, so bow-up = -Mx)
    m_thrust_bow_up = -THR_Y_M * T_tot
    m_hull_bow_up = -m_cg[:, 0]

    # Draft & freeboard estimate from CG_Y and pitch (using initial static_float_eq reference: draft ~ 58.2 mm, freeboard ~ 5.8 mm)
    # More accurately, transform STL vertices at each step for exact draft/freeboard!
    hull = trimesh.load_mesh(STL_PATH)
    # STL was centered at CG_0 = (0, -0.0307266, 0) in v1; shift to local body frame relative to CG_0
    verts_body = hull.vertices - np.array([0.0, -0.030726622, 0.0])
    # Subsample hull vertices for fast exact draft/freeboard
    pts_sub = verts_body[::12]
    draft_mm = np.zeros_like(t)
    freeboard_mm = np.zeros_like(t)
    for k in range(len(t)):
        rot = Rotation.from_euler("xyz", th[k], degrees=True).as_matrix()
        y_world = (pts_sub @ rot.T)[:, 1] + cg[k, 1]
        draft_mm[k] = -float(y_world.min()) * 1000.0
        freeboard_mm[k] = float(y_world.max()) * 1000.0

    # Save CSV
    csv_path = BASE_DIR / f"motion_{case_name}.csv"
    header = (
        "t_s,cg_x_m,cg_y_m,cg_z_m,vx_mps,vy_mps,vz_mps,ax_mps2,ay_mps2,az_mps2,"
        "draft_mm,freeboard_mm,pitch_deg,roll_deg,yaw_deg,thrust_N,fz_wall_N,fy_wall_N,"
        "m_hull_bowup_Nm,m_thrust_bowup_Nm,alpha_L,alpha_R"
    )
    table = np.column_stack([
        t, cg[:, 0], cg[:, 1], cg[:, 2], vel[:, 0], vel[:, 1], vel[:, 2],
        acc[:, 0], acc[:, 1], acc[:, 2], draft_mm, freeboard_mm,
        pitch, roll, yaw, T_tot, f_wall[:, 2], f_wall[:, 1],
        m_hull_bow_up, m_thrust_bow_up, alpha_L, alpha_R,
    ])
    np.savetxt(csv_path, table, delimiter=",", header=header, comments="", fmt="%.6e")
    print(f"Exported {csv_path.name} ({len(t)} rows)")
    return {
        "name": case_name, "thrust_per_prop": thrust_per_prop,
        "t": t, "cg": cg, "th": th, "vel": vel, "acc": acc,
        "draft_mm": draft_mm, "freeboard_mm": freeboard_mm,
        "pitch": pitch, "roll": roll, "yaw": yaw,
        "T_tot": T_tot, "f_wall": f_wall, "m_hull_bow_up": m_hull_bow_up,
        "m_thrust_bow_up": m_thrust_bow_up, "alpha_L": alpha_L, "alpha_R": alpha_R,
    }


def make_plots(cases: dict, dt_case: dict | None):
    c = cases["case_C_0p15N"]
    t = c["t"]

    # Fig 1: 6DOF kinematics
    fig, axs = plt.subplots(2, 2, figsize=(12, 8), dpi=140)
    axs[0, 0].plot(t, c["cg"][:, 2], color=TEAL, lw=2, label="前进位移 ΔZ (m)")
    axs[0, 0].plot(t, (c["cg"][:, 0] - c["cg"][0, 0]) * 1000, color=ORANGE, lw=1.5, label="侧移 ΔX (mm)")
    axs[0, 0].set_title("位移时程 (0.15 N/桨)"); axs[0, 0].legend(); axs[0, 0].grid(alpha=0.25)

    axs[0, 1].plot(t, c["vel"][:, 2], color=TEAL, lw=2, label="前向速度 vz (m/s)")
    axs[0, 1].plot(t, c["vel"][:, 1], color=BLUE, lw=1.4, label="垂向速度 vy (m/s)")
    axs[0, 1].set_title("速度时程"); axs[0, 1].legend(); axs[0, 1].grid(alpha=0.25)

    axs[1, 0].plot(t, c["acc"][:, 2], color=TEAL, lw=1.8, label="前向加速度 az (m/s²)")
    axs[1, 0].set_title("加速度时程"); axs[1, 0].set_xlabel("时间 t (s)"); axs[1, 0].legend(); axs[1, 0].grid(alpha=0.25)

    axs[1, 1].plot(t, c["draft_mm"], color=BLUE, lw=1.8, label="最大吃水 (mm)")
    axs[1, 1].plot(t, c["freeboard_mm"], color=ORANGE, lw=1.8, label="最大干舷 (mm)")
    axs[1, 1].set_title("吃水与干舷变化"); axs[1, 1].set_xlabel("时间 t (s)"); axs[1, 1].legend(); axs[1, 1].grid(alpha=0.25)
    fig.tight_layout(); fig.savefig(BASE_DIR / "fig01_6dof_kinematics_0p15N.png"); plt.close(fig)

    # Fig 2: Attitude
    fig, axs = plt.subplots(3, 1, figsize=(10, 8), dpi=140, sharex=True)
    axs[0].plot(t, c["pitch"], color=TEAL, lw=2); axs[0].set_ylabel("俯仰角 Pitch (°)")
    axs[0].set_title("0.15 N/桨 六自由度姿态角时程（正值为首仰）"); axs[0].grid(alpha=0.25)
    axs[1].plot(t, c["roll"], color=BLUE, lw=2); axs[1].set_ylabel("横滚角 Roll (°)"); axs[1].grid(alpha=0.25)
    axs[2].plot(t, c["yaw"], color=ORANGE, lw=2); axs[2].set_ylabel("偏航角 Yaw (°)"); axs[2].set_xlabel("时间 t (s)"); axs[2].grid(alpha=0.25)
    fig.tight_layout(); fig.savefig(BASE_DIR / "fig02_attitude_0p15N.png"); plt.close(fig)

    # Fig 3: Forces & Moments
    fig, axs = plt.subplots(2, 1, figsize=(10, 7), dpi=140, sharex=True)
    axs[0].plot(t, c["T_tot"], color=TEAL, lw=2, label="总推力 2T (N)")
    axs[0].plot(t, -c["f_wall"][:, 2], color=RED, lw=1.8, label="水动力阻力 -Fz_wall (N)")
    axs[0].plot(t, c["f_wall"][:, 1] - M_KG * G_ACC, color=BLUE, lw=1.5, label="净垂向力 Fy - Mg (N)")
    axs[0].set_title("推力、阻力与净浮力平衡分析 (0.15 N/桨)"); axs[0].legend(); axs[0].grid(alpha=0.25)
    axs[1].plot(t, c["m_hull_bow_up"] * 1000, color=BLUE, lw=1.8, label="壳体水动力/静水俯仰力矩 (mN·m)")
    axs[1].plot(t, c["m_thrust_bow_up"] * 1000, color=ORANGE, lw=1.8, label="推进器直推偏心俯仰力矩 (mN·m)")
    axs[1].set_xlabel("时间 t (s)"); axs[1].set_ylabel("绕CG俯仰力矩 (mN·m, 正=首仰)"); axs[1].legend(); axs[1].grid(alpha=0.25)
    fig.tight_layout(); fig.savefig(BASE_DIR / "fig03_forces_moments_0p15N.png"); plt.close(fig)

    # Fig 4: Thrust sensitivity A/B/C/D
    fig, axs = plt.subplots(2, 2, figsize=(12, 8), dpi=140)
    palette = [("case_A_0p05N", "0.05 N/桨", BLUE), ("case_B_0p10N", "0.10 N/桨", ORANGE),
               ("case_C_0p15N", "0.15 N/桨 (基准)", TEAL), ("case_D_0p20N", "0.20 N/桨", RED)]
    for cname, lbl, col in palette:
        if cname not in cases: continue
        d = cases[cname]
        axs[0, 0].plot(d["t"], d["vel"][:, 2], color=col, lw=1.8, label=lbl)
        axs[0, 1].plot(d["t"], d["pitch"], color=col, lw=1.8, label=lbl)
        axs[1, 0].plot(d["t"], (d["cg"][:, 1] - d["cg"][0, 1]) * 1000, color=col, lw=1.8, label=lbl)
        axs[1, 1].plot(d["t"], d["yaw"], color=col, lw=1.8, label=lbl)
    axs[0, 0].set_title("前向速度 vz (m/s)"); axs[0, 1].set_title("俯仰角 Pitch (°)")
    axs[1, 0].set_title("垂向升沉 ΔY (mm)"); axs[1, 1].set_title("偏航角 Yaw (°)")
    for ax in axs.ravel():
        ax.legend(); ax.grid(alpha=0.25)
    fig.tight_layout(); fig.savefig(BASE_DIR / "fig04_thrust_sensitivity_ABCD.png"); plt.close(fig)

    # Fig 5: dt sensitivity
    if dt_case is not None:
        fig, axs = plt.subplots(1, 3, figsize=(13, 4), dpi=140)
        m1 = c["t"] <= 1.001
        axs[0].plot(c["t"][m1], c["vel"][m1, 2], color=TEAL, lw=2, label="dt=0.005 s")
        axs[0].plot(dt_case["t"], dt_case["vel"][:, 2], "--", color=ORANGE, lw=1.8, label="dt=0.0025 s")
        axs[0].set_title("前向速度 vz (m/s)")
        axs[1].plot(c["t"][m1], c["pitch"][m1], color=TEAL, lw=2, label="dt=0.005 s")
        axs[1].plot(dt_case["t"], dt_case["pitch"], "--", color=ORANGE, lw=1.8, label="dt=0.0025 s")
        axs[1].set_title("俯仰角 Pitch (°)")
        axs[2].plot(c["t"][m1], (c["cg"][m1, 1] - c["cg"][0, 1]) * 1000, color=TEAL, lw=2, label="dt=0.005 s")
        axs[2].plot(dt_case["t"], (dt_case["cg"][:, 1] - dt_case["cg"][0, 1]) * 1000, "--", color=ORANGE, lw=1.8, label="dt=0.0025 s")
        axs[2].set_title("垂向升沉 ΔY (mm)")
        for ax in axs:
            ax.set_xlabel("时间 t (s)"); ax.legend(); ax.grid(alpha=0.25)
        fig.tight_layout(); fig.savefig(BASE_DIR / "fig05_dt_sensitivity.png"); plt.close(fig)


def load_bg_fields(dat_path: Path, shape=(66, 52, 184)):
    n_bg = int(np.prod(shape))
    with h5py.File(dat_path, "r") as h5:
        vof = h5["results/1/phase-3/cells/SV_VOF/1"][:n_bg].reshape(shape)
        p = h5["results/1/phase-1/cells/SV_P/1"][:n_bg].reshape(shape)
        u = h5["results/1/phase-1/cells/SV_U/1"][:n_bg].reshape(shape)
        v = h5["results/1/phase-1/cells/SV_V/1"][:n_bg].reshape(shape)
        w = h5["results/1/phase-1/cells/SV_W/1"][:n_bg].reshape(shape)
    return vof, p, u, v, w


def robot_surface(col, normals, h_idx, v_idx, view_dir, vertices):
    ndot = normals @ view_dir
    vis = np.flatnonzero(ndot > 0)
    depth = vertices[vis].mean(axis=1) @ view_dir
    order = vis[np.argsort(depth)]
    gloss = np.clip(normals[order] @ np.array([0.28, 0.87, 0.41]) * 0.42 + 0.53, 0.25, 0.94)
    base = np.array([0.37, 0.53, 0.67])
    light = np.array([0.95, 0.98, 1.0])
    col.set_verts(vertices[order][:, :, [h_idx, v_idx]])
    col.set_facecolors(base + gloss[:, None] * (light - base))


def render_snapshots_and_wake(c_data):
    axes = v2_bg_axes()
    xc = 0.5 * (axes[0][1:] + axes[0][:-1])
    yc = 0.5 * (axes[1][1:] + axes[1][:-1])
    zc = 0.5 * (axes[2][1:] + axes[2][:-1])
    ix_0 = int(np.argmin(np.abs(xc - 0.0)))
    ix_thr = int(np.argmin(np.abs(xc - 0.058)))
    iy_thr = int(np.argmin(np.abs(yc - (-0.030))))

    hull = trimesh.load_mesh(STL_PATH)
    verts_body = (hull.vertices[hull.faces] - np.array([0.0, -0.030726622, 0.0])) * 1000.0
    normals = hull.face_normals

    cdir = BASE_DIR / "case_C_0p15N"
    snaps = [
        (0.0, V2_DIR / "static_float_verified.dat.h5"),
        (0.5, cdir / "step_0100.dat.h5"),
        (1.0, cdir / "step_0200.dat.h5"),
        (2.0, cdir / "step_0400.dat.h5"),
        (3.0, cdir / "step_0600.dat.h5"),
        (5.0, cdir / "step_1000.dat.h5"),
    ]
    for t_s, dp in snaps:
        vof, p, u, v, w = load_bg_fields(dp)
        vmag = np.sqrt(u**2 + v**2 + w**2)
        if t_s == 0.0:
            pose_cg = c_data["cg"][0] * 1000.0
            pose_th = c_data["th"][0]
        else:
            idx = int(np.argmin(np.abs(c_data["t"] - t_s)))
            pose_cg = c_data["cg"][idx] * 1000.0
            pose_th = c_data["th"][idx]
        rot = Rotation.from_euler("xyz", pose_th, degrees=True).as_matrix()
        moved = verts_body @ rot.T + pose_cg
        onorm = normals @ rot.T

        # 3-view snapshot
        fig, axs = plt.subplots(1, 3, figsize=(14, 4.2), dpi=130)
        # Side (Z, Y)
        axs[0].pcolormesh(zc * 1000, yc * 1000, vof[ix_0, :, :], cmap="Blues", vmin=0, vmax=1, shading="auto")
        col0 = PolyCollection([], lw=0); axs[0].add_collection(col0)
        robot_surface(col0, onorm, 2, 1, np.array([1.0, 0, 0]), moved)
        axs[0].set_xlim(pose_cg[2] - 220, pose_cg[2] + 220); axs[0].set_ylim(-120, 80); axs[0].set_aspect("equal")
        axs[0].set_title(f"侧视 (Z-Y) t={t_s:.1f}s")
        # Top (Z, X)
        axs[1].pcolormesh(zc * 1000, xc * 1000, vmag[:, iy_thr, :], cmap="viridis", vmin=0, vmax=0.6, shading="auto")
        col1 = PolyCollection([], lw=0); axs[1].add_collection(col1)
        robot_surface(col1, onorm, 2, 0, np.array([0, 1.0, 0]), moved)
        axs[1].set_xlim(pose_cg[2] - 260, pose_cg[2] + 200); axs[1].set_ylim(-200, 200); axs[1].set_aspect("equal")
        axs[1].set_title(f"俯视尾流速度 (Z-X) t={t_s:.1f}s")
        # Front (X, Y)
        iz_cg = int(np.argmin(np.abs(zc * 1000 - pose_cg[2])))
        axs[2].pcolormesh(xc * 1000, yc * 1000, vof[:, :, iz_cg].T, cmap="Blues", vmin=0, vmax=1, shading="auto")
        col2 = PolyCollection([], lw=0); axs[2].add_collection(col2)
        robot_surface(col2, onorm, 0, 1, np.array([0, 0, 1.0]), moved)
        axs[2].set_xlim(-150, 150); axs[2].set_ylim(-100, 70); axs[2].set_aspect("equal")
        axs[2].set_title(f"正视 (X-Y) t={t_s:.1f}s")
        fig.tight_layout()
        fig.savefig(BASE_DIR / f"snapshots_3view_t{str(t_s).replace('.', 'p')}s.png")
        plt.close(fig)

        # Wake & pressure slice at thruster plane X = +58 mm
        if t_s in (1.0, 3.0, 5.0):
            fig, axs = plt.subplots(2, 1, figsize=(11, 6.5), dpi=130, sharex=True)
            im0 = axs[0].pcolormesh(zc * 1000, yc * 1000, vmag[ix_thr, :, :], cmap="turbo", vmin=0, vmax=0.7, shading="auto")
            axs[0].contour(zc * 1000, yc * 1000, vof[ix_thr, :, :], levels=[0.5], colors="white", linewidths=1.2)
            # Resample onto uniform grid for matplotlib streamplot
            zu = np.linspace(pose_cg[2] - 450, pose_cg[2] + 250, 140)
            yu = np.linspace(-150, 80, 70)
            ZU, YU = np.meshgrid(zu, yu)
            pts_zy = np.column_stack([YU.ravel(), ZU.ravel()])
            interp_w = RegularGridInterpolator((yc * 1000, zc * 1000), w[ix_thr, :, :], bounds_error=False, fill_value=0.0)
            interp_v = RegularGridInterpolator((yc * 1000, zc * 1000), v[ix_thr, :, :], bounds_error=False, fill_value=0.0)
            axs[0].streamplot(zu, yu, interp_w(pts_zy).reshape(ZU.shape), interp_v(pts_zy).reshape(ZU.shape),
                              color="white", density=1.2, linewidth=0.6, arrowsize=0.8)
            axs[0].set_ylim(-150, 80); axs[0].set_xlim(pose_cg[2] - 450, pose_cg[2] + 250)
            axs[0].set_title(f"右推进器轴面 X=+58mm 速度云图、流线与自由液面 (t={t_s:.1f}s)")
            fig.colorbar(im0, ax=axs[0], label="|V| (m/s)")

            im1 = axs[1].pcolormesh(zc * 1000, yc * 1000, p[ix_thr, :, :], cmap="coolwarm", vmin=-200, vmax=1500, shading="auto")
            axs[1].contour(zc * 1000, yc * 1000, vof[ix_thr, :, :], levels=[0.5], colors="black", linewidths=1.0)
            axs[1].set_ylim(-150, 80); axs[1].set_xlabel("纵向位置 Z (mm)")
            axs[1].set_title("压力云图 (Pa)")
            fig.colorbar(im1, ax=axs[1], label="P (Pa)")
            fig.tight_layout()
            fig.savefig(BASE_DIR / f"flowfield_wake_t{str(t_s).replace('.', 'p')}s.png")
            plt.close(fig)


def render_mp4_animations(c_data):
    axes = v2_bg_axes()
    xc = 0.5 * (axes[0][1:] + axes[0][:-1]) * 1000.0
    yc = 0.5 * (axes[1][1:] + axes[1][:-1]) * 1000.0
    zc = 0.5 * (axes[2][1:] + axes[2][:-1]) * 1000.0
    ix_0 = int(np.argmin(np.abs(xc)))
    ix_thr = int(np.argmin(np.abs(xc - 58.0)))
    iy_thr = int(np.argmin(np.abs(yc - (-30.0))))

    cdir = BASE_DIR / "case_C_0p15N"
    snaps = [(0.0, V2_DIR / "static_float_verified.dat.h5")] + [
        (0.5 * k, cdir / f"step_{k*100:04d}.dat.h5") for k in range(1, 11)
    ]
    snap_t = np.array([s[0] for s in snaps])
    vof_mid, vof_thr, vmag_top, vmag_thr = [], [], [], []
    for _, dp in snaps:
        vof, _, u, v, w = load_bg_fields(dp)
        vmag = np.sqrt(u**2 + v**2 + w**2)
        vof_mid.append(vof[ix_0, :, :])
        vof_thr.append(vof[ix_thr, :, :])
        vmag_top.append(vmag[:, iy_thr, :])
        vmag_thr.append(vmag[ix_thr, :, :])
    vof_mid = np.array(vof_mid); vof_thr = np.array(vof_thr)
    vmag_top = np.array(vmag_top); vmag_thr = np.array(vmag_thr)

    hull = trimesh.load_mesh(STL_PATH)
    verts_body = (hull.vertices[hull.faces] - np.array([0.0, -0.030726622, 0.0])) * 1000.0
    normals = hull.face_normals
    ffmpeg_exe = imageio_ffmpeg.get_ffmpeg_exe()
    t_arr = c_data["t"]
    fps = 24
    dur = float(t_arr[-1])
    total_frames = int(round(dur * 2.0 * fps))  # 2x slow-motion
    frame_times = np.linspace(0.0, dur, total_frames)

    def encode_video(out_name, fig, update_fn):
        tmp = BASE_DIR / (out_name + ".tmp.mp4")
        out = BASE_DIR / out_name
        cmd = [
            str(ffmpeg_exe), "-hide_banner", "-loglevel", "error", "-y",
            "-f", "rawvideo", "-pix_fmt", "rgba", "-s", "1280x720",
            "-r", str(fps), "-i", "pipe:0", "-an",
            "-c:v", "libx264", "-preset", "fast", "-crf", "18",
            "-pix_fmt", "yuv420p", "-movflags", "+faststart", str(tmp),
        ]
        with subprocess.Popen(cmd, stdin=subprocess.PIPE) as proc:
            for tc in frame_times:
                update_fn(float(tc))
                fig.canvas.draw()
                proc.stdin.write(bytes(fig.canvas.buffer_rgba()))
            proc.stdin.close()
            if proc.wait() != 0:
                raise RuntimeError(f"FFmpeg failed on {out_name}")
        tmp.replace(out)
        plt.close(fig)
        print(f"MP4 DONE: {out.name}")

    def interp_field(arr, tc):
        idx = max(0, min(len(snap_t) - 2, int(np.searchsorted(snap_t, tc, side="right") - 1)))
        frac = np.clip((tc - snap_t[idx]) / (snap_t[idx + 1] - snap_t[idx]), 0.0, 1.0)
        return (1.0 - frac) * arr[idx] + frac * arr[idx + 1]

    def interp_pose(tc):
        cg = np.array([np.interp(tc, t_arr, c_data["cg"][:, i]) for i in range(3)]) * 1000.0
        th = np.array([np.interp(tc, t_arr, c_data["th"][:, i]) for i in range(3)])
        vz = float(np.interp(tc, t_arr, c_data["vel"][:, 2]))
        pitch = -th[0]
        return cg, th, vz, pitch

    # 1. Fixed camera view
    fig1 = plt.figure(figsize=(12.8, 7.2), dpi=100, facecolor="#f3f7fa")
    ax1 = fig1.add_axes([0.07, 0.14, 0.88, 0.74], facecolor="white")
    ax1.set_xlim(-250, 1550); ax1.set_ylim(-140, 90); ax1.set_aspect("equal")
    ax1.set_xlabel("纵向位置 Z (mm)"); ax1.set_ylabel("高度 Y (mm)")
    cmap_w = LinearSegmentedColormap.from_list("w", ("#ffffff", "#ccecf4", "#81c3d7"))
    qm1 = ax1.pcolormesh(zc, yc, vof_mid[0], cmap=cmap_w, vmin=0, vmax=1, shading="auto")
    col1 = PolyCollection([], lw=0); ax1.add_collection(col1)
    txt1 = fig1.text(0.07, 0.91, "", fontsize=15, weight="bold", color=INK)
    def upd1(tc):
        cg, th, vz, pitch = interp_pose(tc)
        rot = Rotation.from_euler("xyz", th, degrees=True).as_matrix()
        robot_surface(col1, normals @ rot.T, 2, 1, np.array([1.0, 0, 0]), verts_body @ rot.T + cg)
        qm1.set_array(interp_field(vof_mid, tc).ravel())
        txt1.set_text(f"固定视角 · 0.15 N/桨 | t = {tc:.2f} s | 速度 vz = {vz:.3f} m/s | 俯仰 = {pitch:+.2f}°")
    encode_video("prop310_0p15N_fixed_view.mp4", fig1, upd1)

    # 2. Robot-following side view
    fig2 = plt.figure(figsize=(12.8, 7.2), dpi=100, facecolor="#f3f7fa")
    ax2 = fig2.add_axes([0.07, 0.14, 0.88, 0.74], facecolor="white")
    ax2.set_ylim(-110, 75); ax2.set_aspect("equal")
    ax2.set_xlabel("纵向位置 Z (mm)"); ax2.set_ylabel("高度 Y (mm)")
    qm2 = ax2.pcolormesh(zc, yc, vof_mid[0], cmap=cmap_w, vmin=0, vmax=1, shading="auto")
    col2 = PolyCollection([], lw=0); ax2.add_collection(col2)
    txt2 = fig2.text(0.07, 0.91, "", fontsize=15, weight="bold", color=INK)
    def upd2(tc):
        cg, th, vz, pitch = interp_pose(tc)
        rot = Rotation.from_euler("xyz", th, degrees=True).as_matrix()
        ax2.set_xlim(cg[2] - 240, cg[2] + 240)
        robot_surface(col2, normals @ rot.T, 2, 1, np.array([1.0, 0, 0]), verts_body @ rot.T + cg)
        qm2.set_array(interp_field(vof_mid, tc).ravel())
        txt2.set_text(f"跟随侧视视角 · 0.15 N/桨 | t = {tc:.2f} s | 速度 vz = {vz:.3f} m/s | 俯仰 = {pitch:+.2f}°")
    encode_video("prop310_0p15N_follow_side.mp4", fig2, upd2)

    # 3. Underwater stern/wake view (top-down wake velocity + thruster plane wake)
    fig3 = plt.figure(figsize=(12.8, 7.2), dpi=100, facecolor="#f3f7fa")
    ax3 = fig3.add_axes([0.07, 0.14, 0.84, 0.74], facecolor="white")
    ax3.set_ylim(-200, 200); ax3.set_aspect("equal")
    ax3.set_xlabel("纵向位置 Z (mm)"); ax3.set_ylabel("横向位置 X (mm)")
    qm3 = ax3.pcolormesh(zc, xc, vmag_top[0], cmap="turbo", vmin=0, vmax=0.65, shading="auto")
    fig3.colorbar(qm3, ax=ax3, label="尾流速度 |V| (m/s)")
    col3 = PolyCollection([], lw=0); ax3.add_collection(col3)
    txt3 = fig3.text(0.07, 0.91, "", fontsize=15, weight="bold", color=INK)
    def upd3(tc):
        cg, th, vz, pitch = interp_pose(tc)
        rot = Rotation.from_euler("xyz", th, degrees=True).as_matrix()
        ax3.set_xlim(cg[2] - 420, cg[2] + 180)
        robot_surface(col3, normals @ rot.T, 2, 0, np.array([0, 1.0, 0]), verts_body @ rot.T + cg)
        qm3.set_array(interp_field(vmag_top, tc).ravel())
        txt3.set_text(f"水下尾部双桨尾流视角 · 0.15 N/桨 | t = {tc:.2f} s | 速度 vz = {vz:.3f} m/s | 俯仰 = {pitch:+.2f}°")
    encode_video("prop310_0p15N_underwater_stern.mp4", fig3, upd3)


def main():
    font_path = Path("C:/Windows/Fonts/msyh.ttc")
    if font_path.exists():
        font_manager.fontManager.addfont(font_path)
        plt.rcParams["font.family"] = font_manager.FontProperties(fname=font_path).get_name()
    plt.rcParams["axes.unicode_minus"] = False

    cases = {}
    for cname, tpp in [("case_A_0p05N", 0.05), ("case_B_0p10N", 0.10), ("case_C_0p15N", 0.15), ("case_D_0p20N", 0.20)]:
        if (BASE_DIR / cname / "combined_motion.6dof").exists():
            cases[cname] = load_case_series(cname, tpp)
    dt_case = None
    if (BASE_DIR / "case_C_0p15N_dt0p0025" / "combined_motion.6dof").exists():
        dt_case = load_case_series("case_C_0p15N_dt0p0025", 0.15)

    make_plots(cases, dt_case)
    render_snapshots_and_wake(cases["case_C_0p15N"])
    render_mp4_animations(cases["case_C_0p15N"])
    print("POSTPROCESS AND ANIMATIONS COMPLETE")


if __name__ == "__main__":
    main()
