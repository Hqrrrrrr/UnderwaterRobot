"""Post-process SUB310 & VBS_DYNAMIC310 results and render 5 HD (1920x1080) MP4 animations.

Strictly uses verified intrinsic 'XYZ' Euler rotation matching Fluent C UDF update_pose_from_dt,
real CAD hull STL (robot_cfd_hull.stl), and explicit provenance labels distinguishing:
  - Fluent CFD results (Videos 1-3)
  - Python coupled electromechanical-hydrodynamic model (Videos 4-5)
"""
from __future__ import annotations
import os
from pathlib import Path as _Path
_REPO_ROOT = _Path(__file__).resolve().parents[2]

import argparse
import json
import subprocess
from pathlib import Path

import imageio_ffmpeg
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.patches import Rectangle
import numpy as np
from scipy.spatial.transform import Rotation
import trimesh

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

SUB_DIR = Path(_REPO_ROOT / "CFD" / "Submerged_Propulsion")
PROP_DIR = Path(_REPO_ROOT / "CFD" / "Surface_Propulsion")
VBS_DIR = Path(_REPO_ROOT / "Data" / "Buoyancy_System")
STL_PATH = PROP_DIR / "robot_cfd_hull.stl"

W_HD, H_HD = 1920, 1080
DPI_HD = 120  # figsize=(16, 9) * 120 = 1920 x 1080 exact!
FIGSIZE = (16, 9)


def load_hull_body_mm() -> tuple[np.ndarray, np.ndarray]:
    """Load robot_cfd_hull.stl centered at body CG_empty in mm."""
    hull = trimesh.load_mesh(STL_PATH)
    # Decimate slightly for fast crisp rendering (keep full shape)
    verts_body = (hull.vertices[hull.faces] - np.array([0.0, -0.030726622, 0.0])) * 1000.0
    normals = hull.face_normals
    return verts_body, normals


def draw_robot(col: PolyCollection, normals: np.ndarray, h_idx: int, v_idx: int,
               view_dir: np.ndarray, verts_world: np.ndarray,
               base_rgb=(0.24, 0.56, 0.72), light_rgb=(0.88, 0.96, 1.0)) -> None:
    ndot = normals @ view_dir
    vis = np.flatnonzero(ndot > 0)
    depth = verts_world[vis].mean(axis=1) @ view_dir
    order = vis[np.argsort(depth)]
    gloss = np.clip(normals[order] @ np.array([0.25, 0.88, 0.40]) * 0.48 + 0.50, 0.22, 0.96)
    base = np.array(base_rgb)
    light = np.array(light_rgb)
    col.set_verts(verts_world[order][:, :, [h_idx, v_idx]])
    col.set_facecolors(base + gloss[:, None] * (light - base))


def open_ffmpeg_writer(out_mp4: Path, fps: int = 24):
    ffmpeg = imageio_ffmpeg.get_ffmpeg_exe()
    cmd = [
        ffmpeg, "-y",
        "-f", "rawvideo", "-vcodec", "rawvideo",
        "-s", f"{W_HD}x{H_HD}", "-pix_fmt", "rgb24", "-r", str(fps),
        "-i", "-",
        "-an", "-vcodec", "libx264", "-pix_fmt", "yuv420p",
        "-crf", "20", "-preset", "fast",
        str(out_mp4),
    ]
    return subprocess.Popen(cmd, stdin=subprocess.PIPE, stderr=subprocess.DEVNULL)


def fig_to_rgb(fig) -> np.ndarray:
    fig.canvas.draw()
    buf = np.asarray(fig.canvas.buffer_rgba())
    return np.ascontiguousarray(buf[:, :, :3])


def render_underwater_bg(ax, z0, z1, y0, y1):
    # Subtle depth gradient from surface light cyan to deeper navy
    grad = np.linspace(0, 1, 128)[:, None]
    y_norm = np.linspace(y0, y1, 128)
    # Map Y in [-1.2, 0.2] to color
    depth_f = np.clip((-y_norm) / 1.2, 0.0, 1.0)
    r = (0.04 + 0.14 * (1 - depth_f))[:, None] * np.ones((1, 2))
    g = (0.14 + 0.34 * (1 - depth_f))[:, None] * np.ones((1, 2))
    b = (0.28 + 0.38 * (1 - depth_f))[:, None] * np.ones((1, 2))
    img = np.stack([r, g, b], axis=-1)
    # Above waterline (y > 0) sky blue
    air = y_norm > 0.0
    img[air, :, 0] = 0.78
    img[air, :, 1] = 0.89
    img[air, :, 2] = 0.96
    ax.imshow(img, extent=[z0, z1, y0, y1], origin="lower", aspect="equal", zorder=0)
    if y0 < 0.0 < y1:
        ax.axhline(0.0, color="#e0f2fe", lw=2.0, ls="-", alpha=0.85, zorder=1)


def load_6dof(path: Path):
    arr = np.loadtxt(path, comments="#")
    t = arr[:, 0]
    cg = arr[:, 1:4]
    th = arr[:, 4:7]
    vel = np.column_stack([np.gradient(cg[:, i], t) for i in range(3)])
    pitch = -th[:, 0]  # +bow-up
    yaw = th[:, 1]
    roll = th[:, 2]
    return t, cg, th, vel, pitch, yaw, roll


def render_video1_hover(verts_body, normals, fps=24):
    p = SUB_DIR / "SUB_A_0N" / "combined_motion.6dof"
    if not p.exists():
        print("Skip Video 1: SUB_A_0N not ready")
        return
    out = SUB_DIR / "video1_sub_unpowered_hover.mp4"
    t, cg, th, vel, pitch, yaw, roll = load_6dof(p)
    n_frames = min(144, len(t))
    idxs = np.linspace(0, len(t) - 1, n_frames).astype(int)

    fig = plt.figure(figsize=FIGSIZE, dpi=DPI_HD, facecolor="#0b1f33")
    ax_s = fig.add_axes([0.05, 0.14, 0.62, 0.72])
    ax_f = fig.add_axes([0.70, 0.14, 0.27, 0.72])
    col_s = PolyCollection([], lw=0, zorder=3); ax_s.add_collection(col_s)
    col_f = PolyCollection([], lw=0, zorder=3); ax_f.add_collection(col_f)
    hud = fig.text(0.05, 0.90, "", color="#e2f1ff", fontsize=14, fontweight="bold")
    fig.text(0.05, 0.04, "数据源：ANSYS Fluent 2022 R1 真实三维瞬态 6DOF CFD（减静压单相水 + 精确阿基米德浮力，无动力无阻尼） | 欧拉角内旋 XYZ", color="#93c5fd", fontsize=10.5)

    proc = open_ffmpeg_writer(out, fps=fps)
    for k in idxs:
        rot = Rotation.from_euler("XYZ", th[k], degrees=True).as_matrix()
        moved = verts_body @ rot.T + cg[k] * 1000.0
        onorm = normals @ rot.T

        ax_s.set_xlim(-220, 220); ax_s.set_ylim(-680, -320)
        render_underwater_bg(ax_s, -220, 220, -680, -320)
        draw_robot(col_s, onorm, 2, 1, np.array([1.0, 0, 0]), moved)
        ax_s.set_xlabel("纵向位置 Z (mm)", color="#cbd5e1"); ax_s.set_ylabel("垂向位置 Y (mm)", color="#cbd5e1")
        ax_s.set_title("侧视固定视角 (Z-Y)", color="#f1f5f9", fontsize=12)
        ax_s.tick_params(colors="#cbd5e1")

        ax_f.set_xlim(-140, 140); ax_f.set_ylim(-680, -320)
        render_underwater_bg(ax_f, -140, 140, -680, -320)
        draw_robot(col_f, onorm, 0, 1, np.array([0, 0, 1.0]), moved)
        ax_f.set_xlabel("横向位置 X (mm)", color="#cbd5e1")
        ax_f.set_title("正视固定视角 (X-Y)", color="#f1f5f9", fontsize=12)
        ax_f.tick_params(colors="#cbd5e1")

        hud.set_text(
            f"视频1：水下 0.5m 无动力中性浮力自由悬浮  |  t = {t[k]:.2f} s  |  "
            f"深度 = {-cg[k,1]:.3f} m  |  首仰 = {pitch[k]:+.3f}°  |  横倾 = {roll[k]:+.3f}°  |  "
            f"注射筒行程 = 26.99 mm (吸水 20.52 mL)"
        )
        proc.stdin.write(fig_to_rgb(fig).tobytes())
    proc.stdin.close(); proc.wait(); plt.close(fig)
    print(f"Saved {out}")


def render_video2_cruise(verts_body, normals, fps=24):
    p = SUB_DIR / "SUB_B_0p15N" / "combined_motion.6dof"
    if not p.exists():
        print("Skip Video 2: SUB_B_0p15N not ready")
        return
    out = SUB_DIR / "video2_sub_0p15N_cruise.mp4"
    t, cg, th, vel, pitch, yaw, roll = load_6dof(p)
    n_frames = min(192, len(t))
    idxs = np.linspace(0, len(t) - 1, n_frames).astype(int)

    fig = plt.figure(figsize=FIGSIZE, dpi=DPI_HD, facecolor="#0b1f33")
    ax_fix = fig.add_axes([0.05, 0.50, 0.90, 0.34])
    ax_fol = fig.add_axes([0.05, 0.12, 0.45, 0.30])
    ax_plt = fig.add_axes([0.56, 0.12, 0.39, 0.30])
    col_fix = PolyCollection([], lw=0, zorder=3); ax_fix.add_collection(col_fix)
    col_fol = PolyCollection([], lw=0, zorder=3); ax_fol.add_collection(col_fol)
    hud = fig.text(0.05, 0.90, "", color="#e2f1ff", fontsize=13.5, fontweight="bold")
    fig.text(0.05, 0.03, "数据源：ANSYS Fluent 2022 R1 真实三维瞬态 6DOF CFD（0.15 N/桨 等效执行器盘，无阻尼） | 欧拉角内旋 XYZ", color="#93c5fd", fontsize=10.5)

    proc = open_ffmpeg_writer(out, fps=fps)
    z_max_mm = max(float(cg[:, 2].max() * 1000.0) + 300.0, 1800.0)
    for k in idxs:
        rot = Rotation.from_euler("XYZ", th[k], degrees=True).as_matrix()
        moved = verts_body @ rot.T + cg[k] * 1000.0
        onorm = normals @ rot.T
        z_mm = cg[k, 2] * 1000.0

        ax_fix.cla(); ax_fix.add_collection(col_fix)
        ax_fix.set_xlim(-220, z_max_mm); ax_fix.set_ylim(-750, -250)
        render_underwater_bg(ax_fix, -220, z_max_mm, -750, -250)
        ax_fix.plot(cg[:k+1, 2]*1000.0, cg[:k+1, 1]*1000.0, color="#38bdf8", lw=2.0, alpha=0.8, zorder=2)
        draw_robot(col_fix, onorm, 2, 1, np.array([1.0, 0, 0]), moved)
        ax_fix.set_title("全局固定侧视视角（轨迹与真实长宽高比例）", color="#f1f5f9", fontsize=11.5)
        ax_fix.set_ylabel("Y (mm)", color="#cbd5e1"); ax_fix.tick_params(colors="#cbd5e1")

        ax_fol.cla(); ax_fol.add_collection(col_fol)
        ax_fol.set_xlim(z_mm - 200, z_mm + 200); ax_fol.set_ylim(cg[k, 1]*1000 - 110, cg[k, 1]*1000 + 110)
        render_underwater_bg(ax_fol, z_mm - 200, z_mm + 200, cg[k, 1]*1000 - 110, cg[k, 1]*1000 + 110)
        draw_robot(col_fol, onorm, 2, 1, np.array([1.0, 0, 0]), moved)
        ax_fol.set_title("机器人跟随近景视角", color="#f1f5f9", fontsize=11.5)
        ax_fol.set_xlabel("Z (mm)", color="#cbd5e1"); ax_fol.set_ylabel("Y (mm)", color="#cbd5e1"); ax_fol.tick_params(colors="#cbd5e1")

        ax_plt.cla(); ax_plt.set_facecolor("#0f2a44")
        ax_plt.plot(t[:k+1], vel[:k+1, 2], color="#2dd4bf", lw=2.2, label="前向速度 vz (m/s)")
        ax_plt.plot(t[:k+1], pitch[:k+1] / 10.0, color="#fbbf24", lw=1.8, label="俯仰角/10 (°/10)")
        ax_plt.set_xlim(0, float(t[-1])); ax_plt.set_ylim(-0.2, max(0.50, float(vel[:, 2].max()) * 1.2))
        ax_plt.grid(alpha=0.2); ax_plt.legend(fontsize=9, loc="upper left")
        ax_plt.set_xlabel("时间 t (s)", color="#cbd5e1"); ax_plt.set_title("速度与俯仰实时曲线", color="#f1f5f9", fontsize=11.5)
        ax_plt.tick_params(colors="#cbd5e1")

        hud.set_text(
            f"视频2：水下 0.5m 双推进器启动航行 (0.15 N/桨)  |  t = {t[k]:.2f} s  |  "
            f"深度 = {-cg[k,1]:.3f} m  |  vz = {vel[k,2]:.3f} m/s  |  首仰 = {pitch[k]:+.2f}°  |  "
            f"行程 = 26.99 mm (20.52 mL)"
        )
        proc.stdin.write(fig_to_rgb(fig).tobytes())
    proc.stdin.close(); proc.wait(); plt.close(fig)
    print(f"Saved {out}")


def render_video3_compare(verts_body, normals, fps=24):
    p_surf = PROP_DIR / "case_C_0p15N" / "combined_motion.6dof"
    p_sub = SUB_DIR / "SUB_B_0p15N" / "combined_motion.6dof"
    if not (p_surf.exists() and p_sub.exists()):
        print("Skip Video 3: surface or submerged data missing")
        return
    out = SUB_DIR / "video3_surface_vs_submerged_0p15N.mp4"
    t1, cg1, th1, v1, pit1, _, _ = load_6dof(p_surf)
    t2, cg2, th2, v2, pit2, _, _ = load_6dof(p_sub)
    t_end = min(float(t1[-1]), float(t2[-1]))
    ts = np.linspace(0.05, t_end, 160)

    fig = plt.figure(figsize=FIGSIZE, dpi=DPI_HD, facecolor="#0b1f33")
    ax_top = fig.add_axes([0.05, 0.50, 0.90, 0.34])
    ax_bot = fig.add_axes([0.05, 0.12, 0.90, 0.32])
    c1 = PolyCollection([], lw=0, zorder=3); ax_top.add_collection(c1)
    c2 = PolyCollection([], lw=0, zorder=3); ax_bot.add_collection(c2)
    hud = fig.text(0.05, 0.90, "", color="#e2f1ff", fontsize=13.5, fontweight="bold")
    fig.text(0.05, 0.03, "数据源：ANSYS Fluent 2022 R1 真实三维瞬态 6DOF CFD 同步对比（均 0.15 N/桨，欧拉角内旋 XYZ）", color="#93c5fd", fontsize=10.5)

    proc = open_ffmpeg_writer(out, fps=fps)
    zmax = max(float(np.interp(t_end, t1, cg1[:, 2])), float(np.interp(t_end, t2, cg2[:, 2]))) * 1000.0 + 300.0
    for te in ts:
        i1 = int(np.argmin(np.abs(t1 - te)))
        i2 = int(np.argmin(np.abs(t2 - te)))
        r1 = Rotation.from_euler("XYZ", th1[i1], degrees=True).as_matrix()
        r2 = Rotation.from_euler("XYZ", th2[i2], degrees=True).as_matrix()
        m1 = verts_body @ r1.T + cg1[i1] * 1000.0
        m2 = verts_body @ r2.T + cg2[i2] * 1000.0

        ax_top.cla(); ax_top.add_collection(c1)
        ax_top.set_xlim(-220, zmax); ax_top.set_ylim(-140, 120)
        render_underwater_bg(ax_top, -220, zmax, -140, 120)
        ax_top.plot(cg1[:i1+1, 2]*1000.0, cg1[:i1+1, 1]*1000.0, color="#fbbf24", lw=1.8, zorder=2)
        draw_robot(c1, normals @ r1.T, 2, 1, np.array([1.0, 0, 0]), m1, base_rgb=(0.82, 0.48, 0.16), light_rgb=(1.0, 0.90, 0.72))
        ax_top.set_title(f"水面航行 (PROP310 VOF, 排空 L=0mm)  |  ΔZ={cg1[i1,2]:.3f} m  |  vz={v1[i1,2]:.3f} m/s  |  首仰={pit1[i1]:+.2f}°", color="#fde68a", fontsize=11.5)
        ax_top.set_ylabel("Y (mm)", color="#cbd5e1"); ax_top.tick_params(colors="#cbd5e1")

        ax_bot.cla(); ax_bot.add_collection(c2)
        ax_bot.set_xlim(-220, zmax); ax_bot.set_ylim(-700, -300)
        render_underwater_bg(ax_bot, -220, zmax, -700, -300)
        ax_bot.plot(cg2[:i2+1, 2]*1000.0, cg2[:i2+1, 1]*1000.0, color="#2dd4bf", lw=1.8, zorder=2)
        draw_robot(c2, normals @ r2.T, 2, 1, np.array([1.0, 0, 0]), m2, base_rgb=(0.14, 0.62, 0.72), light_rgb=(0.82, 0.97, 1.0))
        ax_bot.set_title(f"水下 0.5m 航行 (SUB310 中性浮力, L=26.99mm)  |  ΔZ={cg2[i2,2]:.3f} m  |  vz={v2[i2,2]:.3f} m/s  |  首仰={pit2[i2]:+.2f}°", color="#99f6e4", fontsize=11.5)
        ax_bot.set_xlabel("纵向位移 Z (mm)", color="#cbd5e1"); ax_bot.set_ylabel("Y (mm)", color="#cbd5e1"); ax_bot.tick_params(colors="#cbd5e1")

        hud.set_text(f"视频3：水面 vs 水下 0.5m 同步航行对比 (0.15 N/桨)  |  t = {te:.2f} s  |  速度差 = {v2[i2,2]-v1[i1,2]:+.3f} m/s")
        proc.stdin.write(fig_to_rgb(fig).tobytes())
    proc.stdin.close(); proc.wait(); plt.close(fig)
    print(f"Saved {out}")


def render_video4_vbs_mission(verts_body, normals, fps=24):
    p = VBS_DIR / "mission_depth_0p5m_ctrl_D.csv"
    if not p.exists():
        print("Skip Video 4: VBS mission CSV missing")
        return
    out = SUB_DIR / "video4_vbs_full_mission_9stage.mp4"
    d = np.loadtxt(p, delimiter=",", skiprows=1)
    stage_names = {
        1: "阶段1: 水面静浮(排空)", 2: "阶段2: 双筒吸水负浮力", 3: "阶段3: 自由下潜",
        4: "阶段4: 提前排水制动", 5: "阶段5: 目标深度悬浮", 6: "阶段6: 双推进器定深航行",
        7: "阶段7: 关机滑行恢复", 8: "阶段8: 双筒排水上浮", 9: "阶段9: 重返水面静浮",
    }
    idxs = np.linspace(0, len(d) - 1, 240).astype(int)
    fig = plt.figure(figsize=FIGSIZE, dpi=DPI_HD, facecolor="#0b1f33")
    ax_w = fig.add_axes([0.05, 0.14, 0.55, 0.72])
    ax_p = fig.add_axes([0.65, 0.52, 0.30, 0.34])
    ax_l = fig.add_axes([0.65, 0.14, 0.30, 0.30])
    col = PolyCollection([], lw=0, zorder=3); ax_w.add_collection(col)
    hud = fig.text(0.05, 0.90, "", color="#e2f1ff", fontsize=13, fontweight="bold")
    fig.text(0.05, 0.03, "数据源：【Python 机电耦合降阶动力学模型】（非直接 Fluent CFD 求解） | 目标深度 0.50 m，控制方案 D", color="#fdba74", fontsize=10.5)

    proc = open_ffmpeg_writer(out, fps=fps)
    for k in idxs:
        t, stg, h_m, vh, z_m, uz, pit, L_mm, w_mL = d[k, :9]
        rot = Rotation.from_euler("XYZ", [-pit, 0.0, 0.0], degrees=True).as_matrix()
        moved = verts_body @ rot.T + np.array([0.0, -h_m * 1000.0, z_m * 1000.0])

        ax_w.cla(); ax_w.add_collection(col)
        xcen = z_m * 1000.0
        ax_w.set_xlim(xcen - 380, xcen + 380); ax_w.set_ylim(-850, 180)
        render_underwater_bg(ax_w, xcen - 380, xcen + 380, -850, 180)
        ax_w.axhline(-500.0, color="#fbbf24", ls="--", lw=1.2, alpha=0.8)
        ax_w.plot(d[:k+1, 4]*1000.0, -d[:k+1, 2]*1000.0, color="#38bdf8", lw=1.8, zorder=2)
        draw_robot(col, normals @ rot.T, 2, 1, np.array([1.0, 0, 0]), moved)
        ax_w.set_title(stage_names.get(int(stg), f"阶段{int(stg)}"), color="#f1f5f9", fontsize=13)
        ax_w.set_xlabel("前向位置 Z (mm)", color="#cbd5e1"); ax_w.set_ylabel("垂向位置 Y (mm)", color="#cbd5e1"); ax_w.tick_params(colors="#cbd5e1")

        ax_p.cla(); ax_p.set_facecolor("#0f2a44")
        ax_p.plot(d[:k+1, 0], d[:k+1, 2], color="#2dd4bf", lw=2.0, label="实际深度")
        ax_p.axhline(0.50, color="#f87171", ls="--", lw=1.0, label="目标 0.50m")
        ax_p.set_xlim(0, float(d[-1, 0])); ax_p.set_ylim(-0.08, 0.75); ax_p.invert_yaxis()
        ax_p.set_ylabel("深度 h (m)", color="#cbd5e1"); ax_p.grid(alpha=0.2); ax_p.legend(fontsize=8); ax_p.tick_params(colors="#cbd5e1")

        ax_l.cla(); ax_l.set_facecolor("#0f2a44")
        ax_l.plot(d[:k+1, 0], d[:k+1, 7], color="#fbbf24", lw=2.0, label="活塞行程 (mm)")
        ax_l.set_xlim(0, float(d[-1, 0])); ax_l.set_ylim(0, 55)
        ax_l.set_xlabel("时间 t (s)", color="#cbd5e1"); ax_l.set_ylabel("行程 L (mm)", color="#cbd5e1"); ax_l.grid(alpha=0.2); ax_l.legend(fontsize=8); ax_l.tick_params(colors="#cbd5e1")

        hud.set_text(
            f"视频4：双注射筒全流程潜浮航行 (Python 模型)  |  t = {t:.1f} s  |  深度 = {h_m:.3f} m  |  "
            f"uz = {uz:.2f} m/s  |  首仰 = {pit:+.1f}°  |  L = {L_mm:.1f} mm ({w_mL:.1f} mL)"
        )
        proc.stdin.write(fig_to_rgb(fig).tobytes())
    proc.stdin.close(); proc.wait(); plt.close(fig)
    print(f"Saved {out}")


def render_video5_vbs_controls(fps=24):
    files = [("A", "方案A: 开环定时", "#94a3b8"), ("B", "方案B: 分阶段开关", "#fbbf24"),
             ("C", "方案C: 经典PID", "#60a5fa"), ("D", "方案D: 预测制动+抗饱和", "#2dd4bf")]
    data = {}
    for k, lbl, col in files:
        p = VBS_DIR / f"mission_0p5m_ctrl_{k}.csv"
        if p.exists():
            data[k] = (lbl, col, np.loadtxt(p, delimiter=",", skiprows=1))
    if len(data) < 4:
        print("Skip Video 5: missing ctrl CSVs")
        return
    out = SUB_DIR / "video5_vbs_control_comparison_ABCD.mp4"
    n_tot = len(data["D"][2])
    idxs = np.linspace(0, n_tot - 1, 180).astype(int)

    fig = plt.figure(figsize=FIGSIZE, dpi=DPI_HD, facecolor="#0b1f33")
    ax_d = fig.add_axes([0.06, 0.50, 0.88, 0.35])
    ax_l = fig.add_axes([0.06, 0.14, 0.42, 0.28])
    ax_e = fig.add_axes([0.52, 0.14, 0.42, 0.28])
    hud = fig.text(0.06, 0.90, "", color="#e2f1ff", fontsize=13.5, fontweight="bold")
    fig.text(0.06, 0.03, "数据源：【Python 机电耦合降阶动力学模型】（非直接 Fluent CFD 求解） | 四种深度控制策略动态对比 (0.50 m)", color="#fdba74", fontsize=10.5)

    proc = open_ffmpeg_writer(out, fps=fps)
    t_end = float(data["D"][2][-1, 0])
    for idx in idxs:
        ax_d.cla(); ax_d.set_facecolor("#0f2a44")
        ax_l.cla(); ax_l.set_facecolor("#0f2a44")
        ax_e.cla(); ax_e.set_facecolor("#0f2a44")
        t_cur = float(data["D"][2][idx, 0])
        for k, (lbl, col, arr) in data.items():
            ax_d.plot(arr[:idx+1, 0], arr[:idx+1, 2], color=col, lw=2.2, label=lbl)
            ax_l.plot(arr[:idx+1, 0], arr[:idx+1, 7], color=col, lw=1.8, label=lbl)
            ax_e.plot(arr[:idx+1, 0], arr[:idx+1, 13], color=col, lw=1.8, label=lbl)
        ax_d.axhline(0.50, color="#f87171", ls="--", lw=1.2, label="目标深度 0.50m")
        ax_d.set_xlim(0, t_end); ax_d.set_ylim(-0.08, 1.05); ax_d.invert_yaxis()
        ax_d.set_ylabel("深度 h (m)", color="#cbd5e1"); ax_d.set_title("深度跟踪曲线对比", color="#f1f5f9", fontsize=12)
        ax_d.grid(alpha=0.2); ax_d.legend(fontsize=9, ncol=5, loc="lower right"); ax_d.tick_params(colors="#cbd5e1")
        ax_l.set_xlim(0, t_end); ax_l.set_ylim(0, 55); ax_l.set_xlabel("时间 t (s)", color="#cbd5e1"); ax_l.set_ylabel("行程 L (mm)", color="#cbd5e1"); ax_l.grid(alpha=0.2); ax_l.tick_params(colors="#cbd5e1")
        ax_e.set_xlim(0, t_end); ax_e.set_ylim(0, 15); ax_e.set_xlabel("时间 t (s)", color="#cbd5e1"); ax_e.set_ylabel("累计能耗 (J)", color="#cbd5e1"); ax_e.grid(alpha=0.2); ax_e.tick_params(colors="#cbd5e1")
        hud.set_text(f"视频5：四种深度控制策略动态对比 (Python 模型)  |  t = {t_cur:.1f} s")
        proc.stdin.write(fig_to_rgb(fig).tobytes())
    proc.stdin.close(); proc.wait(); plt.close(fig)
    print(f"Saved {out}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--videos", default="1,2,3,4,5")
    args = ap.parse_args()
    sel = {int(x) for x in args.videos.split(",") if x.strip()}
    verts_body, normals = load_hull_body_mm()
    if 1 in sel: render_video1_hover(verts_body, normals)
    if 2 in sel: render_video2_cruise(verts_body, normals)
    if 3 in sel: render_video3_compare(verts_body, normals)
    if 4 in sel: render_video4_vbs_mission(verts_body, normals)
    if 5 in sel: render_video5_vbs_controls()


if __name__ == "__main__":
    main()
