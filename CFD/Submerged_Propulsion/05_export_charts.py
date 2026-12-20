"""Export SUB310 CSVs and HD engineering comparison plots."""
from __future__ import annotations
import os
from pathlib import Path as _Path
_REPO_ROOT = _Path(__file__).resolve().parents[2]

import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

SUB_DIR = Path(_REPO_ROOT / "CFD" / "Submerged_Propulsion")
PROP_DIR = Path(_REPO_ROOT / "CFD" / "Surface_Propulsion")

TEAL, ORANGE, BLUE, RED, INK = "#007f91", "#d97706", "#2563eb", "#dc2626", "#133046"


def export_csv(src_6dof: Path, dst_csv: Path):
    a = np.loadtxt(src_6dof, comments="#")
    t, cg, th = a[:, 0], a[:, 1:4], a[:, 4:7]
    vel = np.column_stack([np.gradient(cg[:, i], t) for i in range(3)])
    acc = np.column_stack([np.gradient(vel[:, i], t) for i in range(3)])
    pit, yaw, roll = -th[:, 0], th[:, 1], th[:, 2]
    table = np.column_stack([t, cg, vel, acc, pit, roll, yaw])
    hdr = "t_s,cg_x_m,cg_y_m,cg_z_m,vx_mps,vy_mps,vz_mps,ax_mps2,ay_mps2,az_mps2,pitch_deg,roll_deg,yaw_deg"
    np.savetxt(dst_csv, table, delimiter=",", header=hdr, comments="", fmt="%.6e")
    return t, cg, vel, acc, pit, roll, yaw


def main():
    ta, cga, va, aa, pita, rolla, yawa = export_csv(
        SUB_DIR / "SUB_A_0N" / "combined_motion.6dof", SUB_DIR / "motion_SUB_A_0N.csv"
    )
    tb, cgb, vb, ab, pitb, rollb, yawb = export_csv(
        SUB_DIR / "SUB_B_0p15N" / "combined_motion.6dof", SUB_DIR / "motion_SUB_B_0p15N.csv"
    )
    ps = np.loadtxt(PROP_DIR / "case_C_0p15N" / "combined_motion.6dof", comments="#")
    ts, cgs, ths = ps[:, 0], ps[:, 1:4], ps[:, 4:7]
    vs = np.column_stack([np.gradient(cgs[:, i], ts) for i in range(3)])
    pits, yaws, rolls = -ths[:, 0], ths[:, 1], ths[:, 2]

    # Fig 1: SUB-A unpowered neutral float
    fig, axs = plt.subplots(2, 2, figsize=(12, 7.5), dpi=140, sharex=True)
    axs[0, 0].plot(ta, (-cga[:, 1] - 0.50) * 1000.0, color=TEAL, lw=2)
    axs[0, 0].set_title("深度漂移 Δh (mm, 正=下潜)"); axs[0, 0].grid(alpha=0.25)
    axs[0, 1].plot(ta, pita, color=BLUE, lw=2)
    axs[0, 1].axhline(-0.0026, color=RED, ls="--", lw=1, label="理论 -0.0026°")
    axs[0, 1].set_title("俯仰角 Pitch (°)"); axs[0, 1].legend(); axs[0, 1].grid(alpha=0.25)
    axs[1, 0].plot(ta, rolla, color=ORANGE, lw=2)
    axs[1, 0].axhline(-0.088, color=RED, ls="--", lw=1, label="理论 -0.088°")
    axs[1, 0].set_title("横滚角 Roll (°)"); axs[1, 0].set_xlabel("时间 t (s)"); axs[1, 0].legend(); axs[1, 0].grid(alpha=0.25)
    axs[1, 1].plot(ta, yawa, color=INK, lw=2)
    axs[1, 1].set_title("偏航角 Yaw (°)"); axs[1, 1].set_xlabel("时间 t (s)"); axs[1, 1].grid(alpha=0.25)
    fig.suptitle("SUB-A：水下 0.5 m 无动力中性浮力 6DOF 自由悬浮 (Fluent 2022 R1 CFD)", fontsize=13)
    fig.tight_layout(); fig.savefig(SUB_DIR / "fig_sub01_hover_SUB_A.png"); plt.close(fig)

    # Fig 2: SUB-B cruise
    fig, axs = plt.subplots(2, 2, figsize=(12, 7.5), dpi=140, sharex=True)
    axs[0, 0].plot(tb, cgb[:, 2], color=TEAL, lw=2, label="前向位移 ΔZ (m)")
    axs[0, 0].plot(tb, cgb[:, 0] * 1000.0 / 1000.0, color=ORANGE, lw=1.6, label="横移 ΔX (m)")
    axs[0, 0].set_title("位移时程 (SUB-B, 0.15 N/桨)"); axs[0, 0].legend(); axs[0, 0].grid(alpha=0.25)
    axs[0, 1].plot(tb, vb[:, 2], color=TEAL, lw=2, label="前向速度 vz (m/s)")
    axs[0, 1].plot(tb, (cgb[:, 1] - cgb[0, 1]), color=BLUE, lw=1.6, label="垂向上浮 ΔY (m)")
    axs[0, 1].set_title("速度与深度变化"); axs[0, 1].legend(); axs[0, 1].grid(alpha=0.25)
    axs[1, 0].plot(tb, pitb, color=BLUE, lw=2, label="俯仰 Pitch")
    axs[1, 0].plot(tb, rollb, color=ORANGE, lw=1.6, label="横滚 Roll")
    axs[1, 0].set_title("俯仰与横滚角 (°)"); axs[1, 0].set_xlabel("时间 t (s)"); axs[1, 0].legend(); axs[1, 0].grid(alpha=0.25)
    axs[1, 1].plot(tb, yawb, color=RED, lw=2, label="偏航 Yaw")
    axs[1, 1].set_title("偏航角 (°)（含离散执行器盘不对称效应）"); axs[1, 1].set_xlabel("时间 t (s)"); axs[1, 1].legend(); axs[1, 1].grid(alpha=0.25)
    fig.suptitle("SUB-B：水下 0.5 m 双推进器启动航行 (0.15 N/桨, Fluent 2022 R1 CFD)", fontsize=13)
    fig.tight_layout(); fig.savefig(SUB_DIR / "fig_sub02_cruise_SUB_B.png"); plt.close(fig)

    # Fig 3: Surface vs Submerged comparison
    fig, axs = plt.subplots(2, 2, figsize=(12, 7.5), dpi=140, sharex=True)
    axs[0, 0].plot(tb, vb[:, 2], color=TEAL, lw=2.2, label="水下 0.5m (SUB-B, 末速 0.372 m/s)")
    axs[0, 0].plot(ts, vs[:, 2], color=ORANGE, lw=2.0, ls="--", label="水面 (PROP310, 末速 0.324 m/s)")
    axs[0, 0].set_title("前向速度对比 vz (m/s)"); axs[0, 0].legend(); axs[0, 0].grid(alpha=0.25)
    axs[0, 1].plot(tb, cgb[:, 2], color=TEAL, lw=2.2, label="水下 0.5m (1.474 m)")
    axs[0, 1].plot(ts, cgs[:, 2], color=ORANGE, lw=2.0, ls="--", label="水面 (1.274 m)")
    axs[0, 1].set_title("累计前进位移对比 ΔZ (m)"); axs[0, 1].legend(); axs[0, 1].grid(alpha=0.25)
    axs[1, 0].plot(tb, pitb, color=TEAL, lw=2.0, label="水下 0.5m")
    axs[1, 0].plot(ts, pits, color=ORANGE, lw=1.8, ls="--", label="水面")
    axs[1, 0].set_title("俯仰角对比 Pitch (°)"); axs[1, 0].set_xlabel("时间 t (s)"); axs[1, 0].legend(); axs[1, 0].grid(alpha=0.25)
    axs[1, 1].plot(tb, (cgb[:, 1] - cgb[0, 1]) * 1000.0, color=TEAL, lw=2.0, label="水下 0.5m (上浮 +32.3 mm)")
    axs[1, 1].plot(ts, (cgs[:, 1] - cgs[0, 1]) * 1000.0, color=ORANGE, lw=1.8, ls="--", label="水面 (下沉 -2.3 mm)")
    axs[1, 1].set_title("垂向位移对比 ΔY (mm)"); axs[1, 1].set_xlabel("时间 t (s)"); axs[1, 1].legend(); axs[1, 1].grid(alpha=0.25)
    fig.suptitle("水面 vs 水下 0.5 m 同步对比 (0.15 N/桨, Fluent 2022 R1 CFD)", fontsize=13)
    fig.tight_layout(); fig.savefig(SUB_DIR / "fig_sub03_surface_vs_submerged.png"); plt.close(fig)

    summary = {
        "SUB_A_0N": {
            "t_end_s": float(ta[-1]),
            "depth_m_min_max_end": [float((-cga[:, 1]).min()), float((-cga[:, 1]).max()), float(-cga[-1, 1])],
            "pitch_deg_min_max_end": [float(pita.min()), float(pita.max()), float(pita[-1])],
            "roll_deg_min_max_end": [float(rolla.min()), float(rolla.max()), float(rolla[-1])],
            "yaw_deg_min_max_end": [float(yawa.min()), float(yawa.max()), float(yawa[-1])],
        },
        "SUB_B_0p15N": {
            "t_end_s": float(tb[-1]),
            "dZ_m": float(cgb[-1, 2] - cgb[0, 2]),
            "vz_end_mps": float(vb[-1, 2]),
            "az_peak_mps2": float(ab[:, 2].max()),
            "dY_mm_end": float((cgb[-1, 1] - cgb[0, 1]) * 1000.0),
            "dX_mm_end": float((cgb[-1, 0] - cgb[0, 0]) * 1000.0),
            "pitch_deg_min_max_end": [float(pitb.min()), float(pitb.max()), float(pitb[-1])],
            "roll_deg_min_max_end": [float(rollb.min()), float(rollb.max()), float(rollb[-1])],
            "yaw_deg_min_max_end": [float(yawb.min()), float(yawb.max()), float(yawb[-1])],
            "CdA_z_calibrated_m2": float(0.30 / (0.5 * 1000.0 * vb[-1, 2] ** 2)),
        },
        "PROP310_case_C_0p15N_ref": {
            "dZ_m": float(cgs[-1, 2] - cgs[0, 2]),
            "vz_end_mps": float(vs[-1, 2]),
            "CdA_z_surface_m2": float(0.30 / (0.5 * 1000.0 * vs[-1, 2] ** 2)),
        },
    }
    (SUB_DIR / "sub310_cfd_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print("Exported SUB310 CSVs, fig_sub01..03, and sub310_cfd_summary.json")


if __name__ == "__main__":
    main()
