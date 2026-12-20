# PROP310 上一轮仿真可靠性独立复核简报

> 目录：`D:\Underwaterrobot\output\gemini\PROP310_VERIFY\`
> 复核对象：`D:\Underwaterrobot\output\gemini\PROP310_START\`

## 一、静浮俯仰角差异分解（CAD vs v1 vs v2_sym_hex）

通过直接对离散六面体单元网格进行独立静水力积分（[`01_discrete_hydrostatics.py`](file:///D:/Underwaterrobot/output/gemini/PROP310_VERIFY/01_discrete_hydrostatics.py) → [`discrete_hydrostatics_report.json`](file:///D:/Underwaterrobot/output/gemini/PROP310_VERIFY/discrete_hydrostatics_report.json)），将**几何离散误差**与 **Fluent VOF 求解误差**彻底分离：

| 网格/来源 | 流体单元数 | 排水体积 (cm³) | 浮心 `B_sub_Z` (mm) | 独立静水力水面首仰 (°) | 独立静水力横滚 (°) | Fluent VOF 终态首仰 (°) | Fluent 横滚 (°) | 浸没纯 `BG` 俯仰 (°) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| CAD `FLOAT310` 基准 (0.25 mm 体素) | — | 675.291 | -109.802 | **+0.163** | **+0.040** | — | — | +0.192 |
| `coarse_3p5mm` (3.5 mm) | 182,611 | 675.733 | -109.206 | +2.461 | +0.186 | — | — | +11.03 |
| **`medium_2p5mm_v2` (PROP310 v2)** | **372,298** | **675.631** | **-109.050** | **+3.226** | **+0.0893** | **+3.477** | **+0.0914** | **+12.86** |
| `fine_1p8mm` (1.8 mm) | 865,402 | 675.260 | -109.465 | +1.469 | +0.0135 | — | — | +8.35 |

- **关键结论**：在 `PROP310 v2_sym_hex` 中，**92.8%**（`+3.226° / +3.477°`）的首仰偏差和 **97.7%**（`+0.0893° / +0.0914°`）的横滚偏差**完全源于 2.5 mm 阶梯六面体对曲面/薄壁离散造成的浮心前移（`+0.752 mm`）**。Fluent VOF + Overset 求解器本身与离散几何精确静水力的偏差仅 **`+0.251°` 俯仰、`+0.002°` 横滚**。
- **网格收敛性**：从 `2.5 mm` 加密至 `1.8 mm` 后，排水体积误差收窄至 `0.005%`（`675.260` vs `675.291 cm³`），静浮首仰从 `+3.226°` 降至 `+1.469°`，横滚降至 `+0.0135°`。

## 二、原报告竖向力数据勘误

- 核查第二版对称网格原始日志 `v2_sym_hex/fluent-20261218-212958-27936.trn`，`t = 3.80 s` 终态真实竖向流体作用力为 **`6.4191555 N`**，整机重力 `M·g = 6.4188816 N`，相对误差仅 **`0.0043%`**（原报告误引用了第一版的 `6.4215 N / 0.041%`）。
- 已将旧版报告备份至 [`REPORT_PROP310_zh.md.bak`](file:///D:/Underwaterrobot/output/gemini/PROP310_VERIFY/REPORT_PROP310_zh.md.bak)，并完成 [`REPORT_PROP310_zh.md`](file:///D:/Underwaterrobot/output/gemini/PROP310_START/REPORT_PROP310_zh.md) 正文修正与勘误备注。

## 三、HDF5 后处理程序独立审计（[`postprocess_audit.json`](file:///D:/Underwaterrobot/output/gemini/PROP310_VERIFY/postprocess_audit.json)）

1. **背景单元编号映射**：从 `.cas.h5` 面-节点拓扑独立重建全部 `631,488` 个 `tank-fluid` 单元质心，与 `reshape(66, 52, 184)` C-order 的最大质心偏差仅 **`4.91 × 10⁻¹¹ m`**（100% 精确一致），未因并行分区重排而错位。
2. **水线物理自检**：远场（`z > 2.5 m`）空气最低单元 `y = +0.00125 m`、纯水最高单元 `y = -0.00125 m`，与水线 `y = 0` 严格对应。
3. **欧拉角约定核查**：Fluent C UDF `update_pose_from_dt` 使用内旋 **`XYZ`**（误差 `1.11 × 10⁻¹⁶`），而原 `08_postprocess_and_animate.py` 使用外旋 **`xyz`**。在 `PROP310` 小姿态（`<3.5°`）下最大矩阵元素差仅 `9.6 × 10⁻⁵`（可忽略）；但在 `±5°` 扰动下可达 `7.86 × 10⁻³`。**后续 `SUB310` 全部后处理与 5 路视频均已严格统一为 `Rotation.from_euler("XYZ", ...)`**。
4. **Overset 非活动单元**：`.dat.h5` 的 `phase-1` 未保存显式 `iblank` 键，后续可视化采用机器人包围盒几何掩码排除背景死单元。
5. **压力出口回流**：`v2` 静浮终段出现 `3,237` 面回流警告（范围 `2,949–3,847`），但终态垂向力平衡误差仅 `0.0043%`、远场速度 `~2×10⁻⁴ m/s`，未引发虚假推进或姿态漂移。

## 四、时间步独立性统一窗口审计（[`dt_convergence_audit.json`](file:///D:/Underwaterrobot/output/gemini/PROP310_VERIFY/dt_convergence_audit.json)）

- `case_C_0p15N`（`dt = 0.005 s`）与 `case_C_0p15N_dt0p0025`（`dt = 0.0025 s`）初始位置一致（`ΔCG = 0.003 mm`、`Δθ = 0.002°`）。
- 统一采用中心差分速度窗口（`±0.02 s`）对比：
  - `t = 0.10 s`：`ΔZ` 差 `-18.0%`，`vz` 差 `-8.5%`；
  - `t = 0.40 s`：`ΔZ` 差 `-7.3%`，`vz` 差 `-7.3%`；
  - `t = 0.80 s`：`ΔZ` 差 `-5.9%`，`vz` 差 `-4.4%`；
  - `t = 0.98 s`：`ΔZ` 差 `-5.8%`，`vz` 差 `-6.4%`，俯仰差 `+0.52°`。
- **原因判断**：差异主要源于一阶时间推进（`unsteady-1st-order`）在 `0→0.20 s` 斜坡加速段的截断误差，而非初始条件或后处理错误。如需进一步收敛证明，可增加 `dt = 0.00125 s` 或改用二阶隐式时间格式（`unsteady-2nd-order`）复核。
