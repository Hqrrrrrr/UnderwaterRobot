# 微型双推进器浮力调节水下机器人（310 g 配重版）

本项目归档了微型水下机器人最新装配体（`new robot.SLDASM`，总配重 310 g）的 CAD 模型、静浮平衡计算、**ANSYS Fluent 2022 R1 三维瞬态两相 VOF / 单相减静压全六自由度 CFD 仿真**、可靠性独立复核以及双注射筒浮力调节简化动力学模型成果。

> **数据来源严格声明**：下文与 [`Docs/`](Docs/) 中所有结论均明确区分 **实际测量数据**、**CAD/体素计算结果**、**Fluent CFD 仿真结果**、**Python 简化动力学模型结果** 和 **理论推测**；所有推进器推力均为指定数值研究工况，非台架实测值。

---

## 🎬 核心仿真视频展示（点击任意画面查看高清原画 MP4）

### 主打演示 ①：水下 0.5 m 双推进器启动航行（`SUB_B_0p15N` · `0.15 N/桨`）

> **[ANSYS Fluent 2022 R1 真实三维瞬态 6DOF CFD]** · 全程 5.0 s 前进 **`1.4738 m`**、末速 **`0.3720 m/s`**（较水面 `+14.8%`）、上浮 **`+32.3 mm`**、首仰 `+0.73°`（峰值 `+1.59°`）、偏航 `+5.82°` · [下载/查看原画 MP4 (1920×1080)](Videos/Submerged_Propulsion/video2_sub_0p15N_cruise.mp4)

<p align="center">
  <a href="Videos/Submerged_Propulsion/video2_sub_0p15N_cruise.mp4">
    <img src="Videos/Previews/video2_sub_0p15N_cruise.gif" alt="水下 0.5 m 双推进器启动航行 CFD 预览" width="100%" />
  </a>
</p>

### 主打演示 ②：水面 vs 水下 0.5 m 同步航行对比（同 `0.15 N/桨`）

> **[ANSYS Fluent 2022 R1 真实三维瞬态 6DOF CFD]** · 水下消除兴波阻力后，等效阻力面积由 **`0.00572`** 降至 **`0.00434 m²`（`-24.1%`）**，5 s 航程领先 **`+0.200 m`** · [下载/查看原画 MP4 (1920×1080)](Videos/Submerged_Propulsion/video3_surface_vs_submerged_0p15N.mp4)

<p align="center">
  <a href="Videos/Submerged_Propulsion/video3_surface_vs_submerged_0p15N.mp4">
    <img src="Videos/Previews/video3_surface_vs_submerged_0p15N.gif" alt="水面 vs 水下 0.5 m 同步航行对比 CFD 预览" width="100%" />
  </a>
</p>

### A. 水下与水面 Fluent 2022 R1 真实 CFD 仿真视频集

| 水下 0.5 m 无动力中性悬浮（`SUB_A_0N`） | 水面 0.15 N/桨 · 固定全局视角 |
| :---: | :---: |
| <a href="Videos/Submerged_Propulsion/video1_sub_unpowered_hover.mp4"><img src="Videos/Previews/video1_sub_unpowered_hover.gif" alt="水下无动力中性悬浮" width="100%" /></a> | <a href="Videos/Surface_Propulsion/prop310_0p15N_fixed_view.mp4"><img src="Videos/Previews/prop310_0p15N_fixed_view.gif" alt="水面固定视角" width="100%" /></a> |
| **Fluent CFD** · 5 s 深度漂移 `≤1 μm`、首仰 `-0.002°` · [原画 MP4](Videos/Submerged_Propulsion/video1_sub_unpowered_hover.mp4) | **Fluent CFD** · 5 s 前进 `1.274 m`、末速 `0.324 m/s` · [原画 MP4](Videos/Surface_Propulsion/prop310_0p15N_fixed_view.mp4) |

| 水面 0.15 N/桨 · 跟随侧视视角 | 水面 0.15 N/桨 · 水下艇尾追随视角 |
| :---: | :---: |
| <a href="Videos/Surface_Propulsion/prop310_0p15N_follow_side.mp4"><img src="Videos/Previews/prop310_0p15N_follow_side.gif" alt="水面跟随侧视视角" width="100%" /></a> | <a href="Videos/Surface_Propulsion/prop310_0p15N_underwater_stern.mp4"><img src="Videos/Previews/prop310_0p15N_underwater_stern.gif" alt="水下艇尾追随视角" width="100%" /></a> |
| **Fluent CFD** · 自由液面与首仰动态 `(+1.68°)` · [原画 MP4](Videos/Surface_Propulsion/prop310_0p15N_follow_side.mp4) | **Fluent CFD** · 推进器尾部与水线近景 · [原画 MP4](Videos/Surface_Propulsion/prop310_0p15N_underwater_stern.mp4) |

### B. 双注射筒浮力调节系统仿真（Python 简化动力学模型，非 Fluent CFD）

| 九阶段潜浮-悬浮-航行-上浮全流程（目标 0.50 m） | 四种深度控制策略动态对比（方案 A / B / C / D） |
| :---: | :---: |
| <a href="Videos/Buoyancy_System/video4_vbs_full_mission_9stage.mp4"><img src="Videos/Previews/video4_vbs_full_mission_9stage.gif" alt="双注射筒九阶段潜浮全流程" width="100%" /></a> | <a href="Videos/Buoyancy_System/video5_vbs_control_comparison_ABCD.mp4"><img src="Videos/Previews/video5_vbs_control_comparison_ABCD.gif" alt="四种深度控制策略对比" width="100%" /></a> |
| **Python 简化模型** · 方案 D 零超调、能耗 `8.06 J` · [原画 MP4](Videos/Buoyancy_System/video4_vbs_full_mission_9stage.mp4) | **Python 简化模型** · 含预测制动与抗饱和对比 · [原画 MP4](Videos/Buoyancy_System/video5_vbs_control_comparison_ABCD.mp4) |

---

## 一、项目介绍与设计目标

- **目标定位**：低速、小型化、可实现**水面漂浮 ↔ 水下中性悬浮 ↔ 定深前向巡航**的微型水下机器人。
- **核心架构**：双对称导流管推进器（左右布置）+ 密封主舱 + **双 30 mL 注射筒（内径 22 mm）丝杆推杆浮力调节系统（VBS）** + 43 段贴壁铅配重（总计 310 g）。
- **坐标系约定（SolidWorks 与 Fluent 一致）**：`+X` 横向左舷、`+Y` 竖直向上、`+Z` 艇首向前（`pitch_bow_up = -THETA_X`）。

---

## 二、主要设计参数表

| 参数 | 数值 | 数据来源 | 说明 |
|---|---:|---|---|
| 机器人总长 | ~242.5 mm | CAD 几何 | 含导流管推进器与尾部 |
| 整机排空质量（双筒 `L=0`） | **654.32024 g** | CAD 质量属性 | **已含 310 g 贴壁配重**（43 段 22 组） |
| 推进器单台质量（左/右） | 18.33 g | CAD 质量属性 | `Drive_V3-1` / `MirrorDrive_V3-2`，桨径 35 mm |
| 减速电机 / 锂电 / 电路板 | 10.5 g / 44 g / 11 g | CAD / 设计参数 | `GM12-1215R` 1:100 减速电机 |
| 双注射筒内径 / 参考有效行程 | 22.0 mm / 50.5 mm | CAD 设计参数 | 双筒理论调节速率 **`0.7603 mL/mm`** |
| 双筒理论最大调节水量 | **38.393 mL** | 理论计算 | 灵敏度核查备选内径 `21.6 mm` |
| 完全浸没排水体积 `V` | 674.840 ~ 675.291 cm³ | CAD / 体素积分 | `WALL310` `674.840` / `FLOAT310` `675.291` |
| 淡水中性浮力所需吸水量 | **20.520 ~ 20.971 mL** | CAD / 体素静水力 | 对应推杆行程 **`L = 26.99 ~ 27.58 mm`** |
| 中性浮力重心 `G` (`WALL310`) | `(-0.005, -8.140, -109.819)` mm | CAD 计算 | `BG_y = +5.216 mm`，`BG_z = -0.0002 mm` |
| 推进器中心线相对重心高度 | `+1.01 mm` (排空) / `+1.14 mm` (中性) | CAD 计算 | `X = ±58.0 mm`，`Y = -7.0 mm` |
| 水面排空静浮吃水 / 干舷 | 57.0 mm / 7.0 mm | `FLOAT310` 体素积分 | 理论首仰 `+0.163°`、横滚 `+0.040°` |

---

## 三、配重与静浮平衡分析

![FLOAT310 淡水排空自由静浮三视图](Figures/Static_Float/FLOAT310.png)

- **310 g 贴壁配重方案评估**：
  - 淡水排空状态下，机器人稳健漂浮，吃水 `57.0 mm`、露出 `7.0 mm` **[CAD/体素积分]**。
  - 淡水完全浸没中性浮力仅需吸入 **`20.52 mL`**（占双筒总容积 `38.39 mL` 的 **`53.4%`**），留有约 `17.9 mL` 的正/负浮力调节余量。
  - `WALL310` 中性浮力理论平衡首仰 **`-0.0026°`**，说明 **310 g 配重方案在淡水下总体非常合理**。
  - **关键敏感性**：因水下稳心高仅 `BG_y = 5.216 mm`，纵向重心/浮心每偏移 **`0.1 mm`** 就会产生约 **`1.1°`** 的水下静态俯仰角；装配后的胶层、螺丝、导线增重需严格控制在 **`±3~5 g`** 内。

---

## 四、CFD 仿真方法及边界条件

- **求解器**：ANSYS Fluent 2022 R1（三维瞬态，双精度，8 核并行，`k-ω SST` 湍流模型，`g = 9.81 m/s²`，淡水 `ρ = 1000 kg/m³`）。
- **网格方案**：纯正交六面体 **Overset 重叠网格**（严禁四面体畸变单元），保留完整推进器环形通水流道，**0 负体积、0 孤立单元**：
  - 水面算例 `PROP310 v2_sym_hex`：`631,488` 背景 + `372,298` 部件 = **`1,003,786` 单元**（域 `1.50 × 0.75 × 4.40 m`）。
  - 水下算例 `SUB310`：`544,732` 背景 + `372,298` 部件 = **`917,030` 单元**（域 `1.60 × 1.20 × 5.40 m`，初始 `CG = (0, -0.50, 0) m`）。
- **推进器建模**：等效执行器盘动量源模型（0.20 s Hermite 平滑斜坡加载），推力作用点与方向随刚体实时旋转（内旋 `XYZ` 欧拉角），严格限制在 `robot-fluid` 域内积分并按实时离散体积归一化。逐歩校验 **`max|T + S_int| ≤ 1.0×10⁻⁶ N`**，无重复计力。
- **单相水下静水压处理**：切换为数学严格等价的**减静压法**（`operating-density = 1000 kg/m³`，初场纯动压 `p_d = 0`）+ UDF 体坐标系精确阿基米德浮力与静水恢复力矩，彻底消除单相静水压离散导致的 `±100 N` 虚假力尖峰。
- **自由度**：正式推进与水下悬浮阶段**全 6DOF 完全释放、零人为阻尼**。

---

## 五、各工况 CFD 结果汇总与对比

### 5.1 核心算例结果表 **[Fluent CFD 真实求解]**

| 工况 | 环境 | 推力 (N/桨) | 时长 (s) | 前进位移 `ΔZ` (m) | 末速 `vz` (m/s) | 等效 `CdA_z` (m²) | 垂向变化 `ΔY` (mm) | 首仰角 (°) | 横滚角 (°) | 偏航角 (°) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `PROP310 static` | 水面静浮 | 0 | 3.80 | — | — | — | 平衡误差 `0.0043%` | +3.477 | +0.091 | -0.019 |
| `case_A_0p05N` | 水面推进 | 0.05 | 5.0 | 0.6140 | 0.1768 | — | -0.14 ~ +1.17 | +1.82~+3.72 → +3.06 | ≤0.093 | ≤0.085 |
| `case_B_0p10N` | 水面推进 | 0.10 | 5.0 | 0.9894 | 0.2613 | — | -1.07 ~ +1.26 | +0.89~+3.75 → +2.96 | ≤0.107 | ≤0.158 |
| **`case_C_0p15N`** | **水面基准** | **0.15** | **5.0** | **1.2737** | **0.3240** | **0.00572** | **-2.30** | **+0.27~+3.79 → +1.68** | **≤0.099** | **-0.018** |
| `case_D_0p20N` | 水面推进 | 0.20 | 5.0 | 1.4956 | 0.3740 | — | -4.12 ~ +1.21 | -0.05~+3.84 → +1.28 | ≤0.095 | ≤0.171 |
| **`SUB_A_0N`** | **水下悬浮** | **0** | **5.0** | **0.0000** | **0.0000** | — | **0.000 (`≤1 μm`)** | **-0.005~0 → -0.002** | **-0.072** | **≤0.0006** |
| **`SUB_B_0p15N`** | **水下基准** | **0.15** | **5.0** | **1.4738** | **0.3720** | **0.00434** | **+32.29 (上浮)** | **0~+1.59 → +0.73** | **-0.015** | **+5.818** |

### 5.2 可视化展示

| 水面 0.15 N/桨推力敏感性对比 | 水下 vs 水面同步航行对比 (`0.15 N/桨`) |
|---|---|
| ![水面推力敏感性](Figures/Surface_Propulsion/fig04_thrust_sensitivity_ABCD.png) | ![水面vs水下对比](Figures/Submerged_Propulsion/fig_sub03_surface_vs_submerged.png) |

| 水下无动力中性悬浮 (`SUB_A_0N`) | 水下 0.15 N/桨启动航行 (`SUB_B_0p15N`) |
|---|---|
| ![水下悬浮](Figures/Submerged_Propulsion/fig_sub01_hover_SUB_A.png) | ![水下巡航](Figures/Submerged_Propulsion/fig_sub02_cruise_SUB_B.png) |

| 水面 `t=3.0 s` 尾流与压力切片 | 双注射筒四种控制策略对比 **[Python 模型]** |
|---|---|
| ![尾流切片](Figures/Surface_Propulsion/flowfield_wake_t3p0s.png) | ![VBS 控制对比](Figures/Buoyancy_System/fig_vbs01_control_ABCD.png) |

### 5.3 核心技术结论

1. **水面 vs 水下推进性能差异 [Fluent CFD]**：在相同 `0.15 N/桨` 推力下，完全浸没消除了兴波阻力，5 s 前进距离由 `1.2737 m` 提升至 **`1.4738 m`**，末速由 `0.3240 m/s` 提升至 **`0.3720 m/s`（`+14.8%`）**，等效阻力面积下降 **`-24.1%`**（`0.00572 → 0.00434 m²`）。
2. **水下上浮 `+32.3 mm` 的成因 [Fluent CFD]**：`SUB_A_0N` 证明中性浮力极其精确（5 s 漂移 `≤ 1 μm`）。加速时推进器高出重心 `1.14 mm` 的低头力矩（`0.34 mN·m`）不足以完全抵消抬头水动力矩，产生 **`+0.73°~+1.59°`** 正攻角。`t=5 s` 时航迹攀升角（`+1.45°`）大于俯仰角（`+0.73°`），表明上浮由 **推进器垂向分力 `2T·sin(pitch)`（平均 `5.05 mN`）+ 壳体正攻角升力** 共同造成。
3. **水下偏航 `+5.82°` 的成因 [Fluent CFD + 模型诊断]**：左右总推力严格相等（`max|T+S_int| ≤ 1e-6 N`），`BG_X` 仅 `-0.008 mm`。时间历程显示 `t > 1 s` 后偏航速率稳定在 `1.5–1.8 deg/s`，原因是 **2.5 mm 网格右执行器盘离散包络体积比左盘大 `18%–21%`（局部动量源分布不对称触发）** + **机器人短粗外形缺乏大垂直尾鳍（裸体航向静稳定性偏弱，放大微小扰动）**。因此 `+5.82°` 的**定量数值受离散误差影响**，但“水下开环易偏航”属于真实的物理特征。
4. **数值可靠性复核 (`PROP310_VERIFY`) [离散静水力 + HDF5 审计]**：
   - 独立离散几何静水力积分证明 `PROP310 v2` 中 **92.8%** 的俯仰偏差（`+3.226°` vs `+3.477°`）和 **97.7%** 的横滚偏差（`+0.0893°` vs `+0.0914°`）源于 2.5 mm 阶梯六面体浮心前移；加密至 `1.8 mm` 后水面首仰收敛至 `+1.469°`。
   - HDF5 背景单元质心与 `reshape(66,52,184)` C-order 的最大偏差仅 **`4.91×10⁻¹¹ m`**。
   - 已勘误 [`Docs/REPORT_PROP310_zh.md`](Docs/REPORT_PROP310_zh.md) 中 `v2` 终态竖向力为 **`6.4191555 N`（误差 `0.0043%`）**。
   - 欧拉角核查确认 Fluent C UDF 使用内旋 `XYZ` 约定，`SUB310` 全部后处理与视频均已统一为 `XYZ`。

---

## 六、浮力调节机构研究进展 **[Python 简化动力学模型]**

- 基于 `GM12-1215R` 7.4 V 供电假设、丝杆导程 `2 mm/rev`、效率 `0.38`、密封摩擦 `6 N` 与内腔空气 `280 mL` 建立机电-水动力耦合模型（[`Buoyancy_System/model/01_vbs_model.py`](Buoyancy_System/model/01_vbs_model.py)），阻力参数已按 `SUB_B_0p15N` 校准为 `CdA_z = 0.00434 m²`。
- 0.5 m 目标深度下最大轴向推力需求约 **`13.84 N`**、最大电机扭矩 **`11.59 mN·m`**（相对假设 7.4 V 堵转扭矩裕度充足，但需实测验证）。
- **控制策略对比**：开环定时（方案 A）稳态偏差 `-127.7 mm`；分阶段开关（方案 B）与经典 PID（方案 C）超调达 `323–355 mm`；带预测制动、速度反馈与积分抗饱和的方案 D 实现 **`0.0 mm` 超调**、`-35.0 mm` 稳态误差与 `8.06 J` 能耗。
- **注**：按阶段规划，浮力控制算法研究现已暂停，后续待实测标定后再行优化。

---

## 七、后续研究方向与实物验证计划

### 7.1 改进方向（规划方向，本轮不开展算法研究）
- 引入 **IMU 姿态反馈** 与 **双推进器差速偏航闭环控制**，抑制水下开环慢偏航。
- 引入 **深度传感器闭环反馈**，结合预测制动实现稳健定深巡航。
- 严格控制装配增重（胶水、螺丝、线束）在 `±3~5 g` 内，并在实水中预留少量可调微配重。

### 7.2 实物制作后必测关键指标
1. 整机排空干重与实际重心（核实相对 `654.32 g` 的偏差）。
2. 水槽静浮吃水与淡水实际中性吸水量（对照 `20.5–21.0 mL`）。
3. 推进器水下台架推力–转速–电流曲线与左右对称性。
4. 双注射筒实际密封摩擦力、行程速度与 7.4 V 负载电流。
5. 5–10 m 开环低速直航实测：实际航速、俯仰角、上浮/下潜趋势与偏航角速率。

---

## 八、文件目录说明与复现指南

```text
UnderwaterRobot/
├── README.md                          # 项目总览与成果展示（本文）
├── .gitignore / .gitattributes        # 临时文件排除与 Git LFS 二进制托管规则
├── CAD/
│   ├── new_robot/                     # 最新装配体 new robot.SLDASM 及全部关联零件
│   ├── WALL310_copy/                  # 43 段贴壁配重装配副本 WALL310.SLDASM
│   └── robot_cfd_hull.stl             # CFD 封闭外壳 STL
├── CFD/
│   ├── Static_Float/                  # v2_sym_hex 静浮脚本/UDF/6dof 及 PROP310_VERIFY 核查脚本
│   ├── Surface_Propulsion/            # PROP310_START 推进脚本/UDF/模板/参数
│   └── Submerged_Propulsion/          # SUB310 深水网格/减静压UDF/运行与后处理脚本
├── Buoyancy_System/model/             # VBS_DYNAMIC310 机电耦合模型与汇总 JSON
├── Scripts/                           # 关键核算、审计与绘图脚本快捷入口
├── Data/                              # 全部 CSV、JSON、6DOF 与逐歩动量源守恒日志
├── Figures/                           # 全部高清三视图、切片与对比曲线 PNG
├── Videos/                            # 8 路 MP4 原画（Git LFS）与 Previews/ 轻量 GIF 预览
│   ├── Previews/                      # 8 路自动播放 GIF 预览图（供 GitHub 首页直接展示）
│   ├── Surface_Propulsion/            # 水面推进 3 路 MP4 (Fluent CFD)
│   ├── Submerged_Propulsion/          # 水下悬浮/航行/对比 3 路 MP4 (Fluent CFD)
│   └── Buoyancy_System/               # 浮力调节与控制对比 2 路 MP4 (Python 模型)
└── Docs/                              # REPORT_PROP310_zh / VERIFY_SUMMARY_zh / REPORT_SUB310_zh
```

### 视频索引
- **水面推进 Fluent CFD**：[`prop310_0p15N_fixed_view.mp4`](Videos/Surface_Propulsion/prop310_0p15N_fixed_view.mp4)、[`prop310_0p15N_follow_side.mp4`](Videos/Surface_Propulsion/prop310_0p15N_follow_side.mp4)、[`prop310_0p15N_underwater_stern.mp4`](Videos/Surface_Propulsion/prop310_0p15N_underwater_stern.mp4)
- **水下中性浮力 Fluent CFD**：[`video1_sub_unpowered_hover.mp4`](Videos/Submerged_Propulsion/video1_sub_unpowered_hover.mp4)、[`video2_sub_0p15N_cruise.mp4`](Videos/Submerged_Propulsion/video2_sub_0p15N_cruise.mp4)、[`video3_surface_vs_submerged_0p15N.mp4`](Videos/Submerged_Propulsion/video3_surface_vs_submerged_0p15N.mp4)
- **浮力调节 Python 动力学模型**：[`video4_vbs_full_mission_9stage.mp4`](Videos/Buoyancy_System/video4_vbs_full_mission_9stage.mp4)、[`video5_vbs_control_comparison_ABCD.mp4`](Videos/Buoyancy_System/video5_vbs_control_comparison_ABCD.mp4)

### 复现说明
- 本仓库已排除体积巨大的 Fluent `.cas.h5`/`.dat.h5` 检查点、`*.msh`、`.trn`/`.log` 过程日志及临时体素缓存，仅保留完整可复现源代码、UDF、Journal、参数 JSON 与结果数据。
- **环境要求**：ANSYS Fluent 2022 R1（3ddp）、Python 3.12（`numpy`、`scipy`、`trimesh`、`h5py`、`matplotlib`、`imageio-ffmpeg`）。
- 运行顺序：`CFD/Surface_Propulsion/01_extract_rigid_body.py` → `CFD/Static_Float/v2_sym_hex/build_v2_sym_hex.py` → `run_static_float_v2.py` → `05_calibrate_and_run_cases.py`（水面）；`CFD/Submerged_Propulsion/01_sub310_neutral_buoyancy.py` → `02_build_sub310_mesh.py` → `02b_mesh_gate_and_base.py` → `03_run_sub310_cases.py`（水下）。

### 未归档内容说明
- 未上传：`.ai/` 内部协作与锁状态、AI 对话记录、`AGENTS.md`/`GEMINI.md`/`*HANDOFF*.md`、历史 v1/重复测试目录、Fluent `*.h5` 检查点与 `*.msh`、`*.trn`/`*.log`、`*.bin`/`*.npy` 体素缓存、临时文件与个人隐私/凭证信息。
- 尚未运行的可选算例：`SUB_C_0p05N` / `SUB_D_0p10N` / `SUB_E_0p20N`、`±5°` 小扰动自由释放、`SUB_B_VOF`、`dt=0.00125 s` 及真实桨叶滑移网格（需台架实测推力-转速曲线）。
