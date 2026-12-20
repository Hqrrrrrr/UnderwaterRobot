# 微型双推进器变浮力水下机器人

**Miniature Twin-Thruster Underwater Robot with Variable Buoyancy System**

> **阶段性研究总结入口**：面向导师与项目负责人的精简汇报请阅读 [`Docs/Research_Summary_zh.md`](Docs/Research_Summary_zh.md)  
> **数据口径说明**：本仓库严格区分**用户提供质量数据**、**设计标称输入**、**CAD/体素计算值**、**CFD 仿真结果**与**Python 简化动力学模型结果**；所有推进器推力均为指定研究工况，非台架实测值。

---

## 1. 项目概述

- **研究背景**：小型低速水下平台受内部空间与能量限制，通常难以同时配置大型推进系统与复杂舵面。采用双对称推进器配合内部变浮力机构，可在紧凑外形下兼顾浮态调节与直航驱动能力。
- **设计目标**：构建总长约 `242.5 mm` 的微型水下机器人样机方案，使其在淡水中具备水面漂浮、水下近似中性悬浮及低速前向航行能力。
- **核心设计思路**：上下分体密封主舱内部布置双 `30 mL` 注射筒与丝杆驱动机构，通过吸入或排出内部水体改变整机质量而保持外部排水体积不变；左右对称安装两台导流管推进器实现推进与差速转向预留。
- **当前研究阶段**：已完成三维装配模型整理、配重与静浮核算、水面与水下六自由度 CFD 仿真及可靠性复核、双注射筒初步动力学建模与阶段性归档。**尚未开展样机水池试验、推进器台架标定及闭环控制实现。**

---

## 2. 机器人整体设计

<p align="center">
  <img src="Figures/Design/robot_structure_annotated.png" alt="整机外观与透明外壳内部结构标注图（SolidWorks 2025 只读导出）" width="100%" />
</p>

<details>
<summary>展开查看 SolidWorks 原始正交工程视图（俯视图 / 侧视图）</summary>

| 透明外壳俯视图 | 透明外壳侧视图 |
| :---: | :---: |
| <img src="Figures/Design/robot_exterior_top.png" alt="俯视图" width="100%" /> | <img src="Figures/Design/robot_exterior_side.png" alt="侧视图" width="100%" /> |

</details>

- **壳体与尾翼**：流线型上下分体密封主舱，合模面预留 20 处紧固螺钉孔位；尾部设置十字形安定面。
- **推进系统**：两侧对称布置导流管推进器（`Drive_V3` / `MirrorDrive_V3`，桨径 `35 mm`，轴线 `X = ±58.0 mm, Y = -7.0 mm`），保留环形通水流道。
- **浮力调节机构（VBS）**：舱内并排布置双 `30 mL` 注射筒（名义内径 `22.0 mm`，参考有效行程 `50.5 mm`），由一台 `GM12-1215R` 1:100 减速电机驱动 `T6×2` 丝杆（导程 `2 mm/rev`）与一体式推杆同步动作。
- **装配完整性核查**：在 SolidWorks 2025 中以只读方式打开仓库内 [`CAD/new_robot/new robot.SLDASM`](CAD/new_robot/new%20robot.SLDASM)，共 **59 个组件全部在目录内解析，0 缺失、0 外部目录引用**（记录见 [`cad_external_refs_audit.json`](Data/CAD_Mass_Ballast/cad_external_refs_audit.json)）。

---

## 3. 主要设计参数

坐标系定义（SolidWorks 与 Fluent 一致）：`+X` 横向左舷，`+Y` 竖直向上，`+Z` 艇首向前（艇首上仰角 `pitch = -THETA_X`）。

| 参数 | 数值 | 数据来源类别 | 备注 |
|---|---:|---|---|
| 外形总长 | 约 `242.5 mm` | CAD 几何 | 含推进器与尾翼 |
| 推进器单台质量（左 / 右） | `18.33 g` | 用户提供数据 | 质量覆盖输入 |
| 减速电机质量（`GM12-1215R`） | `10.5 g` | 用户提供数据 | 质量覆盖输入 |
| 锂电池 / 电路板 / 配重 | `44 g` / `11 g` / `310 g` | 设计标称输入 | 43 段、22 组贴壁配重 |
| 整机排空估算质量（`L = 0`） | `654.32024 g` | CAD 汇总估算值 | 已含 `310 g` 配重；未含胶层/线束/紧固件实测增量 |
| 双注射筒内径 / 参考有效行程 | `22.0 mm` / `50.5 mm` | 设计参数 | 备选核查内径 `21.6 mm` |
| 理论最大调节水量 | `38.393 mL` | 理论计算值 | 调节速率 `0.7603 mL/mm` |
| 完全浸没排水体积 `V` | `674.840 ~ 675.291 cm³` | CAD / 体素计算值 | `WALL310` `674.840` / `FLOAT310` `675.291` |
| 淡水中性浮力理论吸水量 | `20.520 ~ 20.971 mL` | 静水力理论计算 | 对应推杆行程 `26.99 ~ 27.58 mm` |
| 中性浮力重心 `G`（`WALL310`） | `(-0.005, -8.140, -109.819) mm` | CAD 计算值 | 浮心 `B = (-0.013, -2.925, -109.819) mm` |
| 重浮心相对位置（`BG_y` / `BG_z`） | `+5.216 mm` / `-0.0002 mm` | CAD 计算值 | 理论浸没静平衡首仰 `-0.0026°` |
| 推进器中心线相对重心高度 | `+1.01 mm`（排空）/ `+1.14 mm`（中性） | CAD 计算值 | `X = ±58.0 mm, Y = -7.0 mm` |
| 水面排空吃水 / 干舷 | `57.0 mm` / `7.0 mm` | 体素静水力估算 | `FLOAT310` 理论首仰 `+0.163°`、横滚 `+0.040°` |

---

## 4. 阶段性研究成果摘要

| 研究模块 | 当前状态 | 主要结果与验证边界 |
|---|---|---|
| 机械结构与装配归档 | 已完成 | `new robot.SLDASM` 59 组件自包含解析；无缺失文件与外部引用 |
| 配重设计与静浮平衡 | 理论与初算完成 | `310 g` 初始配重方案；淡水中性吸水 `20.52–20.97 mL`，待实物标定 |
| 水面推进仿真（Fluent） | 已完成基准算例 | `0.05–0.20 N/桨`（`5.0 s`）；`0.15 N/桨` 末速约 `0.324 m/s`，含离散网格偏差 |
| 水下悬浮与推进仿真（Fluent） | 已完成 2 项基准 | `SUB_A_0N` 理想参数下漂移 `≤ 1 μm`；`SUB_B_0p15N` 末速约 `0.372 m/s`，存在偏航与上浮 |
| 浮力调节机构初步研究 | 初步模型归档 | Python 降阶模型对比 4 种策略（含假设参数）；控制算法研究已暂停 |
| 样机制作与水池实验 | 待开展 | 干重/重心、水密、静浮吃水、推进器台架与闭环控制均待后续验证 |

---

## 5. 配重设计与静浮平衡分析

<p align="center">
  <img src="Figures/Static_Float/FLOAT310.png" alt="FLOAT310 淡水排空自由静浮三视图" width="88%" />
</p>

- **初始配重方案**：当前采用 43 段、22 组贴壁配重（设计总重 `310 g`），作为理论计算与仿真支持的**样机初始配重方案**。在淡水完全浸没状态下，理论所需吸水量为 `20.52–20.97 mL`（占双筒最大调节容积 `38.393 mL` 的约 `53%–55%`）。
- **静浮灵敏度与误差提示**：由于垂向重浮心距 `BG_y` 仅约 `5.22 mm`，纵向重心每偏移 `0.1 mm` 将导致约 `1.1°` 的水下静俯仰变化。现有方案尚未经实物称重与水槽验证，装配胶层、线束、紧固件、密封材料及加工误差均需通过实物重新标定；**目前不能视为最终优化配重**。
- 详细参数与离散静水力误差分解见 [`Docs/VERIFY_SUMMARY_zh.md`](Docs/VERIFY_SUMMARY_zh.md)。

---

## 6. 水面与水下推进仿真

以下展示最具代表性的两组 Fluent 2022 R1 瞬态 6DOF 仿真动画（等效执行器盘模型，点击预览图查看原画 MP4）：

### （a）水面 vs 水下 0.5 m 同步航行对比（均 `0.15 N/桨`）

<p align="center">
  <a href="Videos/Submerged_Propulsion/video3_surface_vs_submerged_0p15N.mp4">
    <img src="Videos/Previews/video3_surface_vs_submerged_0p15N.gif" alt="水面与水下同步航行对比预览" width="96%" />
  </a>
</p>

数据来源：Fluent 2022 R1 仿真结果（`0.15 N/桨`，`5.0 s`）｜水面末速约 `0.324 m/s`（位移 `1.274 m`），水下末速约 `0.372 m/s`（位移 `1.474 m`，速度提高约 `14.8%`）｜[查看原画 MP4](Videos/Submerged_Propulsion/video3_surface_vs_submerged_0p15N.mp4)

### （b）水下 0.5 m 双推进器启动航行（`SUB_B_0p15N`，`0.15 N/桨`）

<p align="center">
  <a href="Videos/Submerged_Propulsion/video2_sub_0p15N_cruise.mp4">
    <img src="Videos/Previews/video2_sub_0p15N_cruise.gif" alt="水下启动航行预览" width="96%" />
  </a>
</p>

数据来源：Fluent 2022 R1 仿真结果｜`5.0 s` 前进 `1.47376 m`，上浮 `+32.285 mm`，横移 `+50.286 mm`，偏航 `+5.818°`｜[查看原画 MP4](Videos/Submerged_Propulsion/video2_sub_0p15N_cruise.mp4)

<details>
<summary>展开查看其余 6 路仿真与模型动画预览及 MP4 下载链接</summary>

| 名称 | 数据来源 | 预览 | 原画 MP4 |
|---|---|---|---|
| 水下 0.5 m 无动力中性悬浮（`SUB_A_0N`） | Fluent 仿真（理想参数） | <img src="Videos/Previews/video1_sub_unpowered_hover.gif" width="320" /> | [video1_sub_unpowered_hover.mp4](Videos/Submerged_Propulsion/video1_sub_unpowered_hover.mp4) |
| 水面 0.15 N/桨 · 固定全局视角 | Fluent 仿真 | <img src="Videos/Previews/prop310_0p15N_fixed_view.gif" width="320" /> | [prop310_0p15N_fixed_view.mp4](Videos/Surface_Propulsion/prop310_0p15N_fixed_view.mp4) |
| 水面 0.15 N/桨 · 跟随侧视视角 | Fluent 仿真 | <img src="Videos/Previews/prop310_0p15N_follow_side.gif" width="320" /> | [prop310_0p15N_follow_side.mp4](Videos/Surface_Propulsion/prop310_0p15N_follow_side.mp4) |
| 水面 0.15 N/桨 · 水下艇尾追随视角 | Fluent 仿真 | <img src="Videos/Previews/prop310_0p15N_underwater_stern.gif" width="320" /> | [prop310_0p15N_underwater_stern.mp4](Videos/Surface_Propulsion/prop310_0p15N_underwater_stern.mp4) |
| 双注射筒九阶段潜浮全流程（`0.50 m`） | Python 简化动力学模型 | <img src="Videos/Previews/video4_vbs_full_mission_9stage.gif" width="320" /> | [video4_vbs_full_mission_9stage.mp4](Videos/Buoyancy_System/video4_vbs_full_mission_9stage.mp4) |
| 四种深度控制策略初步对比（A/B/C/D） | Python 简化动力学模型 | <img src="Videos/Previews/video5_vbs_control_comparison_ABCD.gif" width="320" /> | [video5_vbs_control_comparison_ABCD.mp4](Videos/Buoyancy_System/video5_vbs_control_comparison_ABCD.mp4) |

</details>

---

## 7. CFD 仿真方法与结果分析

- **求解方法**：ANSYS Fluent 2022 R1（3ddp，8 核并行），`k-ω SST` 湍流模型，全 6DOF 刚体运动（推进与悬浮阶段无人工阻尼）。水面算例采用两相 VOF 与 `1,003,786` 单元正交六面体 Overset 网格（`1.50 × 0.75 × 4.40 m`）；水下算例采用 `917,030` 单元深水单相 Overset 网格（`1.60 × 1.20 × 5.40 m`）配合减静压法（`operating-density = 1000 kg/m³`）与显式体坐标系静水力/力矩。
- **推进建模**：等效执行器盘动量源模型（`0.20 s` Hermite 平滑斜坡），未解析真实桨叶旋转与反扭矩。

| 算例 | 条件 | 推力 (N/桨) | 时长 (s) | 位移 `ΔZ` (m) | 末速 `vz` (m/s) | 垂向变化 `ΔY` (mm) | 首仰角 (°) | 横滚角 (°) | 偏航角 (°) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `v2_sym_hex` | 水面静浮 | 0 | 3.80 | — | — | `F_y` 误差 `0.0043%` | +3.477 | +0.091 | -0.019 |
| `case_A_0p05N` | 水面推进 | 0.05 | 5.0 | 0.6140 | 0.1768 | -0.14 ~ +1.17 | +1.82~+3.72 → +3.06 | `≤0.093` | `≤0.085` |
| `case_B_0p10N` | 水面推进 | 0.10 | 5.0 | 0.9894 | 0.2613 | -1.07 ~ +1.26 | +0.89~+3.75 → +2.96 | `≤0.107` | `≤0.158` |
| `case_C_0p15N` | 水面基准 | 0.15 | 5.0 | 1.2737 | 0.3240 | -2.30 | +0.27~+3.79 → +1.68 | `≤0.099` | -0.018 |
| `case_D_0p20N` | 水面推进 | 0.20 | 5.0 | 1.4956 | 0.3740 | -4.12 ~ +1.21 | -0.05~+3.84 → +1.28 | `≤0.095` | `≤0.171` |
| `SUB_A_0N` | 水下悬浮 | 0 | 5.0 | 0.0000 | 0.0000 | `0.000` (`≤1 μm`) | -0.005~0 → -0.002 | -0.072 | `≤0.0006` |
| `SUB_B_0p15N` | 水下基准 | 0.15 | 5.0 | 1.47376 | 0.3720 | +32.285 | 0~+1.586 → +0.726 | -0.015 | +5.818 |

| 水面推力敏感性对比曲线 | 水面 `t=3.0 s` 尾流与压力切片 |
| :---: | :---: |
| <img src="Figures/Surface_Propulsion/fig04_thrust_sensitivity_ABCD.png" alt="水面推力敏感性" width="100%" /> | <img src="Figures/Surface_Propulsion/flowfield_wake_t3p0s.png" alt="尾流速度与压力切片" width="100%" /> |

### 结果分析与验证边界
- **水面与水下速度差异**：相同 `0.15 N/桨` 下，水下 `5 s` 末速（`0.372 m/s`）较水面（`0.324 m/s`）提高约 `14.8%`。按准稳态阻力假设估算，等效阻力面积由 `0.00572` 降至 `0.00434 m²`（约 `-24.1%`）；该数值属于基于末端速度的估算结果，尚不能直接表述为已证明实际阻力降低 `24.1%` 或全部归因于兴波阻力消失。
- **水下偏航与上浮现象**：`SUB_B_0p15N` 在 `5 s` 时出现上浮 `32.285 mm`、横移 `50.286 mm`、偏航 `5.818°`。需要说明的是，左右执行器盘离散包络体积存在约 `19%` 差异，且部分时间步内残差收敛存在局限性；现有计算尚未充分排除数值离散误差，因此**不能直接认定机器人本体存在固有航向稳定性缺陷**。偏航与上浮的成因目前仅作为可能因素与待验证假设（见 [`Docs/REPORT_SUB310_zh.md`](Docs/REPORT_SUB310_zh.md)）。
- **静浮网格与中性浮力**：`SUB_A_0N` 的 `≤ 1 μm` 深度漂移是在理想中性浮力参数与显式静水恢复力设置下的数值结果，不代表实物精度。针对水面静浮首仰差异，独立离散静水力积分显示 `2.5 mm` 网格本身引入 `+3.226°` 静态首仰（占 Fluent `+3.477°` 的约 `92.8%`），`1.8 mm` 网格离散静水力估算降至 `+1.469°`；但目前尚未完成细网格 Fluent 瞬态求解，因此**尚未完成严格的网格无关性验证**。

---

## 8. 浮力调节机构初步研究

基于假设的减速电机性能、丝杆传动效率（`0.38`）、密封摩擦（`6 N`）与内腔初始空气体积（`280 mL`），建立了 Python 降阶机电-水动力学模型（[`Buoyancy_System/model/01_vbs_model.py`](Buoyancy_System/model/01_vbs_model.py)）。

<p align="center">
  <img src="Figures/Buoyancy_System/fig_vbs01_control_ABCD.png" alt="四种深度控制策略初步对比（Python 简化模型）" width="84%" />
</p>

- **方案 D（预测制动 + 速度反馈 + 抗饱和）初步数据核实**（目标深度 `500 mm`）：
  - 在 `25 s` 启动推进器前的初始下潜阶段（`3–25 s`）最大深度为 `497.45 mm`（未超过 `500 mm`），但 `t = 25 s` 时仍有垂向速度 `+17.95 mm/s`；
  - `22–25 s` 区间平均偏差 `-34.98 mm` 属未稳态过渡偏差（期间深度由 `427.06` 升至 `497.45 mm`），**不能称为稳态误差**；
  - **`25 s` 启动推进器后**，深度于 `30.42–30.44 s` 达到 **`553.26 mm`（最大下潜偏差 `+53.26 mm`）**。因此，“零超调”仅适用于推进器启动前的初始下潜阶段。
- **阶段状态**：本部分仅作为初步模型探索成果归档，当前已暂停控制算法进一步优化。

---

## 9. 当前局限性与后续研究计划

- **样机制作与基础标定**：实测整机排空干重（含胶层、线束、紧固件、密封材料）及重心位置，开展静水密封耐压测试与水槽静浮/中性浮力标定，确认 `310 g` 初始配重是否需要调整。
- **推进与执行机构台架测试**：测定双推进器水下推力–转速–电流曲线及左右一致性；实测双注射筒密封摩擦力、行程速度与 `7.4 V` 负载电流。
- **闭环控制方向（后续规划，尚未实施）**：在完成开环低速直航试验后，计划引入 **IMU 姿态反馈** 与 **双推进器差速闭环控制** 改善航向稳定性，引入 **深度传感器反馈** 改善深度保持能力。
- **数值验证局限**：后续如需提高仿真置信度，需补充细网格 Fluent 瞬态对照、时间步无关性验证（`dt = 0.00125 s` 或二阶时间格式）及基于台架数据的螺旋桨滑移网格仿真。

---

## 10. 技术报告与仓库文件索引

### 文档导航
- [`Docs/Research_Summary_zh.md`](Docs/Research_Summary_zh.md)：阶段性研究总结（适合导师与项目负责人快速审阅）
- [`Docs/REPORT_PROP310_zh.md`](Docs/REPORT_PROP310_zh.md)：水面静浮与双推进器启动航行 CFD 仿真报告
- [`Docs/VERIFY_SUMMARY_zh.md`](Docs/VERIFY_SUMMARY_zh.md)：水面静浮算例数值可靠性复核记录
- [`Docs/REPORT_SUB310_zh.md`](Docs/REPORT_SUB310_zh.md)：水下中性浮力航行 CFD 与浮力调节机构初步研究报告
- [`Docs/Reproducibility_zh.md`](Docs/Reproducibility_zh.md)：软件环境、脚本路径规范、复现边界与 CAD 外部引用核查

### 目录结构
```text
UnderwaterRobot/
├── README.md                          # 项目首页展示与导航
├── requirements.txt                   # Python 依赖清单
├── .gitignore / .gitattributes        # 临时文件忽略与 Git LFS 规则
├── CAD/
│   ├── new_robot/                     # 最新装配体 new robot.SLDASM 及全部关联零件（59 组件自包含）
│   ├── WALL310_copy/                  # 43 段贴壁配重装配副本
│   └── robot_cfd_hull.stl             # CFD 封闭外壳 STL
├── CFD/
│   ├── Static_Float/                  # 静浮计算脚本、UDF 与可靠性复核脚本/JSON
│   ├── Surface_Propulsion/            # 水面推进仿真脚本、UDF 模板与参数
│   └── Submerged_Propulsion/          # 水下仿真脚本、减静压 UDF 与汇总 JSON
├── Buoyancy_System/model/             # 双注射筒降阶机电-水动力学模型与 JSON
├── Scripts/repo_paths.py              # 仓库相对路径与环境变量统一配置
├── Data/                              # 质量/配重、运动学 CSV/6DOF、推力日志及 CAD 审计 JSON
├── Figures/
│   ├── Design/                        # SolidWorks 只读导出的外观/透明结构图与标注双拼图
│   ├── Static_Float/                  # 静浮三视图与网格流道检查图
│   ├── Surface_Propulsion/            # 水面曲线、三视图快照与尾流切片
│   ├── Submerged_Propulsion/          # 水下悬浮、推进与水面/水下对比图
│   └── Buoyancy_System/               # 浮力调节初步对比曲线
├── Videos/
│   ├── Previews/                      # 8 路轻量化 GIF 预览图（供网页内嵌显示）
│   └── Surface_Propulsion/ 等          # 8 路原画 MP4 视频（Git LFS 托管）
└── Docs/                              # 阶段总结、专项技术报告与复现说明
```
