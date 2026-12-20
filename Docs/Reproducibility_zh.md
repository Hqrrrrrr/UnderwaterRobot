# 复现指南、环境说明与验证状态

本文档说明本仓库归档内容的使用环境、脚本路径规范、复现边界及 SolidWorks 装配体外部引用检查结果。

---

## 一、软件环境要求

- **Python 数据分析与绘图环境**：Python 3.12+，依赖见根目录 [`requirements.txt`](../requirements.txt)（`numpy`、`scipy`、`trimesh`、`h5py`、`matplotlib`、`imageio-ffmpeg`、`pandas`、`pillow`）。
- **CFD 求解环境（仅重跑仿真时需要）**：ANSYS Fluent 2022 R1（3ddp 双精度并行版）。通过环境变量 `FLUENT_EXE` 指定可执行文件路径。
- **CAD 查看与参数提取环境（可选）**：SolidWorks 2025。提取脚本如需调用 COM API，请设置环境变量 `SW_INTEROP_DLL` 指向 `SolidWorks.Interop.sldworks.dll`。

---

## 二、脚本路径归一化与复现验证状态

全部 Python 脚本中的本地硬编码绝对路径（`D:\...`）已移除，统一改为相对仓库根目录解析（见 [`Scripts/repo_paths.py`](../Scripts/repo_paths.py)）。`Scripts/` 目录下与 `CFD/` 重复的脚本副本已清理，保留唯一规范版本。

| 模块/脚本 | 归档定位 | 当前验证状态 | 缺失/外部依赖说明 |
|---|---|---|---|
| `Data/**/*.csv`、`*.json`、`*.6dof` | 归档原始结果数据 | 已提交并通过校验 | 无外部依赖，可直接读取复核 |
| `Buoyancy_System/model/01_vbs_model.py` | 简化动力学模型 | **方法参考**（需体素文件） | 依赖未归档的 `geom_build/grid` 体素网格 |
| `CFD/Submerged_Propulsion/05_export_charts.py` | 图表与 CSV 导出 | **代码已语法校验** | 需 `SUB_A_0N/`、`SUB_B_0p15N/` 等 6DOF 路径对应 |
| `CFD/Static_Float/verify_scripts/04_audit_dt_convergence.py` | 时间步审计 | **方法参考** | 依赖未归档的原始 `combined_motion.6dof` 目录布局 |
| `CFD/Static_Float/verify_scripts/01_discrete_hydrostatics.py` | 离散静水力积分 | **方法参考** | 依赖未归档的 `0.25 mm` 原始体素文件 |
| `CFD/Static_Float/verify_scripts/02_audit_postprocessing.py` | HDF5 审计脚本 | **方法参考** | 依赖未归档的 `.cas.h5`/`.dat.h5` 检查点 |
| `CFD/Static_Float/v2_sym_hex/run_static_float_v2.py` 等 | Fluent 求解与建网 | **方法参考** | 需本机 Fluent 2022 R1 及未归档的 `.msh`/`.h5` 文件 |
| `CFD/Submerged_Propulsion/02b_mesh_gate_and_base.py`、`03_run_sub310_cases.py` | 水下 Fluent 求解 | **方法参考** | 需本机 Fluent 2022 R1（通过 `FLUENT_EXE` 指定） |
| `CFD/Surface_Propulsion/01_extract_rigid_body.py` | SolidWorks 参数提取 | **方法参考** | 需 SolidWorks 2025 与 `SW_INTEROP_DLL` |

> **重要说明**：本仓库未包含动辄数百 MB 至数 GB 的 Fluent `.cas.h5`/`.dat.h5` 检查点、`*.msh` 网格、`.trn`/`.log` 过程日志及原始体素二进制文件。因此，**本仓库定位为完整的研究成果归档与求解方法参考**，尚未在独立干净机器上完成从零到终态 CFD 的全流程一键复现。

---

## 三、SolidWorks 装配体外部引用审计结果

在 SolidWorks 2025 中以只读方式（`swOpenDocOptions_ReadOnly`）打开仓库内的 [`CAD/new_robot/new robot.SLDASM`](../CAD/new_robot/new%20robot.SLDASM) 并执行组件依赖核查（记录文件：[`Data/CAD_Mass_Ballast/cad_external_refs_audit.json`](../Data/CAD_Mass_Ballast/cad_external_refs_audit.json)）：

- 装配体总组件数：**59**
- 完全解析（resolved）：**59**
- 轻化 / 压缩：**0 / 0**
- 缺失零件文件：**0**
- 指向 `CAD/new_robot/` 外部目录的引用：**0**
- 检查过程是否保存任何修改：**否**（`saved_any_changes: false`）

结果表明，归档的 `CAD/new_robot/` 文件夹已完整自包含全部关联零件，可独立打开审阅。
