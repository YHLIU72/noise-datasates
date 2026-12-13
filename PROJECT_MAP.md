# 项目地图（一页看懂）

> 找不到东西时先看这一页。**V4.1 是冻结对照；当前新增主线是 V5.0-L（多物理场降阶，`physics_hybrid_synthetic`）**。V5-M/V5-H 需要 CAD、CFD/FEA 和独立锚点，尚未执行。

## 1. 目录职责

| 目录 | 放什么 | 是否维护 |
|---|---|---|
| `docs/` | 审查报告、方案文档（01–04、V5.0 实施说明/字段字典/数据审查 `14–16`、3D 打印叶轮方案） | ✅ 主线文档 |
| `docs/中间产物/` | docx 抽取文本、审查草稿（`*_text.txt`） | ⛔ 归档，勿引用 |
| `src/v50/` | **V5.0-L 主线代码**：参数化几何、平均流/电机、尾迹/宽频、声学/结构、相干合成、虚拟仪器、数据驱动、审计 | ✅ 只改这里 |
| `src/v41/` | V4.1 冻结对照：物理降阶 + BBD 驱动 + 审计 | 🧊 冻结，仅回溯/对照 |
| `src/v40/` | 上一代模型（v4.0 八分量前身） | 🧊 冻结，仅回溯 |
| `src/legacy/` | v4.0/v4.2/v4.3 生成器、早期原型、LHS 实验、沙箱导出副本 | ⛔ 归档 |
| `analysis/` | 作图与检查脚本（`audit_v3.py`、`check_v4.py`、`plot_*.py`、`digitize_grigg.py`…） | ✅ 只读数据、不改数据 |
| `data/v50/` | V5.0-L 主数据 `v50_L_rom`（3510 条）与 `v50_L_rom_unseen_ab`（60 条） | ⚠️ 大文件，Git 忽略，可重建 |
| `data/deliverable/dataset_v50_public/` | V5.0-L 对外交付包（小表入库，谱矩阵/HDF5 走 Release） | ✅ 对外数据集 |
| `data/deliverable/dataset_v50_unseen_ab/` | V5.0-L 未见结构 HVAC-NEW-A/B 验证包（60 条，同一名义电机） | ✅ 验证数据集 |
| `data/v41/` | V4.1 四套对照数据：`v41_nocoupled`/`v41_coupled_trim0`/`v41_coupled_trim4`/`v41_coupled_trim6` | ⚠️ 大文件，Git 忽略，可重建 |
| `data/deliverable/dataset_v41_public/` | V4.1 对外交付包（冻结对照） | 🧊 冻结 |
| `data/deliverable/dataset_v41_unseen_ab/` | V4.1 未见结构 HVAC-NEW-A/B 验证包 | 🧊 冻结 |
| `data/v40/`、`data/legacy/` | 旧数据集（v4.0 BBD 三套、v4.2/v4.3 全量、run_prototype） | ⛔ 归档，约 2.1 GB |
| `data/archive/` | 历史 zip（含 `hvac_v41_code_and_audit.zip`） | ⛔ 归档 |
| `data/designs/` | DOE 表（Box-Behnken、LHS、样例） | ✅ 设计依据 |
| `results/` | 审计输出（`audit_v43/`、`audit/`）与图表（`figures/`、`figures/v41/`） | 🔁 可再生成 |
| `tools/` | 一次性维护脚本（改名映射、文档路径修正），日常不用 | 🧰 维护用 |
| `metadata/` | 实测读数 `grigg_fig5b.csv`、84 工况压力/流量工作簿 | ✅ 数据源 |

## 2. 版本谱系

```
v3.0  原稿审查        → docs/01_review_v3.md, docs/06_manuscript_v3_original.md, analysis/audit_v3.py
v4.0  六分量参考库    → src/legacy/hvac_generator_v4.py …  data/legacy/（原 5,040 条）
v4.1  八分量 + 纹理   → src/legacy/hvac_generator_v42.py
v4.3  麦克风链路      → src/legacy/hvac_generator_v43.py  data/legacy/v4_3_*
V4.0  审查版 BBD      → src/v40/  data/v40/v40_bbd*
V4.1  尾迹耦合        → src/v41/  data/v41/  🧊 冻结对照
V5.0-L 多物理场降阶  → src/v50/  data/v50/  ★当前主线（L_rom）
V5.0-M/H (计划)       → 需 CAD + CFD/FEA + 独立锚点，尚未执行
```

**代码 ↔ 数据 ↔ Release 一一对应**：`src/v4X/`/`src/v50/` 对应 `data/v4X/`/`data/v50/`，对外小表放 `data/deliverable/`，大谱矩阵走 Release。

未见结构验证包 HVAC-NEW-A/B 不是新版本，而是补充评估集：V4.1 在 `data/deliverable/dataset_v41_unseen_ab/`，V5.0-L 在 `data/v50/v50_L_rom_unseen_ab/`（同一名义电机，A/B 不参与拟合）。

## 3. 常用命令（在仓库根目录执行）

```powershell
# V5.0-L 主数据（117 × 30 = 3510 条，约 10–15 min）
python -m src.v50.dataset.bbd --out data\v50\v50_L_rom

# V5.0-L 未见结构 A/B（60 条）
python -m src.v50.dataset.unseen --out data\v50\v50_L_rom_unseen_ab

# V5.0-L 代码/数值验证与数据审计
python -m src.v50.audit.verify --out data\v50\v50_L_rom
python -m src.v50.audit.audit_dataset data\v50\v50_L_rom

# V4.1 冻结对照（117 配置 × 30 工况 = 3510 条）
python src\v41\hvac_study_v41_bbd.py --out data\v41\v41_coupled_trim6 --seed 2026 --kv 0.5 --kl 0.35 --tone_trim 6
python src\v41\hvac_audit_v41.py data\v41\v41_coupled_trim6

# 作图（第一个参数是数据目录）
python analysis\plot_compare.py data\v40\v40_bbd
python analysis\plot_spectra.py data\v40\v40_bbd

# 数字化实测曲线复核
python analysis\digitize_grigg.py applsci-11-09811-g005.png metadata\grigg_fig5b_repeat.csv
```

> 脚本原本在数据目录里用相对路径，搬家后统一改为「从仓库根目录运行 + 显式传数据目录」。
> 若沿用旧的 `cd data… ; python xxx.py` 方式，请显式传入数据路径。

## 4. 归档规则（避免再次堆积）

1. 新版本 = 新目录 `src/v4X/` 或 `src/v50/` + 新 tag `dataset-vN`，**不覆盖旧目录**。
2. 版本被取代时，把整个目录挪进 `legacy/`，并在上表标注 ⛔。
3. 中间产物（`*_text.txt`、`sbx-*.py`、`*_repeat.csv`）直接进 `docs/中间产物/` 或删除，不进根目录。
4. 单文件 >100 MB 绝不进 Git（GitHub 硬限制）；大文件一律 Release 附件。
5. 根目录只允许：`README.md`、`PROJECT_MAP.md`、`.gitignore` 和上述 6 个目录。
