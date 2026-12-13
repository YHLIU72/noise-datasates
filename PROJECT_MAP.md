# 项目地图（一页看懂）

> 找不到东西时先看这一页。**主线是 V4.1**；其它目录都是历史版本或产物，不进主线。

## 1. 目录职责

| 目录 | 放什么 | 是否维护 |
|---|---|---|
| `docs/` | 审查报告、方案文档（01–04、3D 打印叶轮方案、v4.1 审查 docx） | ✅ 主线文档 |
| `docs/中间产物/` | docx 抽取文本、审查草稿（`*_text.txt`） | ⛔ 归档，勿引用 |
| `src/v41/` | **主线代码**：物理模型 + BBD 驱动 + 审计 | ✅ 只改这里 |
| `src/v40/` | 上一代模型（v4.0 八分量前身） | 🧊 冻结，仅回溯 |
| `src/legacy/` | v4.0/v4.2/v4.3 生成器、早期原型、LHS 实验、沙箱导出副本 | ⛔ 归档 |
| `analysis/` | 作图与检查脚本（`audit_v3.py`、`check_v4.py`、`plot_*.py`、`digitize_grigg.py`…） | ✅ 只读数据、不改数据 |
| `data/v41/` | 四套主数据：`v41_nocoupled`/`v41_coupled_trim0`/`v41_coupled_trim4`/`v41_coupled_trim6` | ⚠️ 大文件，Git 忽略，可重建 |
| `data/deliverable/dataset_v41_public/` | **对外交付包**（`runs.csv` 等小表入库，`spectra_*.npy` 走 Release） | ✅ 对外唯一数据集 |
| `data/deliverable/dataset_v41_unseen_ab/` | 未见结构 HVAC-NEW-A/B 验证包（60 条，小表入库，谱矩阵走 Release） | ✅ 验证数据集 |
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
V4.1  尾迹耦合        → src/v41/  data/v41/  ★当前主线
```

**代码 ↔ 数据 ↔ Release 一一对应**：`src/v4X/` 对应 `data/v4X/` 对应 git tag `dataset-vN` 与同名 Release。

未见结构验证包 HVAC-NEW-A/B 不是新版本，而是 `dataset-v1` 的补充评估集，独立发布为 Release `dataset-v1-unseen-ab`（包位置 `data/deliverable/dataset_v41_unseen_ab/`，代码 `src/v41/hvac_study_v41_unseen.py`）。

## 3. 常用命令（在仓库根目录执行）

```powershell
# 生成主数据（117 配置 × 30 工况 = 3510 条）
python src\v41\hvac_study_v41_bbd.py --out data\v41\v41_coupled_trim6 --seed 2026 --kv 0.5 --kl 0.35 --tone_trim 6

# 审计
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

1. 新版本 = 新目录 `src/v4X/` + 新 tag `dataset-vN`，**不覆盖旧目录**。
2. 版本被取代时，把整个目录挪进 `legacy/`，并在上表标注 ⛔。
3. 中间产物（`*_text.txt`、`sbx-*.py`、`*_repeat.csv`）直接进 `docs/中间产物/` 或删除，不进根目录。
4. 单文件 >100 MB 绝不进 Git（GitHub 硬限制）；大文件一律 Release 附件。
5. 根目录只允许：`README.md`、`PROJECT_MAP.md`、`.gitignore` 和上述 6 个目录。
