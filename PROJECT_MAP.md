# 项目地图（一页看懂）

> 找不到东西时先看这一页。**V4.1 是冻结对照；V5.1 是只读冻结基准；V6.0（`src/v60/` + `data/v60_candidate/`，tag `dataset-v6.0-candidate`）已冻结保留；V7.0（`src/v70/` + `data/v70_candidate/v70.0_candidate/`）代码/本地数据冻结保留（模态截断收敛 `all_passed=false`；原 GitHub Release `dataset-v7.0-candidate` 已由 V7.1 取代移除）；当前候选主线是 V7.1（`src/v71/` + `data/v71_candidate/v71.0_candidate/` + `results/v71_audit/`；P2-02 static/Ewald 奇异项扣除 + 本征函数归一化修正 + 解析模态投影 + 名义命令电压修复；6270 accepted + 0 rejected；24/24 任务与 21/21 标称带通过；GitHub Release `dataset-v7.1-candidate`；未外部验证/未标定绝对声级）**。V5-M/V5-H 需要 CAD、CFD/FEA 和独立锚点，尚未执行。

## 1. 目录职责

| 目录 | 放什么 | 是否维护 |
|---|---|---|
| `docs/` | 审查报告、方案文档（01–04、V5.0 `14–16`、V5.1 `21–24`、V6 `25–26`、V7 `27–29`）；根目录 `CHANGELOG_V70.md`、`CHANGELOG_V71.md` | ✅ 主线文档 |
| `docs/中间产物/` | docx 抽取文本、审查草稿（`*_text.txt`） | ⛔ 归档，勿引用 |
| `src/v71/` | **V7.1 当前候选主线代码**：`kernel.py` 归一化修正 + `Room.green(..., static_matrix)` 静态尾替换 + 解析投影；`acoustics/cavity_ewald.py` Ewald/static 奇异项扣除；`coupling/solve.py` 对 Gpp/Gps 应用；`dataset/worker.py` 名义命令电压修复；审计/测试/版本/claims 已更新 | ✅ 当前只改这里；V7.0/V6/V5.1 只读 |
| `src/v70/` | V7.0 冻结候选代码（P0/P1 审查修正；其 P2-02 收敛 `all_passed=false`；原 GitHub Release 已由 V7.1 取代） | 🧊 冻结，对照 |
| `data/v71_candidate/v71.0_candidate/` | **V7.1 四库**（`v71_main` 3510、`v71_unit` 2430、`v71_repeat` 270、`v71_unseen` 60；全部 accepted）、`manifest.json`、`checksums_sha256.txt`、`audit/`、`geometry/`、`geometry_v70/`；zip 资产在 `data/v71_candidate/release_assets/dataset_v71_candidate_v1.zip` | ✅ 当前发布数据（约 0.58 GB，Git 忽略），非实测/非 CFD/FEA |
| `results/v71_audit/` | V7.1 physics_verify（77/77）、24 任务收敛/逐频带表（`all_passed=true`）、dataset_audit、detector、paired_ablation、measurement_layers、uncertainty_external_report、V6↔V7.1/V7.1↔V7.0 配对、ML/PCA-oracle | ✅ 入库（小文件） |
| `src/v60/` | V6.0 冻结候选代码（`dataset-v6.0-candidate`） | 🧊 冻结，对照 |
| `src/v51/` | V5.1 冻结基准：参数化几何/平均流/声学/测量/随机层级与 V51 数据生成 | 🧊 只读冻结 |
| `geometry_v70/` | V7 参考先验几何合同图（`platform_graph.json`、来源/参数/schema 验证；CAD 仅固体，`cad_fluid_domain=unresolved`） | ✅ 证据/先验登记 |
| `data/v70_candidate/v70.0_candidate/` | V7.0 四库（`v70_main` 3510、`v70_unit` 2430、`v70_repeat` 270、`v70_unseen` 60；全部 accepted）、`manifest.json`、`checksums_sha256.txt`、`audit/`、`geometry_v70/` | 🔁 可重建（约 0.5 GB，Git 忽略），非实测/非 CFD/FEA |
| `results/v70_audit/` | V7 物理验证/收敛/数据审计/检测器/配对消融/P0 复核/V6↔V7 配对/ML/PCA-oracle/测量层/不确定性外部报告 | ✅ 入库（小文件） |
| `data/v60_candidate/v60.0_candidate/` | V6.0 冻结四库（`v60_main` 3368/142、`v60_unit` 2400/30、`v60_repeat` 270/0、`v60_unseen` 60/0）、`manifest.json`、`geometry/`、`audit/` | 🧊 冻结，非实测/非 CFD/FEA |
| `results/v60_audit/` | V6 物理验证/收敛/数据审计/检测器/配对消融/MLP 诊断 | 🧊 冻结对照（可重建） |
| `src/v50/` | V5.0-L 旧主线代码：参数化几何、平均流/电机、尾迹/宽频、声学/结构、相干合成、虚拟仪器、数据驱动、审计 | 🧊 保留对照 |
| `src/v41/` | V4.1 冻结对照：物理降阶 + BBD 驱动 + 审计 | 🧊 冻结，仅回溯/对照 |
| `src/v40/` | 上一代模型（v4.0 八分量前身） | 🧊 冻结，仅回溯 |
| `src/legacy/` | v4.0/v4.2/v4.3 生成器、早期原型、LHS 实验、沙箱导出副本 | ⛔ 归档 |
| `analysis/` | 作图与检查脚本（`audit_v3.py`、`check_v4.py`、`plot_*.py`、`digitize_grigg.py`、`mlp_probe_v60.py`…） | ✅ 只读数据、不改数据 |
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
V5.0-L 多物理场降阶  → src/v50/  data/v50/  🧊 旧主线（L_rom）
V5.1   层级随机/参数源 → src/v51/  data/v51/  🧊 只读冻结基准
V6.0   耦合物理候选    → src/v60/  data/v60_candidate/  🧊 冻结（tag dataset-v6.0-candidate；L_rom_candidate，未外部验证/未标定）
V7.0   审查修正候选    → src/v70/  data/v70_candidate/  🧊 本地冻结对照（L_rom_candidate；6270 accepted + 0 rejected；模态截断收敛 all_passed=false；原 GitHub Release 已被 V7.1 取代；见 CHANGELOG_V70.md）
V7.1   static/Ewald 修正 → src/v71/  data/v71_candidate/v71.0_candidate/  ★当前候选主线与 GitHub Release `dataset-v7.1-candidate`（6270 accepted + 0 rejected；24/24 任务与 21/21 标称带通过；`modal_truncation_convergence_verified=true`；名义命令电压修复；见 CHANGELOG_V71.md、docs/29、docs/31）
V5.0-M/H (计划)       → 需 CAD + CFD/FEA + 独立锚点，尚未执行
```

**代码 ↔ 数据 ↔ Release 一一对应**：`src/v4X/`/`src/v50/` 对应 `data/v4X/`/`data/v50/`，对外小表放 `data/deliverable/`，大谱矩阵走 Release。

未见结构验证包 HVAC-NEW-A/B 不是新版本，而是补充评估集：V4.1 在 `data/deliverable/dataset_v41_unseen_ab/`，V5.0-L 在 `data/v50/v50_L_rom_unseen_ab/`（同一名义电机，A/B 不参与拟合）。

## 3. 常用命令（在仓库根目录执行）

```powershell
# V7.1 P2-02 收敛修复审计与测试（本轮已完成；多 worker 时设 OMP/OPENBLAS/MKL_NUM_THREADS=1）
python -m src.v71.audit.verify --out results\v71_audit\physics_verify.json
python -m src.v71.audit.convergence --out-dir results\v71_audit --workers 10
python -m pytest src\v71\tests -q

# V7.1 四库数据（尚未在本轮生成；约 20+ min，60 workers）
python -m src.v71.dataset.study all --workers 60

# V7.0 候选四库（3510+2430+270+60=6270 条；Windows 进程上限 61，建议 60；约 20+ min）
python -m src.v70.dataset.study all --workers 60

# V7.0 物理自检/收敛/数据审计/检测器/配对消融/报告/测量层/不确定性/发布 manifest/测试
python -m src.v70.audit.verify --out results\v70_audit\physics_verify.json
python -m src.v70.audit.convergence --out-dir results\v70_audit --workers 10
python -m src.v70.audit.audit_dataset --root data\v70_candidate\v70.0_candidate --expect-full --out results\v70_audit\dataset_audit.json
python -m src.v70.audit.detector_v60 --library-dir data\v70_candidate\v70.0_candidate\v70_main --out results\v70_audit\detector
python -m src.v70.audit.paired_ablation --out-dir results\v70_audit\paired_ablation --workers 60
python -m src.v70.audit.measurement_layers --out results\v70_audit\measurement_layers.json
python -m src.v70.audit.v7_reports --out results\v70_audit
python -m src.v70.audit.uncertainty_external_report --out-dir results\v70_audit
python -m src.v70.dataset.release --root data\v70_candidate\v70.0_candidate --copy-audit-from results\v70_audit
python tools\benchmark_v70_grouped.py --lib data\v70_candidate\v70.0_candidate\v70_main --task T2 --target det_level --policy fixed --out results\v70_audit\mlp\T2_det_level_fixed.json
python analysis\pca_oracle_v70.py --lib data\v70_candidate\v70.0_candidate\v70_main --task T2 --policy fixed --out results\v70_audit\mlp\pca_oracle_T2_fixed.json
python -m pytest src\v70\tests -q

# V6.0 冻结候选（勿修改；重建/审计命令保留作对照）
python -m src.v60.dataset.study all --workers 60
python -m src.v60.audit.verify --out results\v60_audit\physics_verify.json
python -m src.v60.audit.convergence --out-dir results\v60_audit
python -m src.v60.audit.audit_dataset --root data\v60_candidate\v60.0_candidate --expect-full --out results\v60_audit\dataset_audit.json
python -m src.v60.audit.detector_v60 --library-dir data\v60_candidate\v60.0_candidate\v60_main --out results\v60_audit\detector
python -m src.v60.audit.paired_ablation --out-dir results\v60_audit\paired_ablation --workers 60
python -m src.v60.dataset.release --root data\v60_candidate\v60.0_candidate --copy-audit-from results\v60_audit
python analysis\mlp_probe_v60.py --out-dir results\v60_audit\mlp
python -m pytest src\v60\tests -q

# V5.0-L 主数据（117 × 30 = 3510 条，约 10–15 min；冻结旧主线，仅重建用）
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
