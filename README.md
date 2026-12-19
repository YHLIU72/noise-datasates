# 汽车 HVAC 鼓风机噪声：V4.1 物理降阶模型、BBD 数据集与实测曲线读数

本仓库是鼓风机气动噪声研究的工作仓库。**当前候选主线为 V7.1（`src/v71` + `data/v71_candidate/v71.0_candidate/`，V7.0 的 P2-02 收敛修复：腔体模态 Green 的 static/Ewald 奇异项扣除、本征函数归一化修正与解析模态投影；见 [V7.1 收敛复核](docs/29_v71_static_ewald_convergence.md)、[V7.1 发布说明](docs/31_v71_release_notes.md) 与 [CHANGELOG_V71](CHANGELOG_V71.md)；GitHub Release `dataset-v7.1-candidate` 已发布并取代原 V7.0 的 GitHub Release 上传）**；**V7.0**（`src/v70` + `data/v70_candidate/v70.0_candidate/`）代码/本地数据冻结保留（其收敛限定为 `all_passed=false`；原 `dataset-v7.0-candidate` GitHub Release 已按替换要求移除）；**V6.0**（`src/v60` + `data/v60_candidate/v60.0_candidate/`，tag `dataset-v6.0-candidate`）已冻结保留；同时保留 **V5.1**（`src/v51` + `data/v51/`，只读冻结基准）与 **V5.0-L**（`src/v50` + `data/v50`）及 **V4.1 冻结对照**（`src/v41` + `data/v41`）。V7/V6 均未做外部实验/CFD/FEA 确认，绝不可表述为实测或已验证高保真数据。

> **数据来源声明（请务必区分）**
> - **V7.1（`data/v71_candidate/v71.0_candidate/`，Release `dataset-v7.1-candidate`）**：记录标记为 `physics_hybrid_synthetic` / `fidelity=L_rom_candidate` / `calibration_status=uncalibrated_closure_priors` / `external_validation_status=not_externally_validated`：V7.1 为 static/Ewald 收敛修正的耦合降阶候选合成（**不是实测、不是 CFD/FEA、不是录音，绝对声级未标定，无外部验证**）。6270 accepted + 0 rejected；24 任务分层模态截断收敛 24/24 任务、25–2500 Hz 全部 21 标称带通过（`modal_truncation_convergence_verified=true`，这是候选 ROM 的数值自洽，不是外部精度认证）；2.5–10 kHz 为未验证统计延拓，>10 kHz 未解析；V5.1 径向条带仍全部为分离/未解 regime，Goody 不进入域，TE 宽带为带 `unvalidated` 标签的代理；几何为先验（CAD 流体域 `unresolved`）；`V_supply_command_V` 为名义电压（无隐藏 jitter）；纯音/机械/HF 能量保持 UNKNOWN/INCOMPLETE。
> - `data/v70_candidate/v70.0_candidate/` 的记录标记为 `physics_hybrid_synthetic` / `fidelity=L_rom_candidate` / `calibration_status=uncalibrated_closure_priors` / `external_validation_status=not_externally_validated`：V7.0 为按 V6 独立审查修正的耦合降阶候选合成（**不是实测、不是 CFD/FEA、不是录音，绝对声级未标定**）。V7.0 的确定性模态频带（≤2.5 kHz）**未通过全部分层模态截断收敛认证**（24 任务：网格 24/24、腔体 16/24、风道 23/24；失败逐任务/逐频带公开，见 `results/v70_audit/convergence.json`）；仅 500–2000 Hz 的 7 个标称带在 24 任务上同时通过三项容差（仍非外部精度认证）；2.5–10 kHz 为未验证统计延拓，>10 kHz 未解析；V5.1 径向条带在 V7 判据下全部为分离/未解 regime，Goody 几乎不进域，TE 宽带为带 `unvalidated` 标签的代理；几何为先验（CAD 流体域 `unresolved`）。其旧 `V_supply_command_V` 含隐藏 jitter（详见 docs/30），且原 GitHub Release 已由 V7.1 取代。
> - `data/v60_candidate/v60.0_candidate/` 的记录标记为 `physics_hybrid_synthetic` / `fidelity=L_rom_candidate` / `calibration_status=uncalibrated_closure_priors` / `external_validation_status=not_externally_validated`：V6.0 耦合降阶候选合成，**不是实测、不是 CFD/FEA、不是录音，绝对声级未标定，仅 ≤2.5 kHz 为确定性模态解，2.5–10 kHz 为未验证统计延拓，>10 kHz 未解析**。
> - `data/v50/` 的记录标记为 `physics_hybrid_synthetic` / `fidelity=L_rom`：V5.0 多物理场降阶合成，**不是实测、不是 CFD/FEA、不是录音**。
> - `data/v41/`、`data/v40/`、`data/legacy/` 下全部记录标记为 `physics_synthetic`：未标定物理降阶模型，**不是实测、不是 CFD/FEA、也不是时域录音**。
> - 本仓库唯一的实测量是 `grigg_fig5b.csv`，即 Grigg 等公开论文图 5(b) 曲线的数字化读数（真实台架试验，见第 5 节）；它未用于拟合 V6 声源幅值。
> - 任何对外使用都应保留上述区分，不可把生成数据表述为实测或高保真 CFD/FEA 数据。

## V7.1 static/Ewald 收敛修复（当前候选主线；见 [V7.1 收敛复核](docs/29_v71_static_ewald_convergence.md)、[V7.1 发布说明](docs/31_v71_release_notes.md) 与 [CHANGELOG_V71](CHANGELOG_V71.md)）

- 代码：`src/v71/`（[src/v71/README.md](src/v71/README.md)）；V6.0/V7.0/V5.1 冻结源码、数据未改动；V7.1 数据与发布见下。
- 输出：`data/v71_candidate/v71.0_candidate/{v71_main,v71_unit,v71_repeat,v71_unseen}`，**6270 accepted + 0 rejected**（main 3510、unit 2430、repeat 270、unseen 60；fallback 101、stall 309 显式标记；OASPL_dBA 中位 main 54.61 / unit 54.49 / repeat 57.26 / unseen 54.76）；`manifest.json`、`checksums_sha256.txt`、`audit/`、`geometry/`、`geometry_v70/` 同目录（约 0.58 GB，`.gitignore` 排除，不入 git）。
- **GitHub Release**：`dataset-v7.1-candidate`（Pre-release；取代原 `dataset-v7.0-candidate` 上传），资产 `dataset_v71_candidate_v1.zip`（435,824,599 B，SHA256 `c095b5efda8e0e24323aaf8906c4221ce09a468237135b4acead4702592a2ac2`）与 `checksums_v71_release.txt`；zip 顶层 `v71.0_candidate/` 共 182 文件，`testzip` 通过，`checksums_sha256.txt` 181/181 校验通过。说明见 [docs/31](docs/31_v71_release_notes.md)。
- V7.1 − V7.0 配对（6270 对）：ΔOASPL_dBA 中位 −1.864 dB、Δ确定性 dBA −0.979 dB、ΔBPF W1 −2.192 dB；V7.1 与 V7.0 物理数值不可混用（V7.1 归一化/解析投影/static Ewald 修正所致）。
- 修复 P2-02：`acoustics/cavity_ewald.py` 计算静态 Neumann 盒 Green 投影矩阵（Ewald 反空间 + 周期镜像实空间 + 左奇异项扣除），`Room.green(..., static_matrix=S)` 用 `iωρS` 替换截断静态尾；同时修正 `Room.phi` 归一化 broadcasting（原 `c_m^3∏cos` → 正确 `c_m∏cos`）与端口/面板/偶极投影的高斯混叠（改解析面积平均）。
- 收敛（`results/v71_audit/convergence.json`）：24/24 分层任务通过；网格 24/24（最大总级差 0.00337 dB）、腔体 24/24（最大总级差 0.000306 dB、核心带差 0.0311 dB）、风道 24/24（核心带最大差 0.3898 dB）；**25–2500 Hz 全部 21 个标称带三域全通过**；`detailed_all_passed=true`、`stratified.all_passed=true`、总 `all_passed=true`。V7.0 原为网格 24/24、腔体 16/24、风道 23/24、7 个带通过。
- 自检：`results/v71_audit/physics_verify.json` 77/77 PASS（新增 4 项 V7.1 归一化/解析投影/Ewald α 无关/纯虚互易检查）；`pytest src/v71/tests -q` 15 passed。
- T2 输入审计（V7.0 冻结数据）：确认旧 `V_supply_command_V = 名义电压 + 隐藏逐 run 电压 jitter`（`v70_main` SD 0.0433 V，仅 26/3510 行等于名义值），T2 基线把它当名义指令使用；已按 `cond_id` 换回 V51 名义电压重跑 MLP/ExtraTrees（不重生成数据、标签/划分/预算不变），固定协议 MAE 影响约 0.002–0.054 dB（MLP det_level 0.4278→0.4466 dB；ExtraTrees 0.2796→0.3074 dB；条件外推 pilot 的 MLP 均值变化受单折选参影响，详见 [docs/30](docs/30_v70_t2_nominal_voltage_audit.md) 与 `results/v70_audit/mlp_nominal_voltage/`）；`src/v71` 生成器已修复未来写入名义电压。
- claims 已仅在收敛通过后更新（`src/v71/dataset/{study,release}.py`）：`modal_truncation_convergence_verified=true`、状态 `PASS_V71_EWALD_STATIC...`、新增 `cavity_static_ewald_subtraction`/`cavity_green_version`/`cavity_eigenfunction_normalization_fixed`/`analytic_modal_projection`；限定仍保留“数值自洽非外部精度认证、2.5–10 kHz 未验证统计延拓、>10 kHz 未解”。V7.1 四库数据、manifest、checksums、zip 与 Release 已生成并发布（见上）；配对消融中 `v7_path_decoupled_ports` 因 passivity guard 30/30 被拒绝（消融诊断限制，不影响主数据），详见 docs/31 §6.2/§8。
- 仍在的限定：Goody 当前数据不进入域（`separated_unresolved`）、CAD 流体域 `unresolved`、纯音/机械/HF 能量 UNKNOWN、CSD 当前实对称布局影响 0 dB；修正归一化/解析投影使 V7.1 绝对模态传递相对 V7.0 改变（代表工况总级约 −3.4 dB），V7.0 冻结数据不回溯修改。

## V7.0 审查修正候选（本地冻结；历史 Release 说明见 docs/28；见 [V7 实施与验收](docs/27_v60_review_and_v70_implementation.md) 与 [CHANGELOG_V70](CHANGELOG_V70.md)）

- 代码：`src/v70/`（[src/v70/README.md](src/v70/README.md)）；V5.1 与 V6.0 源码/数据/发布资产未改动。
- 输出：`data/v70_candidate/v70.0_candidate/{v70_main,v70_unit,v70_repeat,v70_unseen}`，**6270 accepted + 0 rejected**（main 3510、unit 2430、repeat 270、unseen 60；fallback 101、stall 309 显式标记）；`manifest.json`、`checksums_sha256.txt`、`audit/`、`geometry_v70/` 同目录（约 0.5 GB，`.gitignore` 排除，不入 git）。
- 核心修正：P0-01 `S_pp=H^T S_qq H*`（legacy 仅消融）；P0-02 动量守恒附着高斯尾迹（V6 的 172 个 `wake deficit` 拒绝全部恢复为 accepted，无填充）；P0-03 BL regime 路由（Goody 只路由给 `turbulent_zpg`，其余用带 `unvalidated` 标签的代理并置掩码 bit8）；P0-04 显式宽带 20–2500 Hz 能量账本（全部 6270 accepted 的宽带确定性账本 PASS；纯音/机械/HF/全谱保持 `UNKNOWN`/`INCOMPLETE`）；P1-02 12 扇区局部流；P1-03 相干有限面积 patch + 有限面积偶极传递；P1-01 `geometry_v70` 参考先验合同（CAD 仅固体，`cad_fluid_domain=unresolved`）；P2-03 独立测量随机子流、三层测量谱与不确定性/外部声明；P0-05 公平基线（`tools/benchmark_v70_grouped.py`、`analysis/pca_oracle_v70.py`）。
- 审计：`results/v70_audit/`（物理验证 73/73；收敛详细+24 任务分层：网格 24/24、腔体 16/24、风道 23/24，**`all_passed=false` 已写入声明限定**；数据审计 PASS 0 error/0 warning；检测器；11 变体配对消融 328/330 accepted；P0 复核；V6→V7 配对 6098 对；ML/PCA-oracle；测量层/不确定性/外部）。
- 原 GitHub Release `dataset-v7.0-candidate`（资产 `dataset_v70_candidate_v1.zip` 433,348,279 B、`checksums_v70_release.txt`）已按“以 V7.1 替换 V7.0 上传”的要求从 GitHub Release 移除；历史说明保留在 [docs/28](docs/28_v70_release_notes.md)。V7.0 本地代码/数据冻结不改，但旧 `V_supply_command_V` 含 jitter（docs/30）且模态截断收敛 `all_passed=false`，请使用 V7.1。
- 关键诚实结论：确定性模态频带为候选降阶结果而非收敛认证解；当前布局下 P0-01 数值影响 0 dB（S 实对称）；Goody 几乎不进域（`goody_domain_fraction=0`，全部 `separated_unresolved`）；TE 绝对源强在 Goody 与分离代理之间差 ~48 dB（源功率），总 OASPL 仅差 ~0.02 dB；无外部验证。
- 复现命令见 [src/v70/README.md](src/v70/README.md) 与 [docs/27](docs/27_v60_review_and_v70_implementation.md)。

## V6.0 候选（已冻结，见 [V6 实施与审查](docs/25_v60_implementation_and_review.md)）

- 代码：`src/v60/`（说明见 [src/v60/README.md](src/v60/README.md)）；V5.1 源码与 `data/v51/` 未改动。
- 输出：`data/v60_candidate/v60.0_candidate/{v60_main,v60_unit,v60_repeat,v60_unseen}`，目标规模 3510 + 2430 + 270 + 60 = **6270** 个任务；实生成 **6098 accepted + 172 rejected**（main 3368/142、unit 2400/30、repeat 270/0、unseen 60/0；拒绝全部为尾迹亏损模型域 guard `wake deficit outside model range`，显式保存在各库 `rejects.csv`，不静默裁剪）；`manifest.json`、`geometry/` 与 `audit/` 同目录。
- 关键物理：12 扇区周向集流器–径向条带–风机系统–有刷直流电机/热闭环（含显式 mean-flow fallback 标记）、统一全局坐标 GeometryGraph 与有限面积/偶极投影、多模态腔体 Green + 多模态风道节点网络、增量声阻 `d(dp)/dQ`、双向简支板声固反馈、分布式 Goody+Corcos 有限面积 CSD 与尾迹纯音、虚拟时域 Welch 测量（复用 V5.1 仪器/背景/传感链路）及无气动配对控制谱。
- 有效性：`validity_mask.npy` 逐频带标记确定性/统计延拓/未解析，并标记附面层筛查、自适应插值、模型形式未验证与能量筛查；fallback/stall 显式入行与掩码。
- 审计：`results/v60_audit/`（数值/解析 59 项验证、网格/模态收敛、数据集审计、V6 控制谱 BPF fold 阈值检测器、配对消融与转速扫频、MLP 诊断）。
- **GitHub Release**：`dataset-v6.0-candidate`（[发布说明](docs/26_v60_release_notes.md)），资产 `dataset_v60_candidate_v1.zip`（367,136,815 B，SHA256 `04c85df7fe09b22f92594cb7feda2e0912baf99dadbf52a9f37e84031bb7d769`）与 `checksums_v60_release.txt`；zip 内含完整的 `v60.0_candidate/`（四库 + `manifest.json` + `geometry/` + `audit/`）。
- 声明：**候选数据集，不是实测、不是 CFD/FEA，未外部验证，绝对声级不可辨识**；MLP 指标仅诊断、不作放行门槛。

## 0. V5.0-L 新增（当前数据主线）

按《HVAC_V50_多物理场高保真噪声数据生成方案》实现 **V5-L（低成本物理增强）**，代码在 `src/v50/`，主数据在 `data/v50/v50_L_rom/`（117×30=3510 条），未见结构 A/B 在 `data/v50/v50_L_rom_unseen_ab/`（60 条）。

V5-L 相对 V4.1 的实质变化：

- **几何**：Hermite/Bézier 参数化叶型、实际弦长/稠度/堵塞/最小通道间隙、蜗壳面积律、芯体 REV；不再把 `blade_chord_ratio` 当作叶型。
- **工作点**：速度三角形 + Euler 功 + 几何损失 + 支路阻力 + 风机—系统稳定交点 + 有刷直流电机/绕组热平衡；不再用多项式压升曲线。
- **纯音**：尾迹对流—扩散 + Sears 蜗舌响应 + 腔体/端口/壳体复传递；纯音与壳体声共享同一压力源和相位。
- **宽频**：Goody/Amiet 型尾缘、前缘湍流、涡脱落、芯体、电机噪声；单一声学效率闭合 + 风机相似律，不再堆叠经验 dB 项。
- **声学**：TMM + 粘热芯体 + 高阶模态 + 腔体 Green 函数 + 扩散场闭合；结构用等效板模态。
- **数据**：`spectra_physical_Pa2.npy`、`spectra_fidelity_mask.npy`（1=closure ≤10 kHz，0=unresolved >10 kHz）、`case_manifest.jsonl`、`uncertainty.csv`、逐模块 `*_fidelity` 字段。

> **明确未完成**：真实 CAD/测绘、OpenFOAM/ANSYS/COMSOL 的 RANS/URANS/LES/FEA、网格/时间收敛、与实测的物理确认、V5-M/H 高保真锚点。因此 V5.0-L 不能宣称绝对精度或“高保真 CFD 数据”；绝对声级由单次标定闭合决定，详见 [V5.0-L 实施说明](docs/14_v50_implementation.md) 与 [字段字典](docs/15_field_dictionary_v50.md)。

快速开始：

```powershell
python -m src.v50.dataset.bbd --out data\v50\v50_L_rom
python -m src.v50.dataset.unseen --out data\v50\v50_L_rom_unseen_ab
python -m src.v50.audit.verify --out data\v50\v50_L_rom
python -m src.v50.audit.audit_dataset data\v50\v50_L_rom
```

**本次实际运行**：主数据 3510 条（117×30）、A/B 60 条，0 拒绝；验证 10/10、审计 35/35 通过；OASPL_dBA 42.0–71.7；BPF 检出率 50.6%、突出度中位数 6.58 dB；Grigg 速度斜率 55.4 vs V5 51.2 dB/decade（趋势对照，非物理确认）。详见 [V5.0-L 实施说明](docs/14_v50_implementation.md) 的 §6.1。

## 1. 仓库现状

> 一页速查见 [PROJECT_MAP.md](PROJECT_MAP.md)（目录职责、版本谱系、常用命令、归档规则）。

| 路径 | 内容 |
|---|---|
| `src/v50/` | **V5.0-L 主线代码**：参数化几何、平均流/电机、尾迹/宽频、声学/结构、相干合成、虚拟仪器、3510 条驱动、验证/审计 |
| `data/v50/` | V5.0-L 主数据 `v50_L_rom`（3510 条）与 `v50_L_rom_unseen_ab`（60 条） |
| `src/v41/` | V4.1 冻结对照代码：`hvac_generator_v41.py`、`hvac_study_v41_bbd.py`、`hvac_audit_v41.py`、审计结果 |
| `data/v41/` | V4.1 四套对照数据（各 3510 条）及 `v41_unseen_hvac_new_ab` 两套未见结构验证数据（60 条） |
| `data/deliverable/dataset_v50_public/` | **V5.0-L 对外交付包**：128 列 `runs.csv`、`designs.csv`、物理/虚拟谱、保真度掩码、manifest、字段字典与审计 |
| `data/deliverable/dataset_v50_unseen_ab/` | **V5.0-L 未见结构验证包**：HVAC-NEW-A/B、60 条记录、同一名义电机 |
| `data/deliverable/dataset_v41_public/` | V4.1 冻结交付包：82 列 `runs.csv`、`designs.csv`、窄带谱矩阵、划分文件与《field_dictionary_zh.md》 |
| `data/deliverable/dataset_v41_unseen_ab/` | V4.1 未见结构验证包：HVAC-NEW-A/B 两套总成、60 条记录、窄带谱、字段字典与生成代码 |
| `src/v40/` | 上一代模型：`hvac_generator_v40.py`、`hvac_study_v40_bbd.py` |
| `src/legacy/` | 归档：v4.0/v4.2/v4.3 生成器、早期原型、LHS 实验、沙箱导出副本 |
| `analysis/` | 作图与检查脚本：`audit_v3.py`、`check_v4.py`、`plot_spectra.py`、`plot_compare.py`、`digitize_grigg.py` |
| `data/v40/`、`data/legacy/` | 归档数据：v4.0 BBD 三套、v4.2/v4.3 全量、早期原型数据集 |
| `data/designs/` | DOE 设计表（Box-Behnken、LHS） |
| `results/` | 审计输出（`audit_v43/`、`audit/`）与图表（`figures/`、`figures/v41/`） |
| `docs/` | 审查与方案文档（`01–04`、3D 打印叶轮方案、V4.1 审查 docx、V5.0 实施/字段/数据审查 `14–16`） |
| `metadata/` | 实测读数 `grigg_fig5b.csv`、84 工况入口压力/流量工作簿 |

大体积产物（`*.npy`、`*.npz`、`*.zip`、`data/v41`、`data/v40`、`data/legacy`、`data/archive`）已由 `.gitignore` 排除，通过 GitHub Releases 分发，详见第 8 节。

## 2. 最新物理模型：V4.1

模型为气动-声学降阶链路：求解风量-压升工作点与转速平衡 → 分解八个互斥声源分量（宽频气动、叶频及其谐波、涡流带、结构纹理、机械/电机、背景等）→ 经管道/壳体传递与听感位置修正 → 叠加室内背景 → 输出 4 Hz 窄带谱。

**V4.1 的关键新增是「叶轮出口尾迹 → 叶频纯音」耦合**（v4.0 缺失该项，导致纯音强度只受蜗舌间隙与转速支配）：

$$\Delta L_{\text{wake}} = 20\left(k_v \log_{10} r_v + k_l \log_{10} r_l\right),\quad k_v = 0.5,\ k_l = 0.35$$

$$r_v = \frac{65 \sin 157^\circ}{b_2 \sin \beta_2},\qquad r_l = \frac{(1-0.79)/(1+0.79)}{(1-r)/(1+r)}$$

其中 `r_v` 表征出口速度尺度比、`r_l` 表征负荷（流量系数）比。耦合项作用于叶频及其谐波，取值区间约 −1.5 ~ +2.0 dB，使 `b2`、`beta2` 对纯音突出度重新产生可解释的影响。

**纯音突出度（tonal prominence）控制**：资料中量产 HVAC 的 BPF 突出度总体落在 3–8 dB，DIN 类判据以约 9 dB 为「明显可听」线。主数据集取 `tone_trim = 6 dB`，实测统计中位数 6.5 dB、p90 为 9.8 dB、>9 dB 占 17%、>15 dB 为 0%。

**内部审计结果**（`v41_extract/hvac_audit_v41_full.txt`）：OASPL 由窄带谱重构残差 4.1e-7 dB；声学量与轴功闭合残差 2.2e-6；BPF 纯音检出率 98.7%。

## 3. 数据集设计（V4.1 BBD）

- **叶轮（13 个）**：Box-Behnken 设计，`b2_mm` = 60/65/70、`D1_D2` = 0.76/0.79/0.82、`beta2_deg` = 150/157/164；`blade_chord_ratio` 固定 1.15 以通过稠度筛选（13/13 全部接受）
- **基座（9 个）**：`tongue_gap_ratio` = 0.04/0.06/0.08 × `evap_thk_mm` = 35/47.5/60
- **配置数**：13 × 9 = 117（对外接口按「叶轮 × 基座」交叉设计描述，内部保留隐藏参数与装配残差）
- **工况（30 个/配置）**：5 种模式（`C1_VENT_REC_COLD`、`C2_VENT_FRE_COLD`、`C3_FOOT_REC_COLD`、`C4_DEF_FRE_HOT`、`C5_VENT_REC_HOT`）× 6 个风挡（1、2、4、5、7、8；供电 4–13.5 V 等间距八挡取其中六挡）
- **记录数**：117 × 30 = **3510**
- **划分**：train 2340 / validation 390 / test 780（按配置分组，避免同一配置跨集泄漏；见 `split.json`）
- **频谱**：20–20000 Hz、df = 4 Hz、4996 点、float32，单位为 **dB re 20 µPa/bin**（非 PSD；PSD = 该值 − 10·lg(df)）
- **一致性**：`OASPL_dB` = `10·lg(Σ 10^(L_k/10))`；`OASPL_dBA` 为加 A 计权后的同式结果

四个版本用于消融对照：`v41_nocoupled`（kv = kl = 0）、`v41_coupled_trim0`（tone_trim = 0）、`v41_coupled_trim4`、`v41_coupled_trim6`（主数据）。固定随机种子 2026，可按 `design_id + cond_id` 配对比较。

## 4. 交付包 `data/deliverable/dataset_v41_public/`

| 文件 | 内容 |
|---|---|
| `field_dictionary_zh.md` | 字段字典（82 列）、单位、读取方式与使用建议 |
| `runs.csv` | 3510 行 × 82 列：工况、可观测量（转速、电流、功率、风量、总压、温湿度）、声学指标、31 个倍频程声级 |
| `designs.csv` | 117 行 × 50 列：结构参数与名义电机参数 |
| `design_summary.csv` | 每配置主工况（吹面/内循环/全冷）6 挡汇总 |
| `runs_reference.csv` | 内部参考/评估值（无测量误差工作点、各声源分量、耦合修正量），仅用于误差分析与审计，**不建议作为模型输入** |
| `freq_Hz.npy` | 频率轴 (4996,) |
| `spectra_measured_dB.npy` | 窄带谱 (3510, 4996) float32，第 i 行对应 `run_id = i` |
| `split.json` | train/val/test 的 `design_id` 与 `run_id` 索引 |

~~~python
import json, numpy as np, pandas as pd
runs = pd.read_csv("dataset_v41_public/runs.csv")
f    = np.load("dataset_v41_public/freq_Hz.npy")
Lp   = np.load("dataset_v41_public/spectra_measured_dB.npy")   # (3510, 4996)
i    = 0
oaspl = 10*np.log10(np.sum(10**(Lp[i]/10)))                 # 应等于 runs.OASPL_dB[i]
~~~

## 5. 真实实测试验读数（唯一的实测部分）

实测资料来自 Grigg 等人在独立汽车 HVAC 总成上的实验。论文报告了声学室内、距总成 1 m 的多转速测量。本仓库从论文图 5(b) 的全内循环、吹脚、后侧曲线提取了 1,000 至 4,000 rpm 共七个转速点的 A 计权声级。CSV 保留读数、原图像素位置、读图误差余量和 DOI，复读脚本核对出版社 PNG 的 SHA-256。数值属于论文实测曲线的数字化读数，读图误差与原试验的仪器不确定度分别处理。[论文 DOI](https://doi.org/10.3390/app11219811)

## 6. 早期版本（v4.0 / v4.2 / v4.3，保留供追溯）

**v4.0 参考库**：60 台参数化虚拟总成 × 84 工况 = 5,040 条`physics_synthetic`记录，用于算法开发与敏感性分析。方案与方程见[方案](02_plan_dataset_v4.md)，文献与验证设计见[实测文献与验证报告](03_literature_and_validation.md)。`metadata/` 中的入口压力/流量工作簿即该版本的计算结果，不是实测值。

**v4.1/v4.2 频谱修订**：`hvac_generator_v4.py` 增加八个声源分量与 Strouhal 涡流带；`hvac_generator_v42.py` 再加结构纹理、共享背景与逐记录起伏。`v42_reference_full/` 为按固定种子生成的 5,040 条本地参考记录的分片（`unit_000.npz`…`unit_059.npz` 存清洁分量与观测谱，`background.npz` 存共享背景，`axes.npz` 存 4 Hz 频轴）。

**v4.3 麦克风采集链路**：`hvac_generator_v43.py` 把八个设备分量与共享背景接入 B&K 4190 + 2669 典型频响、组合自噪声与 24 位 ADC 量化底噪，模拟「用 4190 测量会读到什么」。它是**基于厂家典型规格的频域合成，不是真实录音**；响应与自噪声曲线为手册图读数近似，无具体序列号与实机标定。假设、字段与限制见[《v4.3 麦克风采集链路方案》](04_mic_chain_v43.md)。

~~~powershell
# v4.3 预览（4 个工况）
python -B hvac_generator_v43.py "C:\path\to\v42_reference_full" "C:\path\to\v4_3_preview" --preview --seed 20261207
# v4.3 全量（60 台 / 5,040 条，附带预览）
python -B hvac_generator_v43.py "C:\path\to\v42_reference_full" "C:\path\to\v4_3_full" --full --with-preview --seed 20261207
~~~

## 7. 复现主数据（V4.1）

依赖：Python 3.10+、NumPy、pandas、SciPy（作图另需 matplotlib）。

~~~powershell
# 在仓库根目录执行

# 主数据：尾迹耦合开 + tone_trim = 6 dB
python src\v41\hvac_study_v41_bbd.py --out data\v41\v41_coupled_trim6 --seed 2026 --kv 0.5 --kl 0.35 --tone_trim 6

# 两套未见结构验证数据（默认 seed 20261213、相同 V4.1 模型参数）
python src\v41\hvac_study_v41_unseen.py --out data\v41\v41_unseen_hvac_new_ab

# 消融对照（同一 seed，按 design_id + cond_id 配对）
python src\v41\hvac_study_v41_bbd.py --out data\v41\v41_nocoupled     --seed 2026 --kv 0 --kl 0
python src\v41\hvac_study_v41_bbd.py --out data\v41\v41_coupled_trim0       --seed 2026 --kv 0.5 --kl 0.35
python src\v41\hvac_study_v41_bbd.py --out data\v41\v41_coupled_trim4 --seed 2026 --kv 0.5 --kl 0.35 --tone_trim 4

# 审计与作图
python src\v41\hvac_audit_v41.py data\v41\v41_coupled_trim6
python analysis\plot_compare.py data\v40\v40_bbd
python analysis\plot_spectra.py data\v40\v40_bbd
~~~

要点：遇到不合理工作点会**拒绝**并写入 `rejections.csv`，不允许填造（本次 117/117 配置全部接受、0 拒绝）；`runs_truth_hidden.csv`、`designs_hidden_latent.csv` 为内部审计用，不作为预测模型输入；`BPF_tone_detected = False` 时 `BPF_tone_SPL_dB` 为 NaN，不可填 0 dB。

## 8. 数据获取（GitHub Releases）

仓库只托管代码、文档与小表；大体积数据通过 Release 附件分发。

| Release | 附件 | 内容 |
|---|---|---|
| `dataset-v1` | `dataset_v41_public_v1.zip`（63 MB） | 第 4 节的交付包（3510 条记录 + 谱矩阵 + 字段字典） |
| `dataset-v1` | `v43_narrowband.zip`（90 MB） | 早期 v4.3 分支的窄带/倍频程派生表 |
| `dataset-v1-unseen-ab` | `dataset_v41_unseen_ab_v1.zip`（1.1 MB） | 两套未见结构 HVAC-NEW-A/B（60 条记录 + 谱矩阵 + 字段字典 + 生成代码） |

下载与核对：

~~~powershell
gh release download dataset-v1 --pattern "dataset_v41_public_v1.zip"
Get-FileHash .\dataset_v41_public_v1.zip -Algorithm SHA256

gh release download dataset-v1-unseen-ab --pattern "dataset_v41_unseen_ab_v1.zip"
Get-FileHash .\dataset_v41_unseen_ab_v1.zip -Algorithm SHA256
# 期望：F61C418065C08FC6496F93D5C1A618445AB2FC11A087CCF6628AEC5E4867E9EC
~~~

发布新版本：

~~~powershell
git tag dataset-v2; git push origin refs/tags/dataset-v2
gh release create dataset-v2 data\deliverable\dataset_v41_public_v2.zip --title "Dataset v2" --notes "变更说明"
~~~

**为什么数据不入库**：GitHub 对单个 Git 文件有 100 MB 硬上限，而 `spectra_measured_dB.npy` 约 70 MB、`narrowband_train.csv` 约 331 MB，直接提交会被服务端拒绝；`git clone` 也会被拖到 GB 级。因此 `.gitignore` 排除了：

~~~text
*.npy  *.npz  *.zip  *.7z  *.tar.gz
data/v41/  data/v40/  data/legacy/  data/archive/
~~~

## 9. 历史版本复现（v4.0 / v4.2 / v4.3）

~~~text
python -m pip install numpy scipy pillow matplotlib
python src\legacy\hvac_generator_v4.py --check
python src\legacy\hvac_generator_v4.py data\legacy\v4_reference_full --full
python analysis\check_v4.py data\legacy\v4_reference_full results\audit\v4_checks_local.json
python analysis\audit_v3.py docs\06_manuscript_v3_original.md --quick
python src\legacy\export_tables_v42.py data\legacy\v42_reference_full   # units_60 / conditions_84 / records_5040
~~~

v4.0 全量 ZIP（271 MiB）在此前 Release 中作为 `v4_synthetic_5040.zip` 发布，SHA-256：

~~~text
E629A2DCB1DC395C194CCD7262CE27C8B1C1983A7F482A81B6F465A18B432CFE
~~~

数字化读数可按论文原图复核。下载出版方图 5 的原始 PNG 后运行：

~~~text
python analysis\digitize_grigg.py applsci-11-09811-g005.png metadata\grigg_fig5b_repeat.csv
~~~

## 10. 主要文件

| 文件 | 内容 |
|---|---|
| `src/v50/` | **V5.0-L 多物理场降阶模型**：几何、平均流/电机、尾迹/宽频、声学/结构、相干合成、虚拟仪器、审计 |
| `data/deliverable/dataset_v50_public/`、`dataset_v50_unseen_ab/` | V5.0-L 对外交付包（3510 + 60 条；大谱矩阵/HDF5 走 Release） |
| `docs/14_v50_implementation.md` | V5.0-L 实施说明、闭合、验证与限制 |
| `docs/15_field_dictionary_v50.md` | V5.0-L 字段字典（128/78/51 列） |
| `docs/16_v50_data_review.md` | **V5.0-L 数据审查结果总结**（一致性、V5.0 符合性、复杂度、MLP 可学习性） |
| `analysis/mlp_probe_v50.py`、`analysis/compare_mlp_v41_v50.py` | V5 复杂度/MLP 可学习性探针 |
| `src/v41/hvac_generator_v41.py` | V4.1 物理降阶模型（八声源分量 + 尾迹耦合，冻结对照） |
| `src/v41/hvac_study_v41_bbd.py` | V4.1 BBD 数据集驱动（117 配置 × 30 工况） |
| `src/v41/hvac_audit_v41.py`、`src/v41/hvac_audit_v41_full.txt` | V4.1 全库审计脚本与结果 |
| `data/deliverable/dataset_v41_public/` | 对外交付包 + `field_dictionary_zh.md`（82 列字段字典） |
| `data/deliverable/dataset_v41_unseen_ab/`、`src/v41/hvac_study_v41_unseen.py` | 未见结构 HVAC-NEW-A/B 验证包与生成脚本 |
| `src/v40/hvac_generator_v40.py`、`src/v40/hvac_study_v40_bbd.py` | V4.0 审查期模型与 BBD 驱动 |
| `analysis/plot_spectra.py`、`analysis/plot_compare.py`、`analysis/draw_volute_tongue.py` | 频谱/对比/蜗舌几何作图脚本 |
| `docs/08_design_printed_impeller.md` | 3D 打印叶轮 + 单数据集方案（研究设计依据） |
| `src/legacy/hvac_generator_v4.py`、`hvac_generator_v42.py`、`hvac_generator_v43.py` | v4.0/v4.2/v4.3 早期版本生成器（归档） |
| `docs/01_review_v3.md`、`docs/02_plan_dataset_v4.md`、`docs/03_literature_and_validation.md`、`docs/04_mic_chain_v43.md` | 审查与方案文档 |
| `metadata/grigg_fig5b.csv`、`analysis/digitize_grigg.py` | **真实实测**曲线读数与复读脚本 |
| `analysis/check_v4.py`、`analysis/audit_v3.py`、`results/audit/` | 数值检查工具与已保存结果 |
| `results/figures/`、`results/figures/v41/` | 频谱对照、叶轮/基座/模式对比、纯音档对比图 |
| `PROJECT_MAP.md` | 目录职责、版本谱系、归档规则 |

## 11. 限制与许可

1. **绝对声级未标定**：模型输出的绝对级依赖合成先验，与具体样机存在系统偏差；用于优化排序与规律学习是合适的，用于绝对声压预测需配对试验标定。
2. **不含时域信号**：本仓库不生成麦克风录音，未执行 CFD/FEA，声源模型为工程降阶形式。
3. **纯音统计口径**：`BPF_prominence_dB` 为叶频峰与其邻域背景估计之差，受背景「草堆」下限影响，不可当作实测突出度分布。
4. **划分配置分组**：`split.json` 按配置分组，同一配置的 30 个工况不会跨集，适合评估泛化到新叶轮/新基座的能力。

本仓库尚未指定软件或数据再分发许可。
