# V5.1-S 数据真实性提升与实施审查报告

生成时间（UTC）：2026-12-14T09:36:12.205362+00:00

> **数据性质声明**：本数据为 `physics_hybrid_synthetic` / `L_rom` / `stochastic_reduced_order_closure` 降阶闭合合成数据；**不是实测、不是 CFD/FEA、不是真实录音，也未经真实平台外部验证**。ML/PCA 指标仅作为诊断，不作为放行条件。

## 1. 执行结果总览

| 数据/检查 | 实际结果 | 拒绝数 | 说明 |
|---|---:|---:|---|
| 主库 | 3510 | 0 | audit 36/36 passed; fixed_platform_crossed |
| 样件辅助库 | 2430 | 0 | audit 36/36 passed; fixed_platform_crossed |
| 重复测量辅助库 | 270 | 0 | audit 36/36 passed; fixed_platform_crossed |
| 未见 A/B | 60 | 0 | audit 36/36 passed; fixed_platform_crossed |
| M0 复现 | 3510 | 0 | 17 个文件核对，数值一致 |
| 内部验证 | 14/14 | — | reference self-test/单位/阶次/CSD/模态/虚拟记录/Welch/几何/气动电机 |
| pytest | 16 passed in 7.19s | — | `python -m pytest src/v51/tests -q` |

主库实际配置：117 配置 × 30 工况 = 3510；平台部件池跨组合共享（主库 parts 20：13 叶轮件 + 3 蜗壳/舌件 + 3 芯体件 + 1 平台壳体件），117 个装配、117 个会话。
辅助库和 A/B 使用与主库相同的冻结参考系数/先验；A/B 不参与拟合。

### M0 原版复现

- 命令：`python -m src.v50.dataset.bbd --out data/v51/reproduced_v50 --seed 2026`
- 对比：`data\v50\v50_L_rom` vs `data\v51\reproduced_v50`；runs 3510 → 3510
- 说明：Exact numerical reproduction of V5.0-L: all arrays/tables/HDF5 are identical (runs 3510/3510).  Only metadata timestamps/commit hash differ and designs.csv has identical values with a different column order (pandas/dict ordering in the frozen V5.0 writer); no numerical difference was found.
- 元数据仅生成时间戳与 git commit 不同；`designs.csv` 数值相同但列顺序与历史文件不同（冻结 V5.0 writer/pandas 顺序），无任何数值差异。

## 2. 主库统计与声源占比（实际值）

- OASPL_dB：43.26–75.19 dB；A 计权：36.04–73.79 dBA
- 20 Hz–10 kHz 带限 OASPL：43.24–75.18 dB
- BPF 可检测比例：97.2%；BPF prominence 中位数 32.17 dB
- 掩码计数：{'0': 8775000, '1': 8760960}（1=closure ≤10 kHz，0=unresolved >10 kHz）

| 机制 | 源功率中位数 (W) | 占五机制中位数总和比例 | 说明 |
|---|---:|---:|---|
| trailing_edge | 3.312e-06 | 30.9% | A1 参考标度闭合 |
| leading_edge | 1.238e-06 | 11.6% | A1 参考标度闭合 |
| vortex | 2.962e-06 | 27.6% | M2 局部可用功率预算 |
| core | 2.39e-06 | 22.3% | M2 局部蒸发器 Q·dp_evap 预算 |
| motor | 8.143e-07 | 7.6% | M2 电机损耗驱动 |

声源占比随工况/样本变化，不再固定为 V5.0 的 62/5/13/15/5%；总源功率不做逐工况归一化。TE/LE 绝对值仍是未标定闭合。

## 3. 阶段与单因素配对消融（实际运行）

配对基准键：`design_id+cond_id+unit_id+replicate_id`；子集：中心 I13_B5、4 个极端 BBD 点、2 个 A/B 设计 × 10 个覆盖五模式组的工况 = 80 条/变体；结果文件 `results/v51_review/ablations.csv`。

| variant | stage | geometry_policy | source_policy | tone_policy | csd_policy | latent_policy | measurement_mode | n_runs | n_rejections | n_common_pairs | OASPL_dB_median | BPF_prominence_dB_median | mean_delta_OASPL_vs_M1_dB | mean_abs_delta_OASPL_vs_M1_dB | peaks_median_per_run |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| M1 | M1 | legacy_v50 | reference_scaled_a1 | legacy_cluster | none | none | expected_spectrum_diagnostic | 80 | 0 | 80 | 63.412 | 7.176 | 0.000 | 0.000 | 4.000 |
| M2 | M2 | legacy_v50 | independent_budget | legacy_cluster | none | none | expected_spectrum_diagnostic | 80 | 0 | 80 | 63.391 | 7.186 | -0.017 | 0.059 | 4.000 |
| M3 | M3 | fixed_platform_crossed | independent_budget | order_synchronous | corcos_te_patches | none | expected_spectrum_diagnostic | 80 | 0 | 80 | 60.275 | 32.905 | -3.008 | 5.797 | 26.000 |
| M4 | M4 | fixed_platform_crossed | independent_budget | order_synchronous | corcos_te_patches | hierarchical_priors | expected_spectrum_diagnostic | 80 | 0 | 80 | 61.632 | 32.635 | -2.043 | 5.196 | 27.000 |
| M5 | M5 | fixed_platform_crossed | independent_budget | order_synchronous | corcos_te_patches | hierarchical_priors | virtual_time_series_welch | 80 | 0 | 80 | 61.662 | 32.904 | -2.039 | 5.193 | 28.000 |
| M5_geom_legacy | M5 | legacy_v50 | independent_budget | order_synchronous | corcos_te_patches | hierarchical_priors | virtual_time_series_welch | 80 | 0 | 80 | 61.637 | 32.923 | -2.039 | 5.193 | 28.000 |
| M5_csd_none | M5 | fixed_platform_crossed | independent_budget | order_synchronous | none | hierarchical_priors | virtual_time_series_welch | 80 | 0 | 80 | 61.659 | 32.912 | -2.039 | 5.192 | 28.000 |
| M5_tone_legacy | M5 | fixed_platform_crossed | independent_budget | legacy_cluster | corcos_te_patches | hierarchical_priors | virtual_time_series_welch | 80 | 0 | 80 | 57.425 | 24.671 | -5.531 | 5.531 | 27.000 |
| M5_source_A1 | M5 | fixed_platform_crossed | reference_scaled_a1 | order_synchronous | corcos_te_patches | hierarchical_priors | virtual_time_series_welch | 80 | 0 | 80 | 61.672 | 32.902 | -2.017 | 5.172 | 28.000 |

说明：M1→M2 中心参考点源功率相同（冻结参考点），差异在非参考工况的局部预算驱动；M2→M3 合并了固定平台几何、阶次/相位、模态传递/结构、CSD 与统一 RMS 单位，并伴随模态腔体阻抗带来的绝对声级变化；单因素变体 `M5_geom_legacy`、`M5_csd_none`、`M5_tone_legacy`、`M5_source_A1` 用于分离各因素。各阶段绝对声级差异不作为调参目标。

## 4. 修正后的复杂度与 MLP 探针（仅诊断）

频带 20–10 kHz，df=4 Hz，2496 点；音调掩码为逐运行二维掩码（非全样本并集），二阶差分只在连续 3 个有效点计算；峰计数使用 `scipy.signal.find_peaks(prominence=3 dB, distance=3, width=1)`。

| PCA 量 | rank95 | rank99 | effective rank | top1 share |
|---|---:|---:|---:|---:|
| row_centered | 20 | 153 | 3.6 | 0.793 |
| column_centered | 16 | 137 | 3.2 | 0.818 |
| detrended_residual | 77 | 307 | 12.8 | 0.513 |

- 谱形粗糙度（二阶差分绝对均值）：原始 0.562 dB；纯音掩码后 0.492 dB（中位运行值 0.495 dB）。
- 局部峰：每运行中位数 29.00 个。
- 纯音掩码覆盖：每运行 15.28% 频点。

### 任务误差（测试集，按设计分组的 95% 区间）

| 任务/目标 | 模型 | MAE / 带 MAE | 按设计 95% 半宽 | n设计 |
|---|---|---:|---:|---:|
| T1_observed_workpoint::OASPL_dB | ridge | 2.399 dB | 0.115 | 26 |
| T1_observed_workpoint::OASPL_dB | mlp | 2.980 dB | 0.313 | 26 |
| T1_observed_workpoint::OASPL_dB | residual_mlp | 1.243 dB | 0.194 | 26 |
| T1_observed_workpoint::OASPL_dBA | ridge | 3.232 dB | 0.093 | 26 |
| T1_observed_workpoint::OASPL_dBA | mlp | 3.323 dB | 0.189 | 26 |
| T1_observed_workpoint::OASPL_dBA | residual_mlp | 0.790 dB | 0.042 | 26 |
| T1_observed_workpoint::BPF_prominence_dB | ridge | 6.342 dB | 0.393 | 26 |
| T1_observed_workpoint::BPF_prominence_dB | mlp | 4.815 dB | 0.341 | 26 |
| T1_observed_workpoint::BPF_prominence_dB | residual_mlp | 2.223 dB | 0.196 | 26 |
| T1_observed_workpoint::BPF1_SPL_dB | ridge | 5.090 dB | 0.195 | 26 |
| T1_observed_workpoint::BPF1_SPL_dB | mlp | 4.988 dB | 0.233 | 26 |
| T1_observed_workpoint::BPF1_SPL_dB | residual_mlp | 1.786 dB | 0.113 | 26 |
| T1_observed_workpoint::bands_31 | ridge | 1.717 dB | 0.047 | 26 |
| T1_observed_workpoint::bands_31 | mlp | 2.338 dB | 0.146 | 26 |
| T1_observed_workpoint::bands_31 | residual_mlp | 0.952 dB | 0.028 | 26 |
| T1_observed_workpoint::bands_31 | pca_mlp | 1.316 dB | 0.042 | 26 |
| T2_design_command::OASPL_dB | ridge | 2.768 dB | 0.160 | 26 |
| T2_design_command::OASPL_dB | mlp | 3.677 dB | 0.511 | 26 |
| T2_design_command::OASPL_dB | residual_mlp | 1.244 dB | 0.174 | 26 |
| T2_design_command::OASPL_dBA | ridge | 3.633 dB | 0.099 | 26 |
| T2_design_command::OASPL_dBA | mlp | 4.020 dB | 0.268 | 26 |
| T2_design_command::OASPL_dBA | residual_mlp | 0.949 dB | 0.058 | 26 |
| T2_design_command::BPF_prominence_dB | ridge | 6.342 dB | 0.403 | 26 |
| T2_design_command::BPF_prominence_dB | mlp | 6.382 dB | 0.396 | 26 |
| T2_design_command::BPF_prominence_dB | residual_mlp | 2.418 dB | 0.186 | 26 |
| T2_design_command::BPF1_SPL_dB | ridge | 5.699 dB | 0.181 | 26 |
| T2_design_command::BPF1_SPL_dB | mlp | 5.594 dB | 0.233 | 26 |
| T2_design_command::BPF1_SPL_dB | residual_mlp | 2.026 dB | 0.120 | 26 |
| T2_design_command::bands_31 | ridge | 2.387 dB | 0.086 | 26 |
| T2_design_command::bands_31 | mlp | 2.701 dB | 0.259 | 26 |
| T2_design_command::bands_31 | residual_mlp | 1.013 dB | 0.036 | 26 |
| T2_design_command::bands_31 | pca_mlp | 1.498 dB | 0.036 | 26 |

### 全谱任务 T3（4 Hz 线谱）

| 特征集 | 模型 | 全带 MAE | 纯音带 MAE | 非纯音 MAE | BPF1 峰频误差中位 (Hz) | OASPL 重构 MAE |
|---|---|---:|---:|---:|---:|---:|
| T1_observed_workpoint | frequency_conditioned_ridge | 3.056 | 3.714 | 2.925 | 36.0 | 3.329 |
| T1_observed_workpoint | pca_mlp | 2.988 | 3.596 | 2.866 | 40.0 | 3.848 |
| T2_design_command | frequency_conditioned_ridge | 3.714 | 4.336 | 3.588 | 44.0 | 3.716 |
| T2_design_command | pca_mlp | 2.934 | 3.562 | 2.808 | 44.0 | 3.615 |

- T4 新配置少样本（留叶轮 13 折，5 参考工况）：0-shot MAE 3.041 dB；5-shot MAE 3.008 dB。
- T5_probabilistic_T1：Gaussian NLL=8.022，90% 覆盖=48.2%，MSE=12.970 dB²，平均预测方差=3.954 dB²；样件辅助库条件标准差中位=0.601 dB；重复库重复标准差中位=0.113 dB
- T5_probabilistic_T2：Gaussian NLL=5.065，90% 覆盖=49.6%，MSE=20.363 dB²，平均预测方差=5.334 dB²；样件辅助库条件标准差中位=0.601 dB；重复库重复标准差中位=0.113 dB

### A/B 同族未见设计诊断（非外部验证）

- T1_observed_workpoint / OASPL_dB: MAE=3.916 dB，按设计 95% 半宽=3.556 dB
- T1_observed_workpoint / OASPL_dBA: MAE=3.667 dB，按设计 95% 半宽=1.643 dB
- T1_observed_workpoint / BPF_prominence_dB: MAE=5.110 dB，按设计 95% 半宽=1.347 dB
- T2_design_command / OASPL_dB: MAE=4.943 dB，按设计 95% 半宽=0.950 dB
- T2_design_command / OASPL_dBA: MAE=4.731 dB，按设计 95% 半宽=0.461 dB
- T2_design_command / BPF_prominence_dB: MAE=6.446 dB，按设计 95% 半宽=0.716 dB

### V5.0-L vs V5.1-S 修正对比

> V5.0-L 使用旧 expected 谱测量链，V5.1-S 使用 Welch 时序虚拟观测；差异同时包含模型与测量链变化，仅作诊断。

- v50: row rank95=5, col rank95=1, detrended rank95=7; roughness masked=0.015 dB; T2 OASPL Ridge MAE=1.905 dB, MLP MAE=3.423 dB
- v51: row rank95=20, col rank95=16, detrended rank95=77; roughness masked=0.492 dB; T2 OASPL Ridge MAE=2.768 dB, MLP MAE=3.981 dB; 虚拟期望层 roughness masked=0.143 dB, row rank95=21

### 随机种子与场景敏感性（I13_B5，30 工况）

- seed=2027 vs 2026: mean ΔOASPL=0.507 dB, mean|Δ|=0.846 dB, RMS=1.562 dB
- seed=2028 vs 2026: mean ΔOASPL=-0.101 dB, mean|Δ|=0.205 dB, RMS=0.234 dB
- scenario `all_sigma_zero` vs default: mean ΔOASPL=0.208 dB, mean|Δ|=0.236 dB, RMS=0.316 dB
- scenario `sensitivity_rpm` vs default: mean ΔOASPL=-0.000 dB, mean|Δ|=0.007 dB, RMS=0.010 dB
- scenario `low_uncertainty` vs default: mean ΔOASPL=0.093 dB, mean|Δ|=0.106 dB, RMS=0.140 dB

这些是未标定敏感性场景（非实测方差）；重复库同装配重复标准差中位数 0.113 dB，样件库单位间条件标准差中位数 0.601 dB（见 T5）。

## 5. 实施状态、参数来源、证据等级与未完成项

| 工作项 | 状态 | 证据 |
|---|---|---|
| M0 V5.0 复现 | 已执行，数值一致 | `baseline_reproduction.json`；3510/3510；仅元数据时间/commit/列顺序差异 |
| M1 固定参考源 A1 | 已实现并测试 | 冻结 scales；参考点 W 与 W_ref 误差 1.9e-16；单源加倍测试 |
| M2 独立部件预算 | 已实现并测试 | TE/LE A1；core 局部 dp_evap、motor loss、vortex 可用功率；消融 M2 |
| M3 固定平台/阶次/CSD/模态/Rayleigh | 已实现并测试 | 部件共享、理想 38 叶片相消/边带、CSD 4/0/2、模态/被动性、消融 M3 与单因素 |
| M4 分层先验/共享部件 | 已实现并测试 | `rng_for` 键控、部件池 20/60 件、实际几何/可制造性拒绝、消融 M4 |
| M5 时序/Welch/观测/四层谱/掩码 | 已实现并测试 | 1 Pa RMS=93.9794 dB；Welch 单点 0.35 dB；标签同谱重构误差 5e-5 dB；四层谱文件 |
| 辅助库（2430+270） | 已生成并审计 | 样件库 36/36、重复库 36/36；无条件泄漏 |
| A/B（60） | 已生成并审计 | 同族未见设计，冻结同一参考；36/36；非外部验证 |
| 外部实测/CFD/FEA 锚点（M6） | 未执行/阻塞 | 无数据；未伪造求解/实测输出 |
| 保真等级 2/3 | 仅保留词表，未使用 | 本版本仅 closure(1)/unresolved(0) |
| `multifidelity/` | 仅保留接口占位，未用于生成 | 未声称已验证 |
| ML/PCA 探针 | 仅诊断 | 不作为放行条件 |

- 参数与先验完整清单：`docs/21_v51_parameter_sources.md`、各数据集 `uncertainty.csv`、`prior_registry.json`、`frozen_reference.json`。
- 所有制造/装配/会话先验均为 `assumption`，不是厂家公差；TE/LE 绝对幅值、腔体阻尼、板模态、Corcos 参数均为未标定闭合。
- 已实现并通过内部检查：M1 固定参考源、M2 独立预算、M3 固定平台/阶次/CSD/模态/Rayleigh、M4 分层先验和共享部件、M5 时序/Welch/传感器观测/四层谱与四等级掩码。
- 未执行/阻塞：M6 外部实测/CFD/FEA 锚点；保真度等级 2（插值自已验证求解）与 3（直接求解）未使用；>10 kHz 标记 unresolved；A/B 非跨平台外部验证；无真实录波/实测确认。
- 未使用任何面向 MLP/PCA 的最终谱加噪、系数调参或测试集系数选择；未将未收敛/失败工况填充为有效样本（拒绝记录见各目录 `rejections.csv`）。

## 6. 复现与验证命令

```powershell
python -m src.v51.stochastic.reference
python -m pytest src/v51/tests -q
python -m src.v51.dataset.bbd --stage M5 --out data/v51/v51_main --seed 2026 --workers 48
python -m src.v51.dataset.replicates sample --reference data/v51/v51_main --stage M5 --workers 40
python -m src.v51.dataset.replicates repeat --reference data/v51/v51_main --stage M5 --workers 16
python -m src.v51.dataset.unseen --stage M5 --reference data/v51/v51_main --out data/v51/v51_unseen_ab --seed 20261213 --workers 24
python -m src.v51.audit.baseline_repro
python -m src.v51.audit.verify --out data/v51/v51_main
for d in v51_main,v51_sample_library,v51_repeat_library,v51_unseen_ab: python -m src.v51.audit.audit_dataset data/v51/$d
python -m src.v51.audit.paired_ablation --workers 16
python analysis/mlp_probe_v51.py --data data/v51/v51_main --unseen data/v51/v51_unseen_ab --out results/v51_review
python analysis/compare_v50_v51.py
```

实际运行日志与命令记录位于 `logs/` 与各数据目录 `run.log`/`run_config.json`。
