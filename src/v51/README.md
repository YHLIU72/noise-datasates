# V5.1-S 多物理场噪声数据生成器（降阶物理混合合成）

本目录是 V5.1-S 规范的独立实现，V5.0 原包 `src/v50/` 保持不变。
输出标识始终为：

- `data_origin = physics_hybrid_synthetic`
- `model_version = 5.1-S`
- `fidelity = L_rom`
- `solver_status = stochastic_reduced_order_closure`
- `calibration_status = uncalibrated_closure_priors`

**数据性质**：这是降阶随机闭合合成数据，**不是实测、不是 CFD/FEA、不是真实录音**。
10 kHz 以上在 `spectra_fidelity_mask.npy` 中为 `0 = unresolved`；≤10 kHz 为 `1 = closure`。
本版本未获取外部实测/高保真锚点，`M6` 未执行；`A/B` 只是同族未见结构，不是跨平台外部验证。

## 1. 模块与阶段

| 阶段 | 实现要点 |
|---|---|
| M0 | 直接运行冻结的 `src/v50.dataset.bbd --seed 2026` 复现 V5.0-L；数值结果逐文件核对，见 `results/v51_review/baseline_reproduction.json` |
| M1 | 取消每工况固定宽带功率分配；中心 `I13_B5/C1 P08` 冻结 `c_i0=W_i0/I_i0`；LE 连续频域归一化；无逐工况重缩放 |
| M2 | TE/LE 保留 A1；vortex/core/motor 改用独立局部可用功率/损耗预算（core 使用蒸发器局部压降，motor 使用损耗功率） |
| M3 | 固定平台交叉几何（13 叶轮×3 蜗壳/舌间隙×3 芯体厚度×1 平台）；显式 Z/t_max；逐叶片阶次阵列因子、边带、1X/2X；统一 RMS/功率传递；Corcos 分布式 TE 面片；腔体模态+非均匀面板压力投影+Rayleigh 辐射；并联暖风/旁通支路；芯体实际面积 |
| M4 | 分层制造/装配/会话先验：平台、部件池、逐叶片、装配、会话、运行级抖动；稳定 `rng_for` 键控；`all_sigma_zero` 对照；实际几何约束与拒绝记录 |
| M5 | 20 s / 51200 Hz 虚拟时序、Hann Welch（12800 段长、50% 重叠、159 段、df=4 Hz）、同步复纯音与动态转子相位、传感器观测模型、四层谱与四等级掩码 |

## 2. 目录

| 目录 | 内容 |
|---|---|
| `configs/` | `platform.py`（V51 常量/工况/BBD/平台）、`fidelity.py`（四等级掩码/阶段 flags）、`prior_registry.json`、`frozen_reference.json` |
| `geometry/` | 固定平台参考 `platform_ref.py`、交叉几何策略 `factory.py`、实际叶片 `actual.py`、涡壳/芯体/流路 |
| `aero/`、`motor/` | 1D 平均线/系统压降/工作点；有刷直流电机模型 |
| `unsteady/` | 宽带原始源与独立预算 `broadband.py`、叶片阶次/边带 `orders.py`、尾迹 |
| `acoustics/` | 传递引擎 `engine.py`、V51 模态/TMM 网络 `network_v51.py`、远场活塞辐射 `duct.py`、芯体阻抗 |
| `structure/` | 板模态、非均匀压力投影、Rayleigh 辐射 `rayleigh.py` |
| `coupling/` | 声源组装 `response.py`、CSD `csd.py`、同步纯音/期望谱 `sources.py` |
| `stochastic/` | 规范附录参考代码 `reference.py`（逐字保留）、先验注册 `registry.py`、实现 `realize.py`、冻结参考 `frozen_reference.py` |
| `measurement/` | 虚拟仪器/指标 `metrics.py`、虚拟记录/Welch `record.py`、传感器观测 `sensors.py` |
| `dataset/` | 主库/辅助库/消融驱动 `study.py`、`bbd.py`、`unseen.py`、`replicates.py`、worker `worker.py` |
| `audit/` | 内部验证 `verify.py`、数据审计 `audit_dataset.py`、配对消融 `paired_ablation.py`、参数来源表 `parameter_sources.py`、M0 复现 `baseline_repro.py` |
| `tests/` | pytest 单元/集成测试 |

## 3. 数据层级与划分

- 主库：117 配置 × 30 工况 = 3510（每个名义配置 1 套物理总成；部件池跨交叉组合共享：13 个叶轮件 + 3 个蜗壳件 + 3 个芯体件 + 1 个平台壳体件，共 20 个件实例）。
- 样件辅助库：27 配置 × 3 套样件 × 30 = 2430（默认从主库预选极值/中心配置，U01–U03）。
- 重复测量辅助库：9 配置 × 6 工况 × 5 重复 = 270（同一装配/会话，仅记录实现与运行抖动变化）。
- 未见 A/B：2 × 30 = 60（seed 20261213；读取同一冻结参考系数/先验，不在 A/B 上拟合）。
- 逻辑记录总数 6270（不是独立样件数）；划分见各目录 `split.json`，支持留配置/留叶轮/留基座/联合留叶轮+基座/留工况/留样件/留会话。
- 预处理和模型超参数必须在训练折内拟合；A/B 不参与先验、转换系数或校准。

## 4. 输出文件

每个数据目录包含：

- `runs.csv`：观测输入与标签（OASPL/带限 OASPL/31 个 1/3 倍频程/BPF 指标）；不含真实几何/装配/会话偏差。
- `runs_reference.csv`：真实工作点、源功率、实际制造/装配/会话变量、内部量（仅审计）。
- `spectra_nominal_expected_Pa2.npy`、`spectra_actual_expected_Pa2.npy`、`spectra_virtual_expected_Pa2.npy`、`spectra_virtual_instrument_dB.npy`（`spectra_measured_dB.npy` 仅为兼容别名）。
- `spectra_fidelity_mask.npy`：uint8 四等级逐频掩码。
- `designs.csv`、`parts.csv`、`assemblies.csv`、`sessions.csv`、`uncertainty.csv`、`split.json`、`case_manifest.jsonl`、`rejections.csv`、`sources.h5`、`operators.h5`、`geometry.h5`、`frozen_reference.json`、`prior_registry.json`、`metadata.json`、`run_config.json`、`run.log`。
- 标签（OASPL、A 计权、倍频程、BPF）全部从同一观测 Welch 谱重建；M5 的带状与全闭合 OASPL 列分开；`TO_full_*` 用完整 `f_calc` 16–22500 Hz 积分，`TO_*` 用输出网格 20–20000 Hz。

## 5. 运行命令

```powershell
# 参考自检
python -m src.v51.stochastic.reference
# 单元/集成测试
python -m pytest src/v51/tests -q
# 主库（3510；约数分钟，视 CPU 核数而定）
python -m src.v51.dataset.bbd --stage M5 --out data/v51/v51_main --seed 2026 --workers 48
# 未见 A/B（60）
python -m src.v51.dataset.unseen --stage M5 --reference data/v51/v51_main --out data/v51/v51_unseen_ab --seed 20261213 --workers 24
# 辅助库
python -m src.v51.dataset.replicates sample --reference data/v51/v51_main --stage M5 --workers 40
python -m src.v51.dataset.replicates repeat --reference data/v51/v51_main --stage M5 --workers 16
# 审计/验证/消融/ML 探针
python -m src.v51.audit.verify --out data/v51/v51_main
python -m src.v51.audit.audit_dataset data/v51/v51_main
python -m src.v51.audit.paired_ablation --workers 16
python analysis/mlp_probe_v51.py --data data/v51/v51_main --unseen data/v51/v51_unseen_ab --out results/v51_review
python analysis/compare_v50_v51.py
```

`--stage` 支持 `M1..M5`（M0 用 `src.v50` 完整复现）；`--scenario default|all_sigma_zero|sensitivity_rpm|low_uncertainty`；
`--limit` 仅用于冒烟；`--design-ids/--cond-ids/--units/--replicates` 用于子集。

## 6. 限制与未完成项

- 无实测/CFD/FEA 外部锚点；所有绝对幅值与先验为未标定闭合假设。
- 腔体阻尼、板模态参数、Corcos 参数、TE/LE 绝对标度为闭合假设；未用真实平台数据校准。
- 10–20 kHz 谱值存在但标记 `unresolved=0`，不作为高保真评分。
- A/B 为同族未见设计插值，不是独立平台外部验证。
- M6 外部锚点、直接求解保真等级 2/3 未执行；ML/PCA 结果仅为诊断，不作放行条件。
- 参数来源与证据等级见 `docs/21_v51_parameter_sources.md`；完整审查见 `docs/22_v51_implementation_and_review.md`。
