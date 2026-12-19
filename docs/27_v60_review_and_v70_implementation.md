# V6.0 独立审查 → V7.0 修正：实施与验收报告

- 权威审查：`f:\lyh\HVAC_V6.0_独立审查报告与V7.0修正实施方案.md`
- 冻结父版本：V6.0 代码 `1962a08c062e5a878c1acb6f0dba338adc64edc6`，发布 tag
  `dataset-v6.0-candidate`（说明提交 `7d605f9700fb8e04903e4294e30083d45825b474`）
- V7 新版本：`src/v70/`、`data/v70_candidate/v70.0_candidate/`（`release_id=v70.0_candidate`，
  `model_version=V7.0`，`PARENT_MODEL_VERSION=V6.0`）
- 逐任务修改清单/证据/剩余缺陷：见根目录 [`CHANGELOG_V70.md`](../CHANGELOG_V70.md)（含 P0–P2 全部 ID）。
- **V7.0 仍是候选合成数据**（`physics_hybrid_synthetic` / `L_rom_candidate` /
  `calibration_status=uncalibrated_closure_priors` / `external_validation_status=not_externally_validated`），
  **不是实测、不是 CFD/FEA、没有外部验证锚点**。

## 1. 一句话结论

V7 在独立 `src/v70` 中落实了审查的核心 P0/P1 修正：修正复 CSD 共轭、动量守恒附着高斯尾迹、
边界层 regime 路由、显式宽带能量账本与 UNKNOWN 策略、12 扇区局部流、相干有限面积 patch 与
有限面积偶极传递、SEA/模态重叠筛查、CAD 先验合同与标签、公平 ML 基线与 PCA-oracle 工具、
独立测量随机子流与三层测量谱。V5.1 与 V6.0 冻结资产未修改。

**但 V7 不能声称"全部通过"**：
1. **P2-02 分层模态截断收敛未通过**：24 个分层任务中网格 24/24 通过，腔体模态截断 16/24、
   风道截断 23/24 通过（失败已逐任务/逐频带记录，数据声明已收窄）。
2. **Goody 几乎不进域**：V5.1 径向条带全部被判为 `separated_unresolved`，TE 宽带实际由带
   `unvalidated` 标签的 `pressure_shape` 代理主导；绝对 TE 源强在 Goody 与分离代理两个未标定
   情景之间差 ~48 dB（源功率），但麦克风总 OASPL 仅差 ~0.02 dB（总声级由风道/内部源/纯音主导）。
3. **CAD 流体域仍未提取**：`geometry_v70` 只是参考先验的合同图（schema 通过），无真实空气域。
4. **P1-06、P2-01 多数高阶内容未实施**；无外部实验/CFD/FEA 验证。

## 2. 交付物清单

| 交付物 | 位置 | 状态 |
|---|---|---|
| 逐任务修改记录 | `CHANGELOG_V70.md` | 完成（P0-01…P2-03 全部 ID） |
| V7 源码包 | `src/v70/`（含 `README.md`、`tests/`） | 完成；15 tests passed |
| 四库数据 + manifest | `data/v70_candidate/v70.0_candidate/` | 6270 accepted + 0 rejected；manifest/checksums 已生成（不入 git） |
| 父任务映射 | 各库 `parent_task_map_v6.csv` | 6270 行；V6 accepted/rejected 全部映射 |
| 审计结果 | `results/v70_audit/` | 物理验证 73/73、收敛、数据审计 PASS、检测器、配对消融、P0 复核、库摘要、V6 对照、ML、测量层、不确定性/外部 |
| 几何 | `geometry_v70/`（README、platform_graph.json、sources.csv、parameters.csv、validation.json） | schema PASS，全部 `reference_prior`，`cad_fluid_domain=unresolved` |
| 公平基线工具 | `tools/benchmark_v70_grouped.py`、`analysis/pca_oracle_v70.py`、`analysis/summarize_mlp_v70.py` | 完成并运行（部分为 pilot） |
| 附录工具 | `tools/v60_review_math.py`、`tools/patch_v60_psd.py`、`tools/audit_v60_release.py`、`tools/benchmark_v60_grouped.py`、`tools/v70_geometry_contract.py` | 均按用途运行；V6 冻结树未改 |
| 独立 V6 原始审计 | `results/independent_v60_raw_audit/independent_audit.json` | 附录 C 脚本对规范化硬链接视图运行成功 |
| 日志 | `logs/v70_*.log` | 生成、验证、收敛、数据审计、检测器、配对消融、ML pilot |
| 文档 | 本文件、`src/v70/README.md`、`README.md`、`PROJECT_MAP.md` | 已更新 V7 入口 |
| GitHub Release | `docs/28_v70_release_notes.md`、`docs/checksums_v70_release.txt`；tag `dataset-v7.0-candidate`（Pre-release），资产 `dataset_v70_candidate_v1.zip`（433,348,279 B，SHA256 `bd3a0925d8ffef88d7654d02f4df1668a4c6fbb74575d5287aba4a93bac5771a`）与 `checksums_v70_release.txt` | 已打包上传（zip 顶层 `v70.0_candidate/`，179 文件，`testzip` 通过） |

## 3. 数据快照（E2，`results/v70_audit/v7_library_summary.json` / `dataset_audit.json`）

| 库 | V6 accepted + rejected | V7 accepted + rejected | V7 fallback | V7 stall-cell | V7 OASPL dBA 中位 | V7 确定性 dBA 中位 |
|---|---:|---:|---:|---:|---:|---:|
| `v70_main` | 3368 + 142 | **3510 + 0** | 49 (1.40%) | 195 (5.56%) | 56.58 | 54.92 |
| `v70_unit` | 2400 + 30 | **2430 + 0** | 34 (1.40%) | 103 (4.24%) | 56.37 | 54.72 |
| `v70_repeat` | 270 + 0 | **270 + 0** | 17 (6.30%) | 10 (3.70%) | 59.28 | 57.47 |
| `v70_unseen` | 60 + 0 | **60 + 0** | 1 (1.67%) | 1 (1.67%) | 56.90 | 54.95 |
| 合计 | 6098 + 172 | **6270 + 0** | 101 | 309 | — | — |

- V6 的 172 个拒绝全部为 `ValueError: wake deficit outside model range`（`v60_main` 142 个：
  按独立审计 I06 16、I10 121、I12 5；`v60_unit` 30 个）。V7 用动量守恒尾迹后全部被接受，
  没有伪造或填充；`v6_v7_parent_status_crosstab.csv` 对账：main 3368+142→3510、unit 2400+30→2430、
  repeat 270→270、unseen 60→60。
- 全部 6270 accepted 的 `energy_det_bb_status = PASS_BALANCE_AND_PASSIVE_BOUNDS`；
  `energy_tone_status = INPUT_POWER_ACCOUNTED_RADIATION_UNKNOWN`；
  `energy_mech_status = INPUT_POWER_ACCOUNTED_AVAILABLE_WORK_UNKNOWN`；
  `energy_hf_status = UNKNOWN_HF`；
  `energy_full_status = INCOMPLETE_UNKNOWN_HF_TONE_RADIATION`。
- 能量账本（`source_budget.h5`）：积分残差最大相对值 ~6.4e-16；输入/可用轴功比中位 4.0e-6；
  全部 6270 accepted 的宽带确定性账本 PASS；主库输入功率中位 2.20e-4 W（范围 4.5e-7–8.4e-3 W）；
  主库总辐射中位 1.09e-6 W、
  腔体耗散 1.93e-4 W、板结构耗散 1.00e-6 W、风道耗散余额 1.62e-5 W；全部满足被动界限。
- 有效掩码（按 bin 统计，全库一致）：bit1 确定性 12.43% (621/4996)、bit2 统计 37.53% (1875/4996)、
  bit4 未解 50.04% (2500/4996)；全局 bit8（非 ZPG regime 存在）=100%、bit16（自适应插值）=100%、
  bit32（闭合未验证）=100%、bit64（旧部分能量筛查）=100%、bit128（V7 扇区/regime 组装）=100%。
- 所有库的 `bl_regime_dominant` 都是 `separated_unresolved`；`source_goody_domain_fraction`
  p05/中位/p95 均为 0；`source_separated_fraction` 均为 1。`sector_flow_cv` 中位 0.164（main）、
  0.153（unit）、0.113（repeat）、0.104（unseen）。
- 尾迹：`wake_model=momentum_gaussian_v2` 全部 6270；`wake_branch_feasible=true` 全部；
  动量残差最大 4.2e-16；`wake_deficit_ratio`（中位）main 0.213、unit 0.219、repeat 0.210、unseen 0.198。
- 观测谱 A 计权能量比例（p05/中位/p95）：main 确定性 20–2500 Hz [0.487, 0.712, 0.835]、
  2.5–10 kHz [0.156, 0.274, 0.485]、>10 kHz [0.0075, 0.0137, 0.0281]；V6 main 独立审计对应
  [0.466, 0.669, 0.826]、[0.165, 0.319, 0.511]、[0.0073, 0.0128, 0.0274]（相近）。
- 重复性：repeat 单元格内 OASPL dBA SD 中位 0.107 dB（54 格，范围 0.010–0.475；V6 0.079）；
  unit 条件 SD 中位 0.272 dB（810 格；V6 0.290）。
- **数据审计**（`audit_dataset --expect-full`）：`status=PASS`、`n_errors=0`、`n_warnings=0`；
  OASPL/dBA/IEC26 由观测谱最大重构误差 5e-5 dB；源类求和相对误差 ≤2.2e-7。
- **发布 manifest**：`data/v70_candidate/v70.0_candidate/manifest.json`（含父提交、claims 限定、
  `checksums_sha256.txt`、`audit/`、`geometry_v70/` 拷贝）；大小约 0.5 GB，`.gitignore` 排除不入库。

## 4. P0 复核结论（`results/v70_audit/p0_recheck.json`、`physics_verify.json`）

| 检查 | 结果 | 数值 |
|---|---|---|
| P0-01 rank-one 复反例 | PASS | corrected=0（<1e-24）；legacy=4 |
| P0-01 随机复 Hermitian CSD vs legacy | PASS | 相对差 0.503 |
| P0-01 当前布局 CSD 数值影响 | PASS | `max|Im S_qq|=0`，corrected−legacy=0（实对称） |
| P0-01 源列重排不变性 | PASS | 1.3e-16 |
| P0-02 真实状态动量残差 / 不可行分支 | PASS | 2.3e-16；`theta_w=40δ` 不可行不裁剪 |
| P0-02 V6 拒绝恢复 | PASS | 172 rejected → 0 rejected（全部 accepted，无填充） |
| P0-03 regime 路由 tags | PASS | zpg→Goody；APG→Goody shape tag；分离→proxy tag |
| P0-04 宽带能量账本/UNKNOWN | PASS | 6270 accepted 宽带 PASS；纯音/机械/HF/全谱 UNKNOWN/INCOMPLETE |
| P0-04 power_audit 语义 | PASS | UNKNOWN/FAIL/PASS 三态；缺失分量绝不 PASS |
| P1-03 相干 patch 加密不变性 | PASS | 1 vs 16 patch 相对差 7.2e-16 |
| P1-03 有限面积偶极极限 | PASS | 极小 patch vs 点偶极 4e-6；d=1mm vs d→0 5.5e-4 |
| P1-04 SEA 互易性/模态重叠 | PASS | 违背互易抛错；M(3150)=24.6 仅筛查 |
| P1-01 几何合同 | PASS | 3 节点/4 端口/2 边；`SCHEMA_PASS_NOT_GEOMETRIC_VALIDATION` |
| P2-03 测量随机子流 | PASS | 纯音叠加不改变 rpm 轨迹，波形差 2.8e-17 |

完整 73 项检查（59 项 V6 数值/解析自检 + 14 项 V7 复核）全部通过（`logs/v70_verify.log`）。

## 5. 收敛审计（P2-02，`results/v70_audit/convergence.json`）

**详细代表 I13_B5/C2（seed 2026）**
- 自适应（287 点）vs 全 4 Hz 直接（621 点）：总级差 0.0019 dB、IEC26 最大带差 0.016 dB、
  主峰误差 0 Hz（top-10 次级峰匹配 4 Hz）。
- 腔体 margin 3.6→4.32（2755→4664 模态）：总级差 0.091 dB、200–2500 Hz 核心带最大差 0.257 dB；
  全 26 带最大差 3.209 dB（位于 25–160 Hz 近底噪带，单独报告）。
- 风道 margin 1.2→1.5：总级差 0.001 dB、核心带最大差 0.306 dB。
- 偶极 d=4→0.25 mm：单调收敛，d=1 mm 误差 1.03e-3；CSD 解析线积分误差 2.5e-16。

**24 任务分层审计**（12 设计 × 2 工况；gap/beta/b2/evap 各 3 水平各出现 4 次；5 个模式组；
blower 1/2/4/5/7/8；含 1 个 mean-flow fallback；最低 32.5 dBA；24/24 accepted）
- 宽带频率网格：**24/24 通过**；总级最大差 0.0022 dB、IEC26 最大带差 0.058 dB、主峰误差最大
  4 Hz（1 bin）。top-10 次级峰匹配误差最大 160 Hz（仅诊断；因 1/72 倍频程自适应网格在 >400 Hz
  间距 9–24 Hz，会漏掉窄次级峰；未用于通过判据，也不隐藏）。
- 腔体模态截断（3.6 vs 4.32）：**16/24 通过**；最大总级差 0.459 dB（I05_B1/C6），最大核心带差
  1.019 dB（I05_B1/C6）。失败 8 个：I05_B1/C6、I06_B5/C23、I06_B5/C20、I10_B2/C5、I10_B2/C2、
  I01_B8/C30、I08_B7/C13、I08_B9/C18。
- 风道截断（1.2 vs 1.5）：**23/24 通过**；唯一失败 I05_B1/C1（核心带差 0.654 dB，总级差 0.024 dB）。
- **逐频带三项容差全部通过的标称带：500、630、800、1000、1250、1600、2000 Hz（7 个）**；
  200/250/315/400/2500 Hz 有任务超 0.5 dB；25–160 Hz 近底噪带腔体差 1.4–6.5 dB。
- **诊断（E1/E2）**：慢收敛来自边界/自阻抗块（Gpp 的 in-in/out-out/panel-panel 对角块虚部随
  截断 3.6→8.0 从 2.28e5 增到 2.92e5，不收敛；交叉块 in-out、in/out-panel 稳定）。这是截断
  Neumann 矩形腔模态 Green 函数在壁面/自源处的 1/r 奇异性的已知慢收敛；静态/Ewald 奇异性扣除
  是已识别修复路线，**V7 未实施**。
- **诚实声明**：`convergence.json` 的 `all_passed=false`、`detailed_all_passed=true`、
  `stratified.all_passed=false`；数据 `metadata.json`/`manifest.json` 的 `claims` 写入
  `modal_truncation_convergence_verified=false` 与限定说明；**没有通过调低容差或删任务来伪造通过**。
  确定性模态频带（≤2.5 kHz）是候选降阶结果，不是全局收敛认证；论文使用必须按 §9 限定。

## 6. V6 → V7 配对差异（同 `parent_task_key`，6098 对 accepted-in-both）

（`results/v70_audit/v6_v7_paired_summary.json`、`v6_v7_paired_deltas.csv`；V7−V6）

| 指标 | n | 中位 | 均值 | IQR | p05 | p95 | max abs |
|---|---:|---:|---:|---:|---:|---:|---:|
| ΔOASPL_dBA | 6098 | −0.110 | −0.138 | 0.517 | −1.093 | +0.832 | 5.17 |
| ΔOASPL_deterministic_dBA | 6098 | −0.014 | +0.081 | 0.214 | −0.304 | +0.939 | 3.36 |
| ΔBPF_W1_dB | 6098 | −0.703 | −0.348 | 4.847 | −5.934 | +5.809 | 12.02 |
| ΔBPF_prominence_dB | 6098 | −0.770 | −0.403 | 5.687 | −7.562 | +6.701 | 12.13 |
| ΔOASPL_dB | 6098 | +0.178 | +0.202 | 0.248 | −0.180 | +0.702 | 3.19 |

解释（E2）：V7 与 V6 的差异来自尾迹模型、regime 路由后的 TE 宽带代理、有限面积偶极传递、
相干 patch 与边界层/扇区源变化；中位变化小，但 IQR/极值大（BPF 相关 ±6–12 dB），说明单机制
闭合变化对纯音/宽带局部影响显著，不能声称 V7 只是"数值修正"。

## 7. 配对机制消融（`results/v70_audit/paired_ablation/`）

5 设计 × 6 工况 × 11 变体 = 330 任务；**328 accepted、2 rejected**（均为 `v7_legacy_wake`
I06_B2 C5/C6 的旧尾迹保护），拒绝保留在 `paired_ablation_rejects.csv` 与分母中。
`v7_full` 30/30；其余变体 30/30（legacy_wake 28/30）。

| 变体（相对 v7_full） | 有效配对 n | ΔOASPL dBA 中位 | Δ确定性 dBA | Δ宽带确定性 dBA | ΔBPF W1 dB | Δ净纯音 dB | ΔBPF 相位 rad（圆周） | Δ源总功率 dB | ΔTE 源 dB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| v7_legacy_csd | 30 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| v7_legacy_wake | 28 | +0.359 | +0.040 | 0.000 | +0.871 | +2.382 | 0.000 | 0.000 | 0.000 |
| v7_incoherent_patches | 30 | +0.313 | +0.161 | +0.163 | +0.063 | −0.001 | 0.000 | +0.301 | 0.000 |
| v7_goody_unrouted | 30 | −0.021 | −0.019 | −0.020 | −0.002 | 0.000 | 0.000 | −9.953 | −47.73 |
| v7_sector_single | 30 | −0.008 | −0.008 | −0.009 | −0.002 | 0.000 | 0.000 | −1.778 | −2.03 |
| v7_source_centroid | 30 | +4.221 | +2.019 | +1.963 | +0.654 | +0.015 | 0.000 | +8.259 | +8.67 |
| v7_path_decoupled_ports | 30 | −0.018 | +0.025 | −0.010 | +0.442 | +0.677 | +0.250 | +0.037 | +0.013 |
| v7_workpoint_meanflow | 30 | +0.069 | +0.021 | 0.000 | 0.000 | 0.000 | +0.859 | −0.549 | −0.627 |
| v7_panel_one_way | 30 | +0.106 | +0.051 | +0.017 | −0.113 | −0.170 | +0.074 | −0.015 | −0.013 |
| v7_panel_rigid | 30 | +0.009 | −0.003 | +0.002 | −0.088 | −0.086 | −0.006 | −0.015 | −0.013 |

- `v7_legacy_csd` 全 0：当前 S 实对称，符合 P0-01 分析。
- `v7_source_centroid`（质心相干近似）使 TE 源 +8.7 dB、OASPL +4.2 dB → 有限面积相干积分不是
  可有可无的数值细节（P1-03 必要）。
- `v7_goody_unrouted` 使 TE 源 −47.7 dB、源总功率 −10.0 dB，但 OASPL 仅 −0.02 dB：绝对 TE 源强
  在两个未标定情景间差 ~48 dB，而总声级对 TE 源不敏感（由风道/内部源/纯音主导）。这是最重要的
  物理诚实结论之一。
- `v7_sector_single` 修正后源总功率 −1.78 dB、TE −2.03 dB，OASPL −0.008 dB（12 扇区平均对总级
  影响小，但对源功率有可测影响）。
- 速度扫频（I13_B2，4–13.5 V × 24 点）24/24 accepted，rpm 1083.8–3039.0，BPF 686–1925 Hz，
  blower 档位 OASPL 非单调步数 0（仍保留全部点、不筛）。
- 限制：仅 5 设计 × 6 工况；不是全库分解；固定局部流动/固定 RPM 重解 Q 控制未做。

## 8. 检测器（`results/v70_audit/detector/`）

- 方法：BPF1 局部 5-bin 局部超出（±1X/±2X 排除），阈值=max(10log10 2, 训练折配对无气动纯音控制谱
  99 分位)；W1 为 BPF ±1.5% 总能量；控制谱与观测谱共享同一随机实现。
- 主折（design_split，train 2340 → test 780）：阈值 3.0103 dB（触发下限）；测试控制假阳性 0.0%；
  观测检出率 66.7%（V6 为 76.1%）；训练控制 P99 1.99 dB。
- 合成注入：0 dB SNR 命中 50.3%（392/780）；6/12/20 dB 均 100%。
- 全部折：阈值均为 3.0103 dB；测试控制 FP 0–0.74%；观测检出率 25.6–91.1%。
- 这些是合成自洽性诊断，不是实验检测器性能；A/B/unseen 未用于拟合阈值。

## 9. 公平基线 / PCA-oracle（P0-05，`results/v70_audit/mlp/`；仅诊断）

**固定协议（3 seeds；测试 MAE，dB）**

| 任务/目标 | Ridge | MLP | RF | ExtraTrees | PCA-Ridge | PCA-MLP |
|---|---:|---:|---:|---:|---:|---:|
| T2 det_level | 2.363 | 0.428 | 0.299 | 0.280 | — | — |
| T1 det_level | 0.609 | 0.361 | 0.274 | 0.235 | — | — |
| T2 full_level | 2.411 | 0.437 | 0.315 | 0.284 | — | — |
| T1 full_level | 0.696 | 0.395 | 0.321 | 0.240 | — | — |
| T2 bands_det (20 带) | 2.291 | 0.681 | 0.575 | 0.685 | 2.292 | 0.799 |
| T1 bands_det (20 带) | 1.019 | 0.668 | 0.589 | 0.555 | 1.022 | 0.782 |
| T2 line (621 bin) pilot 1 seed | 2.597 | 0.649 | — | — | 2.598 | 0.840 |
| T1 line (621 bin) pilot 1 seed | 1.193 | 0.599 | — | — | 1.194 | 0.721 |

- 20 带确定性目标 `r_eff≈1.23`，8 个 PCA 分量解释 99.1% 方差；PCA oracle MAE K=8: 0.568 dB，
  K=16: 0.099 dB，K=32: 0.000 dB（K≥秩时 oracle 精确复原，仅表示秩低）。
- 621 bin 线谱 `r_eff≈1.25`，8 分量解释 98.4% 方差；PCA oracle K=128: 0.302 dB；
  MLP pilot 总 MAE 0.60–0.65 dB，但 tone-window MAE 2.67–3.35 dB、W1 条件 MAE 5.3–5.6 dB、
  峰位在 1 bin 内仅 4–6% → 逐 bin 平均误差低 ≠ 纯音/峰值预测好。
- 分组 pilot（1 seed）：T2 det_level MLP/RF/Extra：fixed 0.428/0.299/0.280；base 0.442/0.261/0.257；
  impeller 0.712/0.565/0.428；condition 1.783/1.596/1.627（条件组外推最难）。
- **结论（E2）**：公平基线显示 V6 报告中 MLP-M 2.2 dB 是探针缺陷（未标准化 y、欠训练、无 PCA
  输出/直接多输出）造成的假象；合成标签在分布内很容易被非线性模型拟合（0.24–0.44 dB），
  且 20 带/621 bin 谱高度低秩。这削弱了"当前数据需要复杂架构/学习难度高"的论文叙事，应转向
  跨条件/跨结构/峰值/不确定性任务，且不得用 ML 结果调物理系数。
- 未完成：全策略×3 seeds 的 621 维 RF/Extra/MLP 全量（计算量大，line 仅 pilot 且不含树模型）；
  impeller/base/condition 仅 det_level 1 seed pilot；无 CatBoost/XGBoost/GP/核岭。

## 10. 测量层、不确定性与外部验证（P2-03）

- **三层测量谱**（I13_B5/C2，seed 2026，`measurement_layers.json`）：
  - 解析物理期望：OASPL 44.67 dB / 40.39 dBA / 确定性 39.35 dBA；
  - 虚拟无背景（保留 V51 仪器响应，背景/自噪声置零）：50.59 dB / 46.69 dBA / 45.46 dBA；
  - 虚拟全仪器：50.61 dB / 46.69 dBA / 45.46 dBA。
  - 无背景−期望 = +5.85 dB（Welch/仪器/确定性纯音叠加层），全仪器−无背景 = +0.022 dB
    （背景/自噪声在该中高挡工况几乎不抬高总级）；虚拟观测谱不是物理期望谱本身。
- **A 计权分段能量**见 §3；低挡工况的声级/背景掩盖问题应由该分层谱进一步分析（本轮只对单个代表
  工况给出三层指标）。
- **单位/重复不确定性**：repeat SD 中位 0.107 dB、unit 条件 SD 中位 0.272 dB（未人为放大）；
  assembly hash 跨库重叠：main↔unit 27、main↔repeat 9、unit↔repeat 3、其余 0——
  同一 nominal 设计跨库共享 assembly hash，提示不能随机按行划分训练/测试（须用设计/叶轮/基座/
  工况分组切分）。
- **独立测量随机子流**：V51 `virtual_record` 的 rpm/phase/broadband 子流独立于纯音数量；
  V7 `verify.py` 回归通过（2.8e-17）；对照谱与观测谱共享同一 seed/record_key，仅移除气动纯音。
- **外部验证**：`not_externally_validated`；无自有实验/CFD/FEA 锚点；只允许与公开文献做无量纲
  φ/ψ/BPF 趋势对比，未做数字化或点对点拟合；`uncertainty_external_report.md` 给出该声明与
  操作包线（仅供趋势比较）。

## 11. 几何（P1-01）

`geometry_v70/platform_graph.json`：3 节点（`cavity_main` 假定空气盒 0.032551 m³/0.621 m²、
`ambient_inlet`、`ambient_outlet`）、4 端口（矩形入口/出口面，面积 0.0200/0.0204 m²）、2 边
（inlet/outlet 直管，section 长度 0.200/0.389 m，filter/evap gross 面积插入，端点面积误差<2%）。
全部对象 `reference_prior`，`cad_fluid_domain=unresolved`，`geometry_evidence=reference_prior_no_cad_fluid_domain`；
`sources.csv`/`parameters.csv` 记录真实/先验/未知；`validation.json` = `SCHEMA_PASS_NOT_GEOMETRIC_VALIDATION`。
`geometry_structure/`（4e2f0a9）只含固体/结构报告（例：`keti.stp` 14 个 MANIFOLD_SOLID_BREP，
正体积合计 3.536e6 mm³ 为材料固体，不是空气域）。未做 CAD 除特征/流体域提取/3D 弯管/真实面板/
泄漏；每任务 `GeometryGraph.labels` 与 runs/ref/manifest 都带先验/未解标签。

## 12. 论文使用建议（与 CHANGELOG §18 一致）

1. **只用 20–2500 Hz 的 621 个确定性 bin 作为主任务线谱**；2.5–10 kHz 为平滑统计延拓（未验证，
   `UNKNOWN_HF`）；>10 kHz 未解。不要把 2.5–10 kHz 延拓当作确定性声学解。
2. **确定性频带是候选降阶模型，不是收敛认证解**：分层模态截断审计 8/24 任务腔体、1/24 风道失败；
   若论文报告频带级/窄带绝对值，仅使用分层审计三项容差全部通过的 500–2000 Hz（7 个标称带）或
   更保守的 1000–1600 Hz 核心带，并明确这不等于外部精度认证，也不覆盖未抽样的设计/工况。
3. **不要把 V7 当作实测/CFD/FEA 标签或用于绝对声级标定**；外部验证状态显式不可用。
4. **T2 输入只用 11 维设计+工况**；T1 可用 19 维（含观测 rpm/Q/压升/电流/电压/功率/T_amb）。
   不得使用 `runs_reference.csv` 的隐藏真值（rpm_true、Q_true_*、源功率、collector 模式等）作为输入。
5. **W1/峰值/净纯音指标是条件于观测 rpm 的诊断**；线谱逐 bin MAE 低不代表纯音峰值预测好
   （W1 条件 MAE ~5.5 dB、峰值 1-bin 命中 ~5%）。
6. **ML 结果仅用于论文中的基线/难度分析，不得用于调闭合系数或选择物理情景**；当前公平基线显示
   合成分布内任务较易且标签低秩，论文创新点应放在跨结构/跨工况/峰值/不确定性/检测与机制归因，
   并公开失败/拒绝/收敛分母（如 `paired_summary.csv`）。
7. **机制消融仅作相对诊断**：`v7_goody_unrouted` 与 `v7_full` 的 TE 源差 48 dB 说明绝对 TE
   声源不可辨识；不要把 `v7_full` 的绝对源功率或 OASPL 当作真实数值。
8. **已知未解决**：模态截断慢收敛（边界/自阻抗块静态/Ewald 扣除未做）、Goody 几乎不进域、
   CAD 流体域未提取、纯音/机械/HF 能量未知、扇区/条带/弦向加密与固定 RPM/固定流动控制未做、
   多板/漏声/平均流/风门/换热器详细模型未做、无外部验证。

## 13. 复现命令（V7）

```powershell
python tools\v60_review_math.py
python tools\patch_v60_psd.py --repo .            # dry-run only; frozen V6 untouched
python tools\v70_geometry_contract.py geometry_v70\platform_graph.json
python -m src.v70.dataset.study all --workers 60
python -m src.v70.audit.verify --out results\v70_audit\physics_verify.json
python -m src.v70.audit.convergence --out-dir results\v70_audit --workers 10
python -m src.v70.audit.audit_dataset --root data\v70_candidate\v70.0_candidate --expect-full --out results\v70_audit\dataset_audit.json
python -m src.v70.audit.detector_v60 --library-dir data\v70_candidate\v70.0_candidate\v70_main --out results\v70_audit\detector
python -m src.v70.audit.paired_ablation --out-dir results\v70_audit\paired_ablation --workers 60
python -m src.v70.audit.measurement_layers --out results\v70_audit\measurement_layers.json
python -m src.v70.audit.v7_reports --out results\v70_audit
python -m src.v70.audit.uncertainty_external_report --out-dir results\v70_audit
python -m src.v70.dataset.release --root data\v70_candidate\v70.0_candidate --copy-audit-from results\v70_audit
python -m pytest src\v70\tests -q
```

环境：Windows，Python 3.14.5，NumPy 2.5.5，SciPy 1.18.1，pandas 3.1.2，scikit-learn 1.9.1，
h5py 3.16.0，pyarrow 26.0.1；96 逻辑处理器（60 worker 生成；`OMP/OPENBLAS/MKL_NUM_THREADS=1`）。
V6/V5.1 冻结数据与发布 zip 未改动；独立 V6 原始审计使用硬链接影子视图
`data/v60_candidate/audit_view_v6`（仅规范化 rejects 键，未改原文件）。
