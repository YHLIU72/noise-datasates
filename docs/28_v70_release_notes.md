# Dataset v7.0-candidate · V7.0 审查修正耦合降阶候选噪声数据（未外部验证）

> **历史说明（2026-12-19 后续）：** 本 V7.0 GitHub Release 及其资产（`dataset_v70_candidate_v1.zip`、`checksums_v70_release.txt`）已被 V7.1（`dataset-v7.1-candidate`）按替换要求移除；本文保留为 V7.0 的历史发布说明与审计记录。V7.1 见 `docs/31_v71_release_notes.md`。V7.0 数据中的旧 `V_supply_command_V` 含隐藏 jitter（见 `docs/30_v70_t2_nominal_voltage_audit.md`），且模态截断收敛 `all_passed=false`。

- Release tag：`dataset-v7.0-candidate`
- 数据版本：`7.0-candidate`（release_id `v70.0_candidate`；schema `v70-candidate-1.0`）
- 生成日期：2026-12-19
- 代码提交：V7 实现 `06093e7`（`Add V7.0 review-fix candidate generator, audits and documentation`）；数据生成时 `manifest.json` 记录的仓库基线为 `4e2f0a9`（V7 提交前的 HEAD，V7 源码随后原样提交于 `06093e7`）
- 冻结父版本：V6.0 代码 `1962a08c062e5a878c1acb6f0dba338adc64edc6`，发布 tag `dataset-v6.0-candidate`
- `data_origin`：`physics_hybrid_synthetic`
- `physical_model_version`：`V7.0`
- `fidelity`：`L_rom_candidate`
- `solver_status`：`coupled_reduced_order_closure_v70`
- `calibration_status`：`uncalibrated_closure_priors`
- `external_validation_status`：`not_externally_validated`

> **数据性质：V7.0 候选数据集（candidate only）。不是实测、不是 CFD/FEA、不是录音，未做外部实验/CFD/FEA 验证，绝对声级未标定。**
> V7 是按 V6 独立审查修正的耦合降阶候选合成：修正复 CSD 共轭、动量守恒附着高斯尾迹、边界层 regime 路由与代理标签、显式宽带能量账本、12 扇区局部流、相干有限面积 patch 与有限面积偶极传递，并补充几何先验合同、独立测量随机子流与公平 ML 基线。
> **确定性模态频带（20–2500 Hz）没有通过全部分层模态截断收敛认证**（24 任务：网格 24/24、腔体 16/24、风道 23/24；`all_passed=false` 已写入数据声明）；仅 500–2000 Hz 的 7 个标称带在 24 任务上同时通过三项容差，仍不是外部精度认证；2.5–10 kHz 为未验证的平滑统计延拓，>10 kHz 未解析；Goody 几乎不进域（全部任务 `separated_unresolved`，TE 宽带为带 `unvalidated` 标签的代理）；几何为先验（`cad_fluid_domain=unresolved`）。

---

## 1. 资产

| 文件 | 大小 | SHA256 |
|---|---:|---|
| `dataset_v70_candidate_v1.zip` | 433,348,279 B（约 413.3 MiB） | `bd3a0925d8ffef88d7654d02f4df1668a4c6fbb74575d5287aba4a93bac5771a` |
| `checksums_v70_release.txt` | 109 B | 上述 zip 的 SHA256/字节数清单 |

zip 内顶层目录为 `v70.0_candidate/`，共 179 个文件（无空目录条目；全部 `ZIP_DEFLATED`）；`zipfile.testzip()` 校验通过。解压后可直接用 `manifest.json`、`checksums_sha256.txt`、`audit/`、`geometry_v70/` 与四库目录核对。原始未压缩数据共 580,837,257 B（约 553.9 MiB）。

---

## 2. 目录与文件

```text
v70.0_candidate/
    manifest.json                       # release_id/父版本/模型/fidelity/哈希/库校验和/claims 限定
    checksums_sha256.txt                # 发布目录 178 个数据/审计/几何/manifest 文件的 SHA256 清单（不含本文件自身），已逐一校验 178/178
    geometry/                           # 每任务几何图哈希与示例（platform.json、layout_hypothesis.json、graph_hashes.csv、example_geometry_graph_v70_*.json）
    geometry_v70/                       # 参考先验几何合同：platform_graph.json、parameters.csv、sources.csv、validation.json、README.md
    audit/                              # 本次发布复制的 V7 审计输出（与仓库 results/v70_audit/ 同份）
    v70_main/                           # 117 设计 × 30 工况 × 1 样件 = 3510 accepted
    v70_unit/                           # 27 配置 × 3 样件 × 30 工况 = 2430 accepted
    v70_repeat/                         # 9 配置 × 6 工况 × 5 重复 = 270 accepted（54 单元均满 5 条）
    v70_unseen/                         # HVAC-NEW-A/B × 30 工况 = 60 accepted
        designs.csv, runs.csv, runs_reference.csv, rejects.csv
        parent_task_map_v6.csv          # V7 任务 → V6 父任务映射与 V6 accepted/rejected 状态（V7 新增）
        split.json, parts.csv, assemblies.csv, sessions.csv, uncertainty.csv
        design_summary.csv, case_manifest.jsonl
        metadata.json, run_config.json, run.log
        freq_Hz.npy, freq_calc_Hz.npy
        spectra_observed_dB.npy         # 虚拟时域 Welch 观测 bin 级 (n,4996) float32；不是硬件实测
        spectra_control_no_aero_dB.npy  # 配对无气动纯音控制谱（保留机械纯音/宽带/仪器/背景）
        expected_psd_Pa2_Hz.h5          # 物理平稳宽带期望 PSD [Pa²/Hz]
        expected_bin_Pa2.h5             # 物理期望 bin 功率（宽带 + 纯音 Hann 泄漏）[Pa²/bin]
        tone_table.parquet              # 复 RMS 纯音/阶次/路径/有效性
        source_budget.h5                # 源功率积分/轴功/能量账本/逐级 status/粗源谱
        validity_mask.npy               # uint8 逐 bin 位掩码（V70-MASK-1.0）
        diagnostics.parquet             # 工作点/声学/能流/条件数/扇区 regime/fallback 诊断
        geometry/graph_hashes.csv, geometry/platform.json, geometry/example_geometry_graph_v70_*.json
```

注：`checksums_sha256.txt` 共 178 行（`manifest.json`、审计文件、几何与四库数据文件）；本 release 已对全部 178 个文件重算 SHA256，0 不匹配。

### 2.1 主键与字段隔离

- 主键：`design_id, cond_id, unit_id, replicate_id, assembly_hash, session_key, run_id`（另保留 V51 配对键 `assembly_id/session_id/part_instance_ids`）。
- `runs.csv`：可观测量与标签（工况设定、可观测等效转速/风量/压差/电流/功率/温度、OASPL、频带、BPF 指标、来源/版本/状态字段），**不含**隐藏真值/潜变量。
- `runs_reference.csv`：参考/评估真值（真实工作点、实际几何哈希、潜变量、稳定性/残差、源/腔功率预算、扇区局部流与 regime 路由等），**不得作为 T2 输入**。
- `parent_task_map_v6.csv`：与 V6 相同 `parent_task_key` 的逐任务映射，用于配对对照；V6 的 172 个拒绝在 V7 全部变为 accepted，没有填充或删除任务。
- `rejects.csv`：本发布四库均为 0 行（表头为空集）。

### 2.2 有效性掩码 `validity_mask.npy`（uint8 逐 bin，V70-MASK-1.0）

| 位 | 含义 | 本发布统计 |
|---:|---|---|
| 1 | 20–2500 Hz 确定性模态带（621/4996 bin） | 12.43% bin |
| 2 | 2500–10000 Hz 平滑统计延拓（1875/4996 bin，未验证） | 37.53% bin |
| 4 | >10000 Hz 未解析（2500/4996 bin） | 50.04% bin |
| 8 | 边界层/分离筛查不在附着 ZPG 适用域（存在非 ZPG regime） | 100% 运行置位 |
| 16 | 确定性宽带来自自适应网格插值（非 4 Hz 直接解） | 100% 运行置位 |
| 32 | 模型形式/闭合未验证（所有候选恒置；mean-flow fallback/stall 另强调） | 100% 运行置位 |
| 64 | 源/腔能量筛查通过 | 100% 运行置位 |
| 128 | V7 扇区局部流/regime 路由/相干源组装已启用 | 100% 运行置位 |

所有 6270 accepted 的 `bl_regime_dominant=separated_unresolved`、`source_goody_domain_fraction=0`、`source_separated_fraction=1`。即 bit8 在 V7 中**所有运行**置位（不是 V6 的"多数"），TE 宽带为分离代理而非 Goody。

---

## 3. 实际生成结果（目标 6270；accepted 6270 + rejected 0）

| 库 | 目标任务 | accepted | rejected | 接受率 | fallback | stall-cell | OASPL_dBA 中位 | 确定性 dBA 中位 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `v70_main` | 3510 (117×30) | **3510** | **0** | 100% | 49 (1.40%) | 195 (5.56%) | 56.58 | 54.92 |
| `v70_unit` | 2430 (27×3×30) | **2430** | **0** | 100% | 34 (1.40%) | 103 (4.24%) | 56.37 | 54.72 |
| `v70_repeat` | 270 (9×6×5) | **270** | **0** | 100% | 17 (6.30%) | 10 (3.70%) | 59.28 | 57.47 |
| `v70_unseen` | 60 (2×30) | **60** | **0** | 100% | 1 (1.67%) | 1 (1.67%) | 56.90 | 54.95 |
| **合计** | **6270** | **6270** | **0** | **100%** | **101** | **309** | — | — |

- **V6 拒绝恢复**：V6 的 172 个 `wake deficit outside model range` 拒绝（main 142、unit 30）在 V7 用动量守恒附着高斯尾迹后全部通过真实求解变为 accepted，无填充/删除/重复。`audit/v6_v7_parent_status_crosstab.csv`：main 3368+142→3510、unit 2400+30→2430、repeat 270→270、unseen 60→60。
- **收集器状态**：fallback 与 stall-cell 显式写入 `collector_mode`、诊断与掩码 bit32；不静默混入。`v70_repeat`/`v70_unseen` 比例基于小样本（270/60），不可过度解读。
- **能量账本**：全部 6270 accepted 的 `energy_det_bb_status=PASS_BALANCE_AND_PASSIVE_BOUNDS`；`energy_tone_status=INPUT_POWER_ACCOUNTED_RADIATION_UNKNOWN`；`energy_mech_status=INPUT_POWER_ACCOUNTED_AVAILABLE_WORK_UNKNOWN`；`energy_hf_status=UNKNOWN_HF`；`energy_full_status=INCOMPLETE_UNKNOWN_HF_TONE_RADIATION`。宽带确定性 20–2500 Hz 账本积分最大相对残差 6.4e-16；输入/可用轴功比中位 ~4.0e-6；主库输入功率中位 2.20e-4 W（范围 4.5e-7–8.4e-3 W），总辐射中位 1.09e-6 W、腔体耗散 1.93e-4 W、板结构耗散 1.00e-6 W、风道耗散余额 1.62e-5 W；全部满足被动界限。**该 PASS 只覆盖宽带确定性账本，不代表纯音辐射、机械可用功或高频统计能量已知。**
- **尾迹**：全部 `wake_model=momentum_gaussian_v2`、`wake_branch_feasible=true`，动量残差最大 4.2e-16；`wake_deficit_ratio` 中位 main 0.213、unit 0.219、repeat 0.210、unseen 0.198。
- **扇区局部流**：`sector_flow_cv` 中位 main 0.164、unit 0.153、repeat 0.113、unseen 0.104。
- **A 计权观测能量比例**（main，p05/中位/p95）：确定性 20–2500 Hz [0.487, 0.712, 0.835]；统计延拓 2.5–10 kHz [0.156, 0.274, 0.485]；>10 kHz [0.0075, 0.0137, 0.0281]。逐库完整数值见 `v7_library_summary.json`。
- **重复性/样件差异**：repeat 单元内 OASPL_dBA SD 中位 0.107 dB（54 格，范围 0.010–0.475）；unit 同设计×工况跨样件 SD 中位 0.272 dB（810 格；范围 0.063–0.718，最大 3.05）。
- **跨库重叠警示**：assembly hash 重叠 main↔unit 27、main↔repeat 9、unit↔repeat 3，其余 0。同一 nominal 设计跨库共享 assembly hash；**下游切分必须按设计/叶轮/基座/工况分组，禁止按行随机切分**。A/B（`v70_unseen`）不参与拟合/阈值/标准化。
- **观测 vs 物理期望（20–2500 Hz bin 积分）**：`runs.csv` 与期望谱重构误差最大 5e-5 dB；源分类功率和 vs 总源功率相对误差 ≤2.2e-7；数据审计 `status=PASS`、0 error / 0 warning。

---

## 4. 模型修正要点（V7 相对冻结 V6 的实质差异）

1. **P0-01 复 CSD 共轭**：`S_pp = H^T S_qq H*`（RMS 相量/单边 PSD），修正 V6 的 `H^H S H`；legacy 仅保留于 `legacy_v60_csd=True` 消融。rank-one 反例 corrected=0 vs legacy=4；随机复 Hermitian 相对差 0.503。**当前布局所有 patch 共享相同流向 x，S_qq 实对称，因此 corrected 与 legacy 在本发布数据上数值相同（消融 0 dB）；只有弦向分离 patch 的复对流相位才会激活差异。**
2. **P0-02 动量守恒附着高斯尾迹**：`theta_w=2*theta_te`、`w0=4*theta_te`、`nu_eff=nu+0.01*Ue*delta`；不可行分支抛错不裁剪；真实状态动量残差 2.3e-16；V6 的 172 个拒绝全部恢复。
3. **P0-03 BL regime 路由**：仅 `turbulent_zpg` 用 Goody；APG 用带 tag 的 Goody shape；分离/未解用带 `unvalidated` 标签的 `pressure_shape` 代理并置 bit8。**当前 V5.1 径向条带判据下全部任务为 `separated_unresolved`，Goody 不可达（`goody_domain_fraction=0`）**；Goody 与分离代理两个未标定情景的 TE 源功率差约 48 dB，而总 OASPL 差约 0.02 dB。
4. **P0-04 显式能量账本**：`source_budget.h5` 记录源功率、轴功/电输入、腔体/板/风道耗散、逐级 `PASS/UNKNOWN/FAIL`；宽带 20–2500 Hz 平衡与被动界限 PASS，纯音辐射、机械可用功、HF 保持 UNKNOWN，全谱 `INCOMPLETE_UNKNOWN_HF_TONE_RADIATION`。
5. **P1-01 几何合同**：`geometry_v70/platform_graph.json` 含 3 节点/4 端口/2 边（schema PASS，标注 `SCHEMA_PASS_NOT_GEOMETRIC_VALIDATION`）；全部对象 `reference_prior`；CAD 仅有固体结构（`geometry_structure/`），**未提取闭合空气域**，`geometry_evidence=reference_prior_no_cad_fluid_domain`、`cad_fluid_domain=unresolved`。
6. **P1-02/P1-03 源与传递**：12 扇区周向局部流（扇区均衡/fallback 显式标记）；相干有限面积 patch 力 CSD 与有限面积偶极投影；短偶极间距单调收敛（d=1 mm 误差 1.03e-3，d=0.25 mm 6.4e-5）；patch 加密不变性 7.2e-16。
7. **P1-04 高频筛查**：SEA 互易性检查与模态重叠数筛查（M(3150)=24.6）仅作为范围声明；2.5–10 kHz 仍为未验证统计延拓，不声称确定性解。
8. **P2-02 收敛审计**：新增 24 任务分层审计与逐频带 CSV；结果见第 5 节，**未通过全部容差，数据 claims 明确写 `modal_truncation_convergence_verified=false`**。
9. **P2-03 测量与不确定性**：虚拟时域 rpm/phase/broadband 独立随机子流（纯音叠加不改变 rpm 轨迹，波形差 2.8e-17）；三层测量谱（物理期望/虚拟无背景/虚拟全仪器）；`uncertainty.csv` 列出 `V70-M-*` 模型形式情景；外部验证状态 `not_externally_validated`。
10. **P0-05 公平 ML 基线**：`tools/benchmark_v70_grouped.py`、`analysis/pca_oracle_v70.py`、`analysis/summarize_mlp_v70.py`；仅诊断，不用于调物理闭合。

**明确未实施/未解决的审查项**：静态/Ewald 奇异性扣除（P2-02 慢收敛根因）；CAD 流体域提取/除特征/3D 弯管/真实面板（P1-01）；Goody 在当前数据集实际进域（P0-03 路由完成但数据判据全分离）；P1-06 风门/换热器/平均流声传播、P2-01 多板/安装电机/漏声的多数内容；固定 RPM 重解 Q、固定局部流场消融控制；纯音/机械/HF 能量闭合。详见 `CHANGELOG_V70.md`。

---

## 5. 验证/审计摘要（zip 内 `audit/` 同份）

| 项目 | 结果 | 文件 |
|---|---|---|
| 数值/解析自检 | **73/73 通过**（59 V6 + 14 V7） | `audit/physics_verify.json` |
| 收敛详细 + 24 任务分层 | 详细通过；分层 **`all_passed=false`**：网格 24/24、腔体 16/24、风道 23/24 | `audit/convergence.json`、`audit/convergence_stratified*.csv/json` |
| 数据集审计 | **PASS，0 error / 0 warning** | `audit/dataset_audit.json` |
| 检测器（V7 配对无气动控制谱 fold 阈值） | 主阈值 3.0103 dB（下限）；test 控制 FP 0.0%；观测检出 66.7%；注入 0 dB 50.3%、6/12/20 dB 100% | `audit/detector/` |
| 配对机制消融 + 速度扫频 | 330 任务 328 accepted + 2 rejected；11 变体 | `audit/paired_ablation/` |
| P0 复核 | 所有 P0 检查通过，含诚实边界声明 | `audit/p0_recheck.json` |
| V6→V7 配对差异 | 6098 对 accepted-in-both | `audit/v6_v7_paired_*.csv/json` |
| 测量层/不确定性/外部 | 单代表工况三层谱 + 不确定分层 + 外部声明 | `audit/measurement_layers.json`、`audit/uncertainty_external_report.{json,md}` |
| 公平 ML/PCA-oracle（非门槛） | 固定协议 3 seeds；line 与部分分组为 pilot | `audit/mlp/` |
| 测试 | `pytest src\v70\tests -q` → **15 passed** | 代码仓库 |

### 5.1 收敛关键数值（P2-02；必须与限定一起引用）

**详细代表 I13_B5/C2（seed 2026）**
- 自适应网格（287 点：20–400 Hz 4 Hz + 400–2500 Hz 1/72 倍频程）vs 完整 4 Hz 直接求解（621 点）：总级差 **0.0019 dB**，26 IEC 频带最大差 **0.016 dB**，主峰位置误差 **0 Hz**（top-10 次级峰匹配 4 Hz，仅诊断）。
- 腔体 margin 3.6（2755 模态）vs 4.32（4664 模态）：总级差 **0.091 dB**，200–2500 Hz 核心带最大差 **0.257 dB**；全 26 带最大差 3.209 dB 位于 25–160 Hz 近底噪带（绝对能量可忽略，单独报告）。
- 风道 margin 1.2（71/86 模态）vs 1.5（98/120 模态）：总级差 **0.0010 dB**，核心带最大差 **0.305 dB**。
- 偶极 d=4→0.25 mm 单调收敛，d=1 mm 误差 0.00103；Corcos 解析单区间误差 2.5e-16，CSD Hermitian/PSD 通过。

**24 任务分层审计**（12 设计 × 2 工况；gap 0.04/0.06/0.08、beta 150/157/164、b2 60/65/70、evap 35/47.5/60 各 4 次；5 个工况模式组；blower 1/2/4/5/7/8；含 1 个 mean-flow fallback；最低 32.5 dBA；24/24 accepted）
- 宽带频率网格：**24/24 通过**；总级最大差 0.0022 dB、IEC26 最大带差 0.058 dB、主峰误差最大 4 Hz（1 bin）。top-10 次级峰匹配误差最大 160 Hz（仅诊断；自适应网格在 >400 Hz 间距 9–24 Hz，会漏窄次级峰，不用于通过判据）。
- 腔体模态截断（3.6 vs 4.32）：**16/24 通过**；最大总级差 0.459 dB、最大核心带差 1.019 dB（I05_B1/C6）。8 个失败任务：I05_B1/C6、I06_B5/C23、I06_B5/C20、I10_B2/C5、I10_B2/C2、I01_B8/C30、I08_B7/C13、I08_B9/C18。
- 风道截断（1.2 vs 1.5）：**23/24 通过**；唯一失败 I05_B1/C1（核心带差 0.654 dB，总级差 0.024 dB）。
- **三域三项容差全部通过的标称带：500、630、800、1000、1250、1600、2000 Hz（7 个）**；200/250/315/400/2500 Hz 有任务超 0.5 dB；25–160 Hz 近底噪带腔体差 1.4–6.5 dB。
- **诊断**：慢收敛来自边界/自阻抗块（Gpp 的 in-in/out-out/panel-panel 对角块虚部随截断 3.6→8.0 从 2.28e5 增到 2.92e5，不收敛；交叉块 in-out、in/out-panel 稳定）。根因是截断 Neumann 矩形腔模态 Green 函数在壁面/自源处的 1/r 奇异性的已知慢收敛；静态/Ewald 奇异性扣除是识别出的修复路线，**V7 未实施**。
- **诚实声明**：`convergence.json` 的 `detailed_all_passed=true`、`stratified.all_passed=false`、`all_passed=false`；`metadata.json`/`manifest.json` 的 `claims.modal_truncation_convergence_verified=false` 及 `deterministic_modal_claim_caveat` 明确说明 ≤2.5 kHz 为候选降阶结果，不是全局收敛认证解。未通过调低容差或删任务伪造通过。

### 5.2 V6 → V7 配对差异（`audit/v6_v7_paired_summary.json`；6098 对 accepted-in-both，V7−V6）

| 指标 | n | 中位 | 均值 | IQR | p05 | p95 | max abs |
|---|---:|---:|---:|---:|---:|---:|---:|
| ΔOASPL_dBA | 6098 | −0.110 | −0.138 | 0.517 | −1.093 | +0.832 | 5.17 |
| ΔOASPL_deterministic_dBA | 6098 | −0.014 | +0.081 | 0.214 | −0.304 | +0.939 | 3.36 |
| ΔOASPL_dB | 6098 | +0.178 | +0.202 | 0.248 | −0.180 | +0.702 | 3.19 |
| ΔBPF_W1_dB | 6098 | −0.703 | −0.348 | 4.847 | −5.934 | +5.809 | 12.02 |
| ΔBPF_prominence_dB | 6098 | −0.770 | −0.403 | 5.687 | −7.562 | +6.701 | 12.13 |

中位变化小，但 BPF 相关 IQR/极值达 ±6–12 dB：V7 不是 V6 的"数值修正版"，单机制闭合变化对窄带/纯音局部影响显著。拒绝分母见 `v6_v7_parent_status_crosstab.csv`。

### 5.3 配对机制消融（`audit/paired_ablation/paired_summary.csv`）

5 设计 × 6 工况 × 11 变体 = 330 任务；**328 accepted + 2 rejected**（`v7_legacy_wake` I06_B2/C5、C6 的旧尾迹保护，保留在分母）。以下为相对 `v7_full` 的中位差：

| 变体 | 有效配对 n | ΔOASPL dBA | Δ确定性 dBA | Δ宽带确定性 dBA | ΔBPF W1 dB | Δ净纯音 dB | ΔBPF 相位 rad | Δ源总功率 dB | ΔTE 源 dB |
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

- `v7_legacy_csd` 全 0 与当前 S 实对称一致；`v7_source_centroid`（质心相干近似）使 TE 源 +8.7 dB、OASPL +4.2 dB，说明有限面积相干积分是实质模型项。
- `v7_goody_unrouted` 使 TE 源 −47.7 dB、源总功率 −10.0 dB，但总 OASPL 仅 −0.02 dB：绝对 TE 源强在 Goody/分离代理间不可辨识，麦克风总级由风道/内部源/纯音主导；不能将 `v7_full` 的绝对 TE 源强当作真实值。
- 速度扫频（I13_B2，4–13.5 V × 24 点）24/24 accepted；rpm 1083.8–3039.0，BPF 686.4–1924.7 Hz；非单调步数 0（全部保留不筛）。
- 边界：仅 5 设计 × 6 工况；不是全库分解；固定局部流动、固定 RPM 重解 Q 控制未独立求解。

### 5.4 检测器（`audit/detector/`；合成自洽性诊断，非硬件检测器验证）

- 方法：BPF1 局部 5-bin 局部超出（±1X/±2X 排除）；阈值 = max(10log10 2, 训练折配对无气动纯音控制谱 99 分位)；W1 为 BPF ±1.5% 总能量；控制谱与观测谱共享随机实现，仅移除气动纯音。
- 主折（design_split，train 2340 → test 780）：阈值 3.0103 dB（触发下限）；测试控制 FP **0.0%**；观测检出率 **66.7%**（V6 为 76.1%）；训练控制 P99 1.99 dB；val/test/train 观测检出 70.3%/66.7%/67.9%。
- 合成注入：0 dB SNR 命中 **50.3%**（392/780）；6/12/20 dB 均 **100%**。
- 全部 28 折：阈值均为 3.0103 dB；测试控制 FP 0–0.74%；观测检出率 25.6–91.1%。A/B/unseen 不用于拟合阈值。

### 5.5 公平 ML 基线 / PCA-oracle（`audit/mlp/`；仅诊断，不用于调物理）

**固定协议 3 seeds，测试 MAE（dB）**

| 任务/目标 | Ridge | MLP | RF | ExtraTrees | PCA-Ridge | PCA-MLP |
|---|---:|---:|---:|---:|---:|---:|
| T2 det_level | 2.363 | 0.428 | 0.299 | 0.280 | — | — |
| T1 det_level | 0.609 | 0.361 | 0.274 | 0.235 | — | — |
| T2 full_level | 2.411 | 0.437 | 0.315 | 0.284 | — | — |
| T1 full_level | 0.696 | 0.395 | 0.321 | 0.240 | — | — |
| T2 bands_det (20 带) | 2.291 | 0.681 | 0.575 | 0.685 | 2.292 | 0.799 |
| T1 bands_det (20 带) | 1.019 | 0.668 | 0.589 | 0.555 | 1.022 | 0.782 |
| T2 line (621 bin) 1-seed pilot | 2.597 | 0.649 | — | — | 2.598 | 0.840 |
| T1 line (621 bin) 1-seed pilot | 1.193 | 0.599 | — | — | 1.194 | 0.721 |

- T1 = 结构 + 工况 + 可观测工作点（19 维）；T2 = 仅结构 + 工况指令（11 维），不含任何真实/虚拟 rpm/Q/压力/局部 BL/潜变量。
- 20 带确定性目标 `r_eff≈1.23`，8 个 PCA 分量解释 99.1% 方差；PCA oracle MAE K=8: 0.568 dB、K=16: 0.099 dB、K=32: 0.000 dB（低秩恢复，不代表物理易预测）。
- 621 bin 线谱 `r_eff≈1.25`；MLP pilot 总 MAE 0.60–0.65 dB，但 tone-window MAE 2.67–3.35 dB、W1 条件 MAE 5.3–5.6 dB、峰位 1-bin 命中仅 4–6% → 逐 bin 平均误差低不等于纯音峰值预测好。
- 分组 pilot（1 seed，T2 det_level）：fixed 0.428/0.299/0.280（MLP/RF/Extra）；base 0.442/0.261/0.257；impeller 0.712/0.565/0.428；condition 1.783/1.596/1.627（条件组外推最难）。
- 结论：公平基线显示 V6 曾报的 MLP-M 2.2 dB 是探针缺陷（无 y 缩放/欠训练）；V7 非线性模型在分布内约 0.24–0.44 dB，合成标签高度低秩。ML 指标仅用于论文基线/难度讨论，不能作为外部预测能力证据。未完成全策略×3 seeds 的 621 维 RF/Extra 全量、更多树/核/GP 模型。

### 5.6 测量层、不确定性与外部验证（`audit/measurement_layers.json`、`audit/uncertainty_external_report.md`）

**单代表 I13_B5/C2（seed 2026）三层谱**

| 层 | OASPL dB | OASPL dBA | 确定性 20–2500 dB | 确定性 dBA |
|---|---:|---:|---:|---:|
| physical_expected（解析物理期望） | 44.666 | 40.391 | 44.295 | 39.350 |
| virtual_no_background（V51 仪器响应，背景/自噪声置零） | 50.590 | 46.688 | 50.149 | 45.456 |
| virtual_full_instrument（加 V51 校准背景/自噪声） | 50.613 | 46.693 | 50.172 | 45.457 |
| virtual_full_instrument_no_aero_control（配对无气动控制） | 50.785 | 46.720 | 50.359 | 45.511 |

- 确定性带：无背景 − 物理期望 = **+5.854 dB**（Welch/仪器响应/确定性纯音叠加层的"观测谱 ≠ 物理期望谱"）；全仪器 − 无背景 = **+0.022 dB**（该中高挡工况背景几乎不抬高总级）。`spectra_observed_dB.npy` 是虚拟 Welch 观测谱，不是物理期望本身，也不是硬件实测。
- 不确定性分层：`uncertainty.csv` 区分样件/装配层、会话/重复层、模型形式情景（`V70-M-*`），不强行合并成独立高斯；repeat SD 中位 0.107 dB、unit 条件 SD 中位 0.272 dB。
- 外部验证：`not_externally_validated`；无自有实验/CFD/FEA 锚点；仅可对公开文献做无量纲 φ/ψ/BPF 趋势定性比较，不点对点拟合。操作包线（趋势比较用）见 `uncertainty_external_report.md`（main φ 0.118–0.253、ψ 0.732–1.894、rpm_true 1067–3716 等）。

---

## 6. 使用示例

```python
import json, h5py, numpy as np, pandas as pd

root = "v70.0_candidate"
lib = f"{root}/v70_main"
runs = pd.read_csv(f"{lib}/runs.csv")
ref = pd.read_csv(f"{lib}/runs_reference.csv")     # 仅审计/监督参考，不可作 T2 输入
f = np.load(f"{lib}/freq_Hz.npy")                   # (4996,) 20–20000 Hz, 4 Hz
Lobs = np.load(f"{lib}/spectra_observed_dB.npy")    # (n,4996) float32 虚拟 Welch 观测 dB re 20 µPa/bin
mask = np.load(f"{lib}/validity_mask.npy")          # (n,4996) uint8, V70-MASK-1.0
fdet = f <= 2500.0
oaspl_det = 10*np.log10(np.sum(10**(Lobs[:, fdet]/10), axis=1))  # ≈ runs.OASPL_deterministic_dB

with h5py.File(f"{lib}/expected_psd_Pa2_Hz.h5", "r") as h:
    P_psd = h["physical_expected_psd_Pa2_Hz"][:]     # 物理期望 PSD [Pa²/Hz]
with h5py.File(f"{lib}/source_budget.h5", "r") as h:
    # 键/组见文件属性与 audit/ 说明；逐级 status 为 PASS/UNKNOWN/FAIL
    pass
tones = pd.read_parquet(f"{lib}/tone_table.parquet") # 复 RMS 纯音/阶次/路径/有效性
parent = pd.read_csv(f"{lib}/parent_task_map_v6.csv") # V7 ↔ V6 同父任务配对
```

- **输入特征**：`designs.csv` 结构参数 + `runs.csv` 工况设定；T1 可加可观测工作点列，T2 仅结构/指令。
- **预测标签**：`OASPL_dB/A`、`OASPL_deterministic_*`、`TO_IEC_*`、`BPF_W1_dB`、`BPF_tone_SPL_dB`、观测谱；W1/净纯音/局部超出是三个不同口径，不可混用。
- **不要作为输入**：`runs_reference.csv`、`parent_task_map_v6.csv` 中的 V6 状态、期望 PSD/bin 真值、`tone_table` 内部复声压/相位、`source_budget`、局部流场/潜变量。评估用 `parent_task_map_v6.csv` 仅作配对键，不作特征。
- **频带使用**：>2500 Hz 不得当作确定性模态解；2.5–10 kHz 仅平滑统计延拓；>10 kHz unresolved（bit4）。确定性带 ≤2.5 kHz 也是未全局收敛认证的候选 ROM；若报告频带/窄带绝对值，建议仅用 500–2000 Hz（7 个标称带）或更保守的 1000–1600 Hz 核心带，并说明不覆盖未抽样设计/工况、非外部精度认证。
- **分组切分**：按设计/叶轮/基座/工况分组，禁止随机按行；`v70_unseen`（A/B）不参与拟合/阈值/标准化。

```powershell
# 校验下载资产
Get-FileHash dataset_v70_candidate_v1.zip -Algorithm SHA256
# 期望 bd3a0925d8ffef88d7654d02f4df1668a4c6fbb74575d5287aba4a93bac5771a
# 字节数 433348279
```

---

## 7. 限制（必须随数据保留）

1. **无外部锚点/未标定**：无真实台架/整车/CFD/FEA 数据；Goody/Corcos、前缘 gust、舌部分离、滤芯/蒸发器/暖风/风门局部压力代理、板阻尼/安装、泄漏/结构辐射等绝对水平不可辨识；仅适合方法学、相对敏感性与迁移研究，不宣称"已验证"或"高保真"。
2. **确定性模态频带未全局收敛认证**：24 任务分层中腔体 16/24、风道 23/24 通过；8 个腔体失败、1 个风道失败任务公开列出；慢收敛根因（截断 Neumann 盒 Green 函数边界/自阻抗块 1/r 奇异性）的静态/Ewald 扣除**未实现**。仅 500–2000 Hz 七带三项全通过；25–160 Hz 近底噪带腔体相对灵敏度高（1.4–6.5 dB），绝对能量极低。`claims.modal_truncation_convergence_verified=false`。
3. **Goody 路由实施但数据不进域**：全部 6270 accepted 为 `separated_unresolved`，`goody_domain_fraction=0`；TE 宽带是带 `unvalidated` 标签的分离代理，不是已验证 Goody；绝对 TE 源强在 Goody/分离代理间差 ~48 dB（源功率），但总 OASPL 仅差 ~0.02 dB，表明总声级对 TE 源不敏感且绝对 TE 源不可辨识。
4. **CSD 修正当前影响为 0 dB**：共轭错误已修（reversal 测试通过），但当前所有宽带 patch 同 x、S 实对称，S^T=S，故本发布数据上 corrected=legacy。不能据此声称"CSD 修正改变了 V7 数据"；它在弦向分离 patch 布局下才产生差异。
5. **几何只是先验**：1.5:1 矩形腔/风道、0.5 m/30° 单障板测点、3×3 等效简支板、源 patch 支撑、1 mm 偶极、分支长度比例均非实测 CAD；CAD 仅有固体模型，未提取闭合空气域；`cad_fluid_domain=unresolved`。
6. **高频/能量**：宽带确定性账本 PASS 仅覆盖 20–2500 Hz 宽带平衡与被动界限；纯音辐射（`INPUT_POWER_ACCOUNTED_RADIATION_UNKNOWN`）、机械可用功（`...AVAILABLE_WORK_UNKNOWN`）、高频统计能量（`UNKNOWN_HF`）未知，全谱 `INCOMPLETE_UNKNOWN_HF_TONE_RADIATION`。2.5–10 kHz 为平滑统计延拓（无确定性相消/峰），>10 kHz 未解析。
7. **集流器/流场**：12 扇区闭包固定，未做 12→24→48 扇区加密；mean-flow fallback（101 条）与 stall-cell（309 条）显式标记但不等于三维非定常流场解。
8. **配对消融范围有限**：仅 5 设计 × 6 工况 × 11 变体，2 个 `v7_legacy_wake` 任务拒绝保留在分母；不是全库方差分解；固定 RPM 重解 Q、固定局部流场控制、多板/漏声/平均流声传播/风门/换热器详细模型未独立实施。
9. **ML 仅诊断**：公平基线在合成分布内拟合容易且标签低秩；line 与分组实验为 pilot（1 seed）；ML 未用于、也不得用于调物理系数或选择物理情景。
10. **随机层级先验**：参数/公差/装配/测量登记复用 V5.1，未用新实测校准；repeat/unit 变异仅反映模型内先验，不是实验重复性。
11. **跨库 assembly hash 重叠**：main↔unit 27、main↔repeat 9、unit↔repeat 3；不可按行随机切分；A/B 仅未见设计诊断，不是独立平台外部验证。

完整逐任务修改/公式/字段/实跑数值见 `CHANGELOG_V70.md`、`docs/27_v60_review_and_v70_implementation.md`、`src/v70/README.md` 及 zip 内 `v70.0_candidate/manifest.json`、`audit/`。

---

## 8. 复现

```powershell
python -m src.v70.dataset.study all --workers 60        # 约 20+ min，四库 6270 目标任务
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

环境：Windows，Python 3.14.5，NumPy 2.5.5，SciPy 1.18.1，pandas 3.1.2，scikit-learn 1.9.1，h5py 3.16.0，pyarrow 26.0.1；96 逻辑处理器（60 worker 生成；`OMP/OPENBLAS/MKL_NUM_THREADS=1`）。V6/V5.1 冻结源码、数据与发布 zip 未改动。

---

**引用：** 若使用本数据，请引用仓库 `YHLIU72/noise-datasates` 的 `dataset-v7.0-candidate` Release（V7 代码提交 `06093e7`，父版本 V6.0 `dataset-v6.0-candidate`），并保留 `data_origin=physics_hybrid_synthetic`、`fidelity=L_rom_candidate`、`calibration_status=uncalibrated_closure_priors`、`external_validation_status=not_externally_validated` 标签与上述全部限制说明。仓库尚未指定软件或数据再分发许可。
