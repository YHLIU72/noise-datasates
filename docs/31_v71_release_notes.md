# Dataset v7.1-candidate · V7.1 static/Ewald 收敛修正耦合降阶候选噪声数据（未外部验证）

- Release tag：`dataset-v7.1-candidate`
- 数据版本：`7.1-candidate`（release_id `v71.0_candidate`；schema `v71-candidate-1.0`）
- 生成日期：2026-12-19
- 数据生成与代码提交：`865d236`（`Add V7.1 static/Ewald cavity Green fix and T2 nominal-voltage audit`）
- 父版本：V7.0（`dataset-v7.0-candidate`，生成代码 `06093e7`，发布说明提交 `91b547d`）；V6.0 为祖先（`dataset-v6.0-candidate`，`1962a08`）
- `data_origin`：`physics_hybrid_synthetic`
- `physical_model_version`：`V7.1`
- `fidelity`：`L_rom_candidate`
- `solver_status`：`coupled_reduced_order_closure_v71`
- `calibration_status`：`uncalibrated_closure_priors`
- `external_validation_status`：`not_externally_validated`
- `cavity_green_version`：`v71-static-ewald-1.0`

> **数据性质：V7.1 候选数据集（candidate only），替代并取代原 `dataset-v7.0-candidate` 的 GitHub 数据上传。不是实测、不是 CFD/FEA、不是录音，未做外部实验/CFD/FEA 验证，绝对声级未标定。**
> V7.1 相对 V7.0 修正了 V7.0 剩余的 P2-02 数值缺陷：在腔体模态 Green 函数中实现 static/Ewald 奇异项扣除，并修正本征函数归一化与端口/面板/声源模态投影。**V7.1 的 24 任务分层模态截断收敛全部通过（24/24 任务；25–2500 Hz 全部 21 个标称带三域全通过）**，`manifest.json`/`metadata.json` 的 `modal_truncation_convergence_verified=true`。该通过是候选降阶模型的**数值自洽性**，不是外部精度认证或硬件验证。
> V7.1 同时修正了命令行控制电压泄漏：`runs.csv::V_supply_command_V` 现在严格等于 V51 名义 `V_set`（按 3 位小数），不再包含每次仿真的隐藏电压波动；隐藏的 `V_supply_jitter_V` 与 `V_supply_actual_V` 仅保留在 `runs_reference.csv` 中。2.5–10 kHz 仍为未验证的平滑统计延拓，>10 kHz 未解析；Goody 分支仍不被当前数据触发；CAD 流体域仍未提取。

---

## 1. 资产

| 文件 | 大小 | SHA256 |
|---|---:|---|
| `dataset_v71_candidate_v1.zip` | 435,824,599 B（约 415.6 MiB；解压后 582,653,882 B） | `c095b5efda8e0e24323aaf8906c4221ce09a468237135b4acead4702592a2ac2` |
| `checksums_v71_release.txt` | 108 B | 上述 zip 的 SHA256/字节数清单 |

zip 内顶层目录为 `v71.0_candidate/`，共 **182 个文件**（无目录条目，全部 `ZIP_DEFLATED`）；`zipfile.testzip()` 校验通过。`v71.0_candidate/checksums_sha256.txt` 列出 **181 个文件**（manifest、审计、几何与四库数据；不含该清单自身），已逐一重算校验 181/181 通过，0 不匹配。

原 `dataset-v7.0-candidate` 的 GitHub Release 及其资产（`dataset_v70_candidate_v1.zip`、`checksums_v70_release.txt`）已按“替换 V7.0 上传”的要求从 GitHub Release 移除；V7.0 代码、审计与说明仍保留在仓库历史（`src/v70/`、`results/v70_audit/`、`docs/27`、`docs/28`、`CHANGELOG_V70.md`）。V7.0 数据中旧 `V_supply_command_V` 仍含 jitter，若从历史/本地副本使用旧数据做 T2，必须按 `docs/30_v70_t2_nominal_voltage_audit.md` 的名义电压方法处理。

---

## 2. 目录与文件

```text
v71.0_candidate/
    manifest.json                       # release_id/父版本/模型/fidelity/版本/哈希/库校验和/claims
    checksums_sha256.txt                # 181 个数据/审计/几何/manifest 文件 SHA256（181/181 校验通过）
    geometry/                           # platform.json、layout_hypothesis.json、graph_hashes.csv、example_geometry_graph_v71_*.json
    geometry_v70/                       # 与 V7.0 相同的参考先验几何合同（platform_graph.json、parameters.csv、sources.csv、validation.json、README.md；共享未改动）
    audit/                              # V7.1 审计输出（与仓库 results/v71_audit/ 同份；56 个文件）
    v71_main/                           # 117 设计 × 30 工况 × 1 样件 = 3510 accepted
    v71_unit/                           # 27 配置 × 3 物理样件 × 30 工况 = 2430 accepted
    v71_repeat/                         # 9 配置 × 6 工况 × 5 重复 = 270 accepted（54 单元均满 5 条）
    v71_unseen/                         # HVAC-NEW-A/B × 30 工况 = 60 accepted
        designs.csv, runs.csv, runs_reference.csv, rejects.csv
        parent_task_map_v6.csv          # V7.1 任务 → V6 父任务映射与 V6 accepted/rejected 状态
        split.json, parts.csv, assemblies.csv, sessions.csv, uncertainty.csv
        design_summary.csv, case_manifest.jsonl
        metadata.json, run_config.json, run.log
        freq_Hz.npy, freq_calc_Hz.npy
        spectra_observed_dB.npy         # 虚拟时域 Welch 观测 bin 级 (n,4996) float32；不是硬件实测
        spectra_control_no_aero_dB.npy  # 配对无气动纯音控制谱
        expected_psd_Pa2_Hz.h5          # 物理平稳宽带期望 PSD [Pa²/Hz]
        expected_bin_Pa2.h5             # 物理期望 bin 功率（宽带 + 纯音 Hann 泄漏）[Pa²/bin]
        tone_table.parquet              # 复 RMS 纯音/阶次/替换路径/有效性
        source_budget.h5                # 源功率/轴功/能量账本/逐级 status/粗源谱
        validity_mask.npy               # uint8 逐 bin 位掩码（V70-MASK-1.0，bit 定义与 V7.0 相同）
        diagnostics.parquet             # 工作点/声学/能流/条件数/扇区 regime/fallback 诊断
        geometry/graph_hashes.csv, geometry/platform.json, geometry/example_geometry_graph.json
```

### 2.1 主键与字段隔离

- 主键：`design_id, cond_id, unit_id, replicate_id, assembly_hash, session_key, run_id`。
- `runs.csv`：可观测量与标签，不含隐藏真值/潜变量。**`V_supply_command_V` 为公开名义 V51 控制电压（按 `cond_id` 映射 `V_set`，3 位小数）；`V_motor_meas_V` 等仍为带测量噪声的可观测量。**
- `runs_reference.csv`：参考/评估真值（真实工作点、`V_set_command_V`、`V_supply_jitter_V`、`V_supply_actual_V`、源/腔功率、扇区局部流、regime 路由、隐状态等），**不得作为 T2 输入**。
- `parent_task_map_v6.csv`：与 V6 相同 `parent_task_key` 的逐任务映射；V6 的 172 个拒绝在 V7.1 全部为 accepted，无填充/删除。
- `rejects.csv`：四库均为 0 行。

### 2.2 有效性掩码 `validity_mask.npy`（uint8 逐 bin，V70-MASK-1.0）

位定义与 V7.0 完全一致，未重定义：

| 位 | 含义 | V7.1 本发布统计 |
|---:|---|---|
| 1 | 20–2500 Hz 确定性模态带（621/4996 bin） | 12.43% bin |
| 2 | 2500–10000 Hz 平滑统计延拓（1875/4996 bin，未验证） | 37.53% bin |
| 4 | >10000 Hz 未解析（2500/4996 bin） | 50.04% bin |
| 8 | 边界层/分离筛查不在附着 ZPG 适用域（存在非 ZPG regime） | 100% 运行置位 |
| 16 | 确定性宽带来自自适应网格插值 | 100% 运行置位 |
| 32 | 模型形式/闭合未验证（所有候选恒置） | 100% 运行置位 |
| 64 | 源/腔能量筛查通过 | 100% 运行置位 |
| 128 | V7 扇区局部流/regime 路由/相干源组装已启用 | 100% 运行置位 |

全部 6270 accepted 的 `bl_regime_dominant=separated_unresolved`、`source_goody_domain_fraction=0`、`source_separated_fraction=1`：Goody 分支保留但当前数据不进入域，TE 宽带是带 `unvalidated` 标签的分离代理。该限制未因 V7.1 修复而改变。

---

## 3. 实际生成结果（目标 6270；accepted 6270 + rejected 0）

| 库 | 目标任务 | accepted | rejected | fallback | stall-cell | OASPL_dBA 中位 | 确定性 dBA 中位 |
|---|---:|---:|---:|---:|---:|---:|---:|
| `v71_main` | 3510 (117×30) | **3510** | **0** | 49 (1.40%) | 195 (5.56%) | 54.61 | 53.85 |
| `v71_unit` | 2430 (27×3×30) | **2430** | **0** | 34 (1.40%) | 103 (4.24%) | 54.49 | 53.72 |
| `v71_repeat` | 270 (9×6×5) | **270** | **0** | 17 (6.30%) | 10 (3.70%) | 57.26 | 56.28 |
| `v71_unseen` | 60 (2×30) | **60** | **0** | 1 (1.67%) | 1 (1.67%) | 54.76 | 54.01 |
| **合计** | **6270** | **6270** | **0** | **101** | **309** | — | — |

- **V6 拒绝恢复**：`audit/v6_v7_parent_status_crosstab.csv` 对应 main 3368 accepted+142 rejected→3510、unit 2400+30→2430、repeat 270→270、unseen 60→60；V7.1 全部 6270 accepted，无填充/删除/重复。
- **能量账本**：全部 6270 accepted 的 `energy_det_bb_status=PASS_BALANCE_AND_PASSIVE_BOUNDS`；`energy_tone_status=INPUT_POWER_ACCOUNTED_RADIATION_UNKNOWN`；`energy_mech_status=INPUT_POWER_ACCOUNTED_AVAILABLE_WORK_UNKNOWN`；`energy_hf_status=UNKNOWN_HF`；`energy_full_status=INCOMPLETE_UNKNOWN_HF_TONE_RADIATION`。全库最大相对残差 **5.92e-16**（main）；输入/可用轴功比中位约 **3.9e-7**；main 输入功率中位 **2.20e-5 W**、腔体耗散 **4.55e-6 W**、总辐射 **5.76e-7 W**、板结构耗散 **1.61e-7 W**、风道余额耗散 **1.48e-5 W**；全部满足被动界限。**该 PASS 只覆盖宽带确定性 20–2500 Hz 账本**。
- **尾迹/扇区**：全部 `wake_model=momentum_gaussian_v2`、`wake_branch_feasible=true`，最大动量残差 4.2e-16；`sector_flow_cv` 中位 main 0.164、unit 0.153、repeat 0.113、unseen 0.104。
- **A 计权观测能量比例（main，p05/中位/p95）**：确定性 20–2500 Hz **[0.679, 0.861, 0.912]**；统计延拓 2.5–10 kHz [0.081, 0.133, 0.304]；>10 kHz [0.0048, 0.0067, 0.0190]。与 V7.0（0.712 / 0.274 / 0.0137 中位）相比，确定性带占比升高，原因是 V7.1 修正了模态归一化/投影与静态 Green 传递，见第 5 节。
- **重复性/样件差异**：repeat 单元内 OASPL_dBA SD 中位 **0.0906 dB**（54 格，范围 0.013–0.313）；unit 同设计×工况跨样件 SD 中位 **0.263 dB**（810 格，p05–p95 0.072–0.681，max 1.666）。
- **跨库 assembly hash 重叠**：main↔unit 27、main↔repeat 9、unit↔repeat 3，其余 0。下游切分必须按设计/叶轮/基座/工况分组，禁止按行随机切分；`v71_unseen` A/B 不参与拟合/阈值/标准化。
- **数据审计**：`audit/dataset_audit.json`：`status=PASS`、`n_errors=0`、`n_warnings=0`；OASPL/dBA/IEC26 重构最大误差 5e-5 dB；源分类功率和 vs 总源功率相对误差 ≤1.8e-7。

---

## 4. V7.1 模型修正（相对 V7.0）

1. **P2-02 static/Ewald 奇异项扣除（核心修复）**：新增 `src/v71/acoustics/cavity_ewald.py`。对刚性 Neumann 矩形腔投影分布计算静态 Green 矩阵 `S = S_recip + S_real + S_const`（Ewald 高斯屏蔽倒数项 + 周期/镜像实空间 `erfc(αr)/(4πr)` + 常数项；`α=20 rad/m`，面/板/源 quadrature 12/12/4，镜像 nmax=2，截断 7/α）。`Room.green(f,B,C,static_matrix=S)` 用 `G + iωρ(S − 截断静态尾)` 替换模态和的慢收敛静态尾；同矩形自相互作用的 1/r 奇异用单层势 `VK_rect` + 奇异项扣除恒等式积分。`AcousticModel.solve` 对 `Gpp`（25×25）与 `Gps`（25×16）应用 `S_pp`/`S_ps`。
   - `Gss` 仅通过 Hermitian 部分进入求解功率/能量账本，其静态项 `iωρS_ss`（实对称 S）为 anti-Hermitian、在 Hermitian 化中恒等抵消且不进入麦克风传递 `H`，因此保留原始模态 `Gss`；若直接使用未 Hermitian 化的 `Zs` 原始复数元素需注意该约定。主数据默认路径不受影响。
2. **本征函数归一化修正**：V6/V7.0 的 `Room.phi` 将每模态归一化因子 `c_m=∏√(1+δ_{m_i0})` 乘到每个坐标轴，实际得到 `c_m^3 ∏cos`（多非零分量模态被放大 2^k 倍）；V7.1 改为正确的 `c_m ∏cos`。
3. **解析模态投影**：`face_projection`、`panel_projection`、轴向 `finite_area_dipole_projection` 改为解析面积平均，消除固定 8/10/2 点 Gauss 节点对高 room 模态的混叠（一般斜法向保留高阶 Gauss fallback）。解析投影与 48 点参考相对差 1.20e-14。
4. **T2 命令电压修复**：V7.0 `worker.py` 把含隐藏 per-run `V_supply_jitter_V` 的 `cond_eff` 传入 `observe_run_inputs`，使 `runs.csv::V_supply_command_V = 名义 V_set + jitter`（V7.0 main 只有 26/3510 行等于名义值）。V7.1 改为传入名义 `cond`：本发布 4 库全部 6270 行的 `V_supply_command_V` 严格等于 V51 名义 `V_set`（按 `cond_id`，3 位小数）。隐藏 jitter 仍保留在 `runs_reference.csv` 供审计，不再进入 T2 特征列。

其余 P0/P1 机制（CSD 共轭、动量守恒尾迹、BL regime 路由、显式宽带能量账本、12 扇区、相干有限面积 patch/偶极、测量层/不确定性与公平基线）沿用 V7.0 语义；V5.1/V6.0/V7.0 冻结资产未修改。

---

## 5. V7.1 − V7.0 配对差异（6270 对，同 `parent_task_key`）

（`audit/v71_v70_paired_summary.json`；V7.1 和 V7.0 均为 6270 accepted）

| 指标 | n | 中位 | 均值 | IQR | p05 | p95 | max abs |
|---|---:|---:|---:|---:|---:|---:|---:|
| ΔOASPL_dB | 6270 | **−3.118** | −2.886 | 1.036 | −4.173 | −1.073 | 6.164 |
| ΔOASPL_dBA | 6270 | **−1.864** | −1.875 | 0.702 | −2.840 | −0.387 | 7.250 |
| ΔOASPL_deterministic_dBA | 6270 | **−0.979** | −1.102 | 0.410 | −1.971 | −0.639 | 7.474 |
| ΔBPF_W1_dB | 6270 | **−2.192** | −2.140 | 3.933 | −9.695 | +5.886 | 24.834 |
| ΔBPF_prominence_dB | 6270 | **−1.577** | −2.132 | 4.559 | −8.997 | +3.183 | 26.277 |

**解释**：V7.1 不是 V7.0 的“仅数值精度修正版”，而是修正了模态归一化与静态 Green 传递后的新物理数值实现。代表工况 I13_B5/C2 的总级也由约 50.32 dB 降到 46.89 dB（约 −3.4 dB）。因此 **V7.1 与 V7.0 数据不能混用/直接互换**；V7.0 已冻结且其 GitHub Release 上传已按本次要求被 V7.1 取代。V6→V7.1（6098 对 accepted-in-both）中位：ΔOASPL_dBA −1.993、Δ确定性 dBA −0.949、ΔBPF W1 −2.649 dB（`audit/v6_v7_paired_summary.json`）。

---

## 6. 验证/审计摘要（zip 内 `audit/` 同份）

| 项目 | 结果 | 文件 |
|---|---|---|
| 数值/解析自检 | **77/77 通过**（V7.0 的 73 项 + 4 项 V7.1 归一化/解析投影/Ewald 检查） | `audit/physics_verify.json` |
| 收敛详细 + 24 任务分层 | **`all_passed=true`**：详细代表通过；网格 24/24、腔体 24/24、风道 24/24；21/21 标称带三域全通过 | `audit/convergence.json`、`audit/convergence_stratified*.csv/json` |
| 数据集审计 | **PASS，0 error / 0 warning** | `audit/dataset_audit.json` |
| 检测器（V7.1 配对无气动控制谱 fold 阈值） | 主阈值 3.2869 dB；test 控制 FP 1.28%；观测检出 58.7%；注入 0 dB 19.1%、6/12/20 dB 100%；fold 阈值 3.116–3.407 dB | `audit/detector/` |
| 配对机制消融 + 速度扫频 | 330 任务 **298 accepted + 32 rejected**；速度扫频 24/24 | `audit/paired_ablation/` |
| P0 复核 | 通过（含诚实边界） | `audit/p0_recheck.json` |
| V7.1↔V7.0 / V6↔V7.1 配对 | 6270 对 / 6098 对 | `audit/v71_v70_*`、`audit/v6_v7_*` |
| 测量层/不确定性/外部 | 三层测量谱、分层 SD、外部声明 | `audit/measurement_layers.json`、`audit/uncertainty_external_report.{json,md}` |
| 公平 ML/PCA-oracle（非门槛） | 固定协议 3 seeds + pilots | `audit/mlp/` |
| 测试 | `pytest src\v71\tests -q` → **15 passed** | 代码仓库 |

### 6.1 收敛关键数值（`audit/convergence.json`）

**详细代表 I13_B5/C2（seed 2026）**

- 自适应 287 点 vs 全 4 Hz 621 点：总级差 **0.00221 dB**、IEC26 最大带差 **0.00676 dB**、主峰误差 **0 Hz**（top-10 次级峰 4 Hz，仅诊断）。
- 腔体 margin 3.6（2755 模态）→4.32（4664 模态）：总级差 **0.000162 dB**；全 26 带/200–2500 Hz 核心带最大差 **0.002765 dB**（V7.0 为 0.091 dB 总级差 / 3.209 dB 全带最大差）。
- 风道 margin 1.2（71/86 模态）→1.5（98/120 模态）：总级差 **0.01322 dB**、核心带最大差 **0.13904 dB**。
- 偶极 d=4→0.25 mm 单调；d=1 mm 中心差分误差 **1.0277e-3**（显式诊断容差 1.1e-3；与模态容差无关，V7.0 曾因过紧的 <1e-3 字面阈值导致 `detailed_all_passed=false`）；Corcos 解析误差 2.53e-16；CSD Hermitian/PSD 通过。

**24 任务分层审计**（12 设计 × 2 工况；平衡覆盖 gap 0.04/0.06/0.08、beta 150/157/164、b2 60/65/70、evap 35/47.5/60、5 模式组、blower 1/2/4/5/7/8、1 个 mean-flow fallback；24/24 accepted）

| 指标 | V7.0 | V7.1 |
|---|---:|---:|
| 网格通过 | 24/24 | **24/24**（最大总级差 0.00337 dB、带差 0.0285 dB、主峰 4 Hz） |
| 腔体 margin 通过 | 16/24 | **24/24**（最大总级差 0.000306 dB、核心带差 0.0311 dB） |
| 风道 margin 通过 | 23/24 | **24/24**（最大总级差 0.0677 dB、核心带差 0.3898 dB） |
| 三域全通过标称带 | 7 个（500–2000 Hz） | **21/21（25–2500 Hz）** |
| `detailed_all_passed` / `stratified.all_passed` / `all_passed` | false / false / false | **true / true / true** |
| `failing_tasks` | 9 | **[]** |

（top-10 次级峰最大误差 136 Hz，仅诊断；自适应网格在 >400 Hz 间距 9–24 Hz 会漏窄次级峰；未用于通过判据。逐频带/逐任务表见 `audit/convergence_stratified_bands.csv` 与 `convergence_stratified.csv`。）

### 6.2 配对机制消融（`audit/paired_ablation/paired_summary.csv`）

5 设计 × 6 工况 × 11 变体 = 330 任务；**298 accepted + 32 rejected**。拒因：`v7_legacy_wake` 2 个（I06_B2/C5、C6 旧尾迹保护）；`v7_path_decoupled_ports` **30/30 全部被 passivity guard 拒绝**（`nonpassive cavity/port internal dissipation at batch 101`；原因：在 V7.1 修正模态归一化后，仅保留端口分组对角块的截断自辐射不再保证被动；该变体是消融诊断的非物理简化，不影响主数据，主数据 `multiport_cavity=True` 全部通过；拒绝保留在分母，没有 clip）。该变体 `n_paired=0`，不报告其机制量。

以下为相对 `v7_full` 的中位差（V7.1）：

| 变体 | 有效配对 n | ΔOASPL dBA | Δ确定性 dBA | Δ宽带确定性 dBA | ΔBPF W1 dB | Δ净纯音 dB | Δ源总功率 dB | ΔTE 源 dB | ΔBPF 相位 rad |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| v7_legacy_csd | 30 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| v7_legacy_wake | 28 | +0.105 | +0.017 | 0.000 | +0.913 | +1.410 | 0.000 | 0.000 | 0.000 |
| v7_incoherent_patches | 30 | +0.044 | +0.031 | +0.031 | +0.027 | +0.000 | +0.092 | 0.000 | 0.000 |
| v7_goody_unrouted | 30 | −0.003 | −0.003 | −0.003 | −0.001 | 0.000 | −1.232 | −47.56 | 0.000 |
| v7_sector_single | 30 | −0.001 | −0.001 | −0.001 | −0.000 | 0.000 | −0.361 | −2.05 | 0.000 |
| v7_source_centroid | 30 | +1.149 | +0.609 | +0.607 | +0.252 | +0.002 | +4.734 | +9.14 | 0.000 |
| v7_workpoint_meanflow | 30 | +0.021 | +0.011 | +0.033 | 0.000 | 0.000 | −0.029 | −0.642 | +0.866 |
| v7_panel_one_way | 30 | +0.016 | +0.018 | +0.018 | −0.003 | −0.025 | +0.001 | −0.001 | −0.002 |
| v7_panel_rigid | 30 | −0.006 | −0.008 | −0.008 | −0.010 | +0.034 | +0.001 | −0.001 | −0.018 |

- `v7_legacy_csd` 全 0（当前 S 实对称布局）；`v7_goody_unrouted` 使 TE 源 −47.56 dB、源总功率 −1.23 dB，但总 OASPL 仅 −0.003 dB——绝对 TE 源强不可辨识、总级由风道/内部源/纯音主导的结论不变。
- 与 V7.0 消融数值相比，`v7_source_centroid`、`v7_incoherent_patches`、`v7_sector_single` 的影响量明显变小（例如 centroid 的 ΔOASPL +4.22→+1.15 dBA），与修正归一化/解析投影后传递矩阵变化一致；不可把 V7.0 的消融量直接套到 V7.1。
- 速度扫频（I13_B2，4–13.5 V × 24 点）**24/24 accepted**；rpm 1083.8–3039.0、BPF 686.4–1924.7 Hz；非单调步数 0。

### 6.3 检测器（`audit/detector/`；合成自洽性诊断，不是硬件检测器验证）

- 方法：BPF1 局部 5-bin 局部超出（±1X/±2X 排除）；阈值 = max(10log10 2, 训练折配对无气动纯音控制谱 99 分位)；W1 独立于净纯音/局部得分。
- 主折（design_split，train 2340→test 780）：阈值 **3.2869 dB**（触发下限 0）；测试控制 FP **1.28%**；观测检出率 **58.7%**（V7.0 为 66.7%）；训练控制 P99 3.2869 dB；val/test/train 观测检出 60.8%/58.7%/59.2%。
- 合成注入：0 dB SNR 命中 **19.1%**；6/12/20 dB 均 **100%**。
- 全部 28 折：阈值 3.116–3.407 dB；测试控制 FP 0–3.08%；观测检出率 18.9–80.0%。A/B 不用于拟合阈值。

### 6.4 公平 ML 基线 / PCA-oracle（`audit/mlp/`；仅诊断，不用于调物理）

固定协议 3 seeds，测试 MAE（dB）；**V7.1 的 `runs.csv::V_supply_command_V` 已为名义电压，无 V7.0 的隐藏 jitter 泄漏**：

| 任务/目标 | Ridge | MLP | RF | ExtraTrees | PCA-Ridge | PCA-MLP |
|---|---:|---:|---:|---:|---:|---:|
| T2 det_level | 2.441 | 0.417 | 0.263 | 0.267 | — | — |
| T1 det_level | 0.565 | 0.316 | 0.239 | 0.218 | — | — |
| T2 full_level | 2.455 | 0.432 | 0.276 | 0.278 | — | — |
| T1 full_level | 0.574 | 0.323 | 0.241 | 0.218 | — | — |
| T2 bands_det (20 带) | 2.202 | 0.669 | 0.596 | 0.632 | 2.202 | 0.862 |
| T1 bands_det (20 带) | 1.013 | 0.689 | 0.568 | 0.581 | 1.014 | 0.722 |
| T2 line (621 bin) 1-seed pilot | 2.547 | 0.611 | — | — | 2.547 | 0.772 |
| T1 line (621 bin) 1-seed pilot | 0.944 | 0.563 | — | — | 0.944 | 0.679 |

- T1 = 结构 + 工况 + 可观测工作点（19 维）；T2 = 仅结构 + 名义工况指令（11 维，含名义 `V_supply_command_V`）；standardization 仅在折内拟合，target 标准化，验证选参后 train+val 重拟合，单次 test。
- 分组 pilot（1 seed，T2 det_level，MLP/RF/Extra）：base 0.414/0.239/0.244；impeller 0.757/0.565/0.429；condition **2.613**/1.652/1.659（条件外推最难，pilot 小样本）。
- 20 带确定性目标 `r_eff≈1.26`；PCA oracle（T2/T1 fixed，20 带）K=8 0.649 dB、K=16 0.068 dB、K=32 0.000 dB；621 bin 线谱 `r_eff≈1.24`，K=128 oracle 0.283 dB；tone-window/条件 W1 等更难（line pilot T2 tone 2.78 dB、W1cond 4.22 dB、peak_err_med 50 Hz）。PCA oracle 是低秩诊断，不是预测模型；ML 指标仅作基线/难度讨论，不能作外部预测能力或物理正确性证据，也不得用于调物理闭合。
- 与 V7.0 的同协议数字相比，V7.1 固定协议 T2 det_level MLP 0.417（V7.0 名义电压对照 0.447；V7.0 旧含 jitter 0.428），ExtraTrees 0.267（V7.0 名义 0.307；旧 0.280）。V7.1 数字来自新的 V7.1 数据（物理数值不同，不是同数据重复），仅作背景。

### 6.5 测量层、不确定性与外部验证（`audit/measurement_layers.json`、`audit/uncertainty_external_report.md`）

**代表 I13_B5/C2（seed 2026）三层谱（V7.1）**

| 层 | OASPL dB | OASPL dBA | 确定性 20–2500 dB | 确定性 dBA |
|---|---:|---:|---:|---:|
| physical_expected | 41.091 | 38.563 | 40.869 | 38.170 |
| virtual_no_background | 47.158 | 44.773 | 46.895 | 44.281 |
| virtual_full_instrument | 47.207 | 44.780 | 46.942 | 44.284 |
| virtual_full_instrument_no_aero_control | 47.210 | 44.790 | 46.948 | 44.305 |

- 确定性带：无背景 − 期望 = **+6.025 dB**；全仪器 − 无背景 = **+0.047 dB**。`spectra_observed_dB.npy` 是虚拟 Welch 观测谱，不是硬件实测，也不是物理期望本身。
- 不确定性分层：`uncertainty.csv` 区分样件/装配层、会话/重复层、模型形式情景（`V70-M-*`）；repeat SD 中位 0.0906 dB、unit 条件 SD 中位 0.2627 dB。
- 外部验证：`not_externally_validated`；无自有实验/CFD/FEA 锚点；只允许对公开文献做无量纲 φ/ψ/BPF 趋势定性比较，不点对点拟合。操作包线见 `uncertainty_external_report.md`。

---

## 7. 使用示例

```python
import json, h5py, numpy as np, pandas as pd

root = "v71.0_candidate"
lib = f"{root}/v71_main"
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
    # 键/组见文件属性与 audit/；逐级 status 为 PASS/UNKNOWN/FAIL
    pass
tones = pd.read_parquet(f"{lib}/tone_table.parquet") # 复 RMS 纯音/阶次/路径/有效性
parent = pd.read_csv(f"{lib}/parent_task_map_v6.csv") # V7.1 ↔ V6 同父任务配对
```

- **输入特征**：`designs.csv` 结构参数 + `runs.csv` 名义工况设定（含名义 `V_supply_command_V`）；T1 可加可观测工作点列，T2 仅结构/名义控制指令。
- **预测标签**：`OASPL_dB/A`、`OASPL_deterministic_*`、`TO_IEC_*`、`BPF_W1_dB`、`BPF_tone_SPL_dB`、观测谱；W1/净纯音/局部超出是三个不同口径，不可混用。
- **不要作为输入**：`runs_reference.csv`、`parent_task_map_v6.csv` 中的 V6 状态、期望 PSD/bin 真值、`tone_table` 内部复声压/相位、`source_budget`、局部流场/潜变量；`V_supply_jitter_V`/`V_supply_actual_V` 只供审计。
- **频带使用**：>2500 Hz 不得当作确定性模态解；2.5–10 kHz 仅平滑统计延拓；>10 kHz 未解析（bit4）。V7.1 的 20–2500 Hz 分层模态收敛已通过（24/24 任务、21/21 标称带），但仍是候选 ROM 的数值自洽，不是外部精度认证；论文若报告绝对频带/窄带，仍须声明此边界及不覆盖未抽样设计/工况。
- **分组切分**：按设计/叶轮/基座/工况分组，禁止随机按行；`v71_unseen`（A/B）不参与拟合/阈值/标准化。

```powershell
# 校验下载资产
Get-FileHash dataset_v71_candidate_v1.zip -Algorithm SHA256
# 期望 c095b5efda8e0e24323aaf8906c4221ce09a468237135b4acead4702592a2ac2
# 字节数 435824599
```

---

## 8. 限制（必须随数据保留）

1. **无外部锚点/未标定**：无真实台架/整车/CFD/FEA 数据；Goody/Corcos、前缘 gust、舌部分离、滤芯/蒸发器/暖风/风门局部压力代理、板阻尼/安装、泄漏/结构辐射等绝对水平不可辨识；仅适合方法学、相对敏感性与迁移研究，不宣称“已验证”或“高保真”。
2. **收敛通过是数值自洽，不是外部精度**：24 任务/21 标称带的模态截断收敛通过（static/Ewald 修正后）；仍受模型形式、先验与布局假设限制；不能把 `modal_truncation_convergence_verified=true` 解读为对真实硬件的精度认证。
3. **V7.1 数值传递相对 V7.0 改变**：归一化修正 + 解析投影 + static/Ewald 使 V7.1 总级相对 V7.0 中位约 −1.86 dBA（OASPL_dBA）、−0.98 dBA（确定性）；V7.1 与 V7.0 不可混用；V7.0 冻结数据仍保留旧缺陷。
4. **Goody 路由仍不被数据触发**：全部 6270 accepted 为 `separated_unresolved`，`goody_domain_fraction=0`；TE 宽带是带 `unvalidated` 标签的分离代理；绝对 TE 源强在 Goody/分离代理间差约 48 dB（源功率），而总 OASPL 差 <0.01 dB；不要用绝对 TE 源功率下物理结论。
5. **Gss 约定**：`Gss` 未显式施加静态 Ewald 修正（其静态项 anti-Hermitian、在 Hermitian 功率量中恒等抵消，且不进入 `H`）；若直接使用未 Hermitian 化的 `Zs` 原始复数分块需注意。主数据全部通过被动/能量审计。
6. **路径解耦消融不可用**：`v7_path_decoupled_ports` 30/30 被 passivity guard 拒绝（原因见 §6.2），因此无法用 V7.1 报告该消融量；系消融诊断限制，不影响主数据。
7. **几何只是先验**：1.5:1 矩形腔/风道、0.5 m/30° 单障板测点、3×3 等效简支板、源 patch 支撑、1 mm 偶极、分支长度比例均非实测 CAD；CAD 仅固体模型，未提取闭合空气域；`cad_fluid_domain=unresolved`；`geometry_v70/` 合同为共享参考先验（未命名 V7.1 新合同）。
8. **高频/能量**：宽带确定性账本 PASS 仅覆盖 20–2500 Hz 宽带平衡与被动界限；纯音辐射（`INPUT_POWER_ACCOUNTED_RADIATION_UNKNOWN`）、机械可用功（`INPUT_POWER_ACCOUNTED_AVAILABLE_WORK_UNKNOWN`）、高频统计能量（`UNKNOWN_HF`）未知，全谱 `INCOMPLETE_UNKNOWN_HF_TONE_RADIATION`。2.5–10 kHz 为平滑统计延拓（无确定性相消/峰），>10 kHz 未解析。
9. **集流器/流场**：12 扇区闭包固定，未做 12→24→48 扇区加密；mean-flow fallback（101 条）与 stall-cell（309 条）显式标记但不等于三维非定常流场解。
10. **ML 仅诊断**：分组 pilot 为 1 seed；line 为 1 seed pilot；ML 未用于、也不得用于调物理系数或选择物理情景；PCA oracle 低秩结果不代表预测能力。
11. **随机层级先验与跨库重叠**：参数/公差/装配/测量登记复用 V5.1；repeat/unit 变异仅模型内先验；assembly hash 跨库重叠 main↔unit 27、main↔repeat 9、unit↔repeat 3，禁止按行随机切分；A/B 仅未见设计诊断，不是独立平台外部验证。
12. **CSD 修正**：当前 S 实对称布局下 P0-01 共轭修正数值影响仍为 0 dB（legacy_csd 消融全 0）；需弦向分离 patch 布局才体现差异。

完整方法推导、公式与逐频带表见 `docs/29_v71_static_ewald_convergence.md`、`CHANGELOG_V71.md`、`src/v71/README.md` 及 zip 内 `v71.0_candidate/manifest.json`、`audit/`、`v71.0_candidate/audit/convergence*.json/csv`。

---

## 9. 复现

```powershell
# 四库生成（60 workers；Windows 建议 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1；约 27 min）
python -m src.v71.dataset.study all --workers 60 --root data\v71_candidate\v71.0_candidate
# 审计（本 Release 对应输出在 results/v71_audit/ 与 data/v71_candidate/v71.0_candidate/audit/）
python -m src.v71.audit.verify --out results\v71_audit\physics_verify.json
python -m src.v71.audit.convergence --out-dir results\v71_audit --workers 10
python -m src.v71.audit.audit_dataset --root data\v71_candidate\v71.0_candidate --expect-full --out results\v71_audit\dataset_audit.json
python -m src.v71.audit.detector_v60 --library-dir data\v71_candidate\v71.0_candidate\v71_main --out results\v71_audit\detector
python -m src.v71.audit.paired_ablation --out-dir results\v71_audit\paired_ablation --workers 60
python -m src.v71.audit.measurement_layers --out results\v71_audit\measurement_layers.json
python -m src.v71.audit.v7_reports --out results\v71_audit
python -m src.v71.audit.uncertainty_external_report --root data\v71_candidate\v71.0_candidate --out-dir results\v71_audit
python analysis\compare_v71_v70.py --out results\v71_audit
python -m src.v71.dataset.release --root data\v71_candidate\v71.0_candidate --copy-audit-from results\v71_audit
python -m pytest src\v71\tests -q
```

环境：Windows，Python 3.14.5，NumPy 2.5.5，SciPy 1.18.1，pandas 3.1.2，scikit-learn 1.9.1，h5py 3.16.0，pyarrow 26.0.1；96 逻辑处理器（60 workers，`OMP/OPENBLAS/MKL_NUM_THREADS=1`）。V6.0/V7.0/V5.1 冻结源码、数据未修改。

---

**引用：** 若使用本数据，请引用仓库 `YHLIU72/noise-datasates` 的 `dataset-v7.1-candidate` Release（V7.1 代码/数据生成提交 `865d236`，父版本 V7.0），并保留 `data_origin=physics_hybrid_synthetic`、`fidelity=L_rom_candidate`、`calibration_status=uncalibrated_closure_priors`、`external_validation_status=not_externally_validated`、`modal_truncation_convergence_verified=true`（仅数值自洽）及上述全部限制说明。仓库尚未指定软件或数据再分发许可。
