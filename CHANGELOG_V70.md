# CHANGELOG_V70 — V6.0 独立审查问题的 V7.0 修正实施记录

- **基线（冻结，不修改）：** V6.0 代码提交 `1962a08c062e5a878c1acb6f0dba338adc64edc6`，发布 tag
  `dataset-v6.0-candidate`（说明提交 `7d605f9700fb8e04903e4294e30083d45825b474`），以及 V5.1 数据/代码。
- **V7 新代码：** `src/v70/`（由 `src/v60/` 复制后修正，独立包、独立 `release_id=v70.0_candidate`）。
- **V7 新输出：** `data/v70_candidate/v70.0_candidate/`、`results/v70_audit/`、`geometry_v70/`、
  `tools/benchmark_v70_grouped.py`、`analysis/pca_oracle_v70.py`、`src/v70/audit/*`。
- **权威审查文档：** `f:\lyh\HVAC_V6.0_独立审查报告与V7.0修正实施方案.md`。

## 0. 证据分级与声明

| 标记 | 含义 |
|---|---|
| **E1** | 源码/数学可确证（数学反例、调用链、单元测试） |
| **E2** | 仓库或本次运行报告的数值（非第三方实验验证） |
| **E3** | 物理假设/闭合模型，需实验、CFD/FEA 或独立基准验证 |
| **E4** | 审查报告附录自检（内核/小数据测试，不等价于集成或硬件验证） |

**V7.0 仍然是候选合成数据（`physics_hybrid_synthetic` / `L_rom_candidate` /
`calibration_status=uncalibrated_closure_priors` / `external_validation_status=not_externally_validated`），
不是实测、不是 CFD、不是 FEA、不是录音；没有任何外部实验或高保真仿真锚点。**

> **关键限定（必须先读）**
> 1. 审查要求的 P0/P1/P2 多数已落地并验证，但 **P2-02 分层模态截断收敛未通过**：24 个分层代表任务中，
>    腔体模态截断（默认 3.6× vs +20%）在 8/24 个任务超过预冻结容差（总级最大差 0.459 dB、200–2500 Hz
>    核心带最大差 1.019 dB）；风道截断在 1/24 个任务失败（核心带最大差 0.654 dB）；宽带频率网格
>    24/24 通过（总级最大差 0.0022 dB、IEC26 最大带差 0.058 dB、主峰最大误差 4 Hz=1 bin）。
>    V7 **没有隐藏失败、没有调松容差**：`results/v70_audit/convergence.json`、
>    `convergence_stratified.csv`、`convergence_stratified_bands.csv` 保存全部逐任务/逐频带差异；
>    数据 `metadata.json`/发布 `manifest.json` 的 `claims` 明确写入
>    `modal_truncation_convergence_verified=false` 与限定说明。确定性模态频带（≤2.5 kHz）仅作为
>    **候选降阶结果**，不是全局收敛认证的高保真解；论文使用必须按频带/任务证据限定（见 §14/§18）。
> 2. **Goody 几乎不被进入**：V5.1 径向条带在 V7 判据下几乎全部为 `separated_unresolved`
>    （`beta_end` 约 9–10），TE 宽带实际使用带标签的 `pressure_shape` 代理（未标定、未验证）。
>    `goody_domain_fraction` 中位数≈0；这是诚实结果，未为了保留 Goody 而放宽判据。
> 3. **P0-01 的数值影响在当前布局下为 0 dB**：当前所有源 patch 的流向坐标相同（只沿 z 排列），
>    宽带 `S_qq` 为实对称矩阵，因此 `H^T S H* ≡ H^H S H`。修正的正确性由 rank-one 复反例与随机复
>    Hermitian 测试证明（若保留 V6 约定将产生错误结果，见 §1），并且修正后代码对带相位/弦向分布源
>    才是正确的；当前数据不能用来声称"CSD 修正改变了声级"。
> 4. **CAD 流体域未提取**：`geometry_structure/`（commit `4e2f0a9`）只有固体/结构报告；V7 `geometry_v70`
>    是带有 `reference_prior` 标签的矩形参考先验图，仅通过 Appendix E 的 **schema** 合同，不宣称真实几何。
> 5. **P1-06、P2-01 仅部分/未实施**：没有多腔体/多板/漏声/FEM、频率相关芯体阻抗、平均流声传播、
>    旋转叶栅势流等。

## 1. 任务状态总表

| ID | 优先级 | 审查性质 | V7 状态 | 一句话结论 | 主要证据 |
|---|---|---|---|---|---|
| P0-01 | P0 | E1 | **已实施** | `S_pp=H^T S H*`；legacy 仅作消融；rank-one/复 Hermitian/源重排测试通过；当前布局数值影响 0 dB | `results/v70_audit/physics_verify.json` (`v7_csd_*`)；`p0_recheck.json` |
| P0-02 | P0 | E1/E2 | **已实施** | 动量守恒附着高斯尾迹；不可行分支抛错/不裁剪；V6 的 172 个 `wake deficit` 拒绝在 V7 全部不再因该原因缺失 | `v7_wake_*`；`v6_v7_parent_status_crosstab.csv`；§5 |
| P0-03 | P0 | E1/E3 | **部分实施（路由已实施，新物理模型未实施）** | 明确 5 类 regime 路由，Goody 只用于 `turbulent_zpg`；APG/转捩/分离用带标签代理；掩码 bit8 表示非 ZPG；无新 APG/分离谱模型 | `v7_bl_regime_routing_goody_only_zpg`；`bl_regime_*` 诊断列；§6 |
| P0-04 | P0 | E1 | **已实施（限宽带 20–2500 Hz）** | 显式非重叠功率账本 + 状态；纯音/机械/HF/全谱保持 `UNKNOWN`/`INCOMPLETE`，不伪造 PASS；风道耗散为余额推导 | `v7_energy_*`、`v7_power_audit_unknown_never_pass`；`v7_library_summary.json`；§7 |
| P0-05 | P0 | E1/E2 | **部分实施（工具+初步结果）** | 公平 T1/T2 基线（固定 11/19 维、标准化、3 seeds）、`bands_det`、tone/wideband/order 对齐、rank/PCA oracle 脚本与结果；未完成所有策略×3 seeds 的线谱大模型全量 | `tools/benchmark_v70_grouped.py`、`analysis/pca_oracle_v70.py`、`results/v70_audit/mlp/`；§8 |
| P1-01 | P1 | E1/E3 | **部分实施** | `geometry_v70/` 来源/参数/图/schema 验证与运行标签已落地；CAD 固体未转成闭合空气域，全部 `reference_prior`/`unresolved` | `geometry_v70/validation.json`、`v7_geometry_contract_schema_and_prior_labels`；§9 |
| P1-02 | P1 | E1/E3 | **部分实施** | 12 扇区各自等效流量求径向条带状态，TE/LE 按扇区平均（1/n）进入源，舌部用扇区 0；无 24/48 加密、无逐扇区独立源列/相位/占有投影 | `compute_local_flow`、`sector_*` 列、`v7_sector_single` 消融；§10 |
| P1-03 | P1 | E1/E3 | **部分实施** | 相干 patch CSD（舌/LE 解析指数核）与 TE Corcos 面积积分；有限面积偶极投影；加密不变性测试通过；仍为全局坐标 patch、无旋转/叶栅/Amiet、无弦向多 patch | `v7_coherent_patch_refinement_invariance`、`v7_finite_area_dipole_projection_limits`、`test_v7_coherent_patch_*`；§11 |
| P1-04 | P1 | E1/E3 | **部分实施** | 高频带模态重叠筛查 + 通用 SEA 内核（互易性检查）；2.5–10 kHz 仍为平滑统计延拓（`UNKNOWN_HF`），无标定 SEA/混合 FE-SEA | `v7_sea_kernel_reciprocity_and_modal_overlap_kernel`、`hf_modal_overlap_screen`；§12 |
| P1-05 | P1 | E1/E3 | **部分实施** | 11 个配对变体（legacy CSD/wake、非相干 patch、Goody 不路由、单扇区、单向/刚性板等）+ gap/beta/blower 扫频；固定局部流动/固定 RPM 重解 Q 控制未实施 | `results/v70_audit/paired_ablation/`；§13 |
| P1-06 | P1 | E3 | **未实施** | 风门/换热器/平均流声传播详细模型未新增；仍为 V6 差分芯体阻抗 + 狭缝比较 | 本文件 §14 |
| P2-01 | P2 | E3 | **部分实施** | 增加单向板/刚性边界消融；仍为单等效板(3×3)、单转子安装 SDOF、无漏声/多板/子结构/FEM | `v7_panel_one_way`、`v7_panel_rigid`；§14 |
| P2-02 | P2 | E2/E3 | **部分实施（诚实报告失败）** | 详细代表 + 24 任务分层（gap/beta/b2/evap 各 3 水平、5 模式组、1–8 挡、fallback、低声级）网格/腔体/风道收敛；网格 24/24 通过（总级/频带/主峰）；**腔体 16/24、风道 23/24 通过，8+1 任务失败**；500–2000 Hz 七个标称带全部通过三项容差；已写入声明限定 | `convergence.json`、`convergence_stratified*.csv`；§14 |
| P2-03 | P2 | E2/E3 | **部分实施** | 独立测量随机子流回归测试；期望/无背景/全仪器三层谱；模型形式不确定性扩充；A 计权分段能量比例；assembly 重叠与外部验证声明；**无真实外部锚点** | `v7_measurement_substreams_independent_of_tones`、`measurement_layers.json`、`uncertainty_external_report.*`；§16 |

---

## 2. P0-01 宽带互谱共轭约定（E1，已实施）

**问题。** V6 `simulate_expected_spectrum` 与 `kernel.microphone_psd` 使用了 `H^H S H`
（`einsum("fi,fij,fj->f", H.conj(), S, H)`），但 `p = H^T q`（`p = Σ_i H_i q_i`）且
`S = E[q q^H]` 时正确的谱是 `S_pp = H^T S H* = Σ_ij H_i S_ij H_j*`。复反例：`H=(1,i)`、
`q=(1,i)` → `p = 1 + i·i = 0`，而旧式给出 4。

**修改位置。**
- `src/v70/kernel.py::pressure_psd(H, S)`：`np.einsum("...i,...ij,...j->...", H, S, H.conj())`，
  并检查 Hermitian/PSD/非负；不提供旧错式。
- `src/v70/kernel.py::microphone_psd`：改为 `H @ S @ H.conj()`（标量）。
- `src/v70/coupling/solve.py::simulate_expected_spectrum`：
  - 总谱 `P_raw = pressure_psd(H, S_qq)`；
  - 各类别麦克风贡献 `Psub_raw = einsum("fi,fij,fj->f", H[:, idx], Ssub, H[:, idx].conj())`；
  - 类别交叉项 `P_cross = P_raw − Σ Psub_raw`（允许为负，不再用旧式）；
  - 仅当 `flags["legacy_v60_csd"]=True` 时使用旧式，用于消融与影响度量；
  - `diagnostics.csd_convention` 写入 `v70_H^T_S_H*_corrected`，`csd_impact` 记录当前数据集
    corrected−legacy 差（本布局为 0）；
  - `runs.csv`/manifest/metadata 写入 `csd_convention` 字符串。
- `src/v70/configs.py`：`DEFAULT_FLAGS["legacy_v60_csd"]=False`。

**验证（E1/E4）。**
- `python -m pytest src/v70/tests -q`：`test_v7_pressure_psd_conjugation_rank_one_and_random_hermitian`
  验证 rank-one 反例（corrected=0、legacy=4）、随机复 Hermitian `S=AA^H` 与直接求和一致、
  与 legacy 差 > 1e-3、非 Hermitian/负定输入抛错。
- `results/v70_audit/physics_verify.json`：
  - `v7_csd_rank_one_counterexample_zero`：metric 0.0，legacy=4；
  - `v7_csd_complex_hermitian_differs_from_legacy`：相对差 0.503；
  - `v7_current_patch_csd_real_symmetric_impact_zero`：`max|Im S|=0`，corrected−legacy
    relative <1e-10（当前 patch 全在同一 x 平面，S 实对称）；
  - `v7_source_reorder_microphone_psd_invariance`：1.3e-16。
- `src/v70/audit/paired_ablation.py` 变体 `v7_legacy_csd`（结果见 §13）。

**剩余缺陷。** 真正的弦向相位/复 CSD 需要 P1-03 的弦向多 patch 与曲面坐标（未实施），
当前数据只能证明约定已修正、不能展示其复相位物理影响；`P_class` 作为“类别自谱”对全矩阵
求 PSD 再截断，而 `microphone_power_by_class_det_W` 对每类取 `max(Psub,0)` 积分，
类间相干项仅在 `microphone_cross_term_det_Pa2` 中单独报告（可为负）。

---

## 3. P0-02 选择性拒绝与尾迹动量模型（E1/E2，已实施）

**问题。** V6 `wake_tone` 用固定 `Cd=0.025`、线性宽度与 `du0>Ue` 硬保护；高出口角/高负荷
设计（I06/I10/I12 等）在 172 个任务上抛出 `wake deficit outside model range` 被拒绝，
造成结构性选择偏差。

**修改位置。**
- `src/v70/kernel.py`：
  - `wake_drag(Ue, width, a, rho) = rho*Ue^2*w*sqrt(pi)*(a − a^2/sqrt(2))`；
  - `attached_wake_amplitude(Ue, width, drag_per_span, rho)`：孤立高斯尾迹动量亏损
    `D' = rho Ue^2 w sqrt(pi) (a − a^2/sqrt(2))`，取与 a=0 连通分支
    `a = 2m/(1+sqrt(1−2√2 m))`，`m = D'/(rho Ue^2 w sqrt(pi))`；当 `m > 1/(2√2)`
    抛 `ValueError("attached Gaussian branch infeasible; separated-flow closure required")`；
    不裁剪、不加宽；
  - `wake_state(Ue, delta, gap, rho, nu, theta_w=None, wake_width_m=None, ...)`：`theta_te=delta/8`，
    默认 `theta_w=2 theta_te`（两侧总动量厚度）、`w0=4 theta_te`、`w(x)^2=w0^2+4 nu_eff x/Uc`，
    `nu_eff=nu+eddy_nu_factor*Ue*delta`，返回宽度、亏损比 a、动量残差、阻力/展长等；
    不可行分支返回 `feasible=False, deficit_ratio=nan`；
  - `wake_tone(..., wake_model="momentum_gaussian_v2"|"legacy_cd", theta_w=..., wake_width_m=...)`：
    动量分支按 `√(2π) Ue a(x) (w/s) exp[−(π k w/(Z s))^2] exp(−iωx/Uc)` 生成各 tongue patch 的复 RMS 力；
    `legacy_cd` 精确保留 V6 固定 Cd 分支（用于消融/影响对照）。
- `src/v70/configs.py`（`V70Closures`）：`wake_model="momentum_gaussian_v2"`、
  `wake_width_theta_factor=4.0`、`wake_two_sided_theta_factor=2.0`、`wake_eddy_nu_factor=0.01`；
  `DEFAULT_FLAGS["legacy_v60_wake"]=False`。
- `src/v70/unsteady/sources.py::compute_local_flow`：对扇区 0 局部状态调用 `wake_state`，
  输出 `wake_model/wake_regime/wake_branch_feasible/wake_deficit_ratio/wake_width_m/
  wake_drag_per_span_N_m/wake_theta_w_m/wake_momentum_residual_rel/wake_M_max`；
  `wake_tone_force` 按 flags 选择模型并传入 `theta_w`/`wake_width_m`。
- `src/v70/dataset/worker.py`：以上诊断写入 `runs_reference.csv`/`diagnostics.parquet`/
  `runs.csv`（`wake_deficit_ratio`、`wake_momentum_residual_rel`、`wake_model`），
  拒绝时记录完整 `parent_task_key/unit_id/replicate_id/reason_class/traceback`。

**验证（E1/E2）。**
- `physics_verify.json`：`v7_wake_momentum_residual_and_infeasible_guard`：
  真实局部状态动量残差 2.3e-16、`0<a<1`；`theta_w=40δ` 时不可行且不裁剪/抛错分支正确。
- `test_v7_wake_momentum_closure_and_guard`：随机/解析检查 `drag_per_span = rho Ue^2 theta_w`、
  残差 <1e-10、超界 `m` 抛 `attached Gaussian branch infeasible`。
- 数据：V6 `v60_main` 的 142 个拒绝（全部 `ValueError: wake deficit outside model range`，
  按独立附录 C 审计 I06 16、I10 121、I12 5）在 V7 主库中不再因该保护被拒绝；
  `results/v70_audit/v6_v7_parent_status_crosstab.csv` / `v6_v7_design_comparison.csv` 给出
  逐库、逐设计 accepted/rejected 对账。

**剩余缺陷。** 尾迹初始厚度 `theta_w=delta/4`、`w0=4 theta_te`、`nu_eff` 系数 0.01 仍是
未标定闭合先验（E3）；分离流尾迹模型未实施（不可行分支只会报错/返回不可行，不会伪造分离解）；
`legacy_cd` 消融会重现部分 V6 拒绝，已在配对分母中保留。

---

## 4. P0-03 附着边界层与 Goody 适用域（E1/E3，路由已实施、新物理模型未实施）

**修改位置。**
- `src/v70/aero/passage.py`：`REGIME_CODES`/`REGIME_NAMES` 与
  `classify_bl_regime(Re_x, Re_theta, beta_end, closures)`：
  - `beta_end >= 3.0` → `separated_unresolved` (4)；
  - `Re_theta >= 500` 且 `|beta|<0.5` → `turbulent_zpg` (0)；
  - `Re_theta >= 500` 且 `0.5<=beta<3` → `turbulent_apg_attached` (1)；
  - `Re_theta < 200` 且 `beta<0.5` → `laminar_attached` (3)；
  - 其他 → `transitional` (2)。
  阈值来自 `V70Closures`：`bl_regime_Re_theta_transition=500`、`bl_regime_beta_apg_min=0.5`、
  `bl_regime_beta_separation=3.0`。
- `src/v70/unsteady/sources.py::_sector_radial_state`：对每扇区径向条带取 `delta/tau/theta/beta/Re_x/Re_theta`
  并分类 regime；`compute_local_flow` 输出 `regime_counts/regime_fraction/goody_domain_fraction/
  separated_fraction/bl_regime_dominant/bl_valid_fraction/BL_zpg_flags/sector_regime_code`。
- `src/v70/unsteady/sources.py::_te_wall_scaled`：
  - `regime_routing=False`（消融）→ Goody（tag `goody_legacy_unrouted`）；
  - `turbulent_zpg` → Goody × Z × C_te_force²（`goody_zpg`）；
  - `turbulent_apg_attached` → Goody 形状 × Z × C_te_force²，tag
    `goody_shape_apg_scenario_unvalidated`（未验证场景，不是已验证 APG 模型）；
  - `transitional`/`laminar_attached`/`separated_unresolved` → `pressure_shape` 代理
    （Cp=C_te_force，不再二次乘 C_te_force²），tag
    `pressure_shape_proxy_<regime>_unvalidated`。
- `src/v70/unsteady/sources.py::broadband_source_csd`：TE 对每个扇区计算并按 1/nsec 平均；
  纯音 `compute_tones_v60` 在 `validity` 中附加 `|bl_regime_<dominant>`（非 ZPG 时）。
- `src/v70/dataset/worker.py`：`sep_unresolved = goody_domain_fraction<1 or separated_fraction>0`，
  设掩码 bit8；`runs.csv` 输出 `source_goody_domain_fraction`、`source_separated_fraction`、
  `source_regime_*_fraction`、`bl_regime_dominant`。
- `src/v70/measurement/metrics.py::mask_labels/validity_mask_for_run`：文档更新，位含义不变
  （bit8 现在表示"存在非 ZPG regime 条带"，可以是 APG/转捩/层流/分离）。

**验证（E1/E2/E3）。**
- `physics_verify.json`：`v7_bl_regime_routing_goody_only_zpg` 检查 0/1/4 分支 tag 正确、
  关闭路由回到 legacy Goody、结果有限正值。
- `test_v7_regime_routing_thresholds`：5 个合成输入分别落入 5 类。
- 数据：`results/v70_audit/v7_library_summary.json` 给出各库 `goody_domain_fraction`、
  `separated_fraction` p05/median/p95、`regime_dominant_counts`。
  **结果：V5.1 径向条带的 `beta_end` 约 9–10，几乎全部为 `separated_unresolved`，
  `goody_domain_fraction` 中位数 0，TE 宽带由带 `unvalidated` 标签的 `pressure_shape` 代理主导。**
  这直接回应审查 §7 的担忧：V6 实际上把 Goody 用在了大量非 ZPG 状态上；V7 不再这样做，
  但也没有现成的实验验证替代模型，因此全库掩码 bit8 置位，绝对量级只能当未标定候选。

**剩余缺陷（E3）。** 未实施 Head/Thwaites 边界层动量积分、转捩模型、Rozenberg/非平衡 APG
壁压谱、分离剪切层/纯音分离噪声模型；`pressure_shape` 代理系数未标定；`beta_end`/`Re_theta`
来自 V6 的固定形状因子径向积分闭合，本身未被实验验证；`goody_shape_apg_scenario_unvalidated`
仅作场景标签，不应被当作 APG 模型。

---

## 5. P0-04 统一声学/机械/气动能量账本（E1，宽带 20–2500 Hz 已实施）

**修改位置。**
- `src/v70/kernel.py::power_audit(source_W, radiation_W, loss_W, available_W, rtol=1e-4, atol=1e-12)`：
  返回 `PASS/FAIL/UNKNOWN`、残差、可用余量；None/NaN 永远 `UNKNOWN`，绝不当作 0/PASS。
- `src/v70/coupling/solve.py::AcousticModel`：
  - `_build_networks` 保存 `_term_in_fn/_term_out_fn` 并传给 `ti.terminate/to.terminate`；
  - `solve()` 增加终端辐射传递矩阵 `T_rad_in/T_rad_out`（口腔处 `pnet`）与终端辐射导纳
    `Y_rad_in/Y_rad_out = inv(Z_term)`，面板 `Q_panel_all`、`Zrad_panel`、`Zmech_diag_panel`，
    以及 `panel_feedback/panel_one_way/panel_disabled` 状态。
- `src/v70/coupling/solve.py::simulate_expected_spectrum`（宽带 20–2500 Hz，逐 Hz + 积分）：
  - 输入功率 `src_W = Re tr(Zs^H S_qq)`（由 `Zs`、`S_qq` 直接得到）；
  - 腔体/风道源功率拆分 `w_cav_in/w_duct_in`；
  - 腔体耗散 `w_cav_diss = Re tr(cavity_loss[:, :ns_cav, :ns_cav] S_cav)`（仅腔体块，修复 V6
    `loss_W = tr(cavity_loss S_qq)` 把风道行也算进去的问题）；
  - 终端辐射 `w_rad_in`, `w_rad_out` 与面板辐射 `w_rad_panel` 由 `R_ab = T_a^H Y T_b`、
    `power = Re Σ R_ab S_ba` 计算（2 端口/1 端口通用矩阵形式）；
  - 面板结构耗散 `w_panel_sdiss = Re tr(diag(Zmech)^H q_panel q_panel^H ...)`（对 `S_qq` 的二次型）；
  - 风道/芯体耗散余额 `w_duct_diss_balance = src_W − w_cav_diss − w_panel_sdiss − rad_tot`，
    明确标注 `duct_dissipation_source="balance_residual_not_independent"`；
  - 被动界限检查：`E_cav_in>=E_cav_diss`、`E_rad_cav <= E_cav_in−E_cav_diss`、
    `E_rad_duct <= E_duct_in`、`E_duct_diss_balance>=0`、`E_in <= shaft*(1+rtol)+atol`；
  - `energy_ledger.integrated` 保存所有积分量、`power_audit_status/residual_W`、`passive_bounds_ok`、
    `det_bb_status`；`energy_ledger.statuses` 为状态字符串；
  - 状态策略：
    - `energy_det_bb_status = PASS_BALANCE_AND_PASSIVE_BOUNDS | UNKNOWN | FAIL`；
    - `energy_tone_status = INPUT_POWER_ACCOUNTED_RADIATION_UNKNOWN`（若纯音功率未知则为
      `UNKNOWN_SOME_TONE_POWER`，由 `compute_tones_v60` 的 `tone_power_ledger` 决定）；
    - `energy_mech_status = INPUT_POWER_ACCOUNTED_AVAILABLE_WORK_UNKNOWN` 或 `NO_MECH_TONES`；
    - `energy_hf_status = UNKNOWN_HF`；
    - `energy_full_status = INCOMPLETE_UNKNOWN_HF_TONE_RADIATION`。
- `src/v70/coupling/solve.py::compute_tones_v60`：
  - 气动行：`coherent_group=aero_order_{k}`、`power_role=aero_row_unique_order`；
  - 机械行：`coherent_group=mech_f{fkey}`、`power_role=mech_group_total_first_row /
    mech_group_shared_not_additive`（同频组功率不可重复相加）；
  - `tone_power_ledger`：`aero_input_power_sum_W`、`mech_input_power_unique_groups_W`、
    `n_unknown_power_rows`、`n_aero_rows`、`n_mech_groups`、`power_status`；
  - `diag` 内 `tone_power_ledger` 进入 `tone_table`/diagnostics。
- `src/v70/dataset/worker.py`：`runs.csv` 写 `energy_det_bb_status`、`energy_tone_status`、
  `energy_mech_status`、`energy_hf_status`、`energy_full_status`、各积分功率列；
  `runs_reference.csv` 写全部积分项 + `energy_bb_passive_bounds_ok` +
  `energy_bb_duct_dissipation_source` + `tone_power_ledger_status` 等；
  `diagnostics.parquet` 写相同标量与 tone ledger 状态。
- `src/v70/dataset/study.py`：`source_budget.h5` 新增
  `energy_ledger_per_hz/*`（9 个逐 Hz 场，287×n）、`energy_ledger_integrated/*`、
  `energy_ledger_statuses/*`、`tone_power_ledger_json`、`energy_ledger_version` 属性；
  `metadata.json` 写 `energy_det_bb_status_counts`、`energy_full_status_counts` 与 claims。
- `src/v70/audit/audit_dataset.py`：校验新状态列/参考列、H5 组与逐 Hz 形状 (n,287)、
  积分残差 ≤1e-4、来源功率 ≤ 可用轴功、状态字符串必须保持 `UNKNOWN_HF`/
  `INCOMPLETE_UNKNOWN_HF_TONE_RADIATION`、纯音状态必须含 `UNKNOWN`。

**验证（E1/E2）。**
- `physics_verify.json`：`v7_energy_ledger_balanced_and_unknowns_explicit`（PASS 状态 +
  所有 UNKNOWN 显式）、`v7_power_audit_unknown_never_pass`（UNKNOWN/FAIL/PASS 语义）。
- `test_v70_integration.py`：检查 `source_budget.h5` 中 energy_ledger 组、状态与版本；
  `test_v7_energy_audit_sea_and_modal_screen`。
- 数据：`results/v70_audit/v7_library_summary.json` 的 `energy_ledger` 块给出各库
  `energy_det_bb_status_counts`、`max_rel_residual`、功率分项中位数/范围、`n_passive_bounds_ok`。

**剩余缺陷。** 纯音辐射效率/声功率分配未知（只计输入功率上界，`*_RADIATION_UNKNOWN`）；
机械可用功未知；高频统计频带能量未闭合（`UNKNOWN_HF`）；风道/芯体耗散是余额推导而非独立
模型；能量账本中的源输入功率包含 `Zs` 的源自阻抗块（见 P2-02），该块对模态截断敏感，
因此账本的绝对数值继承同一数值局限；多声源相干合成下"输入功率 ≤ 轴功"只作全局被动界限。

---

## 6. P0-05 公平基线与学习难度（E1/E2，部分实施）

**新增工具。**
- `tools/benchmark_v70_grouped.py`（在附录 D `benchmark_v60_grouped.py` 基础上扩展，保持
  原协议）：固定 11 维 T2 / 19 维 T1 特征（设计 5 + 条件 3 + 类别 one-hot 3 [+ 8 观测]），
  X/y 仅用训练折标准化（`TransformedTargetRegressor(StandardScaler)`），Ridge α∈{0.1,1,10}、
  MLP 隐藏层 (64,64)/(128,128,128)/(256,256) max_iter=1500、RF/ExtraTrees 160 棵树、
  PCA-Ridge/PCA-MLP；验证集选参，train+val 重拟合，test 只评价一次；逐候选记录
  `ConvergenceWarning` 计数与 `n_iter_`；分组策略 fixed/impeller/base/condition/joint 做组泄漏检查；
  目标 det_level/full_level/bands/bands_det/line；新增：
  - `target_rank_diagnostics`：标准化目标的有效秩 `r_eff`/参与率；PCA 累计方差；
  - `pca_oracle_scores`：K=8/16/32/64/128 的 oracle 测试 MAE（仅诊断上界）；
  - `metrics` 增加 tone-window / wideband-nontone / order-aligned MAE（用观测 rpm，条件诊断）；
  - 明确拒绝覆盖已有输出文件。
- `analysis/pca_oracle_v70.py`：独立运行有效秩、PCA oracle 与 direct Ridge 对 det_level、
  bands_det、bands、line 的 fixed/impeller/base/condition 汇总；输出
  `tone_energy_split`（BPF 1–6 阶 ±1.5% 窗能量占比 p05/median/p95）。

**说明（V6 原 `analysis/mlp_probe_v60.py` 的缺陷，E1/E2）。** 原探针未标准化 y、MLP 欠训练且
抑制 `ConvergenceWarning`、没有直接 621 输出 MLP/PCA oracle、数值编码 mode/intake、
条件峰值指标用观测 rpm 且未注明、W1 掩码近似。V7 工具按审查 §14 的协议重做；V6 探针保留为
历史记录，不再作为正式基线。

**结果（E2）。** 见 `results/v70_audit/mlp/` 下的 JSON/MD 摘要（`benchmark_*.json`、
`pca_oracle_*.json`、`mlp_summary.md`）。结果仅作诊断：**不得用 ML 精度调物理闭合系数**。

**剩余缺陷。** 受计算时间限制，线谱 621 维目标的大模型（多输出 RF/MLP）仅完成 fixed 策略
单 seed pilot，未完成全部策略×3 seeds；`impeller/base/joint` 策略仅对部分目标做了 3 seeds/
单 seed pilot；未加入 CatBoost/XGBoost/高斯过程/核岭；未做按叶轮/设计组的数据效率曲线；
上述未完成项在 `mlp_summary.md` 明确列出，pilot 不当正式结论。

---

## 7. P1-01 CAD 几何与拓扑（E1/E3，部分实施）

**已有资料审查。** `geometry_structure/README.md`/`geometry_structure.json`（commit `4e2f0a9`）
是 23 个 CAD 文件的固体/结构报告：包含实体数、固体体积/面积、包围盒、导入/重网格结果；
例如 `keti.stp` 为 14 个 `MANIFOLD_SOLID_BREP` 实体（正体积合计 3,536,420.9 mm³）。
这些都是**材料固体**体积，不是空气域；全机 `CATPart` 未成功导入为单一闭合流体域。

**新增文件。**
- `geometry_v70/platform_graph.json`：Appendix E 合同的约化流体网络：
  - 节点 `cavity_main`（矩形腔，空气体积 0.032551 m³、湿面积 0.621 m²，
    `volume_definition="fluid_domain"` **但 status=reference_prior**，是假定的盒体空气域）、
    `ambient_inlet`、`ambient_outlet`；
  - 4 个端口（inlet/outlet 的 ambient/cavity 面，矩形、法向单位向量、面积/周长来自
    `V51 platform` 的 `inlet_wh/outlet_wh` 布局假设）；
  - 2 条边（inlet/outlet 直管，section 序列在 filter/evap 处插入 gross 面积，端部面积匹配
    端口 <2%；outlet 的 hot/bypass 分支被集中到主路径）；
  - 全部对象 `status=reference_prior`、`source_id` 指向 `V60-LAYOUT-H1` 或
    `open_ambient_assumption`；`cad_fluid_domain="unresolved"`，`geometry_evidence=
    "reference_prior_no_cad_fluid_domain"`；`unresolved_objects` 列出 CAD 空气域/面板边界/3D 分支。
- `geometry_v70/sources.csv`（来源清单+commit+类型+状态）、`parameters.csv`（每参数值/单位/
  status/source_id；真实 CAD 空气参数写 `UNKNOWN`/`unresolved`）、`README.md`（来源、证据、
  局限与未解决项）、`validation.json`。
- `src/v70/geometry/platform.py`：`load_platform_graph`、`validate_platform_graph`（Appendix E
  合同的校验）、`geometry_labels`。
- `src/v70/geometry/graph.py`：`GeometryGraph.labels` 增加
  `geometry_evidence/cad_fluid_domain/geometry_source_id`；每任务图 JSON 都带这些标签。
- `src/v70/dataset/worker.py/study.py/release.py`：`geometry_policy=
  fixed_platform_crossed_v70_reference_prior`、`geometry_evidence`、`cad_fluid_domain` 写入
  runs/ref/manifest/metadata/release。

**验证（E4/E1）。**
- `python tools/v70_geometry_contract.py geometry_v70/platform_graph.json` →
  `SCHEMA_PASS_NOT_GEOMETRIC_VALIDATION`（3 节点/4 端口/2 边；全部 `reference_prior`）。
- `physics_verify.json`：`v7_geometry_contract_schema_and_prior_labels` 通过；
  `test_v7_geometry_contract_and_prior_labels`。
- 只读检查 `geometry_structure/README.md` 确认其性质为 solids/structure 报告（见 §7 上）。

**剩余缺陷。** 没有 CAD 流体域提取/网格划分/配准；真实空气体积、湿面积、泄漏、3D 弯管/
收缩扩张、风门/换热器芯体流道截面、面板边界、叶轮/蜗壳实际间隙等均未入模；`geometry_v70`
仅是参考先验的合同图，不是几何验证；将 CAD 转为可求解流体域需要 OpenCASCADE/Gmsh/COMSOL
等工具，本地 Python/NumPy 环境未完成且不应伪造。

---

## 8. P1-02 12 扇区局部流动与声源（E1/E3，部分实施）

**修改位置。**
- `src/v70/unsteady/sources.py::_sector_radial_state`：对给定扇区等效全环流量
  （`q_j * n_sector`）调用 `radial_profiles`，返回末条带的 `cm/rel/ctheta/delta/tau/theta/
  beta/Re_x/Re_theta/regime`。
- `compute_local_flow(case, op, geom, volute, env, closures, flags)`：
  - 从 `op.collector["q"]` 取 12 扇区流量；`sector_resolved_sources=True` 时对每个扇区分别
    求径向状态（`n_eval=12`），否则只算平均（`n_eval=1`，消融）；
  - 返回完整 `[n_eval, n_strip]` 扇区数组：`sector_q_m3s/sector_rel/sector_Ut/
    sector_delta_te/sector_tau_te/sector_theta_te/sector_beta_end/sector_Re_x/
    sector_Re_theta/sector_regime_code/sector_U_le/...`；
  - 兼容旧键：`U_tongue/delta_tongue/theta_tongue/Ut_tongue` 为扇区 0（蜗舌固定在扇区 0），
    `U_te/delta_te/tau_te/theta_te` 为扇区平均；
  - 诊断：`regime_counts/regime_fraction/goody_domain_fraction/separated_fraction/
    bl_regime_dominant/bl_valid_fraction/sector_flow_cv/sector_U_te_cv`。
- `broadband_source_csd`：TE 对每个扇区的每条带用该扇区局部状态计算 `_te_wall_scaled` 与
  Corcos 面积积分，再按 `1/nsec` 平均（均匀极限退化为单扇区结果）；LE 对每扇区每 patch 的
  U/peq 用相干 patch 核计算再按 `1/nsec` 平均；舌部用扇区 0（蜗舌位置固定）；内部风道源不变。
- `configs.py`：`DEFAULT_FLAGS["sector_resolved_sources"]=True`；`pytest`/ablation 可关闭。
- 输出：`runs.csv`/`ref` 写 `sector_flow_cv`、`sector_U_te_cv`、`n_sectors_evaluated` 等。

**验证（E1/E3）。**
- `v7_library_summary.json`：`sector_flow_cv`、`sector_U_te_cv` 分位数；多数工况 `sector_flow_cv≈0`
  （collector 均衡）或小值，高负荷/非均衡工况有非零值（见数据）；fallback 工况为均匀扇区。
- `paired_ablation.py` 变体 `v7_sector_single`（`sector_resolved_sources=False`）给出单扇区
  vs 12 扇区配对的 ΔOASPL/Δ频带/Δ源类/Δ相位（见 §13 结果）。
- 均匀极限：单扇区（n_eval=1）的计算与 V6 单代表扇区一致（由消融配对可比性验证）。

**剩余缺陷。** 未做 12→24→48 扇区结构加密（collector 闭合固定 12 扇区）；未生成逐扇区独立
源列/CSD，只做 12 扇区平均（近似假设各扇区不相关但只保留均值功率，不保留跨扇区相干/相位）；
未做旋转坐标→静止坐标投影与叶片占有比例 `ZΔθ/(2π)` 缩放；纯音仍按统一转子相位对单蜗舌
扇区 0 求和；局部叶片两侧势流速度/压力分布未实施；扇区源权重是等权 1/12（未按实际占有/
驻留时间加权）。

---

## 9. P1-03 分布式载荷、相干性与有限面积源（E1/E3，部分实施）

**修改位置。**
- `src/v70/kernel.py`：
  - `_line_pair_integral(a, b, g)`：新的数值稳定解析积分（仅用衰减指数与 `expm1`，不计算
    正指数，避免大 `k·L`/低速时 `exp(+|g|d)` 溢出/NaN）；`g` 可为实数 `1/L` 或 `1/L + i k`；
  - `corcos_line_integral` 与 `_interval_line_integral` 都改为调用 `_line_pair_integral`；
  - `coherent_patch_force_csd(f, centers, sides, psd, Lx, Lz, convective=False, Uc=None,
    alpha_x=0, alpha_z=0)`：可分离指数相干 `Γ=exp(−|Δx|/Lx−|Δz|/Lz)`（对流时再乘
    `exp(−i k Δx)`），对每对矩形 patch 在 x/z 方向解析积分（`Ix*Iz`），带 Hermitian/PSD 检查；
  - `finite_area_dipole_projection(room, centers, sides, normals, separation, nq=2)`：
    把 V6 的点偶极投影 `φ(x+d/2 n)−φ(x−d/2 n)` 改为在物理 patch 面积上的 Gauss-Legendre
    平均（法向 x/y 对应切平面 (y,z)/(x,z)），保持 `d→0` 导数极限并抑制高模态耦合。
- `src/v70/coupling/solve.py::_build_cavity_sources`：Tongue/TE/LE 改用
  `finite_area_dipole_projection`（有限面积偶极对，q=F/(iωρd)）。
- `src/v70/unsteady/sources.py::broadband_source_csd`：
  - 舌部分离源：`C_tongue_sep` × `pressure_shape`（`ell=2*gap`），用 `coherent_patch_force_csd`
    （`Lx=tongue_coh_x_over_gap*2*gap`、`Lz=tongue_coh_z_over_b2*b2`，非对流）；
  - TE：`_te_wall_scaled` 后按 `corcos_force_csd_integral`（解析面积积分）或
    `corcos_force_csd`（质心对照，`corcos_area_integral=False`）；
  - LE：局部湍流速度谱 × `(0.5 rho U CL_alpha)²`，用 `coherent_patch_force_csd`
    （`Lx=le_coh_x_over_chord*chord`、`Lz=le_coh_z_over_b2*b2`、`convective=le_convective_phase`、
    `Uc=0.8*mean(U_le)`）；
  - `patch_coherence=False` 回到旧独立 patch 对角近似（消融）。
- `src/v70/configs.py`（V70Closures）：`tongue_coh_x_over_gap=1.0`、`tongue_coh_z_over_b2=0.25`、
  `le_coh_x_over_chord=0.08`、`le_coh_z_over_b2=0.25`、`le_convective_phase=True`，
  `DEFAULT_FLAGS["patch_coherence"]=True`。

**验证（E1/E2）。**
- `physics_verify.json`：
  - `v7_coherent_patch_refinement_invariance`：1 vs 16 patch 总力功率相对差 7.2e-16
    （非对流与对流两种核），而旧独立 patch 近似会随加密缩小（`sum(diag)` 远小于总量）；
  - `v7_finite_area_dipole_projection_limits`：1e-4 m 极小 patch 与点偶极相对差 <1e-5；
    有限 patch d=1mm 与 d→0 相对差 5.5e-4；有限面积 patch 与点偶极相差 15.6%（说明有限面积
    平均确实改变了传递，未忽略）；
  - `v7_csd_*`（见 P0-01）。
- `pytest`：`test_v7_coherent_patch_refinement_invariance_and_psd`（1/4/16/64 patch 总量不变、
  Hermitian/PSD）。
- `paired_ablation.py`：`v7_incoherent_patches`、`v7_source_centroid` 变体。

**剩余缺陷。** 所有 patch 仍按全局坐标 x/z 平面排列：tongue/TE 的 x 中心相同（6 个 patch 仅沿 z），
LE 4 个 patch 仅沿 z；没有真正的弦向多 patch 与旋转叶栅相位；相干长度/对流相位是未标定先验；
源面是平面矩形假设而非叶片/蜗舌曲面局部坐标；未实现 Amiet 有限弦长/展向散射或 LE 阵风
翼型响应；`C_potential=0`（势流干涉仍关闭）；TE 用 Corcos 面积积分而非用户指定的 1×6/
2×6/4×12/8×12 网格收敛研究；有限面积偶极投影只修正了源传递，未改变源面几何/坐标。

---

## 10. P1-04 高频宽带与混合求解（E1/E3，部分实施）

**修改位置。**
- `src/v70/kernel.py::modal_overlap_screen(f, mode_freqs, zeta, min_modes=5, min_overlap=1.0)`：
  统计 `fn<=f` 模态数、三倍频带内模态密度、`M=n(f)·ζ·f`，返回
  `sea_candidate=True` 仅当模态数 ≥ min_modes 且 M ≥ min_overlap；文档明确是筛查指标，
  不是 SEA 适用性证明。
- `src/v70/kernel.py::sea_band_energy(f, P, eta, eta_ij, modal_density=None, rtol=1e-9)`：
  通用两子系统 SEA 能量平衡 `E = (ω L)^{-1} P`，检查 `L=diag(eta+Σ_j η_ij)−η_ji`、
  互易性 `n_i η_ij = n_j η_ji`（若给模态密度）、非负与功率平衡残差；不附带 HVAC 标定损耗因子。
- `src/v70/coupling/solve.py::simulate_expected_spectrum`：对统计频带中心 3150/4000/5000/
  6300/8000/10000 Hz 计算 `hf_modal_overlap_screen` 存入 `diagnostics.statistical`；
  `highfreq_statistical_extension=True` 仍用 V6 平滑延拓（同源形状+顶带比，比例限幅 0.2–5），
  `energy_hf_status="UNKNOWN_HF"`；>10 kHz `validity_mask` bit4 未解。
- `configs.py`：`sea_min_mode_count=5.0`、`sea_min_modal_overlap=1.0`（阈值可追溯）。

**验证（E1/E2）。**
- `physics_verify.json`：`v7_sea_kernel_reciprocity_and_modal_overlap_kernel`：
  SEA 互易性违背抛错、E≥0、M(3150 Hz)=24.6（筛查指示，不升级 HF 状态）；
  低频 100 Hz `sea_candidate=False`。
- `test_v7_energy_audit_sea_and_modal_screen`。
- 数据 `diagnostics.parquet` 的 `statistical`（含 `hf_modal_overlap_screen`）。

**剩余缺陷。** 无标定 SEA 损耗因子/模态密度/耦合损耗因子；2.5–10 kHz 仍是标量比值的平滑
统计延拓，不含真实截面模态转换/局部反共振/传递峰谷；>2.5 kHz 高次纯音仍由同一截断模态
基求解并标 `highfreq_basis_truncated_closure_unvalidated`；无混合 FE-SEA/能量有限元；无局部
啸叫/散射模型；未扩展论文主任务到 2496 维全频带（审查 §11 建议将主任务限定为 621 个
确定性 bin）。

---

## 11. P1-05 机制贡献与配对消融（E1/E3，部分实施）

**修改位置。**
- `src/v70/audit/paired_ablation.py` `VARIANTS`（11 个）：
  `v7_full`；`v7_legacy_csd`（`legacy_v60_csd=True`）；`v7_legacy_wake`（`legacy_v60_wake=True`）；
  `v7_incoherent_patches`（`patch_coherence=False`）；`v7_goody_unrouted`（`regime_routing=False`）；
  `v7_sector_single`（`sector_resolved_sources=False`）；`v7_source_centroid`
  （`corcos_area_integral=False`）；`v7_path_decoupled_ports`（`multiport_cavity=False`）；
  `v7_workpoint_meanflow`（`force_meanflow=True`）；`v7_panel_one_way`
  （`panel_feedback=False, panel_one_way=True`）；`v7_panel_rigid`
  （`panel_feedback=False, panel_one_way=False`）。
- `_extract_result` 增加能量状态、`wake_*`、`source_goody/separated_fraction`、
  `sector_flow_cv`、`csd_convention` 等列。
- `_pair_summary` 保留配对分母：每变体 `n_paired`、`n_tasks_including_rejected`、
  `n_accepted_total`、`n_rejected_total`；被拒任务写入 `paired_ablation_rejects.csv`；
  新增 `v6_reference.csv` 保存冻结 V6 同配对键的 accepted/rejected 记录。
- 保留 speed sweep（I13_B2，4–13.5 V × 24 点，全点保留非单调）；保留 V51 参考 join；
  保留 gap/beta/blower 扫频与 path transfer H/CSD 相干相位。

**结果（E2）。** 见 `results/v70_audit/paired_ablation/paired_summary.csv`、
`paired_ablation_summary.json`（完整配对中位数/IQR/极值/相位圆周差）。
**注意：** `v7_legacy_csd` 在当前布局下与 `v7_full` 完全一致（见 P0-01）；
`v7_goody_unrouted` 与 `v7_full` 的差即为 regime 路由的影响；`v7_incoherent_patches`
显示相干核 vs 旧独立 patch 的影响；`v7_legacy_wake` 可能重现部分 V6 拒绝（计入分母）。

**剩余缺陷。** 审查 §13.2 要求的三类控制只完成了"同电压闭环"（gap/beta/blower 扫频）与
单机制变体；**固定局部流动状态**（冻结气动状态改变 gap/角度）与**固定 RPM 重新求 Q**
（解风机–系统平衡、记录所需电压/转矩/限值）未实现；未做全库机制贡献分解/Shapley；
未做按结构/工况分层的影响分布；扫频仍为同电压闭环，不应当作固定 RPM/固定流量结论。

---

## 12. P1-06 风门、换热器与平均流声传播（E3，未实施）

V7 沿用 V6：`acoustics/core.py` 差分芯体阻抗 Scheme A + 黏热狭缝 Scheme B 比较；
`acoustics/modal_duct.py` 多模态管段（无平均流对流）；`unsteady/sources.py` 内部风道压力代理
（filter/evap/heater/damper），系数 `C_filter/C_evap/C_heater/C_damper` 未标定。
未新增：风门开度/流致噪声独立模型、换热器翅片/狭缝阻抗频率相关性与流声耦合、平均流对流
声传播（Dokumaci 等）、芯体声源功率独立核对。`C_potential=0` 保持不变。
**剩余缺陷：** 以上全部；绝对风道源功率与芯体阻抗无外部/CFD 证据。

---

## 13. P2-01 单等效板、安装电机与漏声（E3，部分实施）

- 已实施：`src/v70/coupling/solve.py::_panel_Y_h` 返回 `Y_free`（自由板导纳
  `inv(diag(Zm)+Zrad)`）及 `Zm_diag/Zrad`；`solve()` 增加 `panel_one_way` 与刚性边界处理：
  - 双向（默认）：`q_panel = Y_free p_panel`（反馈进入 L 求解）；
  - 单向（`panel_feedback=False, panel_one_way=True`）：`q_panel = Y_free(p_panel_rigid)`
    只加到 H，不反馈；`ext_panel` 只驱动自由板；
  - 刚性（`panel_feedback=False, panel_one_way=False`）：面板路径关闭，`ext_panel` 也为 0；
  - `out` 返回 `T_rad_in/out`、`Y_rad_in/out`、`Q_panel_all`、`Zrad_panel`、`Zmech_diag_panel`、
    `panel_feedback/panel_one_way/panel_disabled` 供能量账本与消融使用。
- `paired_ablation.py` 已加入 `v7_panel_one_way`、`v7_panel_rigid` 配对变体。
- 未实施：多板/多腔体、面板子结构模态综合、FEM/BEM、详细的安装支架/电机结构传递、漏声
  路径、旋转部件结构声、多麦克风/声阵列。仍为单等效 3×3 简支板 + 单转子安装 SDOF +
  单平衡/2X/换向器机械源。

---

## 14. P2-02 收敛验证（E2/E3，部分实施；必须读结果与限定）

**修改位置。**
- `src/v70/audit/convergence.py`：
  - `run_convergence(out_dir, seed, workers)`：保留并扩展 I13_B5/C2 详细检查：
    4 Hz 直接 vs 自适应网格（总量/IEC26 频带/**主峰 ≤1 bin**，top-10 次级峰匹配作为附加诊断）、
    腔体模态 margin 3.6→4.32（+20%）、风道 margin 1.2→1.5、偶极 d=4→0.25 mm 收敛、
    Corcos 解析积分；新增 `stratified` 汇总。
  - `_select_strata`：平衡 12 设计 × 2 工况 = 24 任务：gap {0.04,0.06,0.08} 各 4、beta
    {150,157,164} 各 4、b2 {60,65,70} 各 4、evap {35,47.5,60} 各 4；覆盖 5 个模式组、
    blower 1/2/4/5/7/8、低挡低声级与 1 个 mean-flow fallback 任务。
  - `_strata_task`：每任务做 4 Hz 直接解、自适应解（并映射到 4 Hz 网格）、腔体 margin +20%、
    风道 margin 1.5；记录总级差、IEC26 最大带差、主峰误差、top-10 次级峰误差、腔体/风道
    总级差与 200–2500 Hz 核心带最大差，以及逐频带差列表。
  - 输出：`convergence.json`、`convergence_iec26.csv`、`convergence_dipole.csv`、
    `convergence_stratified.csv`、`convergence_stratified_bands.csv`、
    `convergence_stratified_summary.json`。

**结果（E2，见 `results/v70_audit/convergence.json` 与 `convergence_stratified*.csv`）。**
- 详细代表 I13_B5/C2：网格总级差 0.0019 dB、IEC26 最大带差 0.016 dB、主峰误差 0 Hz
  （top-10 次级峰匹配误差 4 Hz = 1 bin）；
  腔体 margin 总级差 0.091 dB、核心带最大差 0.257 dB（全部 26 带最大 3.209 dB，位于
  25–160 Hz 近底噪带，单列报告）；风道核心带最大差 0.306 dB；偶极 d=1 mm 误差 1.03e-3；
  CSD 解析线积分误差 2.5e-16。
- 24 任务分层（平衡设计：gap/beta/b2/evap 各 3 水平各出现 4 次；5 个模式组；blower 1/2/4/5/7/8；
  含 1 个 mean-flow fallback 任务；最低 OASPL 32.5 dBA）：24/24 accepted、0 rejected。
  **网格：24/24 通过**——总级差最大 0.0022 dB、IEC26 最大带差 0.058 dB、主峰误差最大 4 Hz
  （1 个输出 bin，`n_grid_peak_main_pass=24`）。top-10 次级峰匹配误差作为附加诊断仍可到
  4–160 Hz（自适应 1/72 倍频程在 >400 Hz 间距 9–24 Hz，会漏掉/移动窄的次级峰；这是 V6
  自适应网格设计的局限，未隐藏，不用于通过判据）。
- **腔体模态截断：16/24 任务通过**（默认 3.6 vs 4.32：总级差 <0.2 dB 且 200–2500 Hz 核心带
  <0.5 dB）；最大总级差 0.459 dB（I05_B1/C6）、最大核心带差 1.019 dB（I05_B1/C6）。
  失败任务：I05_B1/C6、I06_B5/C23、I06_B5/C20、I10_B2/C5、I10_B2/C2、I01_B8/C30、I08_B7/C13、
  I08_B9/C18（共 8 个）。
- **风道模态截断：23/24 任务通过**；唯一失败 I05_B1/C1（核心带差 0.654 dB，总级差 0.024 dB）。
- **逐频带（24 任务全部三项容差均通过）：500、630、800、1000、1250、1600、2000 Hz
  共 7 个标称带**。200/250/315/400/2500 Hz 有任务超 0.5 dB；25–160 Hz 近底噪带腔体差达
  1.4–6.5 dB（绝对能量极小，但按审查要求仍如实报告，不能引用核心带结论替代）。
  （`bands_with_all_three_pass` 字段；完整逐带表见 `convergence_stratified_bands.csv`。）
- `all_passed=false`（详细代表通过本身全部容差，但分层 24 任务中腔体/风道截断未全通过；
  `detailed_all_passed=true`、`stratified.all_passed=false`）。
- **根因诊断（E1/E2）。** 模态和的慢收敛集中在边界/自阻抗块：Gpp 的 in-in/out-out/panel-panel
  对角块虚部随截断增大（3.6→8.0：2.28e5→2.92e5，不收敛），而交叉块（in-out、in/out-panel）
  与 Gps 交叉块稳定；这是截断 Neumann 矩形腔 Green 函数在壁面/自源处的 1/r 奇异性造成的
  慢（1/K）收敛。静态/Ewald 奇异性扣除是已识别的修复路线，但 V7 未实施（见剩余缺陷）。
- **声明收窄（按审查 §16.4 的"失败处理：缩小有效频带或改进求解"）：** V7 未修改输出频带/
  掩码来假装收敛，而是把所有数据/发布声明中的"确定性模态频带 ≤2.5 kHz"限定为候选降阶结果：
  `claims.modal_truncation_convergence_verified=false`、
  `modal_truncation_convergence_status="NOT_CERTIFIED_GLOBALLY: ..."`、
  `deterministic_modal_claim_caveat=...`；`metadata.json` 与 `manifest.json` 均写入；
  逐频带通过情况见 `convergence_stratified_bands.csv` 与 `v7_library_summary.json`。
  **论文使用必须：** 仅将 20–2500 Hz 视为未外部验证的降阶模型候选；若要用窄带/频带绝对值，
  仅使用分层审计通过且声级非近底噪的频段/任务（当前证据显示 500–2000 Hz 的 7 个标称带在
  全部 24 分层任务上同时通过网格/腔体/风道三项容差，1000–1600 Hz 是其中最保守的核心；
  这仍不是绝对精度认证，也不覆盖未抽样的其它设计/工况）；不得引用"全部任务均有效/收敛"。

**剩余缺陷。** (1) 腔体/风道模态截断未达到审查容差（多任务失败）；静态/Ewald 奇异性扣除
未实现；(2) 12→24→48 扇区与 6→12→24 条带/弦向 patch 网格收敛研究未做（只做了核的
patch 加密解析不变性与单扇区消融）；(3) 时间记录 10/20/40 s 与多 seed 的 Welch 方差/偏差
全量研究未做（只做了子流独立性回归与单例三层测量对照）；(4) 近零反共振/高动态范围频带的
绝对差只报告未逐任务详细分析；(5) 未实施按任务/频带的自动掩码降级（保持 V6 位定义，
仅 bit8/bit128 与声明限定）。

---

## 15. P2-03 不确定性、测量真实性与外部验证（E1/E2/E3，部分实施）

- **独立随机子流（已实施/验证，E1）。** `src/v51/stochastic/reference.py::virtual_record`
  已使用 `rng_for(seed, record_key, 'rpm'/'phase'/'broadband')` 三个独立子流；纯音只做确定性
  叠加，不消耗随机数。`physics_verify.json::v7_measurement_substreams_independent_of_tones`
  验证：相同 seed/record_key 下，无纯音与加纯音的 rpm 轨迹逐点相同，波形差 = 纯音本身
  （2.8e-17）。`virtual_measurement` 在 V7 中通过 `synthesize_record` 复用同一内核；
  对照谱（`spectra_control_no_aero_dB.npy`）与观测谱使用同一 seed/record_key，只去掉气动纯音，
  故 broadband/rpm/仪器随机项共享。
- **三层测量谱（已实施，E2）。** `src/v70/audit/measurement_layers.py` 对 I13_B5/C2 计算
  `physical_expected`（解析期望，无 Welch/背景）、`virtual_no_background`（保留 V51 仪器
  入射/校准响应，但背景与自噪声置零）、`virtual_full_instrument`（完整 V51 背景+自噪声）
  三层 OASPL/dBA/det 频带指标与差值 → `measurement_layers.json`。说明：observed 始终是
  虚拟 Welch 记录，不是硬件实测；低挡/低频是否被背景/63 Hz 截止掩盖由该文件定量给出。
- **模型形式不确定性登记（已实施）。** `src/v70/dataset/study.py::_uncertainty` 在 V5.1
  层级先验（原样复用）之外新增 `V70-M-WAKE`、`V70-M-REGIME`、`V70-M-SECTOR`、
  `V70-M-COHERENCE`、`V70-M-TONES`、`V70-M-HF-EXT` 等 model-form 行；全部为
  `distribution=model_form`、`evidence_level=closure_unvalidated/unvalidated/unresolved/unavailable`，
  不作为独立高斯误差；未人为放大 repeat/unit 方差。
- **A 计权分段能量比例（已实施）。** `worker.py` 在观测谱上按 20–2500 / 2500–10000 /
  10000–20000 Hz 计算 A 计权能量比例并写入 `runs.csv` 的
  `OBSERVED_A_energy_fraction_*`；`v7_reports.py` 输出各库 p05/median/p95；
  `uncertainty_external_report.json` 同时引用附录 C 对冻结 V6 的独立复算结果
  （V6 main 确定性带 A 计权占比中位 0.669、2.5–10 kHz 0.319、>10 kHz 0.0128）。
- **重复性/不确定性分层（已实施，E2）。** `src/v70/audit/uncertainty_external_report.py`
  汇总 V7 repeat 库单元内 OASPL dBA SD、unit 库条件 SD、assembly hash 跨库重叠、操作包线
  （φ/ψ/rpm/Q/P_shaft 分位数）与 V6 独立审计摘要 → `uncertainty_external_report.json/.md`。
  （数值见文件；assembly hash 按设计共享是 provenance/泄漏警示，已记录，不隐藏。）
- **外部验证（未实施真实锚点；E3）。** 无自有实验/CFD/FEA；`external_validation_status=
  not_externally_validated`、`external_anchor_status="unavailable"`；
  `uncertainty_external_report` 明确只允许与公开文献（R1–R9）做无量纲 φ/ψ/BPF 趋势比较，
  不允许点对点对齐/实测标签/调参后再声称独立验证；文献数字化与匹配条件的定量比较未做。
- **检测器注入（V7 审计沿用 V6 脚本 `detector_v60.py`，V7 路径/阈值重算）**：
  `results/v70_audit/detector/detector_summary.json` 给出折内 99 分位阈值（含 10log10(2)
  下限）、控制假阳性、观测检出率、不同注入 dB 与偏 bin/宽度/转速波动等注入结果（详见文件）；
  这些仍为合成自洽性诊断，不是硬件检测器性能。
- **剩余缺陷。** 无硬件实验/独立 CFD/FEA 锚点；未做文献数字化与定量趋势对比；未做 Welch
  10/20/40 s 时间长度全量方差研究；未把真实测量公差/背景谱用于标定先验；`runs.csv` 的
  观测输入仅含设计工况标签/测量值，未加入温湿度等更多会话变量（保持 V6 协议）。

---

## 16. 测试与自动化日志

| 项 | 命令 | 结果文件 |
|---|---|---|
| 附录 A 数学自检 | `python tools/v60_review_math.py` | `math self-test PASS`（终端输出） |
| 附录 B 补丁 dry-run | `python tools/patch_v60_psd.py --repo .` | 匹配 `src/v60/coupling/solve.py` 1+2 处；**未对冻结 V6 应用** |
| 附录 C 冻结 V6 原始审计 | `python tools/audit_v60_release.py --root data/v60_candidate/audit_view_v6 --zip ... --out results/independent_v60_raw_audit` | `results/independent_v60_raw_audit/independent_audit.json`；V6 `rejects.csv` 缺 `unit_id/replicate_id` 键，故用硬链接规范化影子视图（未改 V6 原文件） |
| 附录 E 几何合同 | `python tools/v70_geometry_contract.py geometry_v70/platform_graph.json` | `SCHEMA_PASS_NOT_GEOMETRIC_VALIDATION`，`geometry_v70/validation.json` |
| V7 单元/集成测试 | `python -m pytest src/v70/tests -q` | 15 passed（单元 13 + 集成 2） |
| V7 物理自检 | `python -m src.v70.audit.verify --out results/v70_audit/physics_verify.json` | 73/73 checks passed（`logs/v70_verify.log`） |
| V7 收敛 | `python -m src.v70.audit.convergence --out-dir results/v70_audit --workers 10` | `convergence.json` 等（`logs/v70_convergence.log`）；`all_passed=false`，详见 §14 |
| V7 数据生成 | `python -m src.v70.dataset.study all --workers 60` | `logs/v70_generation.log`；四库快照见 §17 |
| V7 数据审计 | `python -m src.v70.audit.audit_dataset --root data/v70_candidate/v70.0_candidate --expect-full --out results/v70_audit/dataset_audit.json` | 见 §17 |
| V7 检测器 | `python -m src.v70.audit.detector_v60 --library-dir data/v70_candidate/v70.0_candidate/v70_main --out results/v70_audit/detector` | 见 §17 |
| V7 配对消融 | `python -m src.v70.audit.paired_ablation --out-dir results/v70_audit/paired_ablation --workers 60` | 见 §17 |
| V7 报告 | `python -m src.v70.audit.v7_reports --out results/v70_audit` | `v7_library_summary.json`、`p0_recheck.json`、`v6_v7_*` |
| V7 测量层/不确定性 | `python -m src.v70.audit.measurement_layers`；`python -m src.v70.audit.uncertainty_external_report` | `measurement_layers.json`、`uncertainty_external_report.*` |
| V7 发布 manifest | `python -m src.v70.dataset.release --root data/v70_candidate/v70.0_candidate --copy-audit-from results/v70_audit` | `manifest.json`、`checksums_sha256.txt` |
| V7 基线 | `tools/benchmark_v70_grouped.py ...`；`analysis/pca_oracle_v70.py ...` | `results/v70_audit/mlp/` |

运行环境：Windows，Python 3.14.5，NumPy 2.5.5，SciPy 1.18.1，pandas 3.1.2，
scikit-learn 1.9.1，h5py 3.16.0，pyarrow 26.0.1；96 逻辑处理器，生成时设
`OMP_NUM_THREADS=OPENBLAS_NUM_THREADS=MKL_NUM_THREADS=1`，60 worker。

## 17. V7 数据与发布快照

**四库（`data/v70_candidate/v70.0_candidate/`；E2）：**

| 库 | accepted + rejected | fallback | stall-cell | OASPL dBA 中位 | 确定性 dBA 中位 |
|---|---:|---:|---:|---:|---:|
| `v70_main` | 3510 + 0 | 49 (1.40%) | 195 (5.56%) | 56.58 | 54.92 |
| `v70_unit` | 2430 + 0 | 34 (1.40%) | 103 (4.24%) | 56.37 | 54.72 |
| `v70_repeat` | 270 + 0 | 17 (6.30%) | 10 (3.70%) | 59.28 | 57.47 |
| `v70_unseen` | 60 + 0 | 1 (1.67%) | 1 (1.67%) | 56.90 | 54.95 |
| 合计 | **6270 + 0** | 101 | 309 | — | — |

- V6 的 172 个显式拒绝（全部 `wake deficit outside model range`；main 142：I06 16、I10 121、
  I12 5；unit 30）在 V7 全部被接受（`v6_v7_parent_status_crosstab.csv`：main 3368+142→3510、
  unit 2400+30→2430、repeat 270、unseen 60）；无填充、无删除、无重复。
- 全部 6270 accepted 的 `energy_det_bb_status=PASS_BALANCE_AND_PASSIVE_BOUNDS`；
  `energy_tone_status=INPUT_POWER_ACCOUNTED_RADIATION_UNKNOWN`；
  `energy_mech_status=INPUT_POWER_ACCOUNTED_AVAILABLE_WORK_UNKNOWN`；`energy_hf_status=UNKNOWN_HF`；
  `energy_full_status=INCOMPLETE_UNKNOWN_HF_TONE_RADIATION`。宽带积分残差最大相对值 6.4e-16；
  输入/可用轴功比中位 4.0e-6；中位输入功率 2.20e-4 W、总辐射 1.09e-6 W、腔体耗散 1.93e-4 W、
  板结构耗散 1.00e-6 W、风道余额耗散 1.62e-5 W（main）。
- 掩码（按 bin）：确定性 12.43%（621/4996）、统计延拓 37.53%（1875/4996）、>10 kHz 未解 50.04%
  （2500/4996）；全局 bit8/16/32/64/128 均为 100%。全部任务的 `bl_regime_dominant=
  separated_unresolved`、`source_goody_domain_fraction=0`、`source_separated_fraction=1`。
- 尾迹：全部 `momentum_gaussian_v2`、`wake_branch_feasible=true`、动量残差最大 4.2e-16；
  `wake_deficit_ratio` 中位 main 0.213 / unit 0.219 / repeat 0.210 / unseen 0.198。
- A 计权观测能量比例（main，p05/中位/p95）：20–2500 Hz [0.487, 0.712, 0.835]；
  2.5–10 kHz [0.156, 0.274, 0.485]；>10 kHz [0.0075, 0.0137, 0.0281]。
- 重复性：repeat 单元内 OASPL dBA SD 中位 0.107 dB（54 格，0.010–0.475）；unit 条件 SD 中位
  0.272 dB（810 格）；assembly hash 跨库重叠 main↔unit 27、main↔repeat 9、unit↔repeat 3。
- **数据审计** `results/v70_audit/dataset_audit.json`：`status=PASS`、0 error、0 warning；
  OASPL/dBA/IEC26 重构误差 5e-5 dB；源类和误差 ≤2.2e-7。
- **V6→V7 配对**（6098 对 accepted-in-both，`v6_v7_paired_summary.json`）：ΔOASPL dBA 中位
  −0.110（IQR 0.517，p05 −1.093，p95 +0.832，max|Δ| 5.17）；Δ确定性 dBA 中位 −0.014
  （p95 +0.939，max|Δ| 3.36）；ΔBPF W1 中位 −0.703（IQR 4.85，max|Δ| 12.0）；
  ΔBPF 局部超出中位 −0.770；ΔOASPL dB 中位 +0.178。
- **配对消融**（330 任务，328 accepted + 2 rejected，`paired_ablation/`）：
  `v7_legacy_csd` 全 0；`v7_legacy_wake` (n=28) ΔOASPL dBA +0.359、ΔBPF W1 +0.871、净纯音 +2.38 dB；
  `v7_incoherent_patches` +0.313 dBA、源总功率 +0.30 dB、舌部源 −1.01 dB；
  `v7_goody_unrouted` −0.021 dBA、源总功率 −9.95 dB、TE 源 −47.7 dB；
  `v7_sector_single` −0.008 dBA、源总功率 −1.78 dB、TE 源 −2.03 dB；
  `v7_source_centroid` +4.22 dBA、源总功率 +8.26 dB、TE 源 +8.67 dB；
  `v7_path_decoupled_ports` Δ相位 +0.250 rad、净纯音 +0.677 dB；`v7_workpoint_meanflow` +0.069 dBA、
  Δ相位 +0.859 rad；`v7_panel_one_way` +0.106 dBA；`v7_panel_rigid` +0.009 dBA。
  2 个拒绝是 `v7_legacy_wake` I06_B2/C5、C6（旧尾迹保护），保留在分母。
- **检测器**（`detector/`）：主阈值 3.0103 dB（下限），测试控制假阳性 0%，观测检出率 66.7%，
  注入 0 dB 命中 50.3%、6/12/20 dB 100%；各折检出率 25.6–91.1%。合成自洽性诊断，非硬件验证。
- **ML 公平基线**（`mlp/`）：固定协议 3 seeds 测试 MAE（dB）——T2 det_level Ridge 2.363 / MLP 0.428 /
  RF 0.299 / Extra 0.280；T1 det_level 0.609/0.361/0.274/0.235；T2 full_level 2.411/0.437/0.315/0.284；
  T2 bands_det 2.291/0.681/0.575/0.685（PCA-Ridge 2.292、PCA-MLP 0.799）；T1 bands_det
  1.019/0.668/0.589/0.555。line 621-bin 1-seed pilot：T2 MLP 0.649、PCA-MLP 0.840、Ridge 2.597；
  T1 MLP 0.599、PCA-MLP 0.721、Ridge 1.193（W1 条件 MAE 5.3–5.6 dB、峰 1-bin 命中 4–6%）。
  20 带 PCA oracle：K=8 0.568 dB、K=16 0.099 dB（r_eff≈1.23，8 分量解释 99.1% 方差）。
  分组 pilot（T2 det_level，1 seed）：base MLP 0.442/RF 0.261/Extra 0.257；impeller
  0.712/0.565/0.428；condition 1.783/1.596/1.627。
- **发布**：`data/v70_candidate/v70.0_candidate/manifest.json`（release_id `v70.0_candidate`、
  父提交/父 tag、claims 限定、库 checksums、`checksums_sha256.txt`、`audit/` 与 `geometry_v70/` 拷贝）；
  数据目录约 0.5 GB，已加入 `.gitignore`（不入 git）。
- **GitHub Release**：tag `dataset-v7.0-candidate`（Pre-release）；资产 `dataset_v70_candidate_v1.zip`
  （433,348,279 B；SHA256 `bd3a0925d8ffef88d7654d02f4df1668a4c6fbb74575d5287aba4a93bac5771a`；
  顶层 `v70.0_candidate/` 共 179 文件，`testzip` 通过）与 `checksums_v70_release.txt`；
  发布说明 `docs/28_v70_release_notes.md`。
- 上述细节与数值见 `results/v70_audit/` 与 `docs/27_v60_review_and_v70_implementation.md`。

## 18. 论文使用建议

- **定位：** V7.0 是未标定、未外部验证的耦合降阶候选合成数据；适合方法学/代理模型/检测器/
  不确定性诊断与机理消融，不适合作为真实 HVAC 噪声的实验/CFD 标签。
- **主任务频段：** 若做逐点谱预测，主任务限定为 **621 个确定性 bin（20–2500 Hz, 4 Hz）**；
  2.5–10 kHz 仅作平滑统计延拓（`validity_mask` bit2，未验证，能量状态 `UNKNOWN_HF`）；
  >10 kHz 未解（bit4）。由于分层模态截断审计未通过全部任务（§14），确定性频带必须定位为
  **候选降阶结果**；其全频带绝对谱精度不得声称收敛认证。可把 1000–1600 Hz 三频带作为
  模态截断容差在 24 任务上通过的证据点，但这不是外部精度认证。
- **输入/标签：** T2 仅允许设计+工况（11 维，不得接触真值/观测输入）；T1 可用 19 维
  （含观测 rpm/Q/压升/电流/电压/功率/T_amb）。观测谱是虚拟 Welch 记录（`physics_hybrid_synthetic`），
  控制谱是同一随机实现去掉气动纯音后的配对对照；W1/峰值/净纯音指标是条件于观测 rpm 的诊断。
- **哪些是机制诊断：** `paired_ablation` 的 v7 变体差值、`v7_legacy_csd`（当前为 0，因 S 实
  对称）、`v7_legacy_wake`、`v7_incoherent_patches`、`v7_goody_unrouted`、`v7_sector_single`、
  `v7_panel_one_way/rigid`、`v7_workpoint_meanflow`、`v7_path_decoupled_ports`；它们的绝对值
  受闭合先验支配，只可讨论方向/量级/敏感度，不得把中位数差当作真实物理贡献。
- **哪些是合成预测：** 四库的观测/期望/控制谱、频带与 OASPL 列、检测器阈值与注入曲线；
  只能作为合成域基准。
- **哪些有独立外部验证：** 无。`external_validation_status=not_externally_validated` 与
  `external_anchor_status=unavailable` 在所有数据/发布文件中显式保留。
- **已知主要缺陷：** 腔体/风道模态截断未收敛认证（§14）；Goody 几乎不进入、TE 宽带为未验证
  `pressure_shape` 代理（§4）；CAD 流体域未提取、几何为先验（§7）；纯音/机械/HF 能量未知
  （§5）；扇区/条带/弦向加密未做（§8/§9）；固定 RPM/固定局部流动控制与多板/漏声/平均流
  未实施（§11/§12/§13）；无外部验证（§15）。
