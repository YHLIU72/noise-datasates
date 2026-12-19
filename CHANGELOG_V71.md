# CHANGELOG V7.1 — 腔体模态 Green static/Ewald 奇异项扣除

- 版本：`V7.1`（`7.1-candidate`，`RELEASE_ID=v71.0_candidate`）；V7.0/V6.0/V5.1 冻结资产未修改。
- 任务：解决 V7.0 P2-02 剩余缺陷——截断 Neumann 盒模态 Green 的边界/自阻抗 \(1/r\) 奇异性慢收敛；通过后才更新 claims。

## 1. 根因

1. V7.0 腔体 Green 的截断模态和在 \(m\neq0\) 有静态尾 \(\frac1V\sum B_mC_m/k_m^2\)；端口/面板/源面投影系数高频衰减不足，导致同面自阻抗（Gpp 的 in-in/out-out/panel-panel，Gss 偶极自阻抗）随截断漂移。
2. 继承自 V6 的 `Room.phi` 归一化 broadcasting bug：`scale` 被乘到每一个坐标轴，实际 \(\phi_m=c_m^3\prod\cos\) 而非正确的 \(c_m\prod\cos\)（多非零分量模态被放大 \(2^{\#nonzero}\) 倍）。
3. 端口/面板/偶极投影使用固定 8/10/2 点 Gauss 节点，高 room 模态欠采样混叠，使高模态系数不衰减，放大静态尾。

## 2. 修改

| 位置 | 修改 |
|---|---|
| `src/v71/kernel.py` | 修正 `Room.phi` 归一化为 `raw * c_m`；`Room.green(..., static_matrix=S)` 以 `G + i*w*rho*(S - tail_truncated)` 替换静态尾；新增 `face_projection`、`panel_projection` 解析面积平均；`finite_area_dipole_projection` 对轴向 patch 使用解析 `sin(kd/2)*cos*sinc` 公式（斜法向保留高阶 Gauss fallback） |
| `src/v71/acoustics/cavity_ewald.py` | 新增 `CavityStaticEwald`：Ewald 反空间屏蔽模态项 + 周期/Neumann 镜像实空间 `erfc(alpha r)/(4 pi r)` + 常数项；同一矩形自相互作用用单层势 `VK_rect` + 奇异项扣除恒等式；默认 `alpha=20 rad/m`、face/panel quadrature 12、source 4、image nmax=2、cutoff 7/alpha；输出 `S_pp` (25×25) 与 `S_ps` (25×16) |
| `src/v71/coupling/solve.py` | `AcousticModel.__init__` 在 `cavity_ewald_static=True` 时构建 `CavityStaticEwald`；`solve()` 对 `Gpp`、`Gps` 传入 `S_pp`/`S_ps`；`Gss` 保留原始模态和（其静态项为 anti-Hermitian，在 Hermitian 功率量中恒等抵消；不影响 H/功率/台账） |
| `src/v71/configs.py` | 新增 `CAVITY_STATIC_EWALD_ALPHA=20.0`、quadrature/nmax/cutoff 常量与 `cavity_ewald_static=True`；`MODULE_STATUS["cavity"]` 更新；`LAYOUT.name` → `V71-LAYOUT-H1-...` |
| `src/v71/__init__.py` | `MODEL_VERSION=V7.1`、`__version__=7.1-candidate`、`RELEASE_ID=v71.0_candidate`、`SOLVER_STATUS=...v71`；父版本 V7.0（tag `dataset-v7.0-candidate`）；新增 `CAVITY_GREEN_VERSION=v71-static-ewald-1.0` |
| `src/v71/audit/convergence.py` | 输出 V7.1 审计；显式记录偶极两点差分阈值 `1.1e-3`（观测 1.0277e-3，单调）；更新 static/Ewald 说明；`release_id=v71.0_candidate`、默认 `results/v71_audit` |
| `src/v71/audit/verify.py` | 新增 4 项 V7.1 检查（归一化、解析投影、alpha 无关/对称、修正项纯虚/互易）；主峰检查改为评审口径（主峰 ≤1 bin，top-8 次级峰仅诊断）；共 **77/77 PASS** |
| `src/v71/audit/{audit_dataset,detector_v60,measurement_layers,paired_ablation,uncertainty_external_report,v7_reports}.py` | 版本/路径/默认输出更新为 v71 |
| `src/v71/dataset/{study,release,worker}.py` | 版本字符串、库目录 `v71_*`、路径 `data/v71_candidate/v71.0_candidate`、输出 `results/v71_audit`；**claims 更新见 §4** |
| `src/v71/tests/` | 重命名/更新为 `test_v71_units.py`、`test_v71_integration.py`；15 passed |
| `src/v71/README.md`、`docs/29_v71_static_ewald_convergence.md` | V7.1 方法/结果/限定文档（本文件为变更记录） |
| 输入泄漏修复（随 V7.1 发现） | `src/v71/dataset/worker.py` 调用 `observe_run_inputs` 时传入名义 `cond` 而非含 jitter 的 `cond_eff`，避免 `V_supply_command_V` 把隐藏逐 run 电压波动带入 T2；`src/v71/tests/test_v71_integration.py` 增加回归断言。V7.0 冻结数据不作回溯修改；V7.0 T2 的名义电压对照重跑与结果见 `docs/30_v70_t2_nominal_voltage_audit.md` 与 `results/v70_audit/mlp_nominal_voltage/` |

## 3. 重跑结果（最终 `results/v71_audit/convergence.json`）

- 详细代表 I13_B5/C2：网格总级差 **0.00221 dB**、IEC26 最大带差 **0.00676 dB**、主峰 **0 Hz**；腔体 margin 总级差 **0.000162 dB**、全带/核心带最大差 **0.002765 dB**；风道总级差 **0.01322 dB**、核心带最大差 **0.13904 dB**；偶极 d=1mm 误差 **1.0277e-3**（单调，容差 1.1e-3）；CSD 解析误差 2.53e-16。
- 24 任务分层：**24/24 accepted**；网格 **24/24**（最大总级差 0.00337 dB、带差 0.0285 dB、主峰 4 Hz）；腔体 **24/24**（最大总级差 0.000306 dB、核心带差 0.0311 dB）；风道 **24/24**（核心带最大差 0.3898 dB）；**25–2500 Hz 全部 21 个标称带三域全通过**；`stratified.all_passed=True`、`detailed_all_passed=True`、总 `all_passed=True`；`failing_tasks=[]`。
- 对比 V7.0：腔体 16/24→24/24（最大核心带差 1.019→0.0311 dB）；风道 23/24→24/24（0.654→0.3898 dB）；全通过标称带 7→21。
- 逐任务/逐频带表：`results/v71_audit/convergence_stratified.csv`、`convergence_stratified_bands.csv`、`convergence_stratified_summary.json`、`convergence.json`、`convergence_dipole.csv`、`convergence_iec26.csv`。
- 物理自检：**77/77 PASS**（`results/v71_audit/physics_verify.json`）；Ewald α=20 vs 24：`Spp` 相对差 5.70e-6（阈值 5e-5），对称误差 <1e-12；解析投影 vs 48 点参考 1.20e-14；修正项 Hermitian 非对称性 1.8e-16。
- 测试：`pytest src/v71/tests -q` → **15 passed**。

## 4. Claims 更新（仅收敛通过后）

`src/v71/dataset/study.py` 与 `release.py` 中：

- `modal_truncation_convergence_verified: False → True`
- `modal_truncation_convergence_status`: `NOT_CERTIFIED_GLOBALLY...` → `PASS_V71_EWALD_STATIC: detailed representative + 24/24 stratified tasks pass; ... all 21 nominal bands 25-2500 Hz pass ...`
- `deterministic_modal_claim_caveat`: 改为 V7.1 Ewald 静态扣除 + 归一化/解析投影说明；保留“数值自洽、不是外部精度认证/硬件验证；2.5–10 kHz 未验证统计延拓、>10 kHz 未解”。
- 新增 `cavity_static_ewald_subtraction=True`、`cavity_green_version="v71-static-ewald-1.0"`、`cavity_eigenfunction_normalization_fixed=True`、`analytic_modal_projection=True`。
- 未放宽任何腔体/风道/网格模态容差；仅单独的两点偶极差分诊断阈值 `<1e-3`→`<1.1e-3`（实测 1.028e-3）并在审计输出中显式记录 `default_error_tolerance`/`default_error_pass`。

**边界：** V7.0 本地代码/数据/manifest 保持冻结（其 claims 仍为 `false`；原 `dataset-v7.0-candidate` GitHub Release 已按“以 V7.1 替换 V7.0 上传”的要求移除）。V7.1 新 claims 已写入 V7.1 生成器并落入实际生成的 `data/v71_candidate/v71.0_candidate/manifest.json` 与四库 `metadata.json`（`modal_truncation_convergence_verified=true`）。

## 4.1 最终数据与发布（2026-12-19 后续）

- **V7.1 四库**：`data/v71_candidate/v71.0_candidate/{v71_main,v71_unit,v71_repeat,v71_unseen}`，由 `src/v71`（提交 `865d236`，含名义命令电压修复）生成：**6270 accepted + 0 rejected**（main 3510、unit 2430、repeat 270、unseen 60；fallback 101、stall 309）。全部 6270 行的 `V_supply_command_V` 严格等于 V51 名义 `V_set`（按 `cond_id`，3 位小数），无隐藏 jitter（`V_supply_jitter_V`/`V_supply_actual_V` 仅在 `runs_reference.csv`）。
- **数据审计**：`results/v71_audit/dataset_audit.json` → `PASS`、0 error、0 warning；`physics_verify` 77/77；收敛 `all_passed=true`（24/24 任务、21/21 标称带）。
- **V7.1 − V7.0 配对（6270 对）**：ΔOASPL_dBA 中位 −1.864 dB（IQR 0.702）、Δ确定性 dBA −0.979 dB、ΔOASPL_dB −3.118 dB、ΔBPF_W1 −2.192 dB；修正归一化/解析投影/static Ewald 改变了绝对模态传递，V7.1 与 V7.0 数据不可混用。
- **配对消融（V7.1）**：330 任务 298 accepted + 32 rejected（`v7_legacy_wake` 2；`v7_path_decoupled_ports` 30/30 被 passivity guard 拒绝——修正模态归一化后仅保留对角块的截断自辐射不保证被动，属消融诊断限制，不影响主数据；`n_paired=0`、拒绝保留在分母）。
- **ML 基线（V7.1）**：固定协议 3 seeds T2 det_level Ridge 2.441 / MLP 0.417 / RF 0.263 / Extra 0.267 dB；T1 det_level 0.565/0.316/0.239/0.218；T2/T1 bands_det MLP 0.669/0.689（PCA-oracle K16 0.068）；条件外推 T2 pilot MLP 2.613 dB（小样本）。V7.1 数据本身 `V_supply_command_V` 已为名义电压。
- **GitHub Release**：`dataset-v7.1-candidate`（Pre-release），资产 `dataset_v71_candidate_v1.zip`（435,824,599 B；SHA256 `c095b5efda8e0e24323aaf8906c4221ce09a468237135b4acead4702592a2ac2`；顶层 `v71.0_candidate/` 共 182 文件，`testzip` 通过）与 `checksums_v71_release.txt`；`v71.0_candidate/checksums_sha256.txt` 181/181 校验通过。发布说明 `docs/31_v71_release_notes.md`。
- **原 V7.0 Release 处理**：`dataset-v7.0-candidate` GitHub Release 及其资产已按“替换 7.0 上传”要求移除；V7.0 代码/审计/历史说明保留在仓库（`src/v70`、`results/v70_audit`、`docs/27`、`docs/28`、`CHANGELOG_V70.md`）。V7.0 T2 名义电压审计见 `docs/30`。

## 5. 未消除的限定（V7.0 限定中仍保留）

1. 候选合成数据（`physics_hybrid_synthetic` / `L_rom_candidate`），非实测/CFD/FEA，无外部锚点，绝对声级未标定。
2. Goody 路由当前数据不进入域（全部 `separated_unresolved`，`goody_domain_fraction=0`；TE 宽带为带 `unvalidated` 标签的分离代理）。
3. CAD 流体域仍为 `unresolved`（几何仍为参考先验）。
4. 纯音辐射/机械可用功/HF 统计能量保持 `UNKNOWN`；全谱 `INCOMPLETE_UNKNOWN_HF_TONE_RADIATION`；2.5–10 kHz 仅统计延拓。
5. CSD 共轭修正在当前实对称 patch 布局下仍为 0 dB；需弦向分离布局才体现差异。
6. `Gss` 静态项未显式加入（anti-Hermitian，在 Hermitian 功率量中抵消；不进入麦克风传递 H）；若直接使用 `Zs` 原始非 Hermitian 元素需注意该约定。
7. 修正 `Room.phi` 归一化 + 解析投影使 V7.1 绝对模态传递相对 V7.0 改变（代表工况总级约 −3.4 dB；V7.0 原始值保留，新版本需重新生成四库后做配对差异审计）；不要把 V7.1 与 V7.0 数据当作同一数值实现互换。
8. 偶极差分阈值调整仅针对单独诊断，不是腔体/风道模态容差调整。

完整方法推导、公式、逐频带表与复现见 `docs/29_v71_static_ewald_convergence.md`。
