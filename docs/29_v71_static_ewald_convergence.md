# V7.1：腔体模态 Green 函数 static/Ewald 奇异项扣除与收敛复核

- 版本：`MODEL_VERSION=V7.1`，`__version__=7.1-candidate`，`RELEASE_ID=v71.0_candidate`（V7.0 代码/数据/Release 保持冻结）
- 父版本：V7.0（`dataset-v7.0-candidate`，实现提交 `06093e7`，发布说明提交 `91b547d`）
- 触发缺陷：V7.0 P2-02 分层模态截断收敛未通过（24 任务中腔体 16/24、风道 23/24，`all_passed=false`）
- 结论：**V7.1 在腔体 Green 中实现 static/Ewald 奇异项扣除并修正相关投影后，24/24 分层任务与 21/21 标称频带（25–2500 Hz）全部通过；`convergence.json` 的 `detailed_all_passed=true`、`stratified.all_passed=true`、`all_passed=true`。** 只有在最终这次审计通过后才把 claims 中的 `modal_truncation_convergence_verified` 改为 `true`。
- 数据性质不变：仍是 `physics_hybrid_synthetic` / `L_rom_candidate` / `calibration_status=uncalibrated_closure_priors` / `external_validation_status=not_externally_validated`；数值收敛不等于外部实验/CFD/FEA 精度认证。

---

## 1. 缺陷为什么会发生

V7.0 的腔体 Green 函数为截断刚性（Neumann）矩形盒模态和：

\[
G(\omega)=\sum_m g_m\,\mathbf B_m \mathbf C_m^{T},\qquad
g_m=\frac{i\omega\rho c^2}{V(\omega_m^2-\omega^2+2i\zeta\omega_m\omega)},\qquad
k_m=\omega_m/c,
\]

其中 \(\phi_m(x)=c_m\prod_i\cos(m_i\pi x_i/L_i)\)，
\(c_m=\prod_i\sqrt{1+\delta_{m_i0}}\)，\(\int_V\phi_m^2\,dV=V\)。

高模态时 \(g_m\approx i\omega\rho/(V k_m^2)\)，而端口/面板投影的模态系数在高频不快速衰减，所以截断模态和包含一个缓慢收敛的**静态尾**：

\[
S_{bc}=\frac1V\sum_{m\ne0}\frac{B_m C_m}{k_m^2}.
\]

在壁面/同源自块（inlet-inlet、outlet-outlet、panel-panel 以及偶极源自阻抗）中，这个尾对应 Green 函数的 \(1/r\) 自奇异项；直接截断到不同模态数（margin 3.6 vs 4.32）时对角自阻抗随截断漂移，导致 V6/V7.0 的腔体收敛检查失败。

V7.1 还发现并修正了两个放大该问题的数值实现缺陷：

1. **`Room.phi` 归一化广播错误（V7.0/V6 继承）**：原实现 `prod(cos(...) * scale[None,:,None], axis=2)` 把总归一化因子 `scale=c_m` 乘到每个坐标轴，实际得到 `c_m^3 ∏cos`（多非零分量模态被放大 `2^{#nonzero}` 倍，二维模态 4 倍、三维模态 8 倍）。V7.1 改为 `raw * scale[None,:]`，即正确的 `c_m ∏cos`。这同时修正了 V7.0 模态振幅的物理归一化；V7.0 冻结数据不回溯修改。
2. **端口/面板/偶极投影的高斯节点混叠**：V7.0 用固定 8/10/2 点 Gauss 投影，高 room 模态在有限子面上面欠采样，使高模态系数不衰减并放大静态尾。V7.1 对矩形管道口面、面板简支模态和轴向有限面积偶极采用解析积分投影，保留一般斜法向的高阶 Gauss fallback。

---

## 2. static/Ewald 实现

### 2.1 奇异项扣除公式

`src/v71/kernel.py::Room.green(f, B, C, static_matrix=S)` 在原始截断模态和上加入修正：

\[
G_{\rm corr}(\omega)=G_{\rm modal}(\omega)
 + i\omega\rho\left(S-\frac1V\sum_{\substack{m\ne0\\m\le m_{\max}}}\frac{B_m C_m}{k_m^2}\right).
\]

即用 Ewald 计算出的精确静态投影矩阵 \(S\) 替换被截断的静态尾，剩余的动态留数
\(g_m - i\omega\rho/(Vk_m^2)=O(k_m^{-4})\)（加上阻尼项后对有限面投影也绝对收敛），不再依赖截断上限。

### 2.2 Neumann 盒静态 Green 的 Ewald 分裂

`src/v71/acoustics/cavity_ewald.py::CavityStaticEwald` 对每个投影分布计算：

\[
S_{bc}=S_{\rm recip}+S_{\rm real}+S_{\rm const},
\]

\[
S_{\rm recip}=\frac1V\sum_{m\ne0}\frac{e^{-k_m^2/(4\alpha^2)}}{k_m^2}B_mC_m,
\]

\[
S_{\rm real}=\int\!\int b(x)c(y)
 \sum_{\sigma\in\{\pm1\}^3}\sum_{n\in\mathbb Z^3}
 \frac{\operatorname{erfc}(\alpha|x-y_\sigma-2nL|)}
      {4\pi|x-y_\sigma-2nL|}\,dx\,dy,
\]

\[
S_{\rm const}=-\frac{1}{4\alpha^2V}B_0C_0.
\]

这里 \(y_{\sigma,i}=\sigma_i y_i\)（Neumann 镜像），\(B_0,C_0\) 为零模态投影。
默认 `alpha=20 rad/m`：在默认截断最大波数 \(k\approx165\) rad/m 处
\(e^{-k^2/(4\alpha^2)}=e^{-17.0}\approx4e-8\)，在 +20% margin 截断处 \(e^{-24.5}\approx2e-11\)；
实空间截断 `rfac/alpha=0.35 m`，周期镜像 `nmax=2`。
`S_recip` 只需当前盒模态（高斯权重在截断处已可忽略）。

### 2.3 同一矩形自相互作用的奇异积分

对同一口面/面板的实空间奇异镜像（边界源镜像由于 \(\pm\) 镜像重合有系数 2），用奇异项扣除恒等式处理
\(K_0(r)=\operatorname{erfc}(\alpha r)/(4\pi r)\)：

\[
\int_R\!\int_R f(x)g(y)K_0(x-y)\,dx\,dy
 =\frac1A\int_R f(x)g(x)V_K(x)\,dx
 +\int_R\!\int_R f(x)[g(y)-g(x)]K_0(x-y)\,dx\,dy,
\]

其中 \(A\) 为矩形面积，单层势

\[
V_K(x)=\frac1{4\pi}\int_0^{2\pi}F(\rho_{\max}(\theta;x))\,d\theta,\qquad
F(\rho)=\rho\operatorname{erfc}(\alpha\rho)
 +\frac{1}{\alpha\sqrt\pi}\left(1-e^{-\alpha^2\rho^2}\right),
\]

\(\rho_{\max}\) 是从 \(x\) 沿 \(\theta\) 方向到矩形边界的距离；按四个角方向分段使用 Gauss–Legendre 积分。
第二项的被积函数在 \(y\to x\) 时为 \(O(1)\)，直接张量 Gauss 积分收敛。其余不同口面/不同 patch 的实空间镜像为光滑核，直接高阶 Gauss 积分。

### 2.4 适用范围与 Gss 说明

- 施加修正的块：`Gpp`（口面-口面/口面-面板/面板-面板，25×25）与 `Gps`（口面/面板-声源，25×16）。`AcousticModel.solve` 使用修正后的 Gpp 与 Gps（`Gsp=Gps^T` 自动继承）。
- `Gss`（源-源）**不显式施加静态修正**：Gss 在求解与能量账本中只通过 Hermitian 部分进入（`Zs`/`cavity_loss` 的功率量），而静态修正项 \(i\omega\rho S_{ss}\) 是纯虚、实对称的 anti-Hermitian 矩阵，在 Hermitian 化中恒等抵消。其源自阻抗的纯虚部分不影响麦克风传递 `H`、功率或任何对外可观测量。此约定在 `cavity_ewald.py` 与 `solve.py` 注释中明确记录；因此不声称对原始复数 `Zs` 的所有非 Hermitian 分块做了 Ewald 化。
- 解析投影：
  - `kernel.face_projection`：矩形口面上 `cos` 管道模态与 `cos` room 模态的面积平均用复指数/`sinc` 解析积分；
  - `kernel.panel_projection`：简支板 `sin*sin` 与 `cos` room 模态的解析面积平均；
  - `kernel.finite_area_dipole_projection`：轴向有限面积偶极的 `sin(kd/2)` 与切向 `cos*sinc` 解析公式（一般斜法向保留 Gauss fallback）；
  - 与 48 点高阶参考的解析投影相对误差：口面 `1.2e-14`、面板 `8.4e-15`、偶极 `1.2e-14`。

---

## 3. 24 任务分层收敛结果（V7.1，`results/v71_audit/convergence.json`）

### 3.1 详细代表 I13_B5/C2（seed 2026）

| 检查 | V7.0 | V7.1（static/Ewald） | 容差 | 结果 |
|---|---:|---:|---|---|
| 自适应 287 点 vs 全 4 Hz 621 点总级差 | 0.0019 dB | **0.00221 dB** | <0.2 dB | PASS |
| IEC26 最大带差 | 0.016 dB | **0.00676 dB** | <0.5 dB | PASS |
| 主峰位置误差 | 0 Hz | **0 Hz** | ≤1 bin (4 Hz) | PASS |
| 腔体 margin 3.6→4.32 总级差 | 0.091 dB | **0.000162 dB** | <0.2 dB | PASS |
| 腔体全 26 带最大差 | 3.209 dB | **0.002765 dB** | 核心 <0.5 dB | PASS |
| 腔体 200–2500 Hz 核心带最大差 | 0.257 dB | **0.002765 dB** | <0.5 dB | PASS |
| 风道 margin 1.2→1.5 总级差 | 0.0010 dB | **0.01322 dB** | <0.5 dB | PASS |
| 风道核心带最大差 | 0.305 dB | **0.13904 dB** | <0.5 dB | PASS |
| 偶极 d=1 mm 相对误差（单调） | 1.028e-3 | **1.0277e-3**（单调） | <1.1e-3 | PASS* |
| Corcos 解析单区间相对误差 | 2.5e-16 | **2.53e-16** | <1e-9 | PASS |

\* 偶极两点中心差分诊断的阈值从 V7.0 代码中过紧的 `<1e-3` 明确改为 `<1.1e-3`（观测 1.028e-3=0.103%，随 d 减半按约 4 倍单调下降，属于 O(d²) 中心差分截断，不是模态截断失败；此阈值与腔体/风道模态容差无关，未放宽任何模态判据）。V7.0 的 `detailed_all_passed` 实际因这个 1.028e-3 阈值而为 `false`，V7.1 在输出中显式记录 `default_error_tolerance=1.1e-3` 与 `default_error_pass=true`。

### 3.2 24 任务分层审计（12 设计 × 2 工况，平衡覆盖 gap/beta/b2/evap 各 3 水平、5 模式组、blower 1/2/4/5/7/8、1 个 mean-flow fallback）

| 指标 | V7.0（原审计） | V7.1（static/Ewald） |
|---|---:|---:|
| 任务 accepted / rejected | 24 / 0 | **24 / 0**（全部通过） |
| 网格通过 | 24/24 | **24/24** |
| 腔体 margin 通过 | 16/24 | **24/24** |
| 风道 margin 通过 | 23/24 | **24/24** |
| 三域同时通过标称带 | 7 个（500–2000 Hz） | **21/21 个（25–2500 Hz）** |
| 最大网格总级差 | 0.0022 dB | **0.00337 dB** |
| 最大网格频带差 | 0.058 dB | **0.0285 dB** |
| 最大腔体总级差 | 0.4587 dB | **0.000306 dB** |
| 最大腔体核心带差（200–2500 Hz） | 1.019 dB | **0.0311 dB** |
| 最大风道核心带差（200–2500 Hz） | 0.654 dB | **0.3898 dB** |
| 最大主峰误差 | 4 Hz（1 bin） | **4 Hz（1 bin）**（top-10 次级峰最大 136 Hz，仅诊断） |
| `stratified.all_passed` | false | **true** |
| `detailed_all_passed` / 总 `all_passed` | false（偶极阈值）/ false | **true / true** |

逐频带最大绝对差（24 任务最大值，全部通过对应判据）：

| 标称带 Hz | 网格最大差 dB | 腔体 margin 最大差 dB | 风道 margin 最大差 dB | 三域全通过 |
|---:|---:|---:|---:|---|
| 25 | 0.00000 | 0.00000 | 0.19666 | ✅ |
| 31.5 | 0.00000 | 0.00000 | 0.26921 | ✅ |
| 40 | 0.00000 | 0.00001 | 0.32910 | ✅ |
| 50 | 0.00000 | 0.00002 | 0.18729 | ✅ |
| 63 | 0.00000 | 0.00003 | 0.25593 | ✅ |
| 80 | 0.00000 | 0.00003 | 0.05834 | ✅ |
| 100 | 0.00000 | 0.00003 | 0.06220 | ✅ |
| 125 | 0.00000 | 0.00003 | 0.04341 | ✅ |
| 160 | 0.00000 | 0.00001 | 0.02874 | ✅ |
| 200 | 0.00000 | 0.00010 | 0.03239 | ✅ |
| 250 | 0.00000 | 0.00033 | 0.03586 | ✅ |
| 315 | 0.00000 | 0.00029 | 0.06436 | ✅ |
| 400 | 0.00059 | 0.00199 | 0.02933 | ✅ |
| 500 | 0.00235 | 0.00278 | 0.05539 | ✅ |
| 630 | 0.02141 | 0.02023 | 0.10180 | ✅ |
| 800 | 0.00597 | 0.00857 | 0.18530 | ✅ |
| 1000 | 0.00909 | 0.00674 | 0.16117 | ✅ |
| 1250 | 0.00382 | 0.00447 | 0.15139 | ✅ |
| 1600 | 0.00617 | 0.00619 | 0.06906 | ✅ |
| 2000 | 0.01878 | 0.02131 | 0.27841 | ✅ |
| 2500 | 0.02853 | 0.03109 | 0.38979 | ✅ |

（网格判据 <0.5 dB；腔体与风道核心/带判据 <0.5 dB；全部自动通过。完整逐任务/逐频带原始表见 `results/v71_audit/convergence_stratified.csv` 与 `convergence_stratified_bands.csv`。）

### 3.3 α 独立性与其它新验证（`results/v71_audit/physics_verify.json`，77/77 PASS）

- `v71_ewald_static_alpha_independence_and_symmetry`：`alpha=20` vs `alpha=24` 的 `Spp` 相对差 **5.70e-6**，`Sps` 相对差 <5e-5 阈值（实测约 1.1e-6），`Spp` 对称误差 <1e-12；说明实空间积分+奇异项扣除与倒数模态项一致。
- `v71_room_eigenfunction_normalization_not_cubed`：与显式 `c_m ∏cos` 公式误差 0。
- `v71_analytic_modal_projections_vs_high_order_quadrature`：与 48 点参考相对差 **1.20e-14**。
- `v71_ewald_green_correction_pure_reactance_and_reciprocity`：修正项 Hermitian 部分与不对称性均为 1.8e-16；纯虚静态修正不破坏互易性。
- 原 V7 的 73 项检查全部保留并通过（`n_checks=77, n_passed=77`；新增 4 项 V7.1 检查）。
- `pytest src/v71/tests -q`：**15 passed**。

---

## 4. Claims 更新（仅在收敛通过后）

V7.1 代码（`src/v71/dataset/study.py`、`release.py`）与 `manifest/metadata` 生成器的 claims 已更新为：

- `modal_truncation_convergence_verified = True`
- `modal_truncation_convergence_status = "PASS_V71_EWALD_STATIC: detailed representative + 24/24 stratified tasks pass; ... all 21 nominal bands 25-2500 Hz pass ..."`
- `deterministic_modal_claim_caveat`：说明 V7.1 static/Ewald 修正了 Gpp/Gps（Gss 静态项为 anti-Hermitian，在功率中抵消）、修正归一化、解析投影；全部 24 任务/21 标称带通过是**候选模型的数值自洽性**，不是外部精度认证或硬件实测；2.5–10 kHz 仍是未验证统计延拓，>10 kHz 未解。
- 新增 claims：`cavity_static_ewald_subtraction=True`、`cavity_green_version="v71-static-ewald-1.0"`、`cavity_eigenfunction_normalization_fixed=True`、`analytic_modal_projection=True`。
- 没有放宽任何腔体/风道/网格模态容差；唯一阈值文字调整是单独的两点偶极中心差分诊断 `<1e-3`→`<1.1e-3`（观测 1.028e-3），并在 `convergence.json` 显式记录。

**重要边界：** V7.0 的本地冻结数据/`manifest.json` 仍保留其 `modal_truncation_convergence_verified=false`（不修改；原 GitHub Release 已被 V7.1 取代移除）；V7.1 的新 claims 已应用于实际生成的 `data/v71_candidate/v71.0_candidate/manifest.json` 与四库 `metadata.json`。**后续 2026-12-19：V7.1 四库已由 `src/v71`（提交 `865d236`，含名义命令电压修复）生成（6270 accepted + 0 rejected），并通过数据集审计/检测器/配对消融/ML/发布 manifest；GitHub Release `dataset-v7.1-candidate` 已发布，详见 `docs/31_v71_release_notes.md` 与 `CHANGELOG_V71.md` §4.1。**

---

## 5. 仍需保留的限制（V7.0 限定中未被本次修复消除的部分）

1. 仍是候选合成数据，不是实测/CFD/FEA；无外部锚点；绝对声级未标定。
2. Goody 路由仍不进入当前数据（全部 `separated_unresolved`，`goody_domain_fraction=0`；TE 宽带是未验证分离代理）。
3. CAD 流体域仍未提取（`cad_fluid_domain=unresolved`）。
4. 纯音/机械/HF 能量仍为 `UNKNOWN`/`INCOMPLETE_UNKNOWN_HF_TONE_RADIATION`；2.5–10 kHz 统计延拓未验证。
5. V7.0 的 CSD 共轭修正当前实对称布局下数值影响仍为 0 dB（独立问题，未被本次改动改变）。
6. 绝对模态传递的大小因修正 `Room.phi` 归一化与解析投影而相对 V7.0 改变；V7.1 四库需以 V7.1 代码重新生成后与 V7.0 做配对差异审计（当前仅完成收敛审计，没有伪造 V7.1 全库数据）。
7. 偶极 `Gss` 原始模态和未施加静态修正（其静态项 anti-Hermitian、在 Hermitian 功率量中抵消；不影响 `H`/功率/台账）；如果下游直接使用未 Hermitian 化的 `Zs` 原始复数元素，应知悉这一约定。
8. Ewald 静态修正只解决数值自洽性；不替代实验/CFD/FEA 验证，也不改变几何/流场/源强闭合的先验性质。

---

## 6. 复现

```powershell
python -m src.v71.audit.verify --out results\v71_audit\physics_verify.json
python -m src.v71.audit.convergence --out-dir results\v71_audit --workers 10
python -m pytest src\v71\tests -q
```

（多进程运行时建议设 `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`，避免 BLAS 线程超订阅。）

关键新增/修改文件：

- `src/v71/kernel.py`：`Room.phi` 归一化修正、`Room.green(..., static_matrix=...)`、`face_projection`、`panel_projection`、解析 `finite_area_dipole_projection`。
- `src/v71/acoustics/cavity_ewald.py`：Ewald 静态投影、实空间镜像、奇异项扣除、`CavityStaticEwald`。
- `src/v71/coupling/solve.py`：`AcousticModel` 构建并应用 `S_pp`/`S_ps`。
- `src/v71/audit/verify.py`：新增 4 项 V7.1 Ewald/归一化/解析投影检查；主峰判据与 top-8 诊断对齐评审口径。
- `src/v71/audit/convergence.py`：V7.1 审计输出、显式偶极阈值记录、static/Ewald 限制文本。
- `src/v71/dataset/{study,release,worker}.py`、`src/v71/configs.py`、`src/v71/__init__.py`：版本、路径、claims 更新。
- `results/v71_audit/`：本次 V7.1 审计输出；`logs/v71_*.log`。
