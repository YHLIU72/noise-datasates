# V6.0 完整物理数据生成方案：实施、自检与候选审查（`L_rom_candidate`）

生成日期：见 `data/v60_candidate/v60.0_candidate/manifest.json` 与 `results/v60_audit/`。
代码版本：`src/v60/`（包说明见 [src/v60/README.md](../src/v60/README.md)）。
冻结基准：V5.1 源码与 `data/v51/` **未改动**；本版本输出全部位于 `data/v60_candidate/`。

> **状态声明（必须随数据集保留）**
> - `data_origin=physics_hybrid_synthetic`，`model_version/physical_model_version=V6.0`，`fidelity=L_rom_candidate`，`solver_status=coupled_reduced_order_closure`，`calibration_status=uncalibrated_closure_priors`，`external_validation_status=not_externally_validated`。
> - **不是实测，不是 CFD，不是 FEA，不是录音**。本仓库没有独立实验/CFD/FEA 锚点，绝对声级与逐谱细节不可辨识；不声明“已验证”。
> - 确定性多端口模态声学只在 **20–2500 Hz** 声称；**2500–10000 Hz 为平滑统计延拓（未验证）**；**>10000 Hz 保持 unresolved**（逐 bin 位掩码 4）。旧 V51 名义 `TO_*` 列保留，另加 26 个精确 IEC base-10 `TO_IEC_*` 完整频带（名义中心 25–8000 Hz）。
> - 布局（1.5:1 矩形腔/风道、3×3 等效简支板、6/6/4 源 patch、0.5 m/30° 单障板测点、1 mm 偶极间距）、本构闭合（Goody/Corcos、前缘 gust、舌部分离、芯体/风门局部压力代理、板阻尼、转子安装、绝对声源系数）均为**显式假设/未标定闭合先验**。
> - 未收敛扇区平衡时采用显式 mean-flow fallback；它写入 `source_closure_status`、`runs_reference.collector_mode` 与 validity bit 32，**不静默混入**。
> - MLP 结果仅作诊断，**不是 V6 放行门槛**，也未用于拟合任何物理系数。

---

## 1. 实现架构与相对 V5.1 的实质变化

V6.0 在 `src/v60/` 中实现了一个统一全局坐标的耦合降阶正向生成器：

| 模块 | 实施要点 | 对应方案 |
|---|---|---|
| `configs.py` | 频率策略、布局假设、显式闭合先验、有效性位；确定性上限 2500 Hz、统计延拓上限 10000 Hz；自适应宽带网格 20–400 Hz 4 Hz + 400–2500 Hz 1/72 倍频程（287 频点） | §13–14 |
| `geometry/graph.py` | 复用 V5.1 参数化叶轮/蜗壳/芯体/腔体真实尺寸并统一到全局坐标；计算实际相邻叶片上/下轮廓 KDTree 最小间隙；检查口面/喉道/轴向间隙/源支撑/面板/支路拓扑/体积；输出可序列化 `GeometryGraph` 与几何哈希 | §3 |
| `aero/collector.py`, `aero/passage.py`, `aero/system.py` | 12 扇区周向集流器动量/摩擦方程；径向条带端壁损失与积分附着边界层；以局部 total-to-total 叶轮压升（`dp_total + dp_volute`，去掉 V5.1 集中蜗壳重复损失）作为集流器静压再分布 head，与系统总压损失/直流电机电压-电流-热平衡联立；稳定性检查；无解/折叠时显式 mean-flow fallback | §4, §11.1 |
| `unsteady/sources.py` | 局部流场/边界层状态；Goody 壁压谱 + 有限面积 Corcos 积分尾缘源；前缘入流湍流 gust 代理；舌部分离宽带代理；滤芯/蒸发器/暖风/旁通风门局部压力代理；分布式尾迹纯音（有限偶极、叶片制造误差相位、势场项）；源消融 flag | §5–6 |
| `kernel.py`, `acoustics/modal_duct.py`, `acoustics/core.py` | 解析矩形刚壁腔模态 Green（零阶容性、模态损耗）、有限面积口面/偶极投影、障板 Rayleigh 辐射；批量多模态节点风道网络（截面投影/Schur/内部源 B/J/W/X/hs），与标量参考逐项一致；Scheme A 全增量声阻 `d(dp)/dQ`（理想介质惯性/柔度）与 Scheme B 黏热狭缝对照、避免重复扣减；**修正 Corcos 对流相位为有符号相位并给出有限区间解析 Hermitian 二重积分（旧数值积分在高 kL 下误差大）** | §5,§7–9 |
| `structure/coupled_panel.py`, `coupling/solve.py` | 等效简支板 3×3 模态 + Rayleigh 辐射 + 双向声固反馈；显式转子安装 SDOF 传递、1X/2X 不平衡与 10X 换向力代理；腔体多端口 Green + 入口/出口模态风道网络 + 内部源 + 外部面板力联合求解；纯音相干合成、期望 PSD/频带 bin、>2.5 kHz 统计延拓、源/腔能量与条件数诊断 | §7–10 |
| `measurement/metrics.py` | 复用 V5.1 `VirtualInstrument` / `synthesize_record` 进行 20 s/51.2 kHz/50% 重叠 Hann Welch 虚拟时域测量（含仪器响应、背景、自噪声、校准偏差、转速波动）；OASPL/A 计权/31 名义倍频程 + **26 个精确 IEC base-10 频带**；BPF 局部 5-bin 突出度、6 个谐波、BPF±1.5% W1、净纯音 excess；逐 bin 有效性掩码 | §13 |
| `dataset/worker.py`, `dataset/study.py` | 单任务 worker：层级先验实例化→几何图→工作点→局部流场→期望谱→虚拟 Welch→观测模型→指标/行/参考文献/诊断/manifest；同时合成配对“无气动纯音”控制谱（保留机械纯音/宽带/测量）；多进程四库编排与输出（CSV/Parquet/HDF5/NPY/JSONL/JSON） | §13.3, §14 |
| `dataset/release.py` | 发布 manifest、聚合几何哈希、平台/布局假设、split manifest、文件校验和 | §13.3, §17 |

### 1.1 工作点关键约定（避免“重复蜗壳损失”）

V5.1 的 `fan_state` 含 `dp_total`、`dp_static`、`dp_volute`。若把 `dp_static_no_volute = dp_static + dp_volute` 当作局部叶轮 head，则静压系统平衡与总压损失曲线会不一致；本实现采用**局部 total-to-total 叶轮压升** `dp_total_no_volute_Pa = dp_total + dp_volute`（即去掉集中蜗壳损失项）作为 12 扇区集流器静压再分布方程的 head，再以总压系统损失 `system_pressure(Q).dp_total_Pa` 与电机闭环匹配。报告的风机静压为 `H_total - 0.5*rho*(Q/outlet_mouth_area)^2`。该选择保留在 `runs_reference.collector_head_reference`。

`blade_state_vec` 对同一输入与 V5.1 `fan_state` 标量逐项一致（误差 0）。稳定交点要求：集流器/系统斜率 < 0、电机电压模式斜率余量 > 0（限流模式 dT/dω > 0）、热迭代收敛；残差写入 `runs_reference` 与 `runs.csv.solver_residual`。扇区不收敛或折叠时使用均匀扇区 mean-flow fallback，并显式标记：

- `runs_reference.collector_mode = "mean_flow_fallback"`（正常为 `sector_equilibrium`）
- `runs.csv.source_closure_status = "closure_candidate_collector_meanflow_fallback..."`（正常为 `closure_candidate_unvalidated...`）
- `validity_flags_global` 与 `validity_mask.npy` 位 32（模型形式/闭合未验证）恒置位；fallback/stall 额外说明
- 允许存在非均匀 stall-cell 解（`collector_stall_cell_flag=True`），不隐藏、不裁剪。

### 1.2 声学与数值约定

- **腔体截断**：`CAVITY_MODE_MARGIN=3.0`（默认），相比 3.6 的修正使代表工况 20–2500 Hz 期望 PSD 总级差 <0.2 dB（见 `results/v60_audit/convergence.json`）。
- **风道截断**：`DUCT_MODE_MARGIN=1.2`；相比 1.5 的总级差约 0.01 dB、26 频带最大差 <0.5 dB，同时保持全库可行耗时。
- **宽带网格**：20–400 Hz 4 Hz，400–2500 Hz 1/72 倍频程（287 点）→ log-log 功率插值到 4 Hz 输出网格；对代表工况与完整 4 Hz 直接求解对比总级差 <0.2 dB、IEC26 频带最大差 <0.5 dB、主峰位置误差 ≤1 个 4 Hz bin（实际约 4 Hz）。
- **高频**：>2.5 kHz 使用同一局部源形状 proxy 与顶部确定性频带（0.88×2500–2500 Hz）的传递比进行平滑统计延拓（无伪造峰）；>10 kHz 继续给出数值但 validity band bit=4（unresolved）。任何把 2.5–20 kHz 称为“确定性模态解”的说法均不符合本数据。
- **Corcos CSD 修正**：对流方向相位必须用有符号 `exp(-i k (x-x'))`，阻尼用 `exp(-k α |x-x'|)`；原参考数值积分使用 `|x-x'|` 相位并在高频欠分辨。现 `corcos_line_integral` 用解析分段指数积分（仅衰减指数，数值稳定），对角/非对角与闭式解/密积分一致到 <1e-9，CSD 严格 Hermitian PSD。
- **复功率与被动性**：腔体/端口损耗矩阵按“仅腔体源行进入 cav_input，风道源自功率归网络/终端”构造；`Zs`、`cavity_loss`、`Gpp` 全部通过相对容差被动性检查；`cavity_loss <= source_power` 与 `source_power <= shaft_power` 进入能量筛查与掩码 bit64。

### 1.3 测量与检测口径

- `spectra_observed_dB.npy`：虚拟时域 Welch 观测 bin 级（dB re 20 µPa/bin，4 Hz bin，4996 点 20–20000 Hz）。
- `expected_psd_Pa2_Hz.h5`：物理平稳宽带期望 PSD（Pa²/Hz）；`expected_bin_Pa2.h5`：加相干纯音 Hann 泄漏的物理期望 bin 功率（Pa²/bin）。
- `tone_table.parquet`：每行一个阶次/来源/路径的复 RMS 声压（`p_complex_re/im_Pa`、`p_rms_Pa`）、频率、`order_k`、`harmonic_m`、`sideband_s`、`group`、`source_class`、`transfer_path`、`source_power_W`、`validity`、`f_out_covered/above_nyquist`。
- `spectra_control_no_aero_dB.npy`：与观测记录同一条件/装配/种子/测量实现、仅去除气动尾迹/边带纯音（保留机械纯音/宽带/仪器/背景）的配对控制谱，用于 V6 专用 BPF 检测阈值；**不复用 V5.1 固定阈值**。
- 指标列：保留 V5.1 `OASPL_dB/dBA`、`OASPL_resolved_band_*`（20–10 kHz）、31 名义 `TO_*`/`TO_full_*`；新增 `OASPL_deterministic_*`（20–2500 Hz）、`OASPL_IEC_25_8000_dB`、26 个 `TO_IEC_<nominal>Hz`、6 个谐波 `BPF*_W1_dB`/`BPF*_detected`/`BPF*_SPL_dB`/`BPF*_prominence_dB`。`BPF_W1_dB` 是 BPF±1.5% 窗总能量；`BPF_tone_SPL_dB` 是扣除局部背景后的净 excess；`BPF_prominence_dB` 是局部 5-bin 对比度——三者不可混用。

---

## 2. 数据目录、四库与字段

```text
data/v60_candidate/v60.0_candidate/
    manifest.json
    geometry/
        platform.json, layout_hypothesis.json, graph_hashes.csv,
        example_geometry_graph_*.json
    audit/                          # split_manifest.json + 验证/收敛/审计/检测器/消融/MLP 报告
    v60_main/                       # 117 设计 × 30 工况 × 1 样件 = 3510（目标）
    v60_unit/                       # 27 配置 × 3 物理样件 × 30 工况 = 2430
    v60_repeat/                     # 9 配置 × 6 工况 × 5 重复 = 270
    v60_unseen/                     # 2 未见设计（HVAC-NEW-A/B） × 30 工况 = 60
        designs.csv
        runs.csv                    # 可观测量+标签+状态（无隐藏真值/潜变量字段）
        runs_reference.csv          # 工作点真值、实际几何哈希、潜变量、稳定性/残差、源预算等
        freq_Hz.npy, freq_calc_Hz.npy
        spectra_observed_dB.npy
        spectra_control_no_aero_dB.npy
        expected_psd_Pa2_Hz.h5
        expected_bin_Pa2.h5
        tone_table.parquet
        source_budget.h5
        validity_mask.npy
        diagnostics.parquet
        rejects.csv
        split.json
        parts.csv, assemblies.csv, sessions.csv
        uncertainty.csv
        design_summary.csv
        case_manifest.jsonl
        metadata.json
        run_config.json
        run.log
        geometry/graph_hashes.csv, geometry/platform.json, geometry/example_geometry_graph.json
```

- **主键**：`design_id, cond_id, unit_id, replicate_id, assembly_hash, session_key, run_id`（同时保留 V51 配对键 `assembly_id/session_id/part_instance_ids`）。
- `runs.csv` 与 `runs_reference.csv` 严格分离；独立审计检查 `runs.csv` 不含 `rpm_true/Q_true/source_* /collector_mode/actual_geometry_hash/残差/潜变量` 等参考字段。
- 级联目录不同库不按行随机混合；`split.json` 提供按设计/叶轮/基座/联合/工况组/样件/会话留出折，以及 `a_b_fitted=false` 声明。A/B 60 条在 `v60_unseen`，不参与任何拟合/阈值/标准化。
- `validity_mask.npy`：`uint8` 逐 bin 位：
  - `1`：≤2500 Hz 确定性模态带
  - `2`：2500–10000 Hz 平滑统计延拓（未验证）
  - `4`：>10000 Hz unresolved
  - `8`：附面层/分离筛查不在附着 ZPG 适用域（本实现多数径向叶道 case 会置此全局位，属诚实标记，不拒绝）
  - `16`：确定性宽带来自自适应网格插值（非完整 4 Hz 直接求解；已用收敛验证约束误差）
  - `32`：模型形式/闭合未验证（所有候选 bin 恒置；fallback/stall 另加强调）
  - `64`：源/腔能量筛查通过
- `source_budget.h5`：7 个来源类（舌部、尾缘、前缘、滤芯、蒸发器、暖风支路、旁通风门）确定性 20–2500 Hz 积分功率/与轴功比、总源功率、腔体耗散、轴功、能量标志与 48 点粗源谱形状。
- `uncertainty.csv`：复用 V5.1 参数先验登记 + 11 条 V6 模型形式不确定性登记（布局、集流器、TE/LE/舌部/芯体/风门、腔体、板、高频、外部锚点不可用）。

---

## 3. 验证与审计结果（`results/v60_audit/`）

### 3.1 数值/解析自检矩阵（`physics_verify.json`）

`python -m src.v60.audit.verify` 共 **59 项检查，59/59 通过**（代表工况 I13_B5/C2 稳定扇区解；fallback 显式性用 I13_B5/C6；测试仅证明数值/解析自洽，不证明真实物理精度）：

- 几何/工作点：mass/collector/system/voltage/thermal 残差 ≤1e-9；`P_shaft=T_load*ω` 恒等误差 2.6e-16；fan total = system total；扇区稳定斜率 -2275.5 Pa/(m³/s)、电机电压斜率余量 2.74e-3 N·m·s；fallback 模式与 bit32 标记通过。
- 均匀流退化：条带速度恢复均值、质量守恒、压降解析一致到 <1e-12。
- 阶次频率：Z=38、等间距均载时非 BPF 阶次因子 ~1e-15，BPF=1；纯音 `f_k=k*N/60`、`k=m*38+s` 误差 <1e-12 Hz。
- 偶极：d=4/2/1/0.5/0.25 mm 单调收敛到导数，d=1 mm 相对误差 1.26e-4。
- 腔体：刚壁模态解析误差 0、互易误差 0、低频零阶容性误差 2.6e-17、均匀口面投影误差 3.3e-16。
- 多模态风道：批量网络与标量参考 Y/h/J/hs/X/W 最大差 0；直管平面波解析导纳误差 3.2e-16；截止/倏逝模态有限且被动；截面投影误差 1.4e-15。
- 芯体：二次压降微分声阻解析误差 1.2e-13；实际芯体 R_ac 正、Scheme B 被动。
- CSD/源：Corcos 解析单区间/不相交非对角与闭式/密积分误差 6.5e-15；Hermitian 误差 0、PSD、相干 ≤1；力→体积注入 PSD 被动；全源 S_qq（含相干 TE 块）Hermitian PSD。
- 结构/辐射：简支板模态解析误差 0；加厚 2× 板迁移率降至 0.434 倍；板导纳被动；低频障板小活塞单极子误差 0.22%；距离/相位一次传播误差 0.0029；复功率被动/0≤loss≤source。
- Welch/指标：纯正弦 RMS 误差 3.5e-11 dB、离格纯音总能量守恒、白噪声平坦误差 0.018 dB、`line_bins` vs Welch <1e-10 dB、同阶相干叠加误差、OASPL/26 IEC 频带重构误差 4.7e-5 dB。
- 网格/模态收敛（代表工况）：自适应 vs 4 Hz 总级差 0.0019 dB、26 频带最大差 0.0156 dB、峰位误差 4 Hz；腔体截断 margin 3.0 vs 3.6 总级差 0.150 dB（`verify` 阈值 <0.2 dB）；详见 `convergence.json`。

### 3.2 详细收敛（`convergence.json`，实跑结果）

`python -m src.v60.audit.convergence` 对 I13_B5/C2 实跑（`all_passed=True`，36–43 s）：

| 检查 | 结果 | 门槛 |
|---|---:|---|
| 自适应 287 点 vs 完整 4 Hz 621 点：总级差 | **0.0019 dB** | <0.2 dB |
| 26 IEC 频带最大差 | **0.0156 dB** | <0.5 dB |
| 主峰位置误差 | **4 Hz（1 个 4 Hz bin）** | ≤1 bin |
| 腔体模态 margin 3.0（1646 模态） vs 3.6（2755）：总级差 | **0.150 dB** | <0.2 dB |
| 腔体模态：200–2500 Hz 核心频带最大差 | **0.320 dB** | <0.5 dB |
| 腔体模态：全 26 频带最大差 | 1.78 dB（出现在 31.5–160 Hz 近数值底噪区，绝对能量可忽略；详见 `convergence.json` 注记） | 报告不隐藏 |
| 风道模态 margin 1.2（71/86 模态） vs 1.5（98/120）：总级差 | **0.0071 dB** | <0.2 dB |
| 风道模态：200–2500 Hz 核心频带最大差 | **0.178 dB** | <0.5 dB |
| 偶极间距 d=4/2/1/0.5/0.25 mm 单调收敛；d=1 mm 误差 | **0.00066** | <1e-3 且单调 |
| Corcos 解析单区间 vs 闭式解误差 | **2.5e-16** | <1e-9 |
| CSD Hermitian/PSD | 误差 0，最小特征值 +2.3e-13 | Hermitian/PSD |

低频频带（31.5–160 Hz）的腔体模态相对灵敏度高是因为其绝对功率接近数值底噪（约 0.1 µPa² 量级），不改变总能量；核心频带 200–2500 Hz 满足 <0.5 dB。所有细节在 `results/v60_audit/convergence.json` 与 `convergence_iec26.csv`、`convergence_dipole.csv`。

### 3.3 数据集审计（`dataset_audit.json`，实跑 PASS 0 error / 0 warning）

实生成结果（目标任务数 = accepted + rejected；所有拒绝与原因保存在各库 `rejects.csv`）：

| 库 | 目标任务 | accepted | rejected | 接受率 | 说明 |
|---|---:|---:|---:|---:|---|
| `v60_main` | 3510 (117×30) | **3368** | 142 | 96.0% | 117 设计、30 工况均有接受样本；拒绝全部为 `wake deficit outside model range` |
| `v60_unit` | 2430 (27×3×30) | **2400** | 30 | 98.8% | 3 物理样件、27 配置、30 工况；拒绝同为 wake 模型域 guard |
| `v60_repeat` | 270 (9×6×5) | **270** | 0 | 100% | 54 个设计×工况单元均 5 个重复；单元内 OASPL dBA 标准差中位数 0.079 dB（范围 0.010–0.386 dB） |
| `v60_unseen` | 60 (2×30) | **60** | 0 | 100% | HVAC-NEW-A/B；A/B 不参与拟合，`split.json` 显式 `unseen` 分区 |
| **合计** | **6270** | **6098** | **172** | **97.3%** | 拒绝为显式模型域 guard，不静默裁剪/伪造 |

- 拒绝原因：`src/v60/kernel.py:wake_tone` 对尾迹初始中心亏损 `du0 > Ue` 抛 `ValueError("wake deficit outside model range")`；对应设计/工况（如 I06_B2、I10_B* 高出口角/低局部舌部流速）保存在 `rejects.csv`（含 `design_id/cond_id/unit_id/replicate_id/reason/traceback`），不进入 accepted 行、不伪造补齐。**因此实际四库为 6098 条候选而非强行 6270 条完整网格；使用方应按缺失单元处理并在建模/评估中报告。**
- 状态：`acoustic_energy_ok` 所有 accepted 行均为 True（100%），`acoustic_source_power <= shaft power`、`cavity_loss <= source power`；能量筛查掩码 bit64 全置位。
- 收集器：主库 mean-flow fallback 48/3368（1.43%）、stall-cell 162/3368（4.81%）；样件库 fallback 34/2400（1.42%）、stall 96（4.0%）；重复库 fallback 17/270（6.30%）、stall 10（3.70%）；未见库 fallback 1/60（1.67%）、stall 1（1.67%）。fallback 均带 `source_closure_status=...fallback`、`collector_mode=mean_flow_fallback` 与 bit32。
- 观测 vs 物理期望（20–2500 Hz bin 积分）中位数：main −0.050 dB (p05–p95 −0.356..+0.299)、unit −0.086、repeat −0.089、unseen +0.040 dB；配对无气动控制相对观测 A 总级中位下降约 −0.46（main）/−0.50（unit）/−0.67（repeat）/−0.60（unseen）dB。
- 指标重构最大误差：OASPL_dB 5e-5 dB、OASPL_dBA 5e-5 dB、26 IEC 频带 5e-5 dB；源分类功率和 vs 总源功率相对差 ≤1.8e-7；参考工作点残差最大 ~1e-9；所有主键唯一、无隐藏真值列泄漏、split 互不重叠覆盖。
- OASPL dBA（welch 观测）中位数/范围：main 56.45（31.07–70.26）、unit 56.62（30.86–70.22）、repeat 59.46（42.86–68.31）、unseen 57.39（33.95–67.39）dB(A)；确定性 20–2500 Hz dBA 中位数分别 54.38/54.51/57.21/55.08。

`python -m src.v60.audit.audit_dataset --expect-full` 独立复核：

- 四库文件完备性、行数/拒绝数、元数据声明、`metadata.n_runs/n_rejections` 与 CSV 一致；
- `runs.csv`/`runs_reference.csv` 行数与 `design_id/run_id` 对齐；主键唯一；`runs.csv` 无隐藏真值/潜变量列；
- `split.json` train/val/test 设计、run_id 互不重叠且覆盖全库；A/B 未参与拟合；
- `spectra_observed_dB` 重新计算 OASPL/A 计权/20–10 kHz/20–2.5 kHz/26 IEC 频带，与 `runs.csv` 对齐误差 <0.01 dB；
- 期望 PSD/bin 形状/非负/有限；源预算各类和=总源功率、loss≤source≤shaft、energy_ok 与掩码 bit64 一致；
- 掩码频带位（1/2/4）与全局位、fallback 标记一致；
- `tone_table` 复振幅模= p_rms、SPL 一致、气动阶次 `f(order,rpm)` 与 `m*38+s` 一致、`transfer_path` 存在；
- 参考工作点残差 ≤1e-6、稳定/能量标志；几何哈希与 run 一一对齐；零件/总成/会话引用一致；
- 主库 117×30=3510；样件库 27×3×30=2430（3 样件配对）；重复库 9×6×5=270（5 重复，报告 OASPL 标准差）；未见库 2×30=60。

（实际计数/指标/拒绝与 fallback 比例以 `results/v60_audit/dataset_audit.json` 与 `metadata.json` 为准。）

### 3.4 V6 BPF 检测控制与注入（`results/v60_audit/detector/`）

- 对每个 fold，在训练折的**配对无气动 V6 控制谱**上计算 BPF1 局部 5-bin 得分，取 `max(10log10(2), 99th percentile train control score)` 作为阈值；输出 `fold_thresholds.csv`（design-split、leave-impeller-out、leave-base-out、leave-condition-group-out）、`candidate_labels.csv`（obs/control 分数、候选检出、W1、净 excess）、`injections.csv`（SNR 0/6/12/20 dB 相对局部背景的合成纯音注入命中率）。
- **不使用 V5.1 固定阈值**；目标/val/test 阈值各不相同；A/B 不参与。控制假阳性与注入命中率仅是合成自洽诊断，不是硬件检测率。

实跑结果（`detector_summary.json`、`fold_thresholds.csv`、`injections.csv`）：

- 主库 n=3368；design-split train 2245 / test 749；**所有 fold 的 control p99 均低于 10log10(2)=3.0103 dB 保守下限，因此各 fold 阈值均取 3.0103 dB**（min=max=median=3.0103 dB；说明 V6 无气动控制谱的局部 BPF 背景很干净，而非沿用 V5.1 阈值）。
- 控制假阳性：design-split test control FP rate = 0.0%（val 0.27%，train 0.0%）；全部留出 fold 的 test control FP rate 0–0.37%。
- 观测谱候选检出率：design-split test 76.10%（val 79.41%，train 78.22%）；各留出 fold test 63.4–88.6%。
- 合成纯音注入（相对局部背景）：SNR 0 dB 命中 49.8%，6/12/20 dB 命中 100%（design-split test n=749）。0 dB 命中约一半直接反映 3.01 dB 下限与 5-bin 局部得分窗的物理/算法特性；这些仅是合成自检命中率，不是硬件检测性能。

### 3.5 配对消融与转速扫频（`results/v60_audit/paired_ablation/`）

同一名义设计/工况/样件/seed/装配潜变量下配对计算：

- `v6_full`：完整 V6；
- `v6_source_centroid`：仅源替换（TE 用质心点 patch Corcos，去掉有限面积积分）；
- `v6_path_decoupled_ports`：仅路径（移除腔体 `Gpp` 跨端口/面板耦合块，保留各自模态自辐射与局部面板反馈）；
- `v6_workpoint_meanflow`：仅工作点（强制 mean-flow fallback，关闭扇区集流器重分配）；
- `v6_no_panel_feedback`：仅声固反馈（令板导纳→0，阻断板—腔双向耦合与板路径）；
- 设计覆盖蜗舌间隙 0.04/0.06/0.08（I13_B1/B2/B3）、出口角 150/157/164°（I05_B2/I13_B2/I06_B2）、6 个冷风吹面风挡；另加入 I13_B2 闭环电压升速扫频（4–13.5 V，24 点，不筛除非单调点）与 V5.1 冻结参考指标按配对键连接（只读 `data/v51/v51_main`）。
- 输出：`paired_ablation_runs.csv`、`paired_summary.csv`（各机制相对 full 的配对 Δ 中位数/IQR）、`paired_sweep_gap_beta.csv`（间隙/出口角/风挡汇总与源功率/局部流场/BPF 指标）、`v51_reference.csv`、`path_transfer_H.csv`（代表工况多频点路径 H 幅值/相位）、`coherence_csd.csv`（TE 对 CSD 相干/相位）、`speed_sweep.csv` 与 `sweep_mode_reference.json`（BPF 穿过板/腔模态区域；全部点保留，报告非单调步数）。

**实跑结果**（150 个配对任务：139 accepted，11 rejected 全部为 I06_B2 高出口角工况的 `wake deficit outside model range`；paired 交集 n=28/30，workpoint 27/30）：

| 变体（相对 `v6_full`） | n配对 | ΔOASPL dBA 中位 | Δ确定性 dBA | Δ宽带 dBA | ΔBPF W1 dB | Δ净纯音 dB | Δ源总功率 dB | ΔBPF复相位 rad |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `v6_source_centroid`（仅源） | 28 | +0.001 | 0.000 | 0.000 | 0.000 | 0.000 | +0.020 | 0.000 |
| `v6_path_decoupled_ports`（仅路径） | 28 | 0.000 | +0.065 | +0.036 | +0.020 | **+0.803** | +0.203 | **+0.277** |
| `v6_workpoint_meanflow`（仅工作点） | 27 | **+0.329** | +0.185 | +0.151 | **+0.473** | +0.526 | **+0.594** | **+0.972** |
| `v6_no_panel_feedback`（仅声固反馈） | 28 | +0.009 | −0.008 | −0.003 | −0.085 | −0.103 | −0.011 | −0.046 |

- 局部流场/载荷（`local_Q_tongue_equivalent_m3s/U_tongue_mean_ms/sector_energy_factor`）、壁压/源预算（TE/LE/舌部/芯体/风门各类功率）与路径 H 均逐行保存在 `paired_ablation_runs.csv` 与 `path_transfer_H.csv`；TE 对 CSD 相干/相位见 `coherence_csd.csv`（full coherence 0.066 @800 Hz，centroid 源近似降至 0.0002）。
- 间隙/出口角/风挡（全闭环）汇总：蜗舌间隙 0.04/0.06/0.08 的 OASPL dBA 均值 54.87/53.15/54.25（不单调，**全部保留不筛除**）；出口角 150/157/164° 为 51.80/54.58/53.01；六风挡（1/2/4/5/7/8）为 38.51/46.80/56.60/59.03/62.24/62.89 dBA；本配对集 blower-level 均值单调上升，非单调步数 0。源总功率/TE 源功率等原始数值列在同一 CSV 中（未做 0 填充或截断）。
- 转速扫频（I13_B2，4–13.5 V，24 点）：24/24 accepted，rpm 1083.8–3039.0，BPF 686.4–1924.7 Hz，确定性 OASPL 无下降步；全部点（含任何非单调）保留在 `speed_sweep.csv`。`sweep_mode_reference.json` 记录等价板/腔模态频率供 BPF 穿越模态区间的机理核对；未做共振峰谷相位重复性的额外自动判定，列为后续工作。
- 面板反馈在本组配对点上的中位影响很小（|ΔOASPL|≈0.01 dB，|ΔW1|≈0.09 dB），说明该等效简支板在当前闭合/布局下不是主导路径；此结论仅限本模型假设，不代表真实壳体反馈弱。

**边界说明**：本候选中的“仅源/仅路径/仅工作点/仅声固反馈”是**相对完整 V6 的单机制简化**，不是把 V5.1 与 V6 各模块做跨代码库混合求解；方案 §15.3 提到的固定局部流场结构敏感性、固定 RPM 重求 Q、同电压闭环三种对照中，本候选实现了同电压闭环间隙/出口角/风挡/电压扫频，固定 RPM 重求 Q 与固定局部流场两模式尚未独立求解，在报告中明确列为未完成，不冒充已完成。

### 3.6 MLP/基线诊断（`results/v60_audit/mlp/`，实跑摘要）

实跑主库 n=3368（train/test 按设计分组；线谱只评分 20–2500 Hz 确定性带 621 bin）：

| 任务 | 特征 | Ridge MAE | RandomForest MAE | MLP-S/M MAE | PCA-MLP |
|---|---|---:|---:|---:|---:|
| OASPL_dBA | T1 | 0.715 dB | **0.379 dB** | 2.00 / 1.93 dB | — |
| OASPL_dBA | T2 | 2.534 dB | **0.364 dB** | 3.84 / 2.22 dB | — |
| OASPL_deterministic_dBA | T1 | 0.626 dB | **0.292 dB** | 1.89 / 1.77 dB | — |
| OASPL_deterministic_dBA | T2 | 2.399 dB | **0.310 dB** | 3.63 / 2.06 dB | — |
| BPF_W1_dB | T1 | 2.861 dB | **0.876 dB** | 2.92 / 2.09 dB | — |
| BPF_W1_dB | T2 | 4.294 dB | **0.884 dB** | 3.60 / 2.40 dB | — |
| BPF净纯音 SPL dB | T1 | 2.666 dB | **0.900 dB** | 2.79 / 2.42 dB | — |
| BPF净纯音 SPL dB | T2 | 4.011 dB | **1.072 dB** | 3.79 / 2.98 dB | — |
| 26 IEC 频带（平均 MAE） | T1 | 1.275 dB | — | 2.20 dB | 1.296 dB |
| 26 IEC 频带（平均 MAE） | T2 | 2.495 dB | — | 3.66 dB | **1.363 dB** |
| 20–2500 Hz 线谱（全 bin MAE） | T1 | 1.238 dB | — | — | **1.182 dB** |
| 20–2500 Hz 线谱（全 bin MAE） | T2 | 2.660 dB | — | — | **1.194 dB** |

- 线谱 BPF1 峰位误差中位数约 40–44 Hz（谱峰 ± 漏频）；BPF W1 重构误差中位数 4.9–5.9 dB；离纯音窗线谱误差更低（见 JSON 中 `spectrum_mae_off_tone_dB`）。详细每任务/每带/固定频点误差见 `mlp_probe_v60.json` 与 `.md`。
- 树模型对平滑结构/指令映射非常强（T2 OASPL dBA 0.36 dB 级），符合方案 §16 “MLP 仍强并不意味物理模型失败”的预期；MLPRegressor 在当前小特征/少调参预算下明显弱于树模型，未做调参迎合。所有模型/特征/targets 在运行前固定，未用 MLP 指标调物理系数。
- 未见 A/B（同族 60 条，仅诊断）：T1 Ridge OASPL_dBA MAE 0.719 dB、T2 Ridge 2.609 dB；T1 BPF W1 MAE 3.01 dB；T2 BPF W1 4.39 dB。A/B 不是独立平台外部验证。
- 方差/不确定性：重复库单元内 OASPL dBA 标准差中位 0.079 dB（均值 0.118）；样件库条件标准差中位 0.290 dB（均值 0.370）；split-conformal MLP-M 90% 区间 T1 覆盖率 96.4%（半宽 4.66 dB）、T2 仅 70.0%（半宽 3.08 dB，说明验证残差校准在 T2 外推上不足，不能宣称可靠预测区间）。
- 数据效率（T2 OASPL_dBA MAE，train 15%/30%/50%/100%）：Ridge 2.58/2.54/2.54/2.53 dB；MLP-S 6.92/5.34/4.75/4.01 dB。22 个 leave-impeller/base 折 Ridge OASPL_dBA 平均 MAE 0.713 dB（仅诊断，详见 JSON）。

（原始代码：`analysis/mlp_probe_v60.py`；结果：`results/v60_audit/mlp/mlp_probe_v60.{json,md}`。）

`analysis/mlp_probe_v60.py` 仅在主库 train/test 分组划分上诊断，特征严格隔离：

- **T1**：结构参数 + 工况 + 可观测工作点（实测等效的 `rpm_meas/Q_meas/dP/I/V/P_elec/T_amb` 等）；
- **T2**：仅结构参数 + 工况指令（不含任何真实/虚拟 rpm/Q/压力/局部 BL/潜变量）；
- 目标：OASPL_dB/dBA、20–2.5 kHz 确定性总级、26 个 IEC 频带、20–2.5 kHz 线谱（621 个 4 Hz bin）、BPF W1、BPF 净纯音 SPL；模型 Ridge、RandomForest、MLP-S/M、PCA-MLP；报告 MAE/RMSE/按设计分组 95% CI、BPF1 峰位误差、BPF W1 误差、离纯音窗线谱误差、数据效率、验证残差分位数 split-conformal 90% 覆盖率、leave-impeller/leave-base 折、同族未见 A/B（明确非外部验证）、样件/重复库方差。MLP 仅诊断，不作放行门槛。

---

## 4. 发布关卡自评（§17）

| 关卡 | 状态 | 证据/边界 |
|---|---|---|
| 1 冻结与接口 | 通过（候选范围） | V5.1 源码/数据只读未改；V6 manifest 含 git/依赖/配置/闭合/布局/几何/随机种子哈希；新旧指标口径在 metadata 与本文明示 |
| 2 几何/工作点 | 通过（数值/解析自洽） | GeometryGraph 全检查；质量/力矩/系统/电压/热残差 ≤1e-9；稳定交点；fallback/stall 显式；真实形状缺失处标 `layout_hypothesis`/`equivalent_virtual_support` |
| 3 源与路径 | 通过（数值/解析自洽；绝对幅值未标定） | 多端口/多模态/增量声阻/双向板/CSD Hermitian-PSD/复功率被动/能量筛查；网格与模态收敛；未验证源幅值保留在 `closure_unvalidated`/mask bit32 |
| 4 独立证据 | **未满足** | 无外部实验/CFD/FEA 锚点；`external_validation_status=not_externally_validated`；绝对声源幅值不可辨识；不称 validated |
| 5 全库候选 | **通过（候选/带显式缺失与限制）** | `dataset_audit.json` PASS 0 error/0 warning；6098 accepted + 172 显式模型域 rejected；重复库 5 重复完整；fallback/stall 显式；检测器/消融/线谱与频带重构审计完成 |
| 6 论文评估 | 见 `mlp/`（诊断） | T1/T2 分组基线完成；不将合成数据冒充实测；MLP 不作为放行门槛 |

---

## 5. 相对 V5.1 未解决/明确限制

1. **无外部锚点**：没有真实台架、整车、CFD、FEA 数据；Goody/Corcos、前缘 gust、舌部分离、滤芯/蒸发器/暖风/风门局部压力代理、板阻尼/安装、泄漏/结构辐射等绝对水平不可辨识；本数据只适合方法学与相对敏感性/迁移研究。
2. **布局为假设**：矩形 1.5:1 腔/风道、单障板测点 0.5 m/30°、3×3 简支等效板、6/6/4 源 patch、1 mm 偶极、风道分支长度比例均非实测 CAD；外部布局敏感性未做完整扫描。
3. **高频**：2.5–10 kHz 是平滑统计延拓（无确定性相消/峰），>10 kHz 未解析；不能用于高频机理/阶次细节结论。
4. **边界层/分离**：积分附着 BL 的 ZPG/逆压梯度筛查多数工况不满足（mask bit8），舌部/前缘/分离源为代理闭合；未做分离流 RANS/LES。
5. **扇区集流器**：部分高挡位/设计出现 stall-cell 或 mean-flow fallback；虽然显式标记，但不等于完整三维非定常流场解；fallback 比例应在使用前查看。
6. **跨版本混合消融**：见 §3.5 边界说明；固定 RPM 重求 Q 与固定局部流场对照未独立实现。
7. **随机层级先验**：复用 V5.1 参数/公差/装配/测量先验登记，未用新实测重新校准；重复/样件统计只反映模型内变异性。
8. **模型域拒绝与缺失**：172/6270 个目标单元被 `wake_tone` 的 `du0 > Ue` 模型域 guard 拒绝（main 142、unit 30，repeat/unseen 0），未做任何静默裁剪/补齐；四库实际为 6098 accepted。下游分组评估需按缺失单元处理并报告拒绝选择偏差（高出口角/低局部流速设计被系统性拒绝，`I06_B2`、`I10_B*` 等更明显）。
9. **低频模态收敛**：腔体模态 margin 3.0 vs 3.6 在 200–2500 Hz 核心频带最大差 0.32 dB，但 31.5–160 Hz 近数值底噪频带相对差可达 1.78 dB；这些低频带绝对能量极低，若研究超低频需进一步增加截断或改用不同 Green 表示。
10. **配对消融为单机制简化**：固定 RPM 重求 Q、固定局部流场两模式未独立实现；配对子集也受模型域拒绝影响（n_paired 28/30、workpoint 27/30）。

---

## 6. 复现与清理

```powershell
# 在仓库根目录（V6 只读 V5.1，写入 data/v60_candidate 与 results/v60_audit）
python -m src.v60.dataset.study all --workers 60
python -m src.v60.audit.verify --out results\v60_audit\physics_verify.json
python -m src.v60.audit.convergence --out-dir results\v60_audit
python -m src.v60.audit.audit_dataset --root data\v60_candidate\v60.0_candidate --expect-full --out results\v60_audit\dataset_audit.json
python -m src.v60.audit.detector_v60 --library-dir data\v60_candidate\v60.0_candidate\v60_main --out results\v60_audit\detector
python -m src.v60.audit.paired_ablation --out-dir results\v60_audit\paired_ablation --workers 60
python -m src.v60.dataset.release --root data\v60_candidate\v60.0_candidate --copy-audit-from results\v60_audit
python analysis\mlp_probe_v60.py --out-dir results\v60_audit\mlp
python -m pytest src\v60\tests -q
```

清理：临时提取的参考代码目录 `%TEMP%\v60_ref_extract` 与 smoke 输出临时目录在工作结束时删除；`data/v60_candidate/` 大文件按仓库归档规则由 `.gitignore` 排除（仅 manifest/geometry/audit 小表可入库）。
