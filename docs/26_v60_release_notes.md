# Dataset v6.0-candidate · V6.0 耦合降阶物理候选噪声数据

- Release tag：`dataset-v6.0-candidate`
- 数据版本：`6.0.0-candidate`（release_id `v60.0_candidate`）
- 生成日期：2026-12-14
- 代码提交：`1962a08`（`Add V6.0 coupled reduced-order physics candidate generator and audits`）
- `data_origin`：`physics_hybrid_synthetic`
- `physical_model_version`：`V6.0`
- `fidelity`：`L_rom_candidate`
- `solver_status`：`coupled_reduced_order_closure`
- `calibration_status`：`uncalibrated_closure_priors`
- `external_validation_status`：`not_externally_validated`

> **数据性质：V6.0 候选数据集（candidate only）。不是实测、不是 CFD/FEA、不是录音，未做外部实验/CFD/FEA 验证，绝对声级未标定。**
> 确定性多端口模态声学只在 **20–2500 Hz** 声称；**2500–10000 Hz 为未验证的平滑统计延拓**；**>10000 Hz 为 unresolved**（逐 bin validity mask）。布局、源支撑、面板、腔体矩形截面、声源系数/闭合先验均为显式假设。V5.1 源码与 `data/v51/` 未改动。

---

## 1. 资产

| 文件 | 大小 | SHA256 |
|---|---:|---|
| `dataset_v60_candidate_v1.zip` | 367,136,815 B（350.1 MiB） | `04c85df7fe09b22f92594cb7feda2e0912baf99dadbf52a9f37e84031bb7d769` |
| `checksums_v60_release.txt` | — | 上述 zip 的 SHA256/字节数清单 |

zip 内顶层目录为 `v60.0_candidate/`，共 139 个文件；`zipfile.testzip()` 校验通过。解压后可直接用 `manifest.json`、`audit/` 与四库目录核对。

---

## 2. 目录与文件

```text
v60.0_candidate/
    manifest.json                       # release_id/origin/model/fidelity/版本/哈希/校验和/声明
    geometry/
        platform.json, layout_hypothesis.json, graph_hashes.csv
        example_geometry_graph_v60_*.json
    audit/                              # 本次发布时复制的审计/验证/消融/MLP 报告（见第 5 节）
    v60_main/                           # 117 设计 × 30 工况 × 1 样件 = 3510 目标
    v60_unit/                           # 27 配置 × 3 物理样件 × 30 工况 = 2430 目标
    v60_repeat/                         # 9 配置 × 6 工况 × 5 重复 = 270 目标
    v60_unseen/                         # HVAC-NEW-A/B × 30 工况 = 60 目标
        designs.csv, runs.csv, runs_reference.csv, rejects.csv
        split.json, parts.csv, assemblies.csv, sessions.csv, uncertainty.csv
        design_summary.csv, case_manifest.jsonl
        metadata.json, run_config.json, run.log
        freq_Hz.npy, freq_calc_Hz.npy
        spectra_observed_dB.npy         # 虚拟时域 Welch 观测 bin 级 (n,4996) float32
        spectra_control_no_aero_dB.npy  # 配对无气动纯音控制谱 (保留机械纯音/宽带/仪器/背景)
        expected_psd_Pa2_Hz.h5          # 物理平稳宽带期望 PSD [Pa²/Hz]
        expected_bin_Pa2.h5             # 物理期望 bin 功率（宽带 + 纯音 Hann 泄漏）[Pa²/bin]
        tone_table.parquet              # 复 RMS 纯音：order_k/f_Hz/复声压/source_class/transfer_path/validity
        source_budget.h5                # 7 类源功率积分/轴功/腔体耗散/能量标志/粗源谱
        validity_mask.npy               # uint8 逐 bin 位掩码
        diagnostics.parquet             # 工作点/声学/能流/条件数/fallback 诊断
        geometry/graph_hashes.csv, geometry/platform.json, geometry/example_geometry_graph.json
```

### 2.1 主键与字段隔离

- 主键：`design_id, cond_id, unit_id, replicate_id, assembly_hash, session_key, run_id`（另保留 V51 配对键 `assembly_id/session_id/part_instance_ids`）。
- `runs.csv`：可观测量与标签（工况设定、实测等效转速/风量/压差/电流/功率/温度、OASPL、频带、BPF 指标、来源/版本/状态字段），**不含**隐藏真值/潜变量。
- `runs_reference.csv`：参考/评估真值（真实工作点、实际几何哈希、潜变量、稳定性/残差、源/腔功率预算等），**不得作为 T2 输入**。

### 2.2 有效性掩码 `validity_mask.npy`（uint8 逐 bin）

| 位 | 含义 |
|---:|---|
| 1 | ≤2500 Hz 确定性模态带 |
| 2 | 2500–10000 Hz 平滑统计延拓（未验证） |
| 4 | >10000 Hz unresolved |
| 8 | 附面层/分离筛查不在附着 ZPG 适用域（多数叶道工况置位） |
| 16 | 确定性宽带来自自适应网格插值（非 4 Hz 直接解；已做收敛核验） |
| 32 | 模型形式/闭合未验证（所有候选恒置；mean-flow fallback/stall 另强调） |
| 64 | 源/腔能量筛查通过（所有 accepted 行均为 1） |

---

## 3. 实际生成结果（目标 6270；accepted 6098 + rejected 172）

| 库 | 目标任务 | accepted | rejected | 接受率 | 设计/工况/样件/重复 |
|---|---:|---:|---:|---:|---|
| `v60_main` | 3510 (117×30) | **3368** | 142 | 96.0% | 117 设计、30 工况、1 样件 |
| `v60_unit` | 2430 (27×3×30) | **2400** | 30 | 98.8% | 27 配置、3 物理样件、30 工况 |
| `v60_repeat` | 270 (9×6×5) | **270** | 0 | 100% | 9 配置、6 工况、5 重复（54 单元均满 5 条） |
| `v60_unseen` | 60 (2×30) | **60** | 0 | 100% | HVAC-NEW-A/B、30 工况；A/B 不参与拟合 |
| **合计** | **6270** | **6098** | **172** | **97.3%** | 拒绝全部显式记录，不裁剪补齐 |

- **拒绝原因**：172 条全部来自 `src/v60/kernel.py:wake_tone` 的模型域 guard `du0 > Ue`（`ValueError: wake deficit outside model range`）；集中于 I06_B2、I10_B* 等高出口角/低局部舌部流速设计。每条拒绝的 `design_id/cond_id/unit_id/replicate_id/reason/traceback` 保存在各库 `rejects.csv`，不进入 accepted 行。**下游评估须按缺失单元处理，并注意拒绝选择偏差。**
- **收集器状态**：主库 mean-flow fallback 48/3368 = 1.43%、stall-cell 162/3368 = 4.81%；样件库 fallback 34/2400 = 1.42%、stall 96 = 4.00%；重复库 fallback 17/270 = 6.30%、stall 10 = 3.70%；未见库 fallback 1/60 = 1.67%、stall 1 = 1.67%。fallback 写入 `collector_mode=mean_flow_fallback`、`source_closure_status=...fallback` 与 validity bit 32，不静默混入。
- **能量筛查**：所有 accepted 行 `acoustic_energy_ok=True`（100%），`acoustic_source_power <= shaft power`、`cavity_loss <= source power`；bit64 全置位。
- **OASPL_dBA（Welch 观测，中位数 / 范围）**：main 56.45 / 31.07–70.26；unit 56.62 / 30.86–70.22；repeat 59.46 / 42.86–68.31；unseen 57.39 / 33.95–67.39 dB(A)。确定性 20–2500 Hz 的 dBA 中位数分别为 54.38 / 54.51 / 57.21 / 55.08。
- **观测 vs 物理期望（20–2500 Hz bin 积分）中位数**：main −0.050 dB（p05–p95 −0.356..+0.299）、unit −0.086、repeat −0.089、unseen +0.040 dB。
- **重复性/样件差异**：repeat 单元内 OASPL_dBA 标准差中位 0.079 dB（范围 0.010–0.386 dB）；unit 同设计×工况跨 3 样件标准差中位 0.290 dB（均值 0.370 dB）。

---

## 4. 模型要点（与 V5.1 的实质差异）

1. **工作点闭环**：12 扇区周向集流器动量/摩擦 + 径向条带/端壁损失 + 附着边界层 + 总压系统损失 + 直流电机/绕组热平衡。局部叶轮 head 用 total-to-total（`dp_total + dp_volute`，去掉重复蜗壳损失），报告风机静压扣出口动压。稳定交点/残差写入参考行（本库残差最大 ~1e-9）。
2. **统一几何**：全局坐标 `GeometryGraph`；真实相邻叶片上/下轮廓 KDTree 最小间隙；口面/喉道/轴向间隙/源支撑/面板/支路拓扑检查；序列化几何哈希。
3. **声学**：解析矩形刚壁腔体多模态 Green（零阶容性、模态损耗）+ 多模态节点风道网络（截面投影/Schur/内部源，与标量参考逐项一致）+ 双向等效简支板声固反馈 + 障板 Rayleigh 辐射；增量声阻 `d(dp)/dQ`（Scheme A）与黏热狭缝对照（Scheme B，避免重复扣减）。
4. **声源**：Goody 壁压 + 有限面积 Corcos 积分（有符号对流相位、解析 Hermitian 二重积分）尾缘源；前缘入流 gust；舌部分离；滤芯/蒸发器/暖风/风门局部压力代理；分布式尾迹纯音（有限偶极、叶片制造误差相位、势场项）；机械 1X/2X 不平衡与 10X 换向力经板-腔路径。
5. **测量**：复用 V5.1 `VirtualInstrument`/`synthesize_record`（20 s、51.2 kHz、50% 重叠 Hann Welch，含仪器响应、背景、自噪声、校准偏差、转速波动）；新增 26 个精确 IEC 61260 base-10 完整频带 `TO_IEC_*` 与 `OASPL_IEC_25_8000_dB`，同时保留 V51 名义 `TO_*` 列。
6. **检测口径**：`BPF_W1_dB` = BPF±1.5% 窗总能量；`BPF_tone_SPL_dB` = 扣除局部背景的净 excess；`BPF_prominence_dB` = 局部 5-bin 对比度。三者不可混用；检测阈值须用 V6 无气动控制谱按训练折重定，不沿用 V5.1 固定阈值。

---

## 5. 验证/审计摘要（zip 内 `audit/` 同份）

| 项目 | 结果 | 文件 |
|---|---|---|
| 数值/解析自检 | **59/59 通过** | `audit/physics_verify.json` |
| 网格/模态/偶极/CSD 收敛 | `all_passed=True` | `audit/convergence.json` |
| 数据集审计 | **PASS，0 error / 0 warning** | `audit/dataset_audit.json` |
| 检测器（V6 控制谱 fold 阈值） | 阈值均为 3.0103 dB 下限；test 控制 FP 0.0%；观测候选检出 76.1%；注入 6 dB 命中 100% | `audit/detector/` |
| 配对消融 + 间隙/出口角/风挡/转速扫频 | 150 任务 139 accepted；4 变体 + V5.1 冻结参考对照 | `audit/paired_ablation/` |
| MLP/基线诊断（非门槛） | T2 OASPL_dBA：RF 0.364 / Ridge 2.534 / MLP-M 2.215 dB | `audit/mlp/` |
| 测试 | `pytest src\v60\tests -q` → 9 passed | 代码仓库 |

### 5.1 收敛关键数值（I13_B5/C2 代表工况）

- 自适应网格（287 点：20–400 Hz 4 Hz + 400–2500 Hz 1/72 倍频程）vs 完整 4 Hz 直接求解（621 点）：总级差 **0.0019 dB**，26 IEC 频带最大差 **0.0156 dB**，主峰位置误差 **1 个 4 Hz bin**。
- 腔体模态 margin 3.0（1646 模态）vs 3.6（2755 模态）：总级差 **0.150 dB**，200–2500 Hz 核心频带最大差 **0.320 dB**；全 26 频带最大差 1.78 dB 出现在 31.5–160 Hz 近数值底噪区（绝对能量可忽略，已如实报告）。
- 风道模态 margin 1.2（71/86 模态）vs 1.5（98/120 模态）：总级差 **0.0071 dB**，核心频带最大差 **0.178 dB**。
- 偶极间距 d=4/2/1/0.5/0.25 mm 单调收敛；d=1 mm 误差 0.00066。Corcos 解析单区间/闭式误差 2.5e-16，CSD Hermitian/PSD 通过。

### 5.2 数据集审计关键数值

- OASPL_dB、OASPL_dBA、26 IEC 频带由观测谱独立重构的最大误差 **5e-5 dB**；源分类功率和 vs 总源功率相对差 ≤1.8e-7。
- 主键唯一、`runs`/`runs_reference` 1:1 对齐、`split.json` 分区互不重叠并覆盖全库、`runs.csv` 无隐藏真值列泄漏。
- 配对无气动控制相对观测 A 总级中位下降：main −0.46 dB、unit −0.50 dB、repeat −0.67 dB、unseen −0.60 dB。

### 5.3 配对消融摘要（`audit/paired_ablation/paired_summary.csv`）

| 变体（相对 `v6_full`） | n配对 | ΔOASPL dBA | Δ确定性 dBA | ΔBPF W1 dB | Δ净纯音 dB | Δ源总功率 dB | ΔBPF复相位 rad |
|---|---:|---:|---:|---:|---:|---:|---:|
| `v6_source_centroid`（仅源近似） | 28 | +0.001 | 0.000 | 0.000 | 0.000 | +0.020 | 0.000 |
| `v6_path_decoupled_ports`（仅路径解耦） | 28 | 0.000 | +0.065 | +0.020 | **+0.803** | +0.203 | **+0.277** |
| `v6_workpoint_meanflow`（仅工作点 fallback） | 27 | **+0.329** | +0.185 | **+0.473** | +0.526 | **+0.594** | **+0.972** |
| `v6_no_panel_feedback`（仅声固反馈） | 28 | +0.009 | −0.008 | −0.085 | −0.103 | −0.011 | −0.046 |

- 全闭环间隙 0.04/0.06/0.08 的 OASPL_dBA 均值 54.87/53.15/54.25（**不单调，全部保留**）；出口角 150/157/164° 为 51.80/54.58/53.01；六风挡 1/2/4/5/7/8 为 38.51/46.80/56.60/59.03/62.24/62.89。
- I13_B2 电压扫频 4–13.5 V、24 点全部 accepted；rpm 1083.8–3039.0，BPF 686.4–1924.7 Hz；全部点保留。
- **边界**：消融是相对完整 V6 的单机制简化，不是 V5.1/V6 跨代码库混合求解；固定 RPM 重求 Q、固定局部流场两模式未独立求解，明确标为未完成。

### 5.4 MLP/基线诊断摘要（仅诊断，不作放行门槛）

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
| 26 IEC 频带 | T1 | 1.275 dB | — | 2.20 dB | 1.296 dB |
| 26 IEC 频带 | T2 | 2.495 dB | — | 3.66 dB | **1.363 dB** |
| 20–2500 Hz 线谱（全 bin） | T1 | 1.238 dB | — | — | **1.182 dB** |
| 20–2500 Hz 线谱（全 bin） | T2 | 2.660 dB | — | — | **1.194 dB** |

- T1 = 结构 + 工况 + 可观测工作点（`rpm_meas/Q_meas/dP/I/V/P_elec/T_amb` 等）；T2 = 仅结构 + 工况指令，不含任何真实/虚拟 rpm/Q/压力/局部 BL/潜变量。
- 同族未见 A/B（60 条，仅诊断）：T1 Ridge OASPL_dBA MAE 0.719 dB、T2 Ridge 2.609 dB；不是独立平台外部验证。
- 共形 90% 区间（MLP-M）：T1 覆盖率 96.4%（半宽 4.66 dB）、T2 仅 70.0%（半宽 3.08 dB，T2 外推校准不足）。
- 所有模型/特征/目标在运行前固定，未用 ML 指标调任何物理闭合系数；MLP 仅诊断。

---

## 6. 使用示例

```python
import json, h5py, numpy as np, pandas as pd

root = "v60.0_candidate"
lib = f"{root}/v60_main"
runs = pd.read_csv(f"{lib}/runs.csv")
ref = pd.read_csv(f"{lib}/runs_reference.csv")     # 仅审计/训练监督参考，不可作 T2 输入
f = np.load(f"{lib}/freq_Hz.npy")                   # (4996,) 20–20000 Hz, 4 Hz
Lobs = np.load(f"{lib}/spectra_observed_dB.npy")    # (n,4996) float32 dB re 20 µPa/bin
mask = np.load(f"{lib}/validity_mask.npy")          # (n,4996) uint8
fdet = f <= 2500.0
oaspl_det = 10*np.log10(np.sum(10**(Lobs[:, fdet]/10), axis=1))  # ≈ runs.OASPL_deterministic_dB

with h5py.File(f"{lib}/expected_psd_Pa2_Hz.h5", "r") as h:
    P_psd = h["physical_expected_psd_Pa2_Hz"][:]     # (n,4996) Pa²/Hz
tones = pd.read_parquet(f"{lib}/tone_table.parquet") # 复 RMS 纯音/阶次/路径/有效性
```

- **输入特征**：`designs.csv` 结构参数 + `runs.csv` 工况设定；T1 可加可观测工作点列，T2 仅结构/指令。
- **预测标签**：`OASPL_dB/A`、`OASPL_deterministic_*`、`TO_IEC_*`、`BPF_W1_dB`、`BPF_tone_SPL_dB`、观测谱。
- **不要作为输入**：`runs_reference.csv`、期望 PSD/bin 真值、`tone_table` 内部复声压/相位、`source_budget`、局部流场/潜变量。
- **频带使用**：>2500 Hz 不得当作确定性模态解；2.5–10 kHz 仅平滑统计延拓；>10 kHz unresolved（mask bit 4）。`TO_IEC_*` 为精确 base-10 26 带；旧 `TO_*` 为 V51 名义口径。
- **配对键**：评估/消融请用 `design_id + cond_id + unit_id + replicate_id + assembly_hash + session_key + run_id`；四库不可按行随机混合；A/B `v60_unseen` 不参与拟合/阈值/标准化。

```powershell
# 校验下载资产
Get-FileHash dataset_v60_candidate_v1.zip -Algorithm SHA256
# 期望 04c85df7fe09b22f92594cb7feda2e0912baf99dadbf52a9f37e84031bb7d769
```

---

## 7. 限制（必须随数据保留）

1. **无外部锚点**：无真实台架/整车/CFD/FEA 数据；Goody/Corcos、前缘 gust、舌部分离、滤芯/蒸发器/暖风/风门局部压力代理、板阻尼/安装、泄漏/结构辐射等绝对水平不可辨识；仅适合方法学与相对敏感性/迁移研究，不宣称“已验证”。
2. **布局为假设**：1.5:1 矩形腔/风道、0.5 m/30° 单障板测点、3×3 等效简支板、6/6/4 源 patch、1 mm 偶极、分支长度比例均非实测 CAD。
3. **高频**：2.5–10 kHz 为平滑统计延拓（无确定性相消/峰），>10 kHz 未解析。
4. **边界层/分离**：积分附着 BL 的 ZPG 筛查多数工况不满足（mask bit8）；分离流未做 RANS/LES。
5. **集流器**：存在 stall-cell 与 mean-flow fallback（比例见第 3 节），显式标记但不等于三维非定常流场解。
6. **模型域拒绝/缺失**：172/6270 单元被 `wake_tone` guard 拒绝（main 142、unit 30）；使用方须按显式缺失处理并报告选择偏差。
7. **低频模态收敛**：31.5–160 Hz 近底噪频带的腔体模态相对灵敏度高（3.0 vs 3.6 最大 1.78 dB），绝对能量极低；超低频研究需增加截断。
8. **配对消融边界**：固定 RPM 重求 Q、固定局部流场两模式未独立实现；面板反馈在当前等效布局下影响很小（|ΔW1|≈0.09 dB），仅限本模型假设。
9. **随机层级先验**：复用 V5.1 参数/公差/装配/测量登记，未用新实测重新校准；重复/样件统计仅反映模型内变异性。

完整实施、公式、字段与实跑数值见 `docs/25_v60_implementation_and_review.md`、`src/v60/README.md` 及 zip 内 `v60.0_candidate/manifest.json`、`audit/`。

---

## 8. 复现

```powershell
python -m src.v60.dataset.study all --workers 60        # 约 15 min，四库 6270 目标任务
python -m src.v60.audit.verify --out results\v60_audit\physics_verify.json
python -m src.v60.audit.convergence --out-dir results\v60_audit
python -m src.v60.audit.audit_dataset --root data\v60_candidate\v60.0_candidate --expect-full --out results\v60_audit\dataset_audit.json
python -m src.v60.audit.detector_v60 --library-dir data\v60_candidate\v60.0_candidate\v60_main --out results\v60_audit\detector
python -m src.v60.audit.paired_ablation --out-dir results\v60_audit\paired_ablation --workers 60
python -m src.v60.dataset.release --root data\v60_candidate\v60.0_candidate --copy-audit-from results\v60_audit
python analysis\mlp_probe_v60.py --out-dir results\v60_audit\mlp
python -m pytest src\v60\tests -q
```

---

**引用：** 若使用本数据，请引用仓库 `YHLIU72/noise-datasates` 的 `dataset-v6.0-candidate` Release（代码提交 `1962a08`），并保留 `data_origin=physics_hybrid_synthetic`、`fidelity=L_rom_candidate`、`calibration_status=uncalibrated_closure_priors`、`external_validation_status=not_externally_validated` 标签与上述全部限制说明。仓库尚未指定软件或数据再分发许可。
