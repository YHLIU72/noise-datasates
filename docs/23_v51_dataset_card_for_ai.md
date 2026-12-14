# V5.1-S 数据集说明卡（面向 AI / 自动化分析）

> 文件：`docs/23_v51_dataset_card_for_ai.md`  
> 生成日期：2026-12-14  
> 仓库：`F:\lyh\noise dataset`（Git `YHLIU72/noise-datasates`）  
> 适用数据：`data/v51/` 下的 `v51_main`、`v51_sample_library`、`v51_repeat_library`、`v51_unseen_ab`

---

## 0. 先读这一段（机器可读摘要）

```yaml
dataset_name: HVAC_V5.1-S
model_version: 5.1-S
data_origin: physics_hybrid_synthetic
fidelity: L_rom
solver_status: stochastic_reduced_order_closure
calibration_status: uncalibrated_closure_priors
measured: false
cfd: false
fea: false
external_validation: false
task_domain: HVAC centrifugal blower noise (reduced-order multi-physics)
libraries:
  main:           {records: 3510, designs: 117, conditions: 30, units_per_design: 1, replicates: 1, seed: 2026}
  sample_library: {records: 2430, designs: 27,  conditions: 30, units_per_design: 3, replicates: 1, seed: 2026}
  repeat_library: {records: 270,  designs: 9,   conditions: 6,  units_per_design: 1, replicates: 5, seed: 2026}
  unseen_ab:      {records: 60,   designs: 2,   conditions: 30, units_per_design: 1, replicates: 1, seed: 20261213}
logical_records_total: 6270
frequency_output_grid: {file: freq_Hz.npy, min_Hz: 20.0, max_Hz: 20000.0, df_Hz: 4.0, n_bins: 4996}
frequency_internal_grid: {min_Hz: 16.0, max_Hz: 22500.0, df_Hz: 4.0, n_bins: 5622}
fidelity_mask: {0: unresolved (>10 kHz), 1: closure (<=10 kHz), 2: reserved_unused, 3: reserved_unused}
main_observed_dB_reference: 20e-6  # Pa
```

**一句话**：这是一个由降阶物理+随机闭合模型生成的暖通离心风机噪声**合成**数据集（V5.1-S），包含 3510 条主库记录、2430 条样件辅助库记录、270 条重复测量辅助库记录和 60 条未见 A/B 记录；它是**物理混合合成**数据，**不是实测、不是 CFD/FEA、不是真实录音，也未经外部平台验证**。

---

## 1. 目录结构与加载方式

```
data/v51/
├─ v51_main/             # 主库（117 配置 × 30 工况 = 3510）
├─ v51_sample_library/   # 样件辅助库（27 配置 × 3 套样件 × 30 工况 = 2430）
├─ v51_repeat_library/   # 重复测量辅助库（9 配置 × 6 工况 × 5 重复 = 270）
├─ v51_unseen_ab/        # 同族未见 A/B（2 配置 × 30 工况 = 60）
├─ reproduced_v50/       # M0 复现的 V5.0-L 基线（3510），仅作基线核对
├─ ablations/            # M1–M5 及单因素消融子集（80 条/变体）
└─ sensitivity_*/        # 随机种子/场景敏感性子集（I13_B5 × 30 工况）
```

推荐加载代码：

```python
import json, numpy as np, pandas as pd, h5py

root = r"F:\lyh\noise dataset\data\v51\v51_main"
runs = pd.read_csv(f"{root}/runs.csv")                 # 观测输入 + 全部标签（公开可用字段）
ref  = pd.read_csv(f"{root}/runs_reference.csv")       # 真值/隐变量/源功率（仅审计或研究用）
designs = pd.read_csv(f"{root}/designs.csv")
meta = json.load(open(f"{root}/metadata.json", encoding="utf-8"))

freq = np.load(f"{root}/freq_Hz.npy")                  # (4996,), 20..20000 Hz, df=4 Hz
P_nom  = np.load(f"{root}/spectra_nominal_expected_Pa2.npy")       # (n, 4996) Pa^2/bin
P_act  = np.load(f"{root}/spectra_actual_expected_Pa2.npy")        # (n, 4996) Pa^2/bin
P_vir  = np.load(f"{root}/spectra_virtual_expected_Pa2.npy")       # (n, 4996) Pa^2/bin
S_dB   = np.load(f"{root}/spectra_virtual_instrument_dB.npy")      # (n, 4996) dB/bin re 20 uPa
mask   = np.load(f"{root}/spectra_fidelity_mask.npy")              # (n, 4996) uint8

# 行对齐：runs/ref 都由 run_id 标识，且同一顺序；也可用 (design_id, cond_id, unit_id, replicate_id) 对齐
assert (runs.run_id.values == ref.run_id.values).all()

# 从观测 dB/bin 反算 Pa^2/bin（标签 OASPL/TO/BPF 全部由此谱计算）
P_obs = 10.0 ** (S_dB.astype(np.float64) / 10.0) * (2e-5) ** 2

# 只使用 <=10 kHz 的闭合频带（推荐）
band10k = freq <= 10000.0

# HDF5 示例
with h5py.File(f"{root}/sources.h5", "r") as h:
    f_coarse = h["f_coarse_Hz"][:]          # (256,)
    src_psd  = h["source_psd_W_per_Hz"][:]  # (n, 5, 256) W/Hz
    src_names = [x.decode() for x in h["source_names"][:]]
with h5py.File(f"{root}/operators.h5", "r") as h:
    f_op = h["f_operator_Hz"][:]            # (512,)
    H_out = h["H_out"][:]                   # (n, 512) complex64, Pa/(m3/s)
    Z_cav = h["Z_cav"][:]                   # (n, 512) complex64, Pa/(m3/s)
```

**注意**：`spectra_measured_dB.npy` 只是兼容别名，与 `spectra_virtual_instrument_dB.npy` 逐元素相等；它**不是实测数据**。

---

## 2. 四个数据集的用途、独立单元与记录数量

| 库 | 目录 | 记录数 | 名义配置 | 工况 | 样件/装配 | 重复 | 实际生成 seed | 主要用途 |
|---|---|---:|---:|---:|---:|---:|---:|---|
| 主库 | `v51_main` | 3510 | 117 | 30 | 每配置 1 套（U01） | 1 | 2026 | 主训练/测试、设计-工况响应建模 |
| 样件辅助库 | `v51_sample_library` | 2430 | 27 | 30 | 每配置 3 套（U01–U03） | 1 | 2026 | 估计样件间离散性/条件方差 |
| 重复测量辅助库 | `v51_repeat_library` | 270 | 9 | 6（cond 2,5,8,12,16,23） | 每配置 1 套（U01） | 5（rep 0–4） | 2026 | 估计同装配重复测量方差 |
| 未见 A/B | `v51_unseen_ab` | 60 | 2（`HVAC-NEW-A/B`） | 30 | 每配置 1 套（U01） | 1 | 20261213 | 同族未见设计的插值测试，**不是外部验证** |

**逻辑记录 ≠ 独立样本**：

- 主库的 117 个装配来自一个共享部件池（`parts.csv` 仅 20 个件实例）：13 个叶轮件 + 3 个蜗壳/舌件（对应 3 个蜗舌间隙比）+ 3 个芯体件（对应 3 个蒸发器厚度）+ 1 个平台壳体件。同一叶轮件/蜗壳件/芯体件会在不同交叉组合中重复出现。
- 主库 117 个“装配/样件”也不是 117 套完全独立制造的零件：它们是通过固定平台交叉设计（`fixed_platform_crossed`）共享部件的名义组合；只有 `unit_id`/`part_hash` 才代表具体件实例。
- 样件库 81 套装配来自 60 个件实例（13 叶轮×3 套 + 3 蜗壳×3 + 3 芯体×3 + 3 壳体）。
- 重复库 9 套装配来自 13 个件实例；5 个 `replicate_id` **不是** 5 个独立样件，只是同一装配/会话下的重复观测（不同记录实现与运行级电压抖动）。
- **跨库物理件关系**：主库、样件库、重复库使用同一 seed=2026 和相同键控规则，因此同名的 U01 件/装配/会话是**同一物理实现**（例如 `IMP-I13-U01`、`CASE-PLAT-U01` 的 `part_hash` 在主库、样件库、重复库一致）。样件库中只有 U02、U03 是新的独立样件。A/B 使用不同 seed=20261213，因此 A/B 的 `CASE-PLAT-U01` 虽然 ID 字符串相同，其 `part_hash` 与主库不同；**跨库匹配必须用 `(dataset, seed, part_hash)`，不能只用 `part_instance_id`**。

**统计独立单元建议**：

- 按配置/设计分组：`design_id`；按部件泛化：`impeller_id`、`base_id`；按物理样件：`assembly_id` / `unit_id`；按测试批次：`session_key`。
- 不要把同一 `design_id` 的 30 个工况、或同一 `assembly_id` 的 30 个工况当作独立样本；计算置信区间时按 `design_id`（或更粗的 `impeller_id`/`base_id`）聚类。

---

## 3. 设计空间（BBD）

### 3.1 固定平台与名义参数

- 固定名义：`D2 = 160 mm`，`blade_count = 38`，有刷直流电机 `motor_id = M-V5-NOM-001`，`commutator_segments = 10`。
- 固定平台交叉几何（`fixed_platform_crossed`）：
  - 蜗壳宽度 `b_v = 1.30 × 65 mm = 84.5 mm`（由中心叶轮 I13_B5 的 `b2=65 mm` 冻结）。
  - 壳体腔体 `Lx×Ly×Lz = 0.400 × 0.313 × 0.260 m`，板尺寸 `0.2782 × 0.2087 m`，壳体容积 `0.01434 m³`。
  - 最小轴向间隙 `4.0 mm`；70 mm 叶轮间隙 `14.5 mm`（通过），允许最大 `b2 = 80.5 mm`；`b2 > 80.5 mm` 或局部叶片公差违反最小通道会被拒绝。
- 平台哈希：`PLAT-V51-BV84.5-L0.400x0.313x0.260`。

### 3.2 13 个叶轮（`impeller_id`）

| impeller_id | b2_mm | D1_D2 | beta2_deg |
|---|---:|---:|---:|
| I01 | 60 | 0.76 | 157 |
| I02 | 60 | 0.82 | 157 |
| I03 | 70 | 0.76 | 157 |
| I04 | 70 | 0.82 | 157 |
| I05 | 60 | 0.79 | 150 |
| I06 | 60 | 0.79 | 164 |
| I07 | 70 | 0.79 | 150 |
| I08 | 70 | 0.79 | 164 |
| I09 | 65 | 0.76 | 150 |
| I10 | 65 | 0.76 | 164 |
| I11 | 65 | 0.82 | 150 |
| I12 | 65 | 0.82 | 164 |
| I13 | 65 | 0.79 | 157 |

### 3.3 9 个基座（`base_id`）

| base_id | tongue_gap_ratio | evap_thk_mm | 原始 split |
|---|---:|---:|---|
| B1 | 0.04 | 35.0 | train |
| B2 | 0.06 | 35.0 | train |
| B3 | 0.08 | 35.0 | test |
| B4 | 0.04 | 47.5 | val |
| B5 | 0.06 | 47.5 | train |
| B6 | 0.08 | 47.5 | train |
| B7 | 0.04 | 60.0 | train |
| B8 | 0.06 | 60.0 | test |
| B9 | 0.08 | 60.0 | train |

- 主库为 13 叶轮 × 9 基座的全交叉 = **117 个 `design_id`**（`{impeller_id}_{base_id}`，如 `I13_B5`）。
- 原始 split：78 个 train（2340 运行）、13 个 val（390 运行）、26 个 test（780 运行）。
- 变体字段：`tongue_gap_ratio` 是间隙比，`tongue_gap_mm = ratio × 160 mm`；`evap_thk_mm` 为蒸发器芯厚。
- 物理解释：`b2` 变化会改变轴向间隙；`tongue_gap_ratio` 改变蜗舌间隙与蜗壳几何；`evap_thk_mm` 改变芯体流阻（同时影响渗透率/声阻抗）。

### 3.4 30 个工况（`cond_id`、`condition_version = COND-V41-30`）

| cond_id | mode | intake | blend | blower_level | V_set | cond_group |
|---:|---|---|---:|---:|---:|---|
| 1 | VENT | REC | 0.0 | 1 | 4.000000 | C1_VENT_REC_COLD |
| 2 | VENT | REC | 0.0 | 2 | 5.357143 | C1_VENT_REC_COLD |
| 3 | VENT | REC | 0.0 | 4 | 8.071429 | C1_VENT_REC_COLD |
| 4 | VENT | REC | 0.0 | 5 | 9.428571 | C1_VENT_REC_COLD |
| 5 | VENT | REC | 0.0 | 7 | 12.142857 | C1_VENT_REC_COLD |
| 6 | VENT | REC | 0.0 | 8 | 13.500000 | C1_VENT_REC_COLD |
| 7 | VENT | FRE | 0.0 | 1 | 4.000000 | C2_VENT_FRE_COLD |
| 8 | VENT | FRE | 0.0 | 2 | 5.357143 | C2_VENT_FRE_COLD |
| 9 | VENT | FRE | 0.0 | 4 | 8.071429 | C2_VENT_FRE_COLD |
| 10 | VENT | FRE | 0.0 | 5 | 9.428571 | C2_VENT_FRE_COLD |
| 11 | VENT | FRE | 0.0 | 7 | 12.142857 | C2_VENT_FRE_COLD |
| 12 | VENT | FRE | 0.0 | 8 | 13.500000 | C2_VENT_FRE_COLD |
| 13 | FOOT | REC | 0.0 | 1 | 4.000000 | C3_FOOT_REC_COLD |
| 14 | FOOT | REC | 0.0 | 2 | 5.357143 | C3_FOOT_REC_COLD |
| 15 | FOOT | REC | 0.0 | 4 | 8.071429 | C3_FOOT_REC_COLD |
| 16 | FOOT | REC | 0.0 | 5 | 9.428571 | C3_FOOT_REC_COLD |
| 17 | FOOT | REC | 0.0 | 7 | 12.142857 | C3_FOOT_REC_COLD |
| 18 | FOOT | REC | 0.0 | 8 | 13.500000 | C3_FOOT_REC_COLD |
| 19 | DEF | FRE | 1.0 | 1 | 4.000000 | C4_DEF_FRE_HOT |
| 20 | DEF | FRE | 1.0 | 2 | 5.357143 | C4_DEF_FRE_HOT |
| 21 | DEF | FRE | 1.0 | 4 | 8.071429 | C4_DEF_FRE_HOT |
| 22 | DEF | FRE | 1.0 | 5 | 9.428571 | C4_DEF_FRE_HOT |
| 23 | DEF | FRE | 1.0 | 7 | 12.142857 | C4_DEF_FRE_HOT |
| 24 | DEF | FRE | 1.0 | 8 | 13.500000 | C4_DEF_FRE_HOT |
| 25 | VENT | REC | 1.0 | 1 | 4.000000 | C5_VENT_REC_HOT |
| 26 | VENT | REC | 1.0 | 2 | 5.357143 | C5_VENT_REC_HOT |
| 27 | VENT | REC | 1.0 | 4 | 8.071429 | C5_VENT_REC_HOT |
| 28 | VENT | REC | 1.0 | 5 | 9.428571 | C5_VENT_REC_HOT |
| 29 | VENT | REC | 1.0 | 7 | 12.142857 | C5_VENT_REC_HOT |
| 30 | VENT | REC | 1.0 | 8 | 13.500000 | C5_VENT_REC_HOT |

- `V_supply_command_V` 是控制指令电压；实际供电电压在 `runs_reference.csv` 的 `V_supply_actual_V`（含运行级抖动）与 `V_motor_true_V`（电机端电压）。**不要把 `V_supply_command_V` 当作精确端电压真值。**
- 5 个 `cond_group` 对应 5 种模式/进风/冷热组合，是留组泛化的重要分组。

### 3.5 未见 A/B 配置（`v51_unseen_ab`）

| design_id | impeller_id | base_id | b2_mm | D1_D2 | beta2_deg | tongue_gap_ratio | evap_thk_mm |
|---|---|---|---:|---:|---:|---:|---:|
| HVAC-NEW-A | I-NEW-A | B-NEW-A | 63 | 0.78 | 155 | 0.05 | 42.0 |
| HVAC-NEW-B | I-NEW-B | B-NEW-B | 67 | 0.81 | 160 | 0.07 | 55.0 |

A/B 与主库同族（同一平台、同一 38 叶片、同一电机名义文件、同一冻结参考系数），是**族内插值**，不是跨平台外部验证。

---

## 4. 数据生成链（V5.1-S 实现摘要）

所有记录均带同一组标识：`data_origin=physics_hybrid_synthetic`、`model_version=5.1-S`、`fidelity=L_rom`、`solver_status=stochastic_reduced_order_closure`、`calibration_status=uncalibrated_closure_priors`。

| 阶段 | 已实现内容 | 对数据的影响 |
|---|---|---|
| M0 | V5.0-L 原版完整复现（`src/v50` 未改动） | 用于基线核对；M0 复现数据在 `data/v51/reproduced_v50` |
| M1 | 固定参考源转换系数 A1：在中心参考 `I13_B5` / `cond_id=6`（C1 P08）冻结 `c_i0 = W_i0 / I_i0`；不按工况重新缩放总源功率；LE 连续频域归一化 | 声源幅值随工况/几何/转速真实变化，不再固定功率占比 |
| M2 | 独立部件预算：TE/LE 保留 A1；vortex 用局部可用功率 `eta·0.5ρU_gap³A_gap`；core 用蒸发器局部压降 `eta·Q·dp_evap`（不是系统总压降）；motor 用电气/换向刷/摩擦损耗 `eta·P_loss`（不是输入电功率） | 各机制独立随自身驱动变化 |
| M3 | 固定平台交叉几何；显式 Z/t_max；逐叶片阵列因子与 BPF±nX 边带；1X 不平衡与部分装配 2X；统一 RMS/功率单位（`power_transfer=|H|²/Re(Z_cav)`）；TE Corcos 分布式面片（8×4）；腔体模态（≤6 kHz 共 882 模态）+ 非均匀面板压力投影 + Rayleigh 辐射；并联暖风/旁通支路；芯体实际面积 | 峰位/相干/结构/模态耦合更完整，频带内出现明显窄带与模态起伏；绝对声级与 M2 有约 3 dB 中位差（不是调参结果） |
| M4 | 分层先验：平台（E/R20）、部件（叶轮/蜗壳/芯体/壳体）、逐叶片局部偏差、装配（间隙/安装刚度/2X）、会话（温度/传声器增益与位置/流量与压差偏差）、运行（电压抖动） | 产生真实样件/装配/会话离散；部件跨组合共享 |
| M5 | 20 s / 51200 Hz 虚拟时序；Hann Welch（12800 段长、50% 重叠、159 段、df=4 Hz）；同步整数阶复纯音 + 动态转子相位；固定虚拟仪器（增益 + 背景 + 自噪声）；传感器观测模型（偏差/噪声/量化）；四层谱与四等级掩码 | 输出最终观测谱 `spectra_virtual_instrument_dB.npy` 与观测输入；标签全部从同一观测谱重建 |

**源变量与单位**（`metadata.json["source_variables"]`、`sources.h5.attrs`）：

- 五个机制：`trailing_edge`、`leading_edge`、`vortex`、`core`、`motor`，均为**声功率谱密度 W/Hz**。
- TE/LE：A1 参考标度闭合（非绝对标定）；vortex/core/motor：M2 局部能量/损耗预算。
- 机制之间在宽带中按不相干功率相加；同一 TE 面片块内用 Corcos CSD；同一腔体源的进/出口/壳体路径在 M3+ 先复相干合成 `H_total = H_out + H_in + H_case` 再平方。
- 冻结参考（`frozen_reference.json`，`frozen_reference_hash=d2dd3c455c7ba9df`）：
  - `W_ref`（W）：TE `4.2180e-5`、LE `3.4016e-6`、vortex `8.8442e-6`、core `1.0205e-5`、motor `3.4016e-6`。
  - `scales`（W/raw）：TE `9.4783`、LE `9.5958e-4`、vortex `1.3872e-5`、core `1.3248e-7`、motor `1.4708e-8`。
  - `etas`：core `1.3898e-6`、vortex `2.0807e-6`、motor `4.1323e-8`。
  - 主库、样件库、重复库、A/B 共享同一冻结参考，**没有在 A/B 上重新拟合**。

---

## 5. 文件格式与字段字典

每个数据目录（以 `v51_main` 为例）包含 27 个文件：

| 文件 | 大小/形状（主库） | 说明 |
|---|---:|---|
| `runs.csv` | 3510 × 156（5.5 MB） | 观测输入、标签与溯源字段；**建模/公开使用的主要表** |
| `runs_reference.csv` | 3510 × 115（23.9 MB） | 真值工作点、实际制造/装配/会话变量、源功率、模型音调表；**审计/研究用，含不可观测真值** |
| `designs.csv` | 117 × 91（108 KB） | 名义设计因子、派生几何与部件设计 ID |
| `parts.csv` | 20 行（23 KB） | 件实例池（id/type/design/unit/hash/参数与逐叶片偏差） |
| `assemblies.csv` | 117 行（41 KB） | 装配状态（部件引用、装配间隙、安装刚度、2X 参数） |
| `sessions.csv` | 117 行（41 KB） | 会话状态（环境温度、传声器增益/位置偏差、流量/压差偏差） |
| `uncertainty.csv` | 41 行（5.8 KB） | 先验与模型形式不确定性/证据等级 |
| `rejections.csv` | 0 行（表头 6 列） | 本次 0 拒绝；列为 `design_id,cond_id,unit_index,replicate,stage,reason` |
| `split.json` | 8.0 MB | 原始 split + 8 类留组折（详见 §6） |
| `case_manifest.jsonl` | 3510 行（6.0 MB） | 每条运行的输入哈希、模块策略、版本、依赖、种子键等溯源 |
| `freq_Hz.npy` | (4996,) float32 | 输出频率轴 20–20000 Hz，4 Hz |
| `spectra_nominal_expected_Pa2.npy` | (3510, 4996) float32 | 名义期望谱（Pa²/bin） |
| `spectra_actual_expected_Pa2.npy` | (3510, 4996) float32 | 实际样本+会话物理期望谱（Pa²/bin，理想传声器面） |
| `spectra_virtual_expected_Pa2.npy` | (3510, 4996) float32 | 实际物理 + 虚拟仪器期望（Pa²/bin） |
| `spectra_virtual_instrument_dB.npy` | (3510, 4996) float32 | **最终观测 Welch 谱**（dB/bin re 20 µPa） |
| `spectra_measured_dB.npy` | 同形状 | `spectra_virtual_instrument_dB.npy` 的兼容别名（非实测） |
| `spectra_fidelity_mask.npy` | (3510, 4996) uint8 | 四等级掩码：1=closure（≤10 kHz），0=unresolved（>10 kHz） |
| `sources.h5` | 18 MB | 5 个机制源 PSD（W/Hz）在 256 个粗略频点（64–20000 Hz 几何间隔） + 总源功率 |
| `operators.h5` | 71.9 MB | 512 个频点的复传递算子 `H_out/H_in/H_case/H_core` 与 `Z_cav` 审计快照 |
| `geometry.h5` | 0.85 MB | 117 个名义叶片的 camber/upper/lower 坐标与厚度（各 257 点） |
| `metadata.json` | 20 KB | 全部元数据、策略 flags、冻结参考、掩码说明、claims、条件表、硬件/软件版本 |
| `prior_registry.json` | 8.9 KB | 先验注册表（28 条随机先验 + 键作用域） |
| `frozen_reference.json` | 4.0 KB | 冻结参考源转换系数/etas/W_ref/f_calc_hash |
| `run_config.json` / `run.log` | 小 | 本次生成的实际命令、flags、耗时、日志 |
| `nominal_index.csv` | 54 KB | 仅主库：`design_id,cond_id -> nominal_index`（指向名义期望谱行号，供辅助库复用） |
| `design_summary.csv` | 50 KB | 每个设计在 C1 组 6 个挡位下的汇总指标 |
| `validation/`（审计时生成） | `audit.json`、`verification.json` | 数据审计与内部验证报告 |

其他库文件相同，但无 `nominal_index.csv`（26 个文件）；样件库/重复库/A-B 的 nominal 层通过主库 `nominal_index.csv` 查表复用主库名义期望谱（同一 `design_id`+`cond_id`）。

### 5.1 `runs.csv` 字段（156 列）

**键与分组**

- 标识：`run_id`（0-based 连续整数，与 `runs_reference.csv` 行对齐）、`design_id`、`impeller_id`、`base_id`、`split`（`train`/`val`/`test`/`unseen`）、`cond_id`、`cond_group`、`unit_id`、`assembly_id`、`session_id`、`session_key`、`replicate_id`、`library`（`main`/`sample_library`/`repeat_library`/`ab`）。
- 工况名义量：`mode`、`intake`、`blend_door`、`blower_level`、`motor_type`。

**观测输入（可用作特征，含传感器观测误差/量化）**

- `V_supply_command_V`（控制指令）、`V_motor_meas_V`、`rpm_meas`（量化 1 rpm，含传感器误差）、`Q_meas_m3h`（0.1 m³/h）、`dP_fan_total_meas_Pa`、`dP_fan_static_meas_Pa`（0.1 Pa）、`I_meas_A`（0.001 A）、`P_elec_W`（0.01 W）。
- 派生观测量：`BPF_Hz_from_rpm = 38 × rpm_meas / 60`、`U2_tip_ms`、`V_face_evap_ms`、`V_outlet_main_ms`。
- 会话/测量设置：`T_amb_C`（会话环境温度，来自会话实现）、`RH_pct=45`、`p_atm_kPa=101.3`、`mic_r_command_m=0.5`、`mic_theta_deg=30`、`record_time_s=20`、`n_averages=159`、`fs_Hz=51200`、`df_Hz=4`、`qc_flag`（`ok_rom_v51`）。
- **不包含**：真实几何偏差、真实装配/会话偏差、真实源功率、真实工作点、`hot_fraction`、`dP_evap_true` 等；这些只在 `runs_reference.csv`。

**标签 / 目标（全部从同一观测 Welch 谱计算）**

- 总级：`OASPL_dB`（20 Hz–20 kHz 全闭合带）、`OASPL_dBA`（A 计权）、`OASPL_resolved_band_dB`（20–10 kHz 闭合带）、`OASPL_resolved_band_dBA`、`OASPL_full_closure_dB`（= `OASPL_dB`）、`OASPL_full_closure_dBA`、边界说明列 `OASPL_band_limit_Hz=10000`、`OASPL_full_limit_Hz=20000`。
- 1/3 倍频程：`TO_<nominal>Hz`（31 个，20 Hz–20 kHz，基于输出网格 20–20k 观测谱）；`TO_full_<nominal>Hz`（31 个，基于内部 `f_calc` 16–22.5 kHz Welch 谱，边缘带可能含保护带能量，两者仅在边缘带可不同）。
- BPF 指标（基于观测谱 + 观测转速 `rpm_meas`）：
  - `BPF_prominence_dB`：BPF ±1.5% 内峰值 dB 减去两侧邻带（0.85–0.95 与 1.05–1.15 倍 BPF）中位数；`BPF_peak_dB`、`BPF_background_dB`、`BPF_tone_SPL_dB`、`BPF_tone_detected`（bool）。
  - `BPF1_SPL_dB`…`BPF6_SPL_dB`、`BPF1_prominence_dB`…`BPF6_prominence_dB`：1–6 次谐波；超出 20 kHz 或无效时为 NaN。
- `BPF_Hz_from_rpm` 是观测转速下的 BPF 频率；**BPF 阶次恒为 38**。

**溯源/标识字段**

- `data_origin`、`model_version`、`fidelity`、`solver_status`、`calibration_status`、`geometry_policy`（`fixed_platform_crossed`）、`source_policy`（`independent_budget`）、`transfer_policy`（`modal_hybrid_v51`）、`measurement_mode`（`virtual_time_series_welch`）、`stage`（`M5`）、`seed`、`seed_key`、`condition_version`、`prior_id`、`parameter_source_version`、`anchor_version`（`NONE`）、`geometry_hash`、`part_instance_ids`（字符串，`impeller=...|volute=...|core=...|case=...`）、`uncertainty_id`、模块保真度字段 `aero_fidelity`…`stochastic_fidelity`、`motor_id`、`cond_version`。

### 5.2 `runs_reference.csv` 字段（115 列，审计/研究用）

**键**：`run_id`、`design_id`、`cond_id`、`unit_id`、`assembly_id`、`session_key`、`replicate_id`、策略字段（`stage`、`geometry_policy`、`source_policy`、`transfer_policy`、`measurement_policy`、`latent_policy`）、`actual_geometry_hash`、`assembly_hash`。

**真值工作点与内部状态**

- 电/机械：`V_set_command_V`、`V_supply_jitter_V`、`V_supply_actual_V`、`rpm_true`、`rpm_trace_mean`、`rpm_trace_std`、`I_true_A`、`V_motor_true_V`、`P_elec_true_W`、`P_shaft_W`、`torque_Nm`、`eta_motor`、`eta_fan`、`phi`、`psi`、`T_winding_C`、`current_limited`、`power_limited`、`hot_fraction`。
- 流动/系统压降（Pa）：`Q_true_m3h`、`dP_fan_static_true_Pa`、`dP_fan_total_true_Pa`、`dp_inlet_true_Pa`、`dp_filter_true_Pa`、`dp_evap_true_Pa`、`dp_heater_true_Pa`、`dp_case_true_Pa`、`dp_turn_true_Pa`、`dp_outlet_true_Pa`。
- 环境/测量真值：`true_mode`、`true_intake`、`T_amb_true_C`、`rho_true`、`c_true`、`mic_r_actual_m`、`mic_gain_bias_dB`、`session_flow_bias_rel`、`session_dp_bias_rel`、`session_T_amb_C`、`session_mic_pos_m`、`session_mic_gain_bias_dB`。
- 观测误差：`obs_minus_true_rpm`、`obs_minus_true_Q_m3h`、`obs_minus_true_dP_static_Pa`、`obs_minus_true_dP_total_Pa`、`obs_minus_true_I_A`、`obs_minus_true_V_motor_V`、`obs_minus_true_P_elec_W`。

**实际制造/装配变量（已传播进物理计算，`runs.csv` 中不出现）**

- 叶轮/叶片：`b2_actual_mm`、`beta2_actual_deg`、`blade_thk_actual_mm`、`blade_beta_std_deg`、`blade_pos_std_deg`、`blade_thk_std_mm`、`imbalance_kgm`、`imbalance_phase_rad`、`local_margin_mm`、`platform_clearance_mm`、`geometry_note`。
- 蜗壳/芯体/壳体/平台：`tongue_gap_mm_actual`、`tongue_gap_ratio_actual`、`case_wall_actual_mm`、`case_damping_rel`、`mount_stiffness_rel`、`core_permeability_rel`、`platform_E_rel`、`platform_R20_rel`。
- 装配：`has_2x`、`f2x_ratio`、`phase_2x_rad`。

**声源与模型诊断**

- 源功率（W）：`source_trailing_edge_W`、`source_leading_edge_W`、`source_vortex_W`、`source_core_W`、`source_motor_W`；各自 `_over_shaft` 比率；`power_source_core_available_W`、`power_source_vortex_available_W`、`power_source_motor_loss_W`；`W_source_screen_W`、`W_source_over_shaft`。
- 流动/相干诊断：`wake_du_ms`、`wake_w_m`、`wake_delta_m`、`wake_pitch_m`、`wake_x_m`、`csd_patches`（=32 for M3+）、`csd_Uc_ms`、`csd_ax`、`csd_az`。
- 模型音调表：`model_tone_table_json`（JSON 字符串，每条含 `f_Hz`、`order_k`、`p_rms_Pa`、`tone_SPL_dB`、`label`、`group`；包含 BPF 谐波、非 BPF 边带 `ORD_k`、`MOTOR_COMM`、`1X_IMBALANCE`、可能的 `2X_MOUNT`）。
- `OASPL_clean_dB`、`OASPL_clean_dBA`、`OASPL_resolved_band_dB`、`OASPL_resolved_band_dBA`：与 `runs.csv` 中观测总级一致的镜像列（历史命名，不是另一个物理层总级）。

### 5.3 四层谱语义（关键）

| 层 | 文件名 | 单位 | 含义 |
|---|---|---|---|
| 名义期望层 | `spectra_nominal_expected_Pa2.npy` | Pa²/bin | 名义设计 + 名义环境（23 °C, 1.2 kg/m³, 343 m/s）+ 无制造/装配/会话偏差 + 理想传声器面；仅由 `design_id`+`cond_id` 决定（同设计同工况不同样件/重复的 nominal 层相同） |
| 实际期望层 | `spectra_actual_expected_Pa2.npy` | Pa²/bin | 实际样本/会话参数（M4 实现）下的物理模型 + 理想传声器面；不含虚拟仪器增益/背景/自噪声，不含 Welch 随机性 |
| 虚拟仪器期望层 | `spectra_virtual_expected_Pa2.npy` | Pa²/bin | 实际物理 × 虚拟仪器增益（含会话增益偏差）+ 背景 + 自噪声的**期望**，Pa²/bin |
| 虚拟观测层（最终） | `spectra_virtual_instrument_dB.npy` | dB/bin re 20 µPa | 由 20 s 时序经 Hann Welch 得到的**单次观测实现**；`spectra_measured_dB.npy` 为同一数组的别名 |

- 从 dB/bin 还原：`P_bin [Pa²] = 10^(S_dB/10) × (2e-5)²`。
- 若需 Pa²/Hz（PSD）：`PSD = P_bin / df`（`df=4 Hz`）。
- Welch 参数：`fs=51200 Hz`、`duration=20 s`、`nperseg=12800`、`noverlap=6400`、`n_averages=159`、`window=hann`、`detrend=constant`、`scaling=density`。
- 时域合成：宽带平稳高斯（按期望 PSD 着色）+ 同步整数阶复纯音（动态转子相位 `theta(t)=∫2πN/60 dt`，含 1X 不平衡、2X、BPF 谐波/边带、电机换向阶次 10）；默认严格模式 `rpm_sd_frac=0`（无 OU 转速残差）；`sensitivity_rpm` 场景启用 `0.0015` 的文档假设。
- **不要**把 `spectra_nominal_expected_Pa2.npy` 与 `spectra_virtual_expected_Pa2.npy` 混用；建模通常用 `spectra_virtual_instrument_dB.npy` 或其反算 Pa²；做机理/消融时可用 `actual_expected`。
- `spectra_fidelity_mask.npy`：逐频点掩码。主库/辅助库/A-B 均为 `f <= 10 kHz → 1 (closure)`，`f > 10 kHz → 0 (unresolved)`；值 2/3 只在词表中，未使用。掩码不是逐样本不同，而是统一按频率划分。

### 5.4 `sources.h5`、`operators.h5`、`geometry.h5`

- **`sources.h5`**：
  - `f_coarse_Hz`：`(256,)`，64–20000 Hz 几何间隔。
  - `source_names`：`[b'trailing_edge', b'leading_edge', b'vortex', b'core', b'motor']`。
  - `source_psd_W_per_Hz`：`(n_runs, 5, 256)` float32，W/Hz（按上述顺序）。
  - 每个机制的 `source_total_<name>_W`（`(n_runs,)`）。
  - 属性含 `csd_model`、`source_variables`、`te_patch_layout`、`note`。
- **`operators.h5`**：
  - `f_operator_Hz`：`(512,)`（从 4 Hz 网格线性抽样）。
  - `run_id`：`(n_runs,)`。
  - `H_out`、`H_in`、`H_case`、`H_core`：`(n_runs, 512)` complex64，单位 Pa/(m³/s)（传声器压力 / 腔体体积速度，统一 RMS 约定 M3+）。
  - `Z_cav`：`(n_runs, 512)` complex64，Pa/(m³/s)（腔体阻抗；`power_transfer = |H|² / Re(Z_cav)`）。
  - 这些是审计快照（512 点），完整 4 Hz 谱在 `.npy` 四层中；不要用 512 点快照重建窄带峰。
- **`geometry.h5`**：
  - `design_id`：`(n_designs,)`（与 `designs.csv` 顺序一致）。
  - `camber_xy_m`、`upper_xy_m`、`lower_xy_m`：`(n_designs, 257, 2)` float32；`thickness_m`：`(n_designs, 257)` float32。
  - 名义叶片几何（不含 M4 逐叶片局部偏差）。

### 5.5 `parts.csv`、`assemblies.csv`、`sessions.csv`

- **`parts.csv`**（主库 20 行）：`part_instance_id`、`part_type`（`impeller`/`volute`/`core`/`case`）、`part_design_id`（如 `IMPD-I13-a8ad49`、`VOL-G6`、`CORE-47p5`、`CASE-PLAT-V51`）、`unit_index`、`part_hash`、`params_json`、`blades_json`（逐叶片 `beta_deg`/`pos_deg`/`thk_mm` 数组），以及展开的数值列：`beta2_bias_deg`、`blade_thk_bias_mm`、`b2_bias_mm`、`imbalance_gmm`、`imbalance_phase_rad`、`imbalance_kgm`、`blade_beta_deg_std`、`blade_pos_deg_std`、`blade_thk_std_mm`、`gap_part_mm`、`permeability_rel`、`wall_bias_mm`、`damping_rel`。
- **`assemblies.csv`**（主库 117 行）：`assembly_id`（`ASM-{design_id}-U{unit:02d}`）、`design_id`、`unit_id`、`unit_index`、`impeller_part_id`、`volute_part_id`、`core_part_id`、`case_part_id`、`assembly_hash`、`gap_assembly_mm`、`mount_stiffness_rel`、`has_2x`、`f2x_ratio`、`phase_2x_rad`、`params_json`。
- **`sessions.csv`**（主库 117 行）：`session_id`、`session_key`（`SES-{design_id}-U{unit:02d}`）、`design_id`、`unit_id`、`params_json`、`T_amb_C`、`mic_gain_bias_dB`、`mic_pos_m`、`flow_bias_rel`、`dp_bias_rel`。
- **跨表关系**：`runs.csv.part_instance_ids` 是这 4 个部件实例 ID 的拼接字符串；`assemblies.csv`/`sessions.csv` 提供完整展开；`manifest.part_instance_ids` 为字典。

### 5.6 `split.json`（分组划分，8 类留组折）

顶层键：`designs`、`run_ids`、`leave_config_out`、`leave_impeller_out`、`leave_base_out`、`joint_leave_impeller_base`、`leave_condition_group_out`、`leave_condition_out`、`leave_unit_out`、`leave_session_out`、`note`、`role`、`a_b_fitted`。

- `designs`：`{train: [design_id...], val: [...], test: [...]}`（主库 78/13/26；A/B 为空，因为 split=`unseen`）。
- `run_ids`：与 `designs` 对应的 `run_id` 列表（主库 2340/390/780）。
- 每个折是 `{held_out: <level>, test: [...], train: [...]}`；部分折 `train` 为字符串 `"complement"`（表示“除 test 外的全部 ID”，避免巨大冗余列表）。
- `leave_config_out`：117 折（主库），每折留出 1 个 `design_id`。
- `leave_impeller_out`：13 折（留出 1 个 `impeller_id` 的所有 9 个基座）。
- `leave_base_out`：9 折（留出 1 个 `base_id` 的所有 13 个叶轮）。
- `joint_leave_impeller_base`：9 折（`I01/I07/I13` × `B3/B5/B8`）；`test` 为该交叉唯一设计，`train` 排除任何包含被留叶轮或被留基座的设计，另有 `excluded_designs` 列出被排除但不测试的组合。
- `leave_condition_group_out`：5 折（留 1 个 `cond_group`，`test`/`train` 按 `run_id`）。
- `leave_condition_out`：30 折（留 1 个 `cond_id`）。
- `leave_unit_out` / `leave_session_out`：主库各 117 折（主库每个配置只有 1 个 unit/session）；样件库 81 折；重复库 9 折。
- **防泄漏规则**：预处理、特征选择、超参数、校准都必须在每折 `train` 内拟合；`test` 不能出现在 `train`；`train="complement"` 表示除 `test` 外的全部 ID。A/B 与辅助库**不得**用于拟合冻结参考系数或先验（`a_b_fitted=false`）。
- 辅助库的 `designs`/`run_ids` 的 train/val/test 只是继承主设计 split 标签，**不是**辅助库自己的训练折；使用辅助库时应按 `assembly_id`/`unit_id` 或 `session_key` 构造留组折，而不是直接使用其 `split` 列。
- **A/B**：`split.json.designs` 为空（`split='unseen'`）；A/B 是封存的同族未见设计集，主库冻结系数直接应用，不在 A/B 上重拟合。

### 5.7 `case_manifest.jsonl`（每条运行 1 行）

关键字段：`run_id`、`design_id`、`cond_id`、`unit_id`、`assembly_id`、`session_key`、`replicate_id`、`stage`、`library`、全部策略字段（`geometry_policy`、`source_policy`、`flow_state_policy`、`tone_policy`、`transfer_policy`、`structure_policy`、`csd_policy`、`latent_policy`、`measurement_policy`、`sensor_policy`、`measurement_mode`）、`geometry_hash`、`actual_geometry_hash`、`assembly_hash`、`part_instance_ids`（dict）、`seed`、`seed_key`、`prior_registry_version`、`prior_scenario`、`frozen_reference_hash`、`f_calc_hash`、`parameter_source_version`、`fidelity_mask_version`、`input_hash`（模型输入+闭合+种子+部件哈希的 SHA-256）、`code_version`、`git_commit`、`dependency_versions`、`nominal_error`、`status="accepted"`、`validation`、`virtual_time_series`（采样/记录诊断）。

说明：生成时的 `manifest.validation` 写为 `"unit_tests_pending"`（旧字段，生成阶段尚未运行独立 pytest）；实际测试/审计通过记录位于 `logs/v51_pytest.log` 与各数据目录 `validation/audit.json`、`validation/verification.json`。

### 5.8 `metadata.json` 重要键

`data_origin`、`model_version`、`fidelity`、`solver_status`、`calibration_status`、`role`、`library`、`stage`、`flags`、`geometry_policy`、`source_policy`、`transfer_policy`、`latent_policy`、`measurement_policy`、`sensor_policy`、`measurement_mode`、`seed`、`scenario`、`prior_registry_version`、`df/f_min/f_max/f_calc_min/f_calc_max/n_f_calc/n_f_out`、`f_calc_hash`、`frozen_reference_hash`、`frozen_reference`（W_ref/scales/etas/raw_integrals/reference_design/reference_cond_id/f_calc_hash）、`n_designs/n_runs/n_units/n_assemblies/n_sessions/n_parts/n_rejections`、`platform`、`csd_model`、`source_variables`、`spectral_layers`、`mask`、`oaspl_columns`、`sensor_model`、`time_series`、`modules`、`closure_parameters`、`prior_registry`、`claims`、`conditions`、`dependency_versions`、`git_commit`、`package_version`、`files`、`report_reference`。

**哈希说明**：`metadata.f_calc_hash = 7286a9e06d4ed1ae`（对 `f_calc.tolist()` 的 JSON SHA-256 前 16 位）；`metadata.frozen_reference_hash = d2dd3c455c7ba9df`，也是 `frozen_reference.json.f_calc_hash`（对 `f_calc.astype(float64).tobytes()` 的 SHA-256 前 16 位）。两者指同一频率网格，只是摘要算法输入不同；`manifest.f_calc_hash` 使用后者（当前等于 `d2dd3c455c7ba9df`）。

### 5.9 先验注册表与证据等级

`prior_registry.json` 定义 31 条随机性/场景先验，按组：`platform` 2、`impeller_unit` 4、`blade` 3、`volute_unit` 1、`core_unit` 1、`case_unit` 2、`assembly` 4、`test_session` 5、`run` 3、`sensor` 6。每条包含 `group`、`unit`、`distribution`、`mean`、`sigma`/`sigma_log`、`low`、`high`、`evidence_level="assumption"`、`basis`、`key`（其中 `run.rpm_sd_frac` 与 `run.rpm_tau_s` 是场景参数，严格默认 rpm_sd_frac=0）。所有制造/装配/会话/传感器先验均为**未标定假设**，不是厂家公差或实测统计。`uncertainty.csv`（41 行）合并列出：31 条随机先验 + 4 条模型形式假设 = 35 条 `assumption`、5 条 `closure`、1 条 `unavailable`（外部锚点）。

---

## 6. 关键解读规则（其他 AI 必须遵守）

1. **这不是实测数据**：禁止在报告/论文/模型卡中描述为“实测”“实验数据”“CFD/FEA 结果”“真实录音”。`spectra_measured_dB.npy` 只是兼容别名；`data_origin=physics_hybrid_synthetic` 不可改。
2. **评分/建模频带**：仅用 `f <= 10 kHz`（`mask==1`，`spectra_fidelity_mask.npy`）作为闭合可信频带。`10–20 kHz` 数值存在但 `mask==0 (unresolved)`，不得用于高保真评分或作为主要训练目标；若使用必须单独标记并降权/报出。
3. **“标签”是观测谱的函数**：`runs.csv` 中 OASPL、A 计权、31 个 1/3 倍频程、BPF 指标都由 `spectra_virtual_instrument_dB.npy` 同一观测谱计算；用谱反算标签误差约 `5e-5 dB`。不要把它们当作独立物理真值。若自己重算，必须用 `P_bin = 10^(dB/10)×(2e-5)²` 且频带/权重一致。
4. **观测 vs 真值 vs 指令**：
   - `runs.csv` 是“传感器观测”口径：`rpm_meas`、`Q_meas_m3h`、`I_meas_A`、`V_motor_meas_V`、`P_elec_W`、`dP_*_meas_Pa` 均含传感器偏差/噪声/量化；
   - `V_supply_command_V` 是控制指令，不是实际供电电压；实际供电在 `runs_reference.csv` 的 `V_supply_actual_V`；
   - 真值工作点、实际几何/装配/会话、源功率仅在 `runs_reference.csv`。**训练/测试若做“可观测输入→标签”任务，只能用 `runs.csv` 的观测字段，不能把 `runs_reference.csv` 的隐变量混入特征**（除非任务定义明确允许 oracle 输入并标注）。
5. **记录相关性**：同一 `design_id` 下 30 个工况共享同一套物理样件/会话（主库）；样件库同设计的不同 `unit_id` 共享 `design_id` 但样件不同、会话不同；重复库同一装配/会话 5 次重复仅记录噪声/运行抖动不同。**不能随机按行打乱划分训练/测试**；必须按 `design_id`、`impeller_id`、`base_id`、`condition_group`、`session_key` 或 `unit_id` 做分组划分。
6. **跨库泄漏**：主库、样件库、重复库的 U01 是同一物理实现（相同 `part_hash`/`assembly_hash`/`session_key` 对同 design）；样件库 U02/U03 才是新样件。若将主库与辅助库合并，必须按 `design_id`（及物理件）分折，或用重复库只做方差估计，不要把同装配记录分到训练和测试两侧。
7. **A/B 不是外部验证**：`v51_unseen_ab` 与主库同族、同平台、同冻结系数；只能作为同族未见设计泛化/插值诊断，不能宣称跨平台外部验证。
8. **绝对声级未标定**：TE/LE 源幅值、核心/涡流/电机效率 `etas`、腔体阻尼、板模态、Corcos 参数均为闭合假设。V5.1-S 的绝对 OASPL 与 V5.0 不可简单按“哪个更真实”比较；二者测量链也不同（V5.0 expected 谱 vs V5.1 Welch 时序观测）。
9. **结构变化不是噪声**：M4 的几何/装配/会话离散会导致同设计同工况不同样件/重复的 OASPL 变化（样件库单位间标准差中位 0.60 dB；重复库重复标准差中位 0.11 dB），这是建模的真实层次方差，不应被简单当作“随机噪声”抹平。
10. **不要再对最终频谱加独立 dB 噪声**：V5.1-S 明确禁止以改善 ML 指标为目的对最终谱加噪或调系数；当前数据已包含物理随机性、测量噪声与采样统计。
11. **ML/PCA 诊断不是放行条件**：本仓库的 ML 探针只是诊断（见 §8），不能以 MLP 误差或 PCA 秩作为数据“真实性”或“难度”的证明。
12. **`TO_full_*` vs `TO_*`**：`TO_full_*` 用完整内部网格（16–22.5 kHz）计算，`TO_*` 用 20–20 kHz 输出网格计算；两者边缘带可能不同；不要混用或做不匹配比较。
13. **NaN 语义**：`BPFk_SPL_dB` 等在超出频带/无法检测时为 NaN，不要填 0；`has_2x` 在 A/B 与主库中按单位抽样（主库约 33% 为 true），不是每个样件都有 2X。
14. **单位**：文档/列名中 `*_dB` = dB re 20 µPa；`*_dBA` = A 计权 dB；`*_Pa2.npy` = Pa²/bin（不是 Pa²/Hz）；`sources.h5` 为 W/Hz；`operators.h5` 的 H 为 Pa/(m³/s)，Z 为 Pa/(m³/s)；`source_*_W` 为总声功率 W。
15. **谱线语义**：`spectra_virtual_instrument_dB.npy` 每行是同一个 20 s、51200 Hz、df=4 Hz 的 Welch 观测谱（Hann、12800 段长、50% 重叠、159 段平均）；随机实现由 `rng_for(seed, record_key, ...)` 键控，同 key 可复现，不同 key 不同。

---

## 7. 推荐任务定义（避免常见错误）

| 任务 | 输入（只能来自 `runs.csv` / `designs.csv`） | 输出 | 分组/评估 |
|---|---|---|---|
| T1 工作点+噪声预测 | 观测工作点（`rpm_meas`, `Q_meas_m3h`, `I_meas_A`, `P_elec_W`, `dP_*_meas_Pa`, `V_motor_meas_V`, `V_supply_command_V`）+ 会话/工况名义 + 设计因子 | OASPL_dB / OASPL_dBA / 31 个 `TO_*` / `BPF_prominence_dB` / `BPFk_SPL_dB` / 4 Hz 线谱 | 原始 train/val/test 或 leave-config；按 `design_id` 分组报置信区间 |
| T2 设计+控制指令预测 | 名义结构（`D1_D2`, `b2_mm`, `beta2_deg`, `tongue_gap_ratio`, `evap_thk_mm`, 等）+ 工况控制（`mode`, `intake`, `blend_door`, `blower_level`, `V_supply_command_V`） | 工作点（可选辅助任务）+ 上述声学标签 | 同上；不得输入求解器真值 |
| T3 全谱建模 | T1/T2 输入 + 频率 | 4 Hz 线谱（≤10 kHz 闭合带；>10 kHz 单独标记） | 评价：全带 MAE、纯音带 MAE、非纯音带 MAE、积分峰能量、BPF 峰频误差、固定频率误差、OASPL 重构误差 |
| T4 新配置少样本 | 新设计（leave-impeller/leave-base/joint 折）+ 该设计少量参考工况（如 5 条训练许可数据） | 未观测工况的标签/谱 | 在 `split.json` 折内评估；A/B 仅作额外诊断，不参与拟合 |
| T5 概率预测 | 名义结构 + 可用观测 | 条件均值、方差/分位数/区间 | 用样件库（单位间）和重复库（重复间）估计条件方差；不要将同件 30 工况当独立样本 |

**公平协议建议**：固定预处理（标准化/缺失值处理）在训练折内拟合；模型超参数只在验证折选择；测试集只用一次；按 `design_id`/`impeller_id` 聚类报 95% CI；同时报告 Ridge 与 MLP（含残差 MLP / PCA-MLP）基线；不删除可用输入来人为制造难度。

---

## 8. 当前数据的实际统计画像与质量检查

### 8.1 覆盖范围（主库，实测统计）

- 运行数：3510；设计数：117；工况：30；0 拒绝。
- `OASPL_dB`：min 43.26，mean 59.47，max 75.19；`OASPL_dBA`：min 36.04，max 73.79；20 Hz–10 kHz 带限 OASPL：43.24–75.18 dB。
- `rpm_meas`：1055–4203 rpm；`Q_meas_m3h`：84.5–603.5 m³/h。
- 电机限幅：`current_limited` 约 4.6% 记录；`power_limited` 约 5.5% 记录。
- BPF：`BPF_tone_detected` 约 97.2%；`BPF_prominence_dB` 中位数 32.17 dB（V5.0-L 约 6.6 dB；这是 M3 阶次/相位模型变强导致的分布变化，**不是**对真实数据标定得到的分布，不要据此宣称“更真实”）。
- `has_2x`：约 33.3% 的（配置）记录为 true。
- 观测噪声（`obs_minus_true` 中位绝对值）：rpm ≈ 1.79 rpm、Q ≈ 2.60 m³/h、P_elec ≈ 0.17 W、dP_static ≈ 1.73 Pa。
- 源功率占五机制总和的中位数：TE 28.5%、LE 13.1%、vortex 24.5%、core 18.2%、motor 7.4%（随工况变化，不再固定）。
- 掩码：`mask==1` 8,760,960 个频点（3510×2496，≤10 kHz）；`mask==0` 8,775,000 个频点（3510×2500，>10 kHz）。

其他库摘要：

| 库 | OASPL_dB min/mean/max | BPF 中位 prom | BPF 检测 | 备注 |
|---|---|---:|---:|---|
| main | 43.26 / 59.47 / 75.19 | 32.17 dB | 97.2% | seed 2026；117 配置 |
| sample_library | 43.23 / 58.97 / 73.13 | 32.23 dB | 96.7% | 27 配置×3 样件；U01 与主库同物理实现 |
| repeat_library | 54.09 / 61.14 / 73.44 | 31.21 dB | 98.1% | 9 配置×6 工况×5 重复 |
| unseen_ab | 44.38 / 59.11 / 70.47 | 32.31 dB | 98.3% | 2 个同族新设计；非外部验证 |

### 8.2 内部质量检查（均已实际执行）

- M0 复现：`data/v51/reproduced_v50` vs `data/v50/v50_L_rom`，17 个文件逐项核对，0 处数值差异；仅 `metadata.json` 时间/commit 及 `designs.csv` 列顺序差异。报告：`results/v51_review/baseline_reproduction.json`。
- 内部验证（`src/v51/audit/verify.py`）：14/14 通过——reference 自检、冻结参考完整性、A1 源功率误差 1.92e-16、单源加倍、LE 连续归一化、CSD 4/0/2、SDOF 模态、算子被动性、1 Pa RMS 正弦=93.9794 dB、Welch 单点标准差 0.350 dB/同键可复现、共享几何/70 mm 间隙 14.5 mm、理想 38 叶片非 BPF 阶次相消/边带、掩码标签、气动/电机平衡。日志 `logs/v51_verify_main.log`。
- pytest：16 passed（`logs/v51_pytest.log`），涵盖单元、网格/面片/模态收敛、几何共享、气动/电机、阶次、CSD、模态、虚拟记录/Welch、标签/掩码、划分、M5 端到端、M1 legacy、A/B 冻结、M0 复现。
- 数据审计（`src/v51/audit/audit_dataset.py`）：主库、样件库、重复库、A/B 各 36/36 通过；标签同谱重构最大误差约 5e-5 dB；无审计真值列泄漏到 `runs.csv`；A/B 不拟合标志为 false；掩码/时间序列配置/溯源/manifest/HDF5 全部一致。日志 `logs/audit_v51_*.log`。
- 参考自检：`python -m src.v51.stochastic.reference` 通过（`logs/v51_reference_selftest.log`）。

### 8.3 修正后的复杂度与 ML 探针（仅诊断，不是真实性证明）

定义：20–10 kHz、df=4 Hz、2496 点；纯音掩码为逐运行 2-D 掩码（BPF 1–6 次 ±max(2·df, 1.5%·fc) + ±1..2 阶边带）；二阶差分仅对连续 3 个有效点；峰计数用 `scipy.signal.find_peaks(prominence=3 dB, distance=3, width=1)`。

主库（V5.1-S 最终观测层）：

| 复杂度量 | 值 |
|---|---:|
| PCA 行中心化 rank95 / rank99 / effective rank / top1 share | 20 / 153 / 3.6 / 0.793 |
| PCA 列中心化 rank95 / rank99 / effective rank / top1 share | 16 / 137 / 3.2 / 0.818 |
| PCA 去趋势残差 rank95 / rank99 / effective rank / top1 share | 77 / 307 / 12.8 / 0.513 |
| 谱形粗糙度（二阶差分绝对均值，原始 / 纯音掩码后） | 0.562 / 0.492 dB（掩码后中位 0.495 dB） |
| 局部峰（prominence≥3 dB）中位数 | 29 个/运行 |
| 每运行纯音掩码覆盖频点比例 | 15.28% |

对照：V5.0-L（旧 expected 测量链）同为 20–10 kHz/4 Hz：行中心化 rank95=5、列中心化 rank95=1、去趋势 rank95=7；掩码后粗糙度=0.015 dB；T2 OASPL Ridge MAE=1.905 dB，MLP MAE=3.423 dB。V5.1-S 的虚拟期望层（无 Welch 随机性）掩码后粗糙度=0.143 dB、行 rank95=21。说明：V5.1-S 的复杂度提升主要来自物理模型（模态/阶次/CSD）、M4 层级离散与 Welch 采样统计；**不能**把 V5.1-S 说成“对 MLP 很难”，当前残差 MLP 的 31 带 MAE 已达约 0.95–1.01 dB（见下）。

ML 探针（诊断结果，测试集，原始 split）：

| 任务 | 目标 | Ridge MAE | 普通 MLP MAE | 残差 MLP MAE |
|---|---|---:|---:|---:|
| T1 观测工作点 | OASPL_dB | 2.399 dB | 2.980 dB | 1.243 dB |
| T1 观测工作点 | 31 带 | 1.717 dB | 2.338 dB | 0.952 dB |
| T2 设计+控制 | OASPL_dB | 2.768 dB | 3.677 dB | 1.244 dB |
| T2 设计+控制 | 31 带 | 2.387 dB | 2.701 dB | 1.013 dB |

- T3 4 Hz 全谱（20–10 kHz）：频率条件 Ridge 全带 MAE 3.06 dB（T1）/3.71 dB（T2）；PCA-MLP 2.99/2.93 dB；BPF1 峰频中位误差约 36–44 Hz。
- T4 留叶轮少样本（13 折，5 参考工况）：0-shot MAE 3.04 dB → 5-shot 3.01 dB（Ridge，OASPL_dB）。
- T5 概率预测（2-stage MLP）：90% 覆盖率约 48–50%，预测方差明显低估（未校准）；样件库单位间条件标准差中位 0.601 dB，重复库重复标准差中位 0.113 dB。
- A/B 诊断（非外部验证）：T1 OASPL MLP MAE≈3.92 dB；T2≈4.94 dB。
- 完整结果：`results/v51_review/mlp_probe_v51.json`、`mlp_probe_v51.md`、`compare_v50_v51.{json,md,csv}`。

### 8.4 阶段与单因素消融（80 条配对记录/变体，`results/v51_review/ablations.csv`）

- 变体：M1、M2、M3、M4、M5、`M5_geom_legacy`、`M5_csd_none`、`M5_tone_legacy`、`M5_source_A1`。
- 相对 M1 的 OASPL 平均差：M2 ≈ −0.02 dB（平均|Δ| 0.06 dB）；M3 ≈ −3.01 dB（平均|Δ| 5.80 dB，含固定平台+阶次+模态+CSD+单位）；M4 ≈ −2.04 dB（平均|Δ| 5.20 dB）；M5 ≈ −2.04 dB（平均|Δ| 5.19 dB）。
- 单因素相对 M5：`M5_tone_legacy` 平均 −3.49 dB（影响最大）；`M5_source_A1` 平均 +0.02 dB；`M5_geom_legacy` 与 `M5_csd_none` 在当前子集平均影响 <0.001 dB（但谱形/局部差异存在；当前子集仅 80 条配对，不能据此断言全库无影响）。
- 各阶段 n_runs=80，0 拒绝，80 个公共配对键。

### 8.5 随机种子/场景敏感性（I13_B5 × 30 工况）

- seed 2027 vs 2026：平均 OASPL Δ=+0.507 dB，平均|Δ|=0.846 dB，RMS=1.562 dB。
- seed 2028 vs 2026：平均 Δ=−0.101 dB，平均|Δ|=0.205 dB，RMS=0.234 dB。
- 场景 `all_sigma_zero` vs default：RMS=0.316 dB；`sensitivity_rpm`（OU 0.15%）：RMS=0.010 dB；`low_uncertainty`（0.5σ）：RMS=0.140 dB。
- 这些数值是未标定敏感性假设的结果，**不是实测方差**。详见 `results/v51_review/sensitivity_summary.json`。

---

## 9. 未完成/阻塞项与限制（必须如实传递）

- **无实测/CFD/FEA 外部锚点**（M6 未执行）：没有真实实验谱、真实流场/结构求解结果；所有绝对幅值和先验是未标定闭合。
- **保真度等级 2/3 未使用**：仅保留四等级词表；实际数据只有 `1=closure (≤10 kHz)` 与 `0=unresolved (>10 kHz)`。
- **绝对声级不可靠**：TE/LE 绝对幅值仅为 A1 参考标度；vortex/core/motor 效率 `etas` 为闭合假设；腔体/板/Corcos 参数为假设；A/B 也不能校准绝对级。
- **BPF 强度偏高**：M3 后 BPF prominence 中位约 32 dB，明显高于 V5.0 与真实 HVAC 常见范围的可能性很大；这是模型结构造成的，不是物理验证。
- **A/B 非外部验证**：同族同平台插值设计，不能用于声称跨平台泛化。
- **辅助库关系**：主库与样件库/重复库的 U01 物理实现相同；样件库 U02/U03 为新增样件；重复库同一装配重复 5 次。跨库合并需按设计/样件分组，防止泄漏。
- **T5 方差模型未校准**：探针的 90% 区间覆盖约 48–50%，预测方差偏小；真实条件方差估计应使用样件库（单位间）与重复库（重复间）。
- **模型形式不确定性**：见 `uncertainty.csv`（35 assumption、5 closure、1 unavailable）与 `docs/21_v51_parameter_sources.md`。
- **Git/发布状态**：`data/v51/` 与 `*.npy`/`*.h5` 在 `.gitignore` 中，未提交大文件；V5.1-S 代码/文档/结果当前为本地工作区变更，尚未推送远端。数据目录内 `metadata.git_commit` 为生成时仓库 HEAD `b2f6d0ad37...`（V5.0 release 提交），代码实际版本以 `package_version=5.1-S` 和当前工作区为准。

---

## 10. 复现命令与版本信息

实际执行命令（主库/辅助库/A-B/审计/探针）：

```powershell
python -m src.v51.stochastic.reference
python -m pytest src/v51/tests -q
python -m src.v51.dataset.bbd --out data/v51/v51_main --stage M5 --seed 2026 --workers 48
python -m src.v51.dataset.replicates sample --reference data/v51/v51_main --sample-out data/v51/v51_sample_library --stage M5 --seed 2026 --workers 40
python -m src.v51.dataset.replicates repeat --reference data/v51/v51_main --repeat-out data/v51/v51_repeat_library --stage M5 --seed 2026 --workers 16
python -m src.v51.dataset.unseen --stage M5 --reference data/v51/v51_main --out data/v51/v51_unseen_ab --seed 20261213 --workers 24
python -m src.v51.audit.baseline_repro
python -m src.v51.audit.verify --out data/v51/v51_main
python -m src.v51.audit.audit_dataset data/v51/v51_main
python -m src.v51.audit.audit_dataset data/v51/v51_sample_library
python -m src.v51.audit.audit_dataset data/v51/v51_repeat_library
python -m src.v51.audit.audit_dataset data/v51/v51_unseen_ab
python -m src.v51.audit.paired_ablation --workers 16
python analysis/mlp_probe_v51.py --data data/v51/v51_main --unseen data/v51/v51_unseen_ab --out results/v51_review
python analysis/compare_v50_v51.py
python -m src.v51.audit.sensitivity
python -m src.v51.audit.report
```

版本：`model_version=5.1-S`；Python 3.14.5；numpy 2.5.5；scipy 1.18.1；pandas 3.1.2；h5py 3.16.0；scikit-learn 1.9.1。  
溯源/审计文件：`logs/`、`results/v51_review/`、`data/v51/*/validation/`、`docs/21_v51_parameter_sources.md`、`docs/22_v51_implementation_and_review.md`、`src/v51/README.md`。

---

## 11. 最小列选择清单（给快速建模的 AI）

- **只做总级/频带回归**：`runs.csv` 的观测输入列 + 标签列即可；不要加载 70 MB 谱矩阵。
- **做 4 Hz 谱建模**：加载 `freq_Hz.npy`、`spectra_virtual_instrument_dB.npy`、`spectra_fidelity_mask.npy`、`runs.csv`；用 `run_id` 对齐；只用 `mask==1` 的频点（或显式分层处理 `>10 kHz`）。
- **需要名义/实际/虚拟期望对照**：再加载 `spectra_nominal_expected_Pa2.npy`、`spectra_actual_expected_Pa2.npy`、`spectra_virtual_expected_Pa2.npy`。
- **需要机理/审计/隐变量**：加载 `runs_reference.csv`（注意不要泄漏进特征）、`parts.csv`、`assemblies.csv`、`sessions.csv`、`sources.h5`、`operators.h5`；按 `run_id` 或 `(design_id, cond_id, unit_id, replicate_id)` 对齐。
- **做划分**：读 `split.json`；分组键按任务选择 `design_id` / `impeller_id` / `base_id` / `cond_group` / `unit_id` / `session_key`；`train="complement"` 需自行展开为补集；A/B 仅诊断。
- **报告不确定性**：引用 `uncertainty.csv` 与 `docs/21_v51_parameter_sources.md`；不要声称已通过实测验证。
