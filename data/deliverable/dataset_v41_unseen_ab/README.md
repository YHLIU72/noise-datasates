# 未见结构 HVAC 总成噪声数据包 · HVAC-NEW-A / HVAC-NEW-B

> **数据来源：`physics_synthetic`。** 由未标定的 V4.1 物理降阶模型生成，**不是实测、不是 CFD/FEA、不是时域录音**。绝对声级未与具体样机标定。

本包提供两套全新 HVAC 总成结构的噪声记录，用于**未见结构验证**：它们与原数据集 117 个 BBD 配置的叶轮参数、基座参数及整套组合均不重复，且保留在 V4.1 的尺寸适用范围内。

## 1. 结构参数

| 关键尺寸 | HVAC-NEW-A | HVAC-NEW-B |
|---|---|---|
| `design_id` | `I14_B10` | `I15_B11` |
| 叶轮外径 `D2_mm` | 160 | 160 |
| 叶片数 `blade_count` | 38 | 38 |
| 叶轮内径 `impeller_inner_diameter_mm` | 124.8 | 129.6 |
| 内外径比 `D1_D2` | 0.78 | 0.81 |
| 叶轮出口宽度 `b2_mm` | 63 | 67 |
| 叶片出口角 `beta2_deg` | 155° | 160° |
| 蜗舌名义间隙 `tongue_gap_mm` | 8.0 | 11.2 |
| 蜗舌间隙比 `tongue_gap_ratio` | 0.05 | 0.07 |
| 蒸发器芯厚 `evap_thk_mm` | 42 | 55 |

未在输入表中给出的其余结构、换热器、壳体、材料与电机参数沿用 V4.1 BBD 基准 `FIXED` 设定与中心参考电机（见 `designs.csv` 与 `metadata.json`）。两套总成共用同一标定参考电机；叶轮、基座与装配潜变量按部件独立抽取，并保留装配残差。

## 2. 规模与工况

- 2 个配置 × 30 个工况 = **60 条记录**
- 工况与主数据集一致：5 组（`C1_VENT_REC_COLD`、`C2_VENT_FRE_COLD`、`C3_FOOT_REC_COLD`、`C4_DEF_FRE_HOT`、`C5_VENT_REC_HOT`）× 6 个风挡（1、2、4、5、7、8）
- 窄带谱：20–20000 Hz，`df = 4 Hz`，4996 点，float32，单位 dB re 20 µPa/bin（非 PSD）
- 测量链：固定 LabA 半消声室、0.5 m / 30°、背景与自噪声并入观测谱
- 生成参数：`seed = 20261213`、`tone_trim = 6 dB`、`kv = 0.5`、`kl = 0.35`，与主数据同模型

## 3. 文件清单

| 文件 | 内容 |
|---|---|
| `runs.csv` | 60 行 × 83 列：工况、工作点观测量、声学指标、31 个 1/3 倍频程带 |
| `designs.csv` | 2 行 × 53 列：结构参数、名义电机参数、`split = unseen` |
| `runs_reference.csv` | 60 行 × 37 列：无测量误差的参考量、声源分量、尾迹耦合修正（仅审计/误差分析） |
| `design_summary.csv` | 两配置在主工况 6 个风挡下的汇总 |
| `freq_Hz.npy` | 频率轴，形状 `(4996,)` |
| `spectra_measured_dB.npy` | 窄带谱，形状 `(60, 4996)`，第 i 行对应 `run_id = i` |
| `split.json` | `unseen` 分组的 `design_id` 与 `run_id` 索引 |
| `metadata.json` | 数据来源、模型版本、生成配置、设计标签与固定参数说明 |
| `field_dictionary_zh.md` | 完整字段字典 |
| `code/` | 可复现生成脚本（`hvac_study_v41_unseen.py` 及其依赖） |
| `SHA256SUMS.txt` | 各文件 SHA-256 |

## 4. 读取示例

~~~python
import json
import numpy as np
import pandas as pd

base = "dataset_v41_unseen_ab"
runs = pd.read_csv(f"{base}/runs.csv")
designs = pd.read_csv(f"{base}/designs.csv")
freq = np.load(f"{base}/freq_Hz.npy")
Lp = np.load(f"{base}/spectra_measured_dB.npy")   # (60, 4996)

i = 0
oaspl = 10 * np.log10(np.sum(10 ** (Lp[i] / 10)))  # 等于 runs.OASPL_dB[i]
assert abs(oaspl - runs.OASPL_dB[i]) < 1e-3

# 按配置取最高挡吹面/内循环/全冷工况
ref = runs[(runs.cond_group == "C1_VENT_REC_COLD") & (runs.blower_level == 8)]
print(ref[["design_id", "rpm_meas", "Q_meas_m3h", "OASPL_dBA", "BPF_prominence_dB"]])
~~~

## 5. 复现

在仓库根目录执行：

~~~powershell
python src\v41\hvac_study_v41_unseen.py --out data\v41\v41_unseen_hvac_new_ab
~~~

`code/` 内的三个脚本互相 import，直接在同一目录运行即可：

~~~powershell
python code\hvac_study_v41_unseen.py --out data\v41\v41_unseen_ab
~~~

## 6. 使用限制

1. 仅用于**未见结构**的模型泛化评估与虚拟设计探索；绝对声级需配对试验标定后才能用于声压预测。
2. 输入表之外的结构参数固定为基准值，因此两套数据的差异只反映表列尺寸与对应潜变量的影响；不要把结论外推到未建模的部件改动。
3. `runs_reference.csv` 含声源分解与无误差工作点，**不适合作为预测模型输入**。
4. 与主数据集配对分析时按 `design_id + cond_id` 关联；两套配置无第二样件、第二实验室或重复测量。
