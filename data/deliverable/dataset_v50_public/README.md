# HVAC V5.0-L 公共数据集

> **数据性质：`physics_hybrid_synthetic` / `fidelity = L_rom`。**
> 本包是 V5.0-L 多物理场降阶合成数据，**不是实测、不是 CFD/FEA、不是录音**。
> V5-M（RANS/URANS）与 V5-H（LES/IDDES 锚点）未执行；绝对声级由单次标定闭合决定，未与具体样机标定。

- 记录数：3510
- 频率：20–20000 Hz，df=4 Hz，4996 点
- 主谱：`spectra_measured_dB.npy`（虚拟仪器输出，dB re 20 µPa/bin）
- 物理谱：`spectra_physical_Pa2.npy`（仪器前逐频点均方声压）
- 保真度掩码：`spectra_fidelity_mask.npy`（1=closure ≤10 kHz；0=unresolved >10 kHz）
- 声源/算子/几何：`sources.h5`、`operators.h5`、`geometry.h5`（大文件，可走 Release）
- 字段说明：`field_dictionary_zh.md`
- 验证/审计：`validation/verification.json`、`validation/audit_report.json`

主数据为 117 配置 × 30 工况；划分见 `split.json`。

~~~python
import numpy as np, pandas as pd
runs = pd.read_csv("runs.csv")
f = np.load("freq_Hz.npy")
Lp = np.load("spectra_measured_dB.npy")
i = 0
oaspl = 10*np.log10(np.sum(10**(Lp[i]/10)))   # ≈ runs.OASPL_dB[i]
~~~
