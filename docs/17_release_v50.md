# Dataset v5.0-L · V5-L 多物理场降阶噪声数据

- Release tag：`dataset-v5.0-L`
- 数据版本：`5.0.0-L`
- 生成日期：2026-12-13
- 代码提交：`087ea71`（数据/代码 `f1aca6a`，复杂度探针 `a2e78f8`，审查总结 `087ea71`）
- `data_origin`：`physics_hybrid_synthetic`
- `fidelity`：`L_rom`
- `solver_status`：`reduced_order_closure`

> **数据性质：V5-L 降阶物理合成。不是实测、不是 CFD/FEA、不是录音。**
> V5-M（RANS/URANS）与 V5-H（LES/IDDES 锚点）未执行；绝对声级由单次标定闭合决定，未与具体样机标定。

---

## 1. 资产

| 文件 | 大小 | SHA256 |
|---|---:|---|
| `dataset_v50_public_v1.zip` | 271,213,931 B（271.2 MB） | `30c6a6ae45ebf7f2dd580e0c18fa87fcd75a2ccb86f03e4e8ab0cc5e50223c76` |
| `dataset_v50_unseen_ab_v1.zip` | 4,688,299 B（4.7 MB） | `986fddd80d0203e03a86daeabf7c79607a6cbe08f42a085c6d77d3ca8edee35d` |
| `checksums_v50_release.txt` | — | 两个 zip 的 SHA256 清单 |

---

## 2. 主数据包内容（`dataset_v50_public_v1.zip`）

117 个配置 × 30 个工况 = **3510 条**。

| 文件 | 内容 |
|---|---|
| `runs.csv` | 3510 × 128：工况、工作点、OASPL、31 带、BPF 指标、来源/保真度字段 |
| `designs.csv` | 117 × 78：冻结 DOE、实际叶型/蜗壳几何、材料/电机/CAD/零件 ID |
| `runs_reference.csv` | 3510 × 51：无测量误差工作点、部件压降、尾迹、声源功率、纯音参考（仅审计） |
| `design_summary.csv` | 117 × 49：C1 主工况 6 挡汇总 |
| `freq_Hz.npy` | (4996,)：20–20000 Hz，4 Hz |
| `spectra_measured_dB.npy` | (3510, 4996) float32：虚拟仪器输出，dB re 20 µPa/bin |
| `spectra_virtual_instrument_dB.npy` | 同一数组的别名 |
| `spectra_physical_Pa2.npy` | (3510, 4996) float32：仪器前逐频点均方声压 |
| `spectra_fidelity_mask.npy` | (3510, 4996) uint8：1=closure（≤10 kHz），0=unresolved（>10 kHz） |
| `sources.h5` | (3510, 5, 256)：5 类宽频机制源功率谱 |
| `operators.h5` | (3510, 512)：出口/进口/壳体/芯体复传递与腔体阻抗 |
| `geometry.h5` | 117 套叶型中弧线/上下表面/厚度 |
| `case_manifest.jsonl` | 3510 行：输入哈希、版本、模块保真度、验证状态 |
| `split.json` | 基座留组、留叶轮、留工况组、联合留组、unseen |
| `uncertainty.csv` | 8 个模块的标准不确定度假设（`U-V5L-001`） |
| `metadata.json` | 来源、闭合、限制、版本、声明 |
| `field_dictionary_zh.md` | 字段字典（128/78/51 列） |
| `validation/` | 验证/审计 JSON、COMSOL 冒烟、外部趋势对照 |

## 3. 未见结构包内容（`dataset_v50_unseen_ab_v1.zip`）

HVAC-NEW-A/B × 30 工况 = **60 条**。A/B 使用同一名义电机，未参与 V5-L 参数拟合或调参；属于同平台插值型新组合，不是跨平台验证。

文件结构与主数据包一致。

---

## 4. 关键结果

| 项目 | 主数据 | A/B |
|---|---:|---:|
| 记录数 | 3510（117×30） | 60（2×30） |
| 拒绝 | 0 | 0 |
| 数据审计 | 35/35 通过 | 35/35 通过 |
| 代码/数值验证 | 10/10 通过 | 10/10 通过 |
| OASPL_dBA | 41.97–71.68 | 42.55–71.09 |
| BPF 启发式检出率 | 50.6% | 53.3% |
| BPF 突出度中位数 | 6.58 dB | 6.84 dB |
| 转速 | 1076–4177 r/min | 1132–4072 r/min |
| 风量 | 87.7–594.4 m³/h | 92.6–589.8 m³/h |
| 源功率/轴功 | 4.37e-8–6.52e-7 | 4.81e-8–6.20e-7 |
| 风机效率 | 0.426–0.577 | — |

**MLP 可学习性摘要**（详见 `docs/16_v50_data_review.md`）：

| 任务 | OASPL_dBA MAE | 31 带平均 MAE | BPF 突出度 MAE |
|---|---:|---:|---:|
| 随机 80/20 | 0.14 dB | 0.20 dB | 0.95 dB |
| 留基座 | 0.12 dB | 0.17 dB | 0.85 dB |
| 留叶轮 | 0.19 dB | 0.25 dB | 1.45 dB |
| 主库 → A/B | 0.10 dB | 0.16 dB | 0.84 dB |

> 普通 MLP 可轻易拟合总级/31 带；BPF 是唯一明显非线性的目标。当前数据是确定性的，没有测量/样件随机变异，**不是**“MLP 难以拟合”的基准。

---

## 5. 使用

```python
import json
import numpy as np
import pandas as pd

runs = pd.read_csv("dataset_v50_public/runs.csv")
f = np.load("dataset_v50_public/freq_Hz.npy")                  # (4996,)
Lp = np.load("dataset_v50_public/spectra_measured_dB.npy")     # (3510, 4996)
mask = np.load("dataset_v50_public/spectra_fidelity_mask.npy") # (3510, 4996)

i = 0
oaspl = 10 * np.log10(np.sum(10 ** (Lp[i] / 10)))               # ≈ runs.OASPL_dB[i]
# >10 kHz 的 mask=0，训练/评估时应加权或截断
```

- **输入特征**：`designs.csv` 结构参数 + 工况设定 + 工作点观测量。
- **预测标签**：`OASPL_dB/A`、`TO_*`（31 带）、`BPF_prominence_dB`/`BPF_tone_SPL_dB`。
- **不要作为输入**：`runs_reference.csv`、`spectra_physical_Pa2.npy`（若目标是从观测谱预测）。
- **高频**：>10 kHz 未解析；`TO_full_20000Hz` 含未解析闭合内容，必须结合掩码。
- **划分**：至少报告留基座、留叶轮、A/B；随机 80/20 只作为插值参考。

---

## 6. 限制

1. **不是实测、不是 CFD/FEA、不是录音。** 没有同平台 HVAC 实测物理确认。
2. **V5-M/V5-H 未执行。** 没有 3D RANS/URANS/LES/CAA/FEA 算例与高保真锚点。
3. **>10 kHz 未解析。** `spectra_fidelity_mask.npy` 在 >10 kHz 全为 0；`TO_full_20000Hz` 不是已解析 LES 结果。
4. **无样件公差/装配/重复测量随机变异。** 每个 `design_id + cond_id` 只有一条确定性记录。
5. **宽频 CSD 仅对角项。** 多源宽带相干/干涉未建模；只有纯音路径保留相干相位。
6. **V5-L 内部简化**：芯体管道面积替换、1.2 kHz 以上扩散场混合、等效板结构、二值 mask、512 点算子归档。
7. **绝对声级未标定。** 由 `eta_w0`、`system_scale`、`C_tongue`、`eta_bb` 等单次闭合决定；不得用于绝对精度声明。

---

## 7. 复现

```powershell
# 主数据（3510 条）
python -m src.v50.dataset.bbd --out data\v50\v50_L_rom

# A/B（60 条）
python -m src.v50.dataset.unseen --out data\v50\v50_L_rom_unseen_ab

# 验证/审计
python -m src.v50.audit.verify --out data\v50\v50_L_rom
python -m src.v50.audit.audit_dataset data\v50\v50_L_rom

# 复杂度 / MLP 探针
python analysis\mlp_probe_v50.py
python analysis\compare_mlp_v41_v50.py
```

字段、闭合、验证与限制的完整说明：

- `docs/14_v50_implementation.md`
- `docs/15_field_dictionary_v50.md`
- `docs/16_v50_data_review.md`

---

**引用：** 若使用本数据，请引用仓库 `YHLIU72/noise-datasates` 的 `dataset-v5.0-L` Release，并保留 `data_origin`/`fidelity` 标签与上述限制说明。仓库尚未指定软件或数据再分发许可。
