# v4.3 数据整理说明

本文件夹由 `organize_v43.py` 从 `frequency_domain_synthetic_microphone_chain_from_v4.2` 自动整理生成，包含按 **训练/验证/测试** 划分的表格化数据、结构参数表、字段与假设说明工作簿。

> ⚠️ 数据性质：frequency_domain_synthetic_microphone_chain。typical manufacturer specifications and chart readings; not calibrated to a serial-numbered microphone, ADC, test room or target HVAC assembly

> 输出范围：simulated rear 1 m measurement point; not a real microphone recording

## 一、文件夹内容

| 文件 | 说明 |
|------|------|
| `README.md` | 本说明文档 |
| `字段与假设说明.xlsx` | 多工作表：数据概览、字段字典、结构参数、生成参数与假设、仪器链、自噪声、ADC/Welch、参考文献、v4.1 基础参数 |
| `结构参数_units_geometry.csv` | 60 台总成的结构与几何参数（每行一台） |
| `conditions_train.csv` | 训练集工况级主表（3360 条） |
| `conditions_validation.csv` | 验证集工况级主表（840 条） |
| `conditions_test.csv` | 测试集工况级主表（840 条） |
| `octave_train.csv` | 训练集倍频程长表 |
| `octave_validation.csv` | 验证集倍频程长表 |
| `octave_test.csv` | 测试集倍频程长表 |

## 二、数据规模

- 总成数：60 台
- 每台工况：84 个（4 送风模式 × 7 转速 × 3 压力水平）
- 记录总数：5040 条
- 数据划分：train=3360，validation=840，test=840

## 三、conditions_*.csv 列说明

| 列名 | 含义 | 单位/取值 |
|------|------|-----------|
| `unit` | 总成编号 (0-59) | - |
| `split` | 数据划分 (train/validation/test) | - |
| `sample_key_unit` | 源 v4.2 记录 key 的总成编号 | - |
| `mode_index` | 送风模式索引 | 0=face,1=face_foot,2=foot,3=defrost |
| `mode_name` | 送风模式名称 | - |
| `speed_index` | 转速档位索引 (0-6) | - |
| `nominal_rpm` | 该档位名义转速 | rpm |
| `pressure_index` | 入口压力水平索引 (0-2) | 0=自由,1=半堵,2=全堵 |
| `pressure_fraction` | 入口压力占风机压头比例 | - |
| `rpm` | 实际转速 (含抖动) | rpm |
| `Pin_Pa` | 入口静压 (表压) | Pa |
| `Q_m3s` | 体积流量 | m^3/s |
| `dp_fan_total_Pa` | 风机总压升 | Pa |
| `dp_core_Pa` | 核心部件压降 | Pa |
| `dp_other_incl_exit_Pa` | 其他含出口压降 | Pa |
| `Pshaft_W` | 轴功率 | W |
| `eta_total` | 总效率 | - |
| `phi` | 流量系数 | - |
| `residual_Pa` | 工作点求解残差 | Pa |
| `dR_dQ_Pa_s_m3` | 系统阻力对流量导数 | Pa·s/m^3 |
| `oaspl_Z_db` | 20–10000 Hz 总声压级 (Z 计权) | dB SPL |
| `oaspl_A_db` | 20–10000 Hz 总声压级 (A 计权) | dB(A) |
| `closure_Z` | Z 计权窄带/总级闭合相对误差 | - |
| `closure_A` | A 计权窄带/总级闭合相对误差 | - |
| `closure_oct_Z` | Z 计权倍频程/总级闭合相对误差 | - |
| `closure_oct_A` | A 计权倍频程/总级闭合相对误差 | - |

## 四、octave_*.csv 列说明（长格式）

每行对应「一条记录 × 一个倍频程中心频率」，共 27 个频带。

| 列名 | 含义 | 单位 |
|------|------|------|
| `unit` | 总成编号 (0-59) | - |
| `split` | 数据划分 | - |
| `mode_name` | 送风模式 | - |
| `nominal_rpm` | 名义转速 | rpm |
| `pressure_index` | 入口压力水平索引 | - |
| `band_center_Hz` | 倍频程/三分之一? 此处为名义中心频率 | Hz |
| `window_Z_dB` | 报告倍频程 (窗口内) Z 计权级 | dB SPL |
| `window_A_dB` | 报告倍频程 (窗口内) A 计权级 | dB(A) |
| `full_Z_dB` | 完整倍频程 Z 计权级 | dB SPL |
| `full_A_dB` | 完整倍频程 A 计权级 | dB(A) |
| `device_window_Z_dB` | 仅 HVAC 设备贡献 (窗口) Z 计权级 | dB SPL |
| `instrument_window_Z_dB` | 仅仪器 (麦克风自噪声+ADC) (窗口) Z 计权级 | dB SPL |
| `device_to_instrument_delta_Z_dB` | 设备级减仪器级 (窗口) Z 计权差 | dB |

## 五、结构参数（结构参数_units_geometry.csv）

| 列名 | 含义 |
|------|------|
| `D_imp_mm` | 叶轮直径 (mm) |
| `B_imp_mm` | 叶轮宽度 (mm) |
| `Z_blade` | 叶片数 |
| `uneven_mod_rad` | 叶片不均匀度调制 (rad) |
| `tongue_gap_over_D` | 蜗舌间隙/叶轮直径 |
| `H_evap_mm` | 蒸发器高度 (mm) |
| `fin_pitch_mm` | 翅片间距 (mm) |

> 另含 `accepted_conditions`、`rejected_conditions` 两列，表示该台生成/被拒的工况数。

## 六、默认参数与关键假设

完整清单见 `字段与假设说明.xlsx` 的工作表。要点：

- **麦克风**：Brüel & Kjær Type 4190, typical response
- **前置放大器**：Brüel & Kjær Type 2669, typical loaded attenuation -0.2 dB
- **有效灵敏度**：0.048861861047790535 V/Pa（标称 50 mV/Pa，加载衰减 -0.2 dB）
- **测量点**：[1.0, 0.0, 0.0] m，0 degree free-field response facing the HVAC assembly
- **ADC**：24 位，采样率 48000.0 Hz，峰值范围 ±5.0 V；ideal uniform quantizer; no analog noise, distortion, clipping or dither
- **Welch 近似**：时长 3.0 s，段长 12000 点（0.25 s），重叠 0.5，有效平均 22.0；frequency-domain approximation; no time waveform, leakage phase or clipping model
- **自噪声基准**：Lin 17.0 dB / A 15.0 dB（20–20000 Hz），approximate visual digitization of handbook Figure 4.16
- **网格**：{"df_Hz": 4, "points": 2496, "range_Hz": [20, 10000], "frequency_cell_widths_Hz": "4 Hz interior; 2 Hz at 20 Hz and 10 kHz integration boundaries", "spectrum_units": {"mic_voltage_v2_nb": "V^2 per frequency cell", "mic_equiv_p2_nb": "Pa^2 per frequency cell before free-field correction", "report_p2_nb": "Pa^2 per frequency cell after free-field correction"}, "level_reference_Pa": 2e-05}
- **随机种子**：seed=20261207，种子流={"record_observation": 530}

## 七、数据来源链

`hvac_v4.py`(v4.1 八声源物理源模型) → `hvac_v42.py`(v4.2 频域合成，加纹理/背景/观测起伏) → `hvac_v43.py`(v4.3 麦克风+前放+ADC+Welch 采集链路)。本表数据为最终 v4.3 采集链路输出。

## 八、注意事项

1. 全部为**频域合成**数据，非实测、非标定到具体样机；绝对声级未与实际总成配对校准。
2. 窄带频谱（2496 点，4 Hz 间隔）体积大，未放入 CSV；原始 `unit_XXX.npz` 中保留全部 22 个字段。
3. `spec_oct_window_*` 为 20 Hz–10 kHz 内可报告倍频程；`spec_oct_full_*` 为完整倍频程。
4. `closure_*` 为能量闭合相对误差，越小越好（本数据量级约 1e-6 或更小）。
5. CSV 使用 UTF-8-BOM 编码，Excel 可直接打开无乱码。
