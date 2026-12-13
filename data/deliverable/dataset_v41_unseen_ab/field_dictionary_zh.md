# HVAC 鼓风机噪声数据集 · 字段说明

本说明用于未见结构验证数据包（HVAC-NEW-A / HVAC-NEW-B），介绍文件构成、字段含义、单位与使用建议。全部记录为 `physics_synthetic`，不是实测、CFD/FEA 或时域录音。

---

## 1. 内容与规模

- **设计**：2 个完整总成（HVAC-NEW-A / HVAC-NEW-B），与原 117 套 BBD 的叶轮参数、基座参数及组合均不重复
  - 输入参数：叶轮外径 `D2_mm`、叶片数 `blade_count`、叶轮内径 `impeller_inner_diameter_mm`、出口宽度 `b2_mm`、出口安装角 `beta2_deg`、蜗舌名义间隙 `tongue_gap_mm`、蒸发器芯厚 `evap_thk_mm`
  - 未在输入中指定的其余结构、电机与材料参数沿用 V4.1 BBD 基准 `FIXED` 值与中心参考电机
- **工况**：每个配置 30 个工况 = 5 组工作模式 × 6 挡位
- **记录数**：2 × 30 = **60 条**
- **评估分组**：`unseen`（两套配置的 60 条记录全部留作未见结构评估，见 `split.json`）
- **频谱**：20–20000 Hz，频率间隔 4 Hz，共 4996 个频率点

---

## 2. 文件清单

| 文件 | 内容 |
|---|---|
| `designs.csv` | 每个配置一行：结构参数、名义电机参数、所属划分 |
| `runs.csv` | 每个工况一行：工况、观测量、声学指标（主要数据表） |
| `runs_reference.csv` | 内部参考/评估值（无测量误差的工作点与各声源分量），用于误差分析、声源分解与审计；**不建议作为模型输入** |
| `design_summary.csv` | 每个配置一行：主工况（吹面/内循环/全冷）6 挡的汇总指标 |
| `freq_Hz.npy` | 频率轴，形状 (4996,) |
| `spectra_measured_dB.npy` | 窄带谱，形状 (60, 4996)，float32；第 i 行对应 `runs.csv` 中 `run_id = i` |
| `split.json` | `unseen` 分组的 `design_id` 与 `run_id` 索引 |

---

## 3. `runs.csv` 字段字典（83 列，含 `split`）

### 3.1 标识与归属
| 字段 | 说明 |
|---|---|
| `run_id` | 记录编号（0..59），对应 `spectra_measured_dB.npy` 行号 |
| `design_id` | 配置编号，格式 `叶轮ID_基座ID`（如 `I14_B10`） |
| `impeller_id` | 叶轮编号（I14–I15） |
| `base_id` | 基座配置编号（B10–B11） |
| `split` | 所属分组：固定为 `unseen` |
| `unit_id` | 样件编号 |
| `session_id`、`lab`、`replicate` | 测试会话、实验室、重复序号 |

### 3.2 工况设定
| 字段 | 说明 |
|---|---|
| `cond_id` | 工况编号（1–30） |
| `cond_group` | 工况组：C1 吹面/内循环/全冷、C2 吹面/外循环/全冷、C3 吹脚/内循环/全冷、C4 除霜/外循环/全热、C5 吹面/内循环/全热 |
| `mode` | 出风模式：VENT / BILEVEL / FOOT / DEF / FOOT_DEF |
| `intake` | 进风：REC（内循环）/ FRE（外循环） |
| `blend_door` | 混合风门位置：0 / 0.5 / 1 |
| `blower_level` | 挡位（1、2、4、5、7、8） |

### 3.3 电气与控制
| 字段 | 单位 | 说明 |
|---|---|---|
| `motor_type` | — | 电机类型（BRUSHED_DC） |
| `V_supply_V` | V | 供电电压 |
| `V_motor_meas_V` | V | 电机端电压（观测） |
| `rpm_set` | r/min | 转速指令（若有） |
| `I_meas_A` | A | 电流（观测） |
| `P_elec_W` | W | 电功率（观测） |

### 3.4 工作点观测量
| 字段 | 单位 | 说明 |
|---|---|---|
| `rpm_meas` | r/min | 转速（观测） |
| `Q_meas_m3h` | m³/h | 风量（观测） |
| `dP_fan_total_meas_Pa` | Pa | 风机全压（观测） |
| `BPF_Hz_from_rpm` | Hz | 叶片通过频率 = 叶片数 × 转速/60 |
| `U2_tip_ms` | m/s | 叶轮外缘线速度 |
| `V_face_evap_ms` | m/s | 蒸发器迎面风速 |
| `V_outlet_main_ms` | m/s | 主出风口风速 |
| `hot_flow_fraction` | — | 暖风支路流量占比 |

### 3.5 环境与测量条件
| 字段 | 单位 | 说明 |
|---|---|---|
| `T_amb_C` | ℃ | 环境温度 |
| `RH_pct` | % | 相对湿度 |
| `p_atm_kPa` | kPa | 大气压 |
| `mic_r_m` | m | 传声器距离 |
| `mic_theta_deg` | ° | 传声器角度 |
| `record_time_s` | s | 记录时长 |
| `n_averages` | — | 平均次数 |

### 3.6 声学指标（标签）
| 字段 | 单位 | 说明 |
|---|---|---|
| `OASPL_dB` | dB | Z 计权总声压级（20–20000 Hz 能量求和） |
| `OASPL_dBA` | dB(A) | A 计权总声压级 |
| `TO_20Hz` … `TO_20000Hz`（31 列） | dB | 1/3 倍频程带声压级，21 个标称中心从 20 Hz 到 20 kHz（Z 计权） |
| `BPF_prominence_dB` | dB | BPF 纯音突出量 = BPF±1.5% 内最大谱线级 − 两侧背景中位数 |
| `BPF_peak_dB` | dB | BPF 邻域局部最大谱线级 |
| `BPF_background_dB` | dB | BPF 邻域背景每频点平均级 |
| `BPF_tone_SPL_dB` | dB | 扣除背景后积分的纯音级（未检出为 NaN） |
| `BPF_tone_detected` | — | 纯音检出标志（True/False） |

> 频谱参考量：`p0 = 2×10⁻⁵ Pa`；`spectra_measured_dB` 为每频点级（dB re 20 µPa/bin，非 PSD）。若需 PSD(dB/Hz)，用 `值 − 10·lg(4)`。

### 3.7 部件压降（模型估算）
| 字段 | 单位 | 说明 |
|---|---|---|
| `dP_inlet_est_Pa`、`dP_filter_est_Pa`、`dP_evap_est_Pa`、`dP_heater_blend_est_Pa`、`dP_case_est_Pa`、`dP_outlet_est_Pa` | Pa | 各部件压降估算 |
| `dP_system_est_Pa` | Pa | 系统总阻力估算 |

### 3.8 元数据
| 字段 | 说明 |
|---|---|
| `qc_flag` | 质量标记（ok / suspect_…） |

---

## 4. `designs.csv` 字段字典

| 分组 | 字段 |
|---|---|
| 标识 | `design_id`、`impeller_id`、`base_id`、`split` |
| 叶轮 / 蜗壳几何 | `D2_mm`、`b2_mm`、`D1_D2`、`beta2_deg`、`blade_count`、`blade_thk_mm`、`blade_chord_ratio`、`blade_chord_mm`、`blade_solidity`、`blade_spacing_irreg`、`bellmouth_ratio`、`tongue_gap_ratio`、`tongue_radius_ratio`、`volute_exp_deg` |
| 换热器 / 壳体 / 风道 | `evap_thk_mm`、`evap_area_cm2`、`evap_fin_pitch_mm`、`evap_fin_thk_mm`、`heater_thk_mm`、`heater_area_cm2`、`filter_area_cm2`、`filter_type`、`case_wall_mm`、`case_rib_factor`、`case_density`、`lining_coverage`、`duct_len_m`、`vent_area_cm2`、`foot_area_cm2`、`def_area_cm2`、`outlet_edge_mm`、`door_blockage` |
| 电机 | `motor_type`、`motor_mount_fn_Hz`、`commutator_segments`、`bldc_slots`、`bldc_poles`、`pwm_freq_Hz`、`motor_cover` |
| 名义电机参数（全局共享） | `rpm_top`、`motor_Ke_nom`、`motor_R20_nom`、`motor_I_limit_A`、`motor_P_limit_W`、`motor_Vloss_V` |
| 目标流量 | `Q_target_max_m3h` |
| 本数据集专用 | `design_label`（HVAC-NEW-A/B）、`impeller_inner_diameter_mm`、`tongue_gap_mm`、`split`（= unseen） |

---

## 5. `runs_reference.csv` 字段字典（37 列，仅用于评估/审计）

| 字段 | 说明 |
|---|---|
| `run_id` | 对应 `runs.csv` 的 `run_id` |
| `true_mode`、`label_error`、`anomaly_type` | 真实模式、标签错误标志、异常类型标记 |
| `Q_true_m3h`、`dP_true_Pa`、`rpm_true` | 参考风量 / 全压 / 转速（无测量误差） |
| `x_flow`、`phi`、`psi`、`eta_fan`、`torque_Nm` | 流量系数、压力系数、风机效率、扭矩 |
| `P_shaft_W`、`P_el_true_W`、`I_true_A`、`V_terminal_true_V`、`eta_motor` | 轴功率、电功率、电流、端电压、电机效率 |
| `W_source_screen_W`、`current_limited`、`power_limited` | 声源功率筛查、限流/限功率标志 |
| `tongue_gap_act`、`imbalance_gmm`、`whistle_on`、`U_mic_jet` | 实际蜗舌间隙、不平衡量、啸叫标志、传声器处射流风速 |
| `LpA_src_fan_broadband`、`LpA_src_fan_tonal`、`LpA_src_motor`、`LpA_src_structure_borne`、`LpA_src_core_duct_flow`、`LpA_src_outlet_edge`、`LpA_src_whistle` | 各声源的 A 计权贡献（dB(A)） |
| `BPF_source_power_W`、`BPF_source_Lw_dB`、`BPF_T_rel_dB`、`wake_correction_dB`、`BPF_tone_expected_SPL_dB`、`Lw_fan_base_dB` | BPF 基频声源功率/声功率级、相对声源级、几何修正量、期望纯音级、宽带基准源级 |

> `runs_reference.csv` 提供无测量误差的参考量与声源分解，便于误差分析、验证与解释；**不建议直接作为预测模型输入**（会造成信息泄漏）。

---

## 6. 使用建议

- **模型输入（特征）**：结构参数（`designs.csv`）+ 工况设定 + 工作点观测量（`rpm_meas`、`Q_meas_m3h`、`dP_fan_total_meas_Pa` 等）。
- **预测标签**：`OASPL_dB`、`OASPL_dBA`、`TO_*`（31 带）、`BPF_prominence_dB` / `BPF_tone_SPL_dB`。
- **不建议作输入**：`runs_reference.csv` 全部字段。
- **划分注意**：同一 `design_id` 的全部工况只属于同一 `split`，禁止跨集合泄漏；做跨配置泛化时按 `design_id` 分组。
- **单位与参考**：声压参考 20 µPa；`spectra_measured_dB` 为每频点级（非 PSD）。
