# HVAC V5.0-L 数据集 · 字段说明

本说明随 `data/v50/v50_L_rom/` 与 `data/v50/v50_L_rom_unseen_ab/` 一同交付。**数据为 V5-L 降阶物理合成，不是实测、不是 CFD/FEA、不是录音。**

## 1. 数据性质与规模

- `data_origin = physics_hybrid_synthetic`
- `fidelity = L_rom`
- `solver_status = reduced_order_closure`
- 主数据：117 配置 × 30 工况 = **3510 条**
- 未见结构：HVAC-NEW-A/B 各 30 工况 = **60 条**，同一名义电机
- 频率：20–20000 Hz，df = 4 Hz，**4996 点**
- 划分：原基座留组 train 2340 / val 390 / test 780；另附留叶轮、留工况组、联合留组（`split.json`）

> 绝对声级由单次标定的闭合参数决定（`eta_w0`、`system_scale`、`C_tongue`、`eta_bb`），未与具体样机标定。不得表述为实测或高保真 CFD/FEA。

## 2. 文件清单

| 文件 | 内容 |
|---|---|
| `designs.csv` | 每个配置一行：冻结 DOE、实际叶型/蜗壳几何、材料/电机/CAD ID |
| `runs.csv` | 每个工况一行：工况、工作点、声学标签（主要数据表） |
| `runs_reference.csv` | 无测量误差工作点、部件压降、尾迹、声源功率、纯音参考；**仅审计，不作模型输入** |
| `design_summary.csv` | 每个配置 C1 主工况 6 挡汇总 |
| `freq_Hz.npy` | 频率轴 (4996,) |
| `spectra_measured_dB.npy` | (3510, 4996) float32；虚拟仪器输出，dB re 20 µPa/bin；第 i 行对应 `run_id=i` |
| `spectra_virtual_instrument_dB.npy` | 同一数组的无歧义别名 |
| `spectra_physical_Pa2.npy` | (3510, 4996) float32；虚拟仪器前的理想观测点逐频点均方声压 |
| `spectra_fidelity_mask.npy` | (3510, 4996) uint8；1=closure（≤10 kHz），0=unresolved（>10 kHz） |
| `sources.h5` | 逐算例声源总功率、粗频轴 |
| `operators.h5` | 传递算子复现说明 |
| `geometry.h5` | 117 套叶型中弧线/上下表面/厚度 |
| `case_manifest.jsonl` | 每条记录的输入哈希、版本、模块保真度、验证状态 |
| `split.json` | 基座留组、留叶轮、留工况组、联合留组、unseen |
| `uncertainty.csv` | 各模块标准不确定度假设 |
| `metadata.json` | 来源、闭合、限制、版本、声明 |

## 3. `runs.csv` 字段（128 列）

### 3.1 标识与划分

| 字段 | 说明 |
|---|---|
| `run_id` | 0..3509（主数据），对应谱矩阵行号 |
| `design_id` | 配置编号，`叶轮ID_基座ID`（如 `I13_B5`） |
| `impeller_id` | I01–I13（A/B 为 I-NEW-A/B） |
| `base_id` | B1–B9（A/B 为 B-NEW-A/B） |
| `split` | train / val / test / unseen |
| `unit_id`、`session_id`、`lab`、`replicate` | 样件、虚拟会话、固定 LabA、重复序号 |
| `cond_version` | 工况表版本（`COND-V41-30`，与 V4.1 对齐） |

### 3.2 工况

| 字段 | 说明 |
|---|---|
| `cond_id` | 1–30 |
| `cond_group` | C1 吹面/内循环/全冷；C2 吹面/外循环/全冷；C3 吹脚/内循环/全冷；C4 除霜/外循环/全热；C5 吹面/内循环/全热 |
| `mode` | VENT / FOOT / DEF |
| `intake` | REC（内循环）/ FRE（外循环） |
| `blend_door` | 0（全冷）/ 1（全热） |
| `blower_level` | 1、2、4、5、7、8 |
| `V_supply_V` | 供电电压（4–13.5 V 八等距挡取六挡） |

### 3.3 电气与工作点

| 字段 | 单位 | 说明 |
|---|---|---|
| `motor_type` | — | BRUSHED_DC |
| `V_motor_meas_V` | V | 电机端电压（模型工作点） |
| `rpm_set` | r/min | 指令转速；本数据为 NaN（电压控制） |
| `I_meas_A` | A | 电流 |
| `P_elec_W` | W | 电功率 |
| `rpm_meas` | r/min | 转速 |
| `Q_meas_m3h` | m³/h | 风量 |
| `dP_fan_total_meas_Pa` | Pa | 风机全压 |
| `dP_fan_static_Pa` | Pa | 风机静压（= 系统压降，稳定交点） |
| `BPF_Hz_from_rpm` | Hz | 叶片通过频率 = 叶片数 × rpm/60 |
| `U2_tip_ms` | m/s | 叶轮外缘线速度 |
| `V_face_evap_ms` | m/s | 蒸发器迎面风速 |
| `V_outlet_main_ms` | m/s | 主出风口风速 |
| `hot_flow_fraction` | — | 暖风支路流量占比（冷工况 0，全热≈1） |

### 3.4 环境与虚拟测量

| 字段 | 单位 | 说明 |
|---|---|---|
| `T_amb_C` | ℃ | 23.0（名义） |
| `RH_pct` | % | 45.0（名义） |
| `p_atm_kPa` | kPa | 101.3（名义） |
| `mic_r_m` | m | 0.5 |
| `mic_theta_deg` | ° | 30 |
| `record_time_s` | s | 20.0（虚拟等效记录时长） |
| `n_averages` | — | 159（虚拟等效平均次数；不是实际 Welch 段数） |

### 3.5 声学标签

| 字段 | 单位 | 说明 |
|---|---|---|
| `OASPL_dB` | dB | Z 计权总级，20–20000 Hz 能量求和 |
| `OASPL_dBA` | dB(A) | A 计权总级 |
| `TO_full_20Hz` … `TO_full_20000Hz`（31 列） | dB | 用内部 16–22.5 kHz 频轴计算的完整 31 个 1/3 倍频程；20 Hz/20 kHz 边缘带完整 |
| `TO_20Hz` … `TO_20000Hz`（31 列） | dB | 用 20–20 kHz 输出谱计算的 31 带；20 Hz/20 kHz 边缘带为截断值 |
| `BPF_prominence_dB` | dB | BPF±1.5% 内最大谱线级 − 两侧背景中位数 |
| `BPF_peak_dB` | dB | BPF 邻域局部最大谱线级 |
| `BPF_background_dB` | dB | BPF 邻域背景每频点平均级 |
| `BPF_tone_SPL_dB` | dB | 扣背景后积分纯音级；未检出 NaN |
| `BPF_tone_detected` | — | 启发式检出标志；不是 DIN/ECMA 标准判据 |

> 参考声压 `p0=20 µPa`。`spectra_measured_dB` 为每频点级（非 PSD）；PSD(dB/Hz) = 值 − 10·lg(4)。`TO_*` 与 `TO_full_*` 在非边缘带一致；字段字典明确区分，避免 V4.1 的“31 列/21 中心”歧义。
>
> **高频注意**：`spectra_fidelity_mask.npy` 在 >10 kHz 全为 `0 = unresolved`。`TO_full_20000Hz` 由内部 16–22.5 kHz 频轴计算，因此包含未解析闭合内容；它不是已解析 LES/实测的 20 kHz 频带。使用高频标签时必须结合掩码与 `metadata.json` 的 `high_frequency_note`。

### 3.6 部件压降

`dP_inlet_est_Pa`、`dP_filter_est_Pa`、`dP_evap_est_Pa`、`dP_heater_blend_est_Pa`、`dP_case_est_Pa`、`dP_outlet_est_Pa`、`dP_system_est_Pa`（Pa）。`dP_system_est_Pa` 与 `dP_fan_static_Pa` 在稳定工作点相等（审计残差 <0.1 Pa）。

### 3.7 来源与保真度

| 字段 | 说明 |
|---|---|
| `data_origin` | `physics_hybrid_synthetic` |
| `fidelity` | `L_rom` |
| `solver_status` | `reduced_order_closure` |
| `uncertainty_id` | `U-V5L-001`（见 `uncertainty.csv`） |
| `aero_fidelity` | `1D_meanline_closure` |
| `tone_fidelity` | `wake_transport_sears_closure` |
| `broadband_fidelity` | `semiempirical_power_closure` |
| `transfer_fidelity` | `tmm_multimode_rom` |
| `structure_fidelity` | `modal_plate_rom` |
| `motor_fidelity` | `lumped_dynamic_thermal_rom` |
| `measurement_fidelity` | `virtual_instrument` |
| `geometry_hash`、`motor_id`、`cond_version` | 追溯 ID |
| `qc_flag` | `ok_rom` |

## 4. `designs.csv` 字段（78 列）

| 分组 | 字段 |
|---|---|
| 标识 | `design_id`、`impeller_id`、`base_id`、`split` |
| 零部件 ID | `impeller_part_id`、`volute_part_id`、`core_stack_part_id`、`case_part_id` |
| 冻结 DOE | `D2_mm`、`b2_mm`、`D1_D2`、`beta2_deg`、`blade_count`、`blade_thk_mm`、`tongue_gap_ratio`、`evap_thk_mm` |
| 实际叶型 | `blade_beta1_deg`、`blade_wrap_deg`、`blade_chord_mm`、`blade_chord_ratio`、`blade_solidity`、`passage_min_mm`、`inlet_blockage`、`outlet_blockage`、`A1_m2`、`A2_m2`、`geometry_ok`、`geometry_note` |
| 蜗壳/腔体 | `volute_A_out_m2`、`volute_r_outer_max_m`、`volute_volume_m3`、`volute_length_m`、`case_volume_m3`、`case_cavity_Lx_m`、`case_cavity_Ly_m`、`case_cavity_Lz_m`、`plate_f11_Hz` |
| 换热器/壳体/风道 | `evap_area_cm2`、`evap_fin_pitch_mm`、`evap_fin_thk_mm`、`heater_thk_mm`、`heater_area_cm2`、`filter_area_cm2`、`filter_type`、`case_wall_mm`、`case_rib_factor`、`case_density`、`lining_coverage`、`duct_len_m`、`vent_area_cm2`、`foot_area_cm2`、`def_area_cm2`、`outlet_edge_mm`、`door_blockage`、`bellmouth_ratio`、`tongue_radius_ratio`、`volute_exp_deg` |
| 电机 | `motor_type`、`motor_mount_fn_Hz`、`commutator_segments`、`bldc_slots`、`bldc_poles`、`pwm_freq_Hz`、`motor_cover`、`rpm_top`、`motor_Ke_nom`、`motor_R20_nom`、`motor_I_limit_A`、`motor_P_limit_W`、`motor_Vloss_V`、`motor_id` |
| 目标流量/版本 | `Q_target_max_m3h`、`material_version`、`cond_version`、`cad_hash`、`geometry_hash` |

## 5. `runs_reference.csv` 字段（51 列，仅审计）

| 字段 | 说明 |
|---|---|
| `run_id`、`design_id`、`cond_id`、`true_mode`、`true_intake` | 关联 |
| `Q_true_m3h`、`dP_true_Pa`、`dP_fan_total_true_Pa`、`rpm_true` | 无测量误差工作点 |
| `phi`、`psi`、`eta_fan`、`torque_Nm`、`P_shaft_W`、`P_el_true_W`、`I_true_A`、`V_terminal_true_V`、`eta_motor`、`T_winding_C` | 气动/电机/热参考 |
| `hot_fraction`、`current_limited`、`power_limited` | 支路与限值标志 |
| `dp_inlet_true_Pa` … `dp_outlet_true_Pa` | 部件压降参考 |
| `W_source_screen_W`、`W_source_over_shaft` | 声源功率筛查与声学效率 |
| `wake_du_ms`、`wake_w_m`、`wake_delta_m`、`wake_pitch_m` | 尾迹状态 |
| `tone_BPF1_q`、`BPF1_SPL_dB` … `BPF6_SPL_dB` | 蜗舌体积速度与纯音参考 |
| `source_trailing_edge_W`、`source_leading_edge_W`、`source_vortex_W`、`source_core_W`、`source_motor_W` | 宽频源功率 |
| `OASPL_clean_dB`、`OASPL_clean_dBA` | 虚拟仪器前理想谱的总级 |
| `fidelity`、`solver_status` | 来源 |

> `runs_reference.csv` 含真值与声源分解，**不建议作为预测模型输入**（信息泄漏）。

## 6. 划分与泄漏防控

`split.json` 包含：

- `designs` / `run_ids`：原 V4.1 基座留组（train B1/B2/B5/B6/B7/B9；val B4；test B3/B8）。
- `leave_impeller_out`：13 折，每折留出一个叶轮 ID。
- `leave_condition_group_out`：5 折，每折留出一个 C 组。
- `joint_leave_group`：留出 `(叶轮, 基座)` 组合。
- `unseen`：HVAC-NEW-A/B 的 `design_id`/`run_id`。
- `anchor_ids = []`：本版本没有直接求解锚点，因此不存在锚点级泄漏；但所有记录共享同一降阶闭合，不能视为独立高保真试验。

## 7. 使用建议

- **输入特征**：`designs.csv` 的结构参数 + 工况设定 + 工作点观测量（`rpm_meas`、`Q_meas_m3h`、`dP_fan_static_Pa`、`I_meas_A` 等）。
- **预测标签**：`OASPL_dB`、`OASPL_dBA`、`TO_*`（31 带）、`BPF_prominence_dB`/`BPF_tone_SPL_dB`。
- **不要作为输入**：`runs_reference.csv` 的全部字段、`spectra_physical_Pa2.npy`（若目标是从观测谱预测，物理谱是泄漏）。
- **高频率**：>10 kHz 的谱点存在，但 `spectra_fidelity_mask=0`（unresolved）；训练/评估时应按掩码加权或截断，不得把该频带当作已解析 LES 结果。
- **划分**：同一 `design_id` 的全部工况只属于同一 split；跨配置泛化按 `design_id` 分组。A/B 不参与任何拟合/调参。
