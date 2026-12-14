# V5.1-S 参数来源与证据等级表

本表由 `python -m src.v51.audit.parameter_sources` 生成。
所有随机先验与闭合常数均来自规范建议值或本仓库闭合假设，**不是厂家图纸公差、不是实测标定值**；除 `reference.py` 附录自检与内部数值测试外，没有外部实测/CFD/FEA 锚点。

证据等级定义：
- `assumption`：未标定的敏感性场景先验/闭合假设；
- `closure`：降阶模型闭合常数（非直接求解）；
- `model_form`：模型形式不确定性说明；
- `unavailable`：需要的实测/高保真锚点当前缺失，未执行。

## 1. 冻结参考源转换系数（A1/M2）

- 参考设计：`I13_B5`；参考工况 `cond_id=6`
- 参考配置：`C1_VENT_REC_COLD`
- `f_calc_hash`：`d2dd3c455c7ba9df`，频率范围 16.0–22500.0 Hz，点数 5622
- 冻结规则：`c_i0 = W_i0 / I_i0`，参考工况只冻结一次；主库/辅助库/A-B 共享同一冻结文件；禁止按工况或按 A/B 重新缩放总源功率。

| 机制 | W_ref (W) | raw_integral | A1/M1 转换系数 scales (W/raw) | M2 独立预算效率 eta | 说明 |
|---|---:|---:|---:|---:|---|
| trailing_edge | 4.21802e-05 | 4.4502e-06 | 9.47827 | n/a (A1 only) | A1 参考标度闭合；未标定绝对幅值 |
| leading_edge | 3.40163e-06 | 0.00354492 | 0.000959579 | n/a (A1 only) | A1 参考标度闭合；连续频域归一化 |
| vortex | 8.84423e-06 | 0.637578 | 1.38716e-05 | 2.08074e-06 | M2 独立可用功率预算 eta*0.5*rho*U_gap^3*A_gap |
| core | 1.02049e-05 | 77.0279 | 1.32483e-07 | 1.38984e-06 | M2 局部蒸发器压降/流量预算 eta*Q*dp_evap |
| motor | 3.40163e-06 | 231.285 | 1.47075e-08 | 4.13233e-08 | M2 电机损耗驱动 eta*P_loss |

`M1` 对所有五个机制使用冻结 `scales`；`M2` 保持 TE/LE 使用 A1，同时将 vortex/core/motor 改为独立局部预算；`core` 使用蒸发器局部压降（不是系统总压降），`motor` 使用电气/换向刷/摩擦损耗（不是输入电功率）。

## 2. 分层随机先验（`prior_registry.json`）

registry_version：`V51-PRIOR-1.0`；说明：Initial V5.1-S sensitivity priors. Unless evidence_level says otherwise these are modelling assumptions taken from the initial ranges in the V5.1-S specification section 8.1; they are NOT manufacturer tolerances or calibrated measurement statistics. All sigma values can be scaled by a scenario factor (0 = all_sigma_zero control).

| prior_id | 层级组 | 单位 | 分布 | 均值/中位数 | sigma | 下限 | 上限 | 证据等级 | 依据 | 随机键 |
|---|---|---|---|---:|---:|---:|---:|---|---|---|
| platform.E_rel | platform | relative | lognormal_rel | 1 | 0.05 | 0.8 | 1.25 | assumption | spec 8.1 initial range 3-8%; handbook nominal E | platform_id |
| platform.R20_rel | platform | relative | lognormal_rel | 1 | 0.02 | 0.92 | 1.08 | assumption | spec 8.1 initial range 1-3%; same physical motor across all runs | motor_id |
| impeller.beta2_deg | impeller_unit | deg | normal | 0 | 0.5 | -2 | 2 | assumption | spec 8.1 initial range 0.3-0.8 deg; uniform exit-angle bias | impeller_unit_id |
| impeller.blade_thk_mm | impeller_unit | mm | normal | 0 | 0.05 | -0.2 | 0.2 | assumption | spec 8.1 initial range 0.02-0.08 mm; thickness bias | impeller_unit_id |
| impeller.b2_mm | impeller_unit | mm | normal | 0 | 0.12 | -0.5 | 0.5 | assumption | spec 8.1 initial range 0.05-0.20 mm; blade height bias | impeller_unit_id |
| blade.beta_local_deg | blade | deg | normal | 0 | 0.15 | -0.6 | 0.6 | assumption | spec 8.1 'to be measured; small perturbation vs zero control'; smooth 60% + independent 40% | impeller_unit_id+blade_index |
| blade.pos_local_deg | blade | deg | normal | 0 | 0.04 | -0.16 | 0.16 | assumption | spec 8.1 local circumferential position deviation; zero-mean over Z blades | impeller_unit_id+blade_index |
| blade.thk_local_mm | blade | mm | normal | 0 | 0.02 | -0.08 | 0.08 | assumption | spec 8.1 local thickness deviation; smooth 60% + independent 40% | impeller_unit_id+blade_index |
| impeller.imbalance_gmm_median | impeller_unit | g*mm | lognormal | 0.4 | 0.5 | 0.05 | 3 | assumption | V5 original scale 0.4 g*mm median; rotor balance grade to be measured | impeller_unit_id |
| volute.gap_part_mm | volute_unit | mm | normal | 0 | 0.15 | -0.5 | 0.5 | assumption | spec 8.1 initial range 0.10-0.25 mm; tongue/volute part tolerance | volute_unit_id |
| assembly.gap_mm | assembly | mm | normal | 0 | 0.1 | -0.35 | 0.35 | assumption | spec 8.1 assembly offset separate from part tolerance | assembly_id |
| core.permeability_rel | core_unit | relative | lognormal_rel | 1 | 0.05 | 0.8 | 1.25 | assumption | spec 8.1 initial range 3-10% relative; updates steady resistance and acoustic resistance | core_unit_id |
| case.wall_mm | case_unit | mm | normal | 0 | 0.08 | -0.3 | 0.3 | assumption | spec 8.1 initial range 0.05-0.15 mm | case_unit_id |
| case.damping_rel | case_unit | relative | lognormal_rel | 1 | 0.15 | 0.7 | 1.45 | assumption | spec 8.1 initial range 10-25% relative | case_unit_id |
| assembly.mount_stiffness_rel | assembly | relative | lognormal_rel | 1 | 0.1 | 0.75 | 1.35 | assumption | spec 8.1 initial range 5-15% relative; equivalent boundary stiffness scaling | assembly_id |
| assembly.p_2x | assembly | probability | bernoulli | 0.35 | 0 | 0 | 1 | assumption | spec 5.1: 2X not guaranteed on every unit | assembly_id |
| assembly.f2x_ratio | assembly | relative | lognormal_rel | 0.35 | 0.25 | 0.05 | 1 | assumption | 2X excitation relative to 1X when present | assembly_id |
| session.T_amb_C | test_session | degC | normal | 23 | 1 | 18 | 28 | assumption | spec 8.1 initial range 0.5-2 C; session-constant | session_id |
| session.mic_gain_bias_dB | test_session | dB | normal | 0 | 0.15 | -0.5 | 0.5 | assumption | fixed LabA calibration bias; session-constant | session_id |
| session.mic_pos_m | test_session | m | normal | 0 | 0.005 | -0.02 | 0.02 | assumption | microphone position repeatability; session-constant | session_id |
| session.flow_bias_rel | test_session | relative | normal | 0 | 0.006 | -0.02 | 0.02 | assumption | V5 sensitivity scale; session flow bias | session_id |
| session.dp_bias_rel | test_session | relative | normal | 0 | 0.01 | -0.03 | 0.03 | assumption | V5 sensitivity scale; session dP bias | session_id |
| run.voltage_jitter_V | run | V | normal | 0 | 0.05 | -0.1 | 0.1 | assumption | spec 8.1 initial range 0.02-0.10 V; sampled per condition | run_key |
| run.rpm_sd_frac | run | relative | fixed_sigma | 0 | 0.0015 | 0 | 0.006 | assumption | spec 5.2 OU speed residual proxy; default 0 in strict mode; sensitivity scenario S1 uses this value | scenario |
| run.rpm_tau_s | run | s | fixed | 0.3 | 0 | 0.1 | 1 | assumption | spec 5.2 OU correlation time; sensitivity scenario S1 | scenario |
| sensor.rpm_rel_sigma | sensor | relative | normal | 0 | 0.0012 | -0.004 | 0.004 | assumption | tachometer observation model; quantize 1 rpm | run_key |
| sensor.Q_rel_sigma | sensor | relative | normal | 0 | 0.012 | -0.04 | 0.04 | assumption | flow observation repeatability; quantize 0.1 m3/h | run_key |
| sensor.dP_rel_sigma | sensor | relative | normal | 0 | 0.01 | -0.03 | 0.03 | assumption | pressure sensor repeatability plus 1 Pa floor | run_key |
| sensor.I_rel_sigma | sensor | relative | normal | 0 | 0.005 | -0.02 | 0.02 | assumption | current sensor repeatability plus 0.05 A floor | run_key |
| sensor.V_sigma_V | sensor | V | normal | 0 | 0.01 | -0.03 | 0.03 | assumption | terminal voltage measurement repeatability | run_key |
| sensor.P_rel_sigma | sensor | relative | normal | 0 | 0.006 | -0.02 | 0.02 | assumption | electrical power observation repeatability | run_key |

层级键控规则：所有随机变量使用 `rng_for(seed, *keys)` / `key_rng`，不使用 Python 内置 `hash()`；部件按 `(part_design_id, unit_index)` 跨组合共享；装配/会话/运行键互不混淆。`scenario=all_sigma_zero` 将所有先验 sigma 置零作为对照；`sensitivity_rpm` 启用文档假设的 OU 转速残差（0.15% 标准差，tau=0.3 s），默认严格模式 `rpm_sd_frac=0`。

## 3. 平台、气动、电机与声源闭合参数

| 参数组 | 参数 | 数值 | 单位 | 证据等级/来源 |
|---|---|---:|---|---|
| 平台 | 参考 impeller b2 | 65.000 | mm | 中心设计 I13_B5 nominal |
| 平台 | 蜗壳宽度 b_v | 84.500 | mm | 1.30×65 mm 固定平台假设 |
| 平台 | 腔体 Lx×Ly×Lz | 0.4000×0.3130×0.2600 | m | 中心蜗壳外廓推导的平台固定包络 |
| 平台 | 板 a×b | 0.2782×0.2087 | m | 平台固定板尺寸 |
| 平台 | 最小轴向间隙 | 4.0 | mm | 可制造性假设；70 mm 叶轮间隙 14.5 mm |
| 平台 | 最大允许 b2 | 80.5 | mm | 由固定 b_v 与最小间隙导出 |
| 平台 | 平台哈希 | PLAT-V51-BV84.5-L0.400x0.313x0.260 | — | 平台几何冻结标识 |
| 气动闭合 | disk_coeff | 0.05 | — | 精简平均线闭合，未用 CFD 标定 |
| 气动闭合 | eta_diffuser | 0.9 | — | 精简平均线闭合，未用 CFD 标定 |
| 气动闭合 | eta_w0 | 0.59 | — | 精简平均线闭合，未用 CFD 标定 |
| 气动闭合 | f_blade | 0.008 | — | 精简平均线闭合，未用 CFD 标定 |
| 气动闭合 | k_block | 0.6 | — | 精简平均线闭合，未用 CFD 标定 |
| 气动闭合 | k_diff | 0.2 | — | 精简平均线闭合，未用 CFD 标定 |
| 气动闭合 | k_flow | 0.1 | — | 精简平均线闭合，未用 CFD 标定 |
| 气动闭合 | k_inc | 0.1 | — | 精简平均线闭合，未用 CFD 标定 |
| 气动闭合 | system_scale | 1.76 | — | 精简平均线闭合，未用 CFD 标定 |
| 气动闭合 | zeta_misc | 0.03 | — | 精简平均线闭合，未用 CFD 标定 |
| 气动闭合 | zeta_volute | 0.45 | — | 精简平均线闭合，未用 CFD 标定 |
| 电机 | C_th | 120 | 见平台 SI 定义 | 名义电机文件（非实测） |
| 电机 | I_limit | 17.8087 | 见平台 SI 定义 | 名义电机文件（非实测） |
| 电机 | J | 0.002 | 见平台 SI 定义 | 名义电机文件（非实测） |
| 电机 | Ke | 0.023015 | 见平台 SI 定义 | 名义电机文件（非实测） |
| 电机 | Kt | 0.023015 | 见平台 SI 定义 | 名义电机文件（非实测） |
| 电机 | L_a | 0.0011 | 见平台 SI 定义 | 名义电机文件（非实测） |
| 电机 | P_limit | 231.513 | 见平台 SI 定义 | 名义电机文件（非实测） |
| 电机 | R20 | 0.209464 | 见平台 SI 定义 | 名义电机文件（非实测） |
| 电机 | R_th0 | 0.9 | 见平台 SI 定义 | 名义电机文件（非实测） |
| 电机 | T_fric0 | 0.006 | 见平台 SI 定义 | 名义电机文件（非实测） |
| 电机 | V_brush | 0.998809 | 见平台 SI 定义 | 名义电机文件（非实测） |
| 电机 | alpha_cu | 0.00393 | 见平台 SI 定义 | 名义电机文件（非实测） |
| 电机 | k_fric | 1e-05 | 见平台 SI 定义 | 名义电机文件（非实测） |
| 电机 | rpm_limit | 5500 | 见平台 SI 定义 | 名义电机文件（非实测） |
| 声源闭合 | C_LE | 0.02 | 见实现 | 闭合参数/假设（A1或原始闭合） |
| 声源闭合 | C_TE | 0.05 | 见实现 | 闭合参数/假设（A1或原始闭合） |
| 声源闭合 | C_VS | 0.15 | 见实现 | 闭合参数/假设（A1或原始闭合） |
| 声源闭合 | C_core | 2e-06 | 见实现 | 闭合参数/假设（A1或原始闭合） |
| 声源闭合 | C_motor | 1e-08 | 见实现 | 闭合参数/假设（A1或原始闭合） |
| 声源闭合 | C_tongue | 2 | 见实现 | 闭合参数/假设（A1或原始闭合） |
| 声源闭合 | eta_bb | 5e-07 | 见实现 | 闭合参数/假设（A1或原始闭合） |
| 声源闭合 | eta_motor_tone | 2e-09 | 见实现 | 闭合参数/假设（A1或原始闭合） |
| 声源闭合 | tone_rel_width | 0.0015 | 见实现 | 闭合参数/假设（A1或原始闭合） |

## 4. 声学传递、结构、CSD 与测量参数

| 模块 | 参数 | 数值/说明 | 证据等级 |
|---|---|---|---|
| 腔体模态 | 矩形刚壁模态数（≤6 kHz） | 882 个（平台包络） | closure |
| 腔体模态 | modal zeta / zero-mode zeta0 | 0.08 / 0.20 | assumption (damping) |
| 腔体模态 | 模态窗/扩散交叉 f_diff | 5000 Hz 平滑过渡（f_window 固定） | assumption/closure |
| 腔体模态 | 模态截断 mode_c_max_hz | 6000 Hz（制造前收敛检查 6000 vs 8000 <0.1 dB） | closure |
| 声学网络 | 芯体实际面积/厚度 | 使用实际面积、完整厚度与并联暖风/旁通支路 | closure |
| 结构 | 板模态 | 8×8=64 个固定平台模态；非均匀压力投影；Rayleigh 积分 | closure |
| 结构 | 板阻尼 zeta0 | 0.03 × damping_rel | assumption |
| 结构 | 材料 | case_PP_T20（E/rho/nu 见 rayleigh.py） | assumption/closure |
| CSD | Corcos alpha_x, alpha_z | 0.10, 0.70 | assumption |
| CSD | 对流速度 Uc | 0.8·w2 | closure |
| CSD | TE 面片 | nx=8, nz=4（32 面片），3 阶 Gauss 胞平均 | closure |
| CSD | 面片数收敛 | 4×2 / 8×4 / 12×6 积分功率差 <0.1 dB；谱形平均差约 0.4 dB | closure check |
| 单位/辐射 | 远场活塞指向性 | 精确 baffled piston RMS 公式；`power_transfer=|H|²/Re(Z_cav)` | closure |
| 测量 | 采样率/时长/分辨率 | 51200 Hz / 20 s / df=4 Hz | closure (virtual) |
| Welch | 窗/段长/重叠/平均段数 | Hann / 12800 / 50% / 159 段 | closure (virtual) |
| 测量 | 虚拟仪器 | LabA 固定增益、背景 13 dB(A)、自噪声 14.5 dB(A) | virtual instrument assumption |
| 传感器 | 观测误差/量化 | 见 `prior_registry.json` sensor.* 条目；未标定假设 | assumption |
| 运行日志 | 主库/辅助库/A-B 实际命令 | 保存于各目录 `run.log`/`run_config.json` 与 `logs/` | traceability |
| ML 探针 | 频带/阈值 | 20–10 kHz, df=4 Hz, prominence=3 dB, distance=3, width=1 | diagnostic protocol |

## 5. 外部锚点与未完成项

- 实测/CFD/FEA 外部锚点：**未获取、未执行**（`M6` 阻塞）。
- 直接求解/插值保真度等级 2/3：本版本未设置，仅保留词表。
- 10 kHz 以上：谱值存在但标记 `unresolved=0`，不作为高保真评分。
- 制造公差/装配/会话先验：均为敏感性假设，不是厂家公差。
- 腔体阻尼、板模态、Corcos 参数、TE/LE 绝对幅值：闭合假设。
- A/B：同族未见设计插值，不是独立平台验证。

