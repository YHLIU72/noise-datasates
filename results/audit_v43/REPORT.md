# HVAC 数据库研究适用性审查

输入：`v4_3_reference_full`

诊断计数：BLOCK=0；WARN=4；INFO=0。
BLOCK 表示不能直接按当前方案开展完整研究；WARN 为需人工核实的问题；INFO 为记录。
本程序不能认证数据是否来自实际麦克风测量，也不能证明创新性、预测精度或声源因果关系。

**结论：未发现已实施硬检查的阻断项；研究适用性仍须结合后面的证据判断。**

## 数据来源与口径

输入清单已原样保存为 manifest_snapshot.json。原字段说明明确为合成库；如果新数据为实测，需另有原始记录、仪器校准、采样/窗函数、测点及样机记录。程序仅检验数组及其关系，不能以谱形或闭合误差认证来源。

## 频率轴与积分假设

按字段说明固定使用 20–10000 Hz、4 Hz 间隔，首末格宽2 Hz。主谱字段为 Pa²/频率格，不再乘4 Hz。仅对已识别的清单频轴键自动检查；其他键或采集参数需人工核对。A计权按格中心近似计算。27个频带假设采用精确中心频率1000×10^(k/10)，k=-16…10（标称25 Hz至10 kHz），边界频带截断，不与full字段直接比较。若实测采用其他中心频率或滤波器，应调整计算定义。

## 异常值筛查

10b_outlier_screen.csv 是按相同模式/转速档/压力档跨总成的MAD筛查（|robust z|>4），不是删值规则。几何差异本身可能产生合法异常值；MAD=0的组不做该项筛查。

## 数据库完整性与结构样本

有效工况 5040 / 5040，有效总成 ID 60，精确不同七维几何向量 60。这些是数据层级计数，不等同于独立实测样机数。全库图表仅用于质量审计，不用于选择模型。

## 数据划分与泛化条件

训练 40 台、验证 10 台、测试 10 台。仅训练/验证数据参与后续探索；最终测试谱不参与模型、峰族、坐标或超参数选择。几何距离为训练集标准化欧氏距离，并不是可靠性保证。若多个样机属于同一平台，应另做平台级留出。

## 模型二：阶次先验与轨迹监督

一倍叶频：可评估 2880 条，检测 1 条，命中率 0.0%（分母为非重叠、窗口内且背景格足够的记录）。 共获得 208 对相邻转速档且两端均检测到峰的轨迹记录。窗口半宽 max(8 Hz, 阶次×转速误差/60)，默认转速误差 2.0 r/min，局部峰显著性阈值 6.0 dB；重叠、频带外与背景不足样本不作峰值检测。候选窗口内找峰存在选择偏差，命中率只是先验筛查，不能证明独立声源或真实轨迹；应结合瀑布图人工确认。

## 候选流动尺度

用21格中值滤波提取近似连续谱（不是声源分离），以组内尺度中位数为参考，采用累计线性谱量插值进行保积分重分箱；比较公共参考频段内128个对数频带的平均成对JS散度。正差值表示变换后更接近。原/变换频段保留能量分别记录，频带内容会随坐标变化，比较仅为筛查。UQ/g、UQ/D为代理尺度；BPF、fr为对照。同一总成内g与D固定，归一化后的UQ/g与UQ/D完全等价；BPF与fr同理。此项组内筛查不能区分这些尺度的几何作用，跨结构几何缩放需进一步验证。若跨训练总成结果不稳定，不应强行保留流动尺度分支；后续须用验证集及独立物理依据确认。

## 幅值物理先验

沿同一总成、模式和压力档的观测路径，拟合 OA_Z=b+10m log10(U)，记录有效指数、R²和残差。它同时含有流量、传播及其他状态的影响，不能解释为纯气动声源指数或强制全工况单调。

## 模型一：低维谱形与基础回归

训练集拟合谱形PCA，验证集对比8–128维（实际rank见表）。oracle使用验证样本真实PCA系数和总Z级，仅检验表示重构能力，不能当作预测性能或严格误差下限；Ridge仅由输入预测系数与总级，是低成本跨总成基线。当前验证集按总成平均NB MAE选择rank=128，MAE=2.222 dB；未训练所提网络。

## 少样本校准基础

使用验证总成模拟新样机，固定12个候选支持工况（基于转速档、压力档、模式的maximin覆盖），其余固定查询集，所有K共用查询集。仅以K个支持谱计算总Z级平均偏差，做统一全谱倍率校准；这是简单工程基线，不是拟提出的FSCA。最终测试总成不参与本次筛选。

## 问题列表

- [WARN] provenance_marker: Manifest contains a synthetic/simulation marker; verify source records and do not report as measured without evidence
- [WARN] orphan_npz: ['axes.npz', 'background_input_v42.npz'] (total 2)
- [WARN] label_mismatch: spec_nb_A_db: max abs difference 1.254 dB, screening tolerance 0.1; verify bin/window/weighting/floor conventions before training
- [WARN] label_mismatch: spec_oct_window_A_db: max abs difference 0.537 dB, screening tolerance 0.5; verify bin/window/weighting/floor conventions before training

## 输出文件

- [00_issues.csv](00_issues.csv)
- [01_array_inventory.csv](01_array_inventory.csv)
- [02_acoustic_consistency.csv](02_acoustic_consistency.csv)
- [03_duplicate_rows.csv](03_duplicate_rows.csv)
- [04_samples.csv](04_samples.csv)
- [05_units.csv](05_units.csv)
- [06_coverage.csv](06_coverage.csv)
- [07_feature_summary.csv](07_feature_summary.csv)
- [08_geometry_summary.csv](08_geometry_summary.csv)
- [09_geometry_correlations.csv](09_geometry_correlations.csv)
- [10_operating_correlations.csv](10_operating_correlations.csv)
- [10b_outlier_screen.csv](10b_outlier_screen.csv)
- [11_efficiency_check.csv](11_efficiency_check.csv)
- [12_split_assignments.csv](12_split_assignments.csv)
- [13_split_counts.csv](13_split_counts.csv)
- [14_geometry_coverage.csv](14_geometry_coverage.csv)
- [15_geometry_distance.csv](15_geometry_distance.csv)
- [16_blade_split.csv](16_blade_split.csv)
- [17_peak_records.csv](17_peak_records.csv)
- [18_peak_summary.csv](18_peak_summary.csv)
- [19_peak_trajectories.csv](19_peak_trajectories.csv)
- [20_coordinate_groups.csv](20_coordinate_groups.csv)
- [21_coordinate_by_unit.csv](21_coordinate_by_unit.csv)
- [22_coordinate_summary.csv](22_coordinate_summary.csv)
- [23_pca_baseline.csv](23_pca_baseline.csv)
- [24_pca_by_unit.csv](24_pca_by_unit.csv)
- [25_joint_split_feasibility.csv](25_joint_split_feasibility.csv)
- [26_calibration_plan.csv](26_calibration_plan.csv)
- [27_calibration_baseline.csv](27_calibration_baseline.csv)
- [28_speed_scaling.csv](28_speed_scaling.csv)

## 图表

![01_blade_count](figures/01_blade_count.png)
![02_OA_by_speed](figures/02_OA_by_speed.png)
![03_spectrum_envelope](figures/03_spectrum_envelope.png)
![04_bpf_alignment](figures/04_bpf_alignment.png)
![05_peak_hit_rate](figures/05_peak_hit_rate.png)
![06_rpm_frequency_map](figures/06_rpm_frequency_map.png)
![07_flow_coordinate](figures/07_flow_coordinate.png)
![08_pca_baseline](figures/08_pca_baseline.png)
![09_few_shot_baseline](figures/09_few_shot_baseline.png)
![10_speed_exponents](figures/10_speed_exponents.png)