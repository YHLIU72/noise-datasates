**汽车 HVAC 裸总成正常工况多尺度声学噪声数据库生成方案**

**文档版本：v3.0（最终封版冻结版）**

**适用对象：裸 HVAC 总成（前向多翼离心鼓风机 + 蒸发器芯体 + 紧凑混风腔/四风门模式，无外接风道，无压缩机/冷凝器）**

**测量基准：半消声室距离测点 1.0 m，覆盖正常量产合格工况（剔除异常风门啸叫与失速闷死奇异点）**

**核心输出：多尺度声学频谱数据集 hvac_frozen_plan_a_1m_db.npz（60 台总成  4 模式  7 转速  3 背压 = 5,040 条样本），同步提供窄带频谱（20 Hz \~ 10 kHz）、27 频带 1/3 倍频程、总声压级及纯净分量真值。**

**1. 总体设计与工程定位**

**1.1 为什么不采用常规经验公式或纯三维仿真？**

- **纯经验公式/简易曲线拼接：无法刻画三维混风腔高阶声模态、蒸发器高频吸声、多开口/壳体空间干涉以及 BLDC 电机阶次，易导致“以公式拟合公式”的循环论证。**
- **全量三维瞬态 CFD + FEM/BEM 仿真：多维设计工况空间动辄上千个瞬态算例，单台机群计算周期过长，难以支撑大样本设计空间覆盖与快速迭代。**
- **本方案定位（降阶多物理场解析耦合引擎）：在保证极高计算效率（全库 5,040 条样本约 2\~3 秒完成）的同时，通过气动工作点自洽耦合、内部流场状态级联、三子系统壳体声振模态、Howe-Bechert 偏流涡声阻尼、Amiet 湍流切割干草堆展宽、部分相干空间干涉与 BLDC 电磁阶次构建完整因果链，为物理引导神经网络训练、双分支无监督解耦评估以及后续 NSGA-II / MOEA/D 混合整数几何优化提供高一致性的基准数据源。**

**1.2 核心边界与正常工况假设**

1. **裸总成无外接风道：空调箱出风法兰直接向半消声室空气辐射，不再模拟下游长风管波导传递；不同工作模式通过有效出风开口面积比例 mode_area_ratio、内部风门转向局部损失系数 mode_turn_zeta 与双辐射通道空间几何配置体现差异。**
2. **1.0 m 测量距离：几何扩散按 1.0m 半消声室反射面传播模型计算，并叠加 ISO 9613 型高频空气吸收与仪器底噪。**
3. **正常量产工况：剔除异常风门自激啸叫与深喘振/倒灌奇异点；进风静压背压 Pin 按当前转速动压能力动态封顶，保证每个工况点均落在稳定气动分支上。**
4. **制造公差与非优化几何冻结：与 7 个优化变量无关的壳体壁厚、混风腔容积、法兰面积、结构阻尼及残余动不平衡在生成数据库中固定为标称常数，避免不可观测噪声污染结构-噪声映射梯度（留待后续做鲁棒性扰动检验）。**

**2. 结构参数空间与工况采样方案**

**2.1 方案 A：7 维混合整数优化结构参数空间（6 连续 + 1 离散奇数/质数）**

**前向多翼离心叶轮最优叶栅节距约为 topt11.5mm。当叶轮外径 D_imp 在 135165mm 变化时，理论匹配叶片数恰好落在 3745 区间。选用奇数/质数序列 {37, 39, 41, 43, 45}（共 5 个离散水平），既契合车规叶轮规避偶数极槽对称激励的工程习惯，又保证相邻水平之间具备清晰的频率与稠度步长（约 5%）。**

**序号**

**变量名**

**类型**

**采样/取值区间**

**物理与优化博弈角色**

**1**

**D_imp**

**连续**

**[135.0, 165.0]mm**

**叶轮外径：增压能力与叶尖线速度随直径增大；过大增加外包络尺寸**

**2**

**B_imp**

**连续**

**[55.0, 80.0]mm**

**叶轮轴向宽度：增大出口通流面积；宽径比过大（>0.44）诱发前盘分离与畸变**

**3**

**Z_blade**

**离散整数**

**{37, 39, 41, 43, 45}**

**叶片数：决定 BPF 主阶次与叶栅稠度；过稀易滑移分离，过密易阻塞与抬高高频底噪**

**4**

**uneven_mod**

**连续**

**[0.00, 0.09]rad**

**不等距调制幅值（约 05.15）：打散单音尖峰改善单音突显度，但带来轻微叶道畸变与效率折减**

**5**

**tongue_gap**

**连续**

**[0.05, 0.13]**

**蜗舌间隙比 c/Dimp：增大可削弱 BPF 单音与旋流畸变，但加剧蜗壳内漏导致风压效率下降**

**6**

**H_evap**

**连续**

**[38.0, 65.0]mm**

**蒸发器流向厚度：增厚可强化旋流整流与高频吸声，但增加流阻压降与包络尺寸**

**7**

**fin_pitch**

**连续**

**[1.20, 1.90]mm**

**蒸发器翅片间距：增大可降低通流阻力，但削弱多孔高频吸声并减少换热面积**

**2.2 固定标称边界参数（fixed_consts）**

- **V_plenum_L = 6.8：混风腔基准容积（L）**
- **L_plenum_mm = 195.0：混风腔基准声程长度（mm）**
- **A_vent_cm2 = 185.0：本体吹面主法兰基准截面积（cm2）**
- **t_wall_mm = 2.5：PP-TD20 塑料壳体基准壁厚（mm）**
- **eta_struct = 0.05：壳体结构标称滞回阻尼损耗因子**
- **unbalance = 0.60：合格叶轮标称残余动不平衡系数**

**2.3 分层拉丁超立方采样（Stratified LHS）与训练/测试集划分**

- **样机总数：5 个 Z_blade 水平  每水平 12 台（对 6 个连续变量在各自水平内做独立 LHS）= 60 台虚拟空调总成。**
- **分层切分：每个叶片数水平内前 10 台划入训练集（共 50 台），后 2 台划入独立测试集（共 10 台），保证训练与测试在 5 个叶片数水平上严格均衡。**

**2.4 工作模式与 73 规范工况网格**

- **四种工作模式（mode_id {0,1,2,3}）：**
- **0：吹面模式（mode_area_ratio = 1.00, mode_turn_zeta = 2.10）**
- **1：吹面 + 吹脚双分流模式（mode_area_ratio = 1.12, mode_turn_zeta = 2.45）**
- **2：吹脚模式（mode_area_ratio = 0.68, mode_turn_zeta = 3.20）**
- **3：除霜模式（mode_area_ratio = 0.54, mode_turn_zeta = 4.10）**
- **工况网格（每模式 73=21 点，单机 84 点，全库 5,040 点）：**
- **7 档转速：[1000, 1530, 2060, 2600, 3130, 3660, 4200] rpm（含 8rpm 微小稳态波动）。**
- **3 档动态进风静压背压：按当前转速叶尖动压动态限制上限 Pcap=120, 0.26120utip2，每转速档位测试 0.0、-0.50 \* dp_dyn_cap、-1.00 \* dp_dyn_cap（均带 $\pm 4\\%$ 扰动）。**

**3. 多物理场声学与声振耦合计算链路**

**3.1 气动工作点自洽耦合与 Parseval 能量守恒调制**

1. **稳定右分支插值求根：在 1,000 点流量网格上计算前向多翼风机压力系数 fan()（计入蜗舌间隙、叶栅节距 t=Dimp/Z 偏离 11.5mm 的滑移/阻塞损失、宽径比 B/D>0.44 损失及不等距调制损失）与裸总成系统阻力 Psys(Q)=Pevap(Q)+Plocal(Q)-Pin，在满足静稳定性条件处通过线性插值求取连续流量 Q、内部压升 Pint 与轴功率 Pshaft。**
2. **状态级联：按“蜗壳旋流畸变 Dscroll  蒸发器整流衰减  下游湍流与出口流速”顺序传递流场状态，驱动宽频声功率与声腔流致阻尼。**
3. **不等距叶片 Parseval 能量守恒：由叶片角位置 b 计算离散傅里叶阶次模平方 corder，在 $1\times\text{BPF}$ 与 $2\times\text{BPF}$ 谐波带内按 Sears 权重归一化总能量，保证调整 uneven_mod 仅改变单音能量在阶次谱上的分布与尖峰高度，不会凭空抹除总声能。**

**3.2 混风腔三维声模态与 Howe-Bechert 偏流涡声阻尼**

- **预计算混风腔三维本征频率 flmn=c02(l/Lx)2+(m/Ly)2+(n/Lz)2（l,m,n{0..3}）。**
- **在每个工况点，根据风门/出口马赫数 Mflap,Mout 与斯特劳哈尔数 Stlip 动态更新各模态总阻尼 cav,tot，再计算混风腔传递函数 tf_plenum_flow_db——自动体现高风量下强偏流对腔体共振峰的阻尼压平效应。**

**3.3 三子系统结构声振模态（刚度-阻尼-质量三区统一导纳）**

**针对裸塑料壳体拆分为三个随几何参数联动的子结构：**

1. **蜗壳加筋浅壳子系统（尺寸与曲率随 D_imp、tongue_gap 变化，计入注塑加强筋等效涂抹刚度与 Donnell 浅壳曲率刚度）；**
2. **蒸发器/混风腔加筋壁板子系统（跨度随 H_evap 变化）；**
3. **电机-叶轮悬臂安装盘模态 f_mount（随叶轮旋转质量惯量与蜗壳安装刚度变化，驱动低频 1,2 机械不平衡辐射及 8 极 12 槽 BLDC 电机 12,24,36 电磁阶次辐射）。**

**壁板声功率透射率采用模态共振项 + 经 f11 刚度门控的非共振质量透射项统一表达，避免低频刚度区透射率虚高与高频重复衰减。**

**3.4 干草堆展宽、多通道部分相干干涉与 1.0 m 多尺度导出**

- **干草堆展宽（Haystacking）：进气湍流被叶片切割后，将部分单音能量按散射比例 scat 转化为半宽 fhay 的洛伦兹裙边，并单独存入 haystack_gt_dba。**
- **部分相干干涉：各模式双辐射通道间按相干函数 12(f) 计算余弦干涉项，并与箱体首阶模态 f11,box 前后相位变化结合，得到 1.0m 测点声压平方谱。**
- **三尺度与附加指标导出：叠加 40 次平均 Welch 卡方统计微起伏后，通过分数频带权重矩阵 w_oct 与 IEC 61672 A 计权曲线导出窄带谱（spec_nb_db / spec_nb_dba）、27 频带 1/3 倍频程（spec_oct_db / spec_oct_dba）、总声压级（oaspl）及 1008000Hz 窄带最大单音突显度（tonal_prominence_db）。**

**4. 数据库输出字段速查表**

**.npz 键名**

**张量维度**

**说明**

**param_names**

**[7]**

**7 个优化结构参数名称列表**

**z_blade_levels**

**[5]**

**[37, 39, 41, 43, 45] 奇数/质数叶片水平**

**struct_params_7d**

**[60, 7]**

**[D_imp, B_imp, Z_blade, uneven_mod, tongue_gap, H_evap, fin_pitch]**

**struct_modal_freqs**

**[60, 3]**

**[f_mount, f11_scroll, f11_box]（Hz）**

**is_train_unit / is_train_sample**

**[60] / [5040]**

**样机级与样本级分层训练/测试掩码（50 台训练 / 10 台测试）**

**unit_ids**

**[5040]**

**每条样本所属空调样机编号（0..59）**

**operating_points**

**[5040, 6]**

**[N_rpm, P_in, Q_m3h, dP_int, P_shaft_W, mode_id]**

**freqs_nb / freqs_oct**

**[2496] / [27]**

**窄带频率轴（20\~10000 Hz, df=4 Hz）与 1/3 倍频程中心频率轴**

**spec_nb_db / spec_nb_dba**

**[5040, 2496]**

**1.0 m 测点线性与 A 计权窄带频谱**

**spec_oct_db / spec_oct_dba**

**[5040, 27]**

**1.0 m 测点线性与 A 计权 1/3 倍频程频谱**

**oaspl**

**[5040, 2]**

**[OASPL_dB_1m, OASPL_dBA_1m]**

**tonal_prominence_db**

**[5040]**

**100\~8000 Hz 窄带最大单音突显度（dB）**

**broad_gt_dba / tonal_gt_dba**

**[5040, 2496]**

**纯净宽频与相干单音真值谱（dBA）**

**haystack_gt_dba / em_gt_dba**

**[5040, 2496]**

**干草堆散射分量与 BLDC 电机电磁阶次分量真值谱（dBA）**

**5. 完整 Python 生成代码（最终封版版）**

**Python**

**import numpy as np**

**import time**

**# =====================================================================**

**# 1. 分层拉丁超立方采样 (Stratified LHS)：方案 A 混合整数 7 参数空间**

**#    Z_blade in {37, 39, 41, 43, 45}，每水平 12 台 -> 60 台 (50 训练 + 10 测试)**

**# =====================================================================**

**def sample_plan_a_structures(n_per_z=12, seed=2026):**

**&#x20;   rng = np.random.default_rng(seed)**

**&#x20;   z_levels = [37, 39, 41, 43, 45]**

**&#x20;   cont_bounds = [**

**&#x20;       ("D_imp",      135.0, 165.0),  # 连续0: 叶轮外径 [mm]**

**&#x20;       ("B_imp",       55.0,  80.0),  # 连续1: 叶轮轴向宽度 [mm]**

**&#x20;       ("uneven_mod",  0.00,  0.09),  # 连续2: 不等距调制幅值 [rad] (车规真实上限 \~5.15°)**

**&#x20;       ("tongue_gap",  0.05,  0.13),  # 连续3: 蜗舌间隙比 c/D_imp [-]**

**&#x20;       ("H_evap",      38.0,  65.0),  # 连续4: 蒸发器流向厚度 [mm]a**

**&#x20;       ("fin_pitch",    1.20,  1.90), # 连续5: 蒸发器翅片间距 [mm]**

**&#x20;   ]**

**&#x20;   struct_list, is_train_unit = [], []**

**&#x20;   for z_val in z_levels:**

**&#x20;       lhs_block = np.zeros((n_per_z, len(cont_bounds)), dtype=np.float64)**

**&#x20;       for d, (\_, low, high) in enumerate(cont_bounds):**

**&#x20;           perm = rng.permutation(n_per_z)**

**&#x20;           u = (perm + rng.random(n_per_z)) / n_per_z**

**&#x20;           lhs_block[:, d] = low + u \* (high - low)**

**&#x20;       # 7 维优化参数顺序: [D_imp, B_imp, Z_blade, uneven_mod, tongue_gap, H_evap, fin_pitch]**

**&#x20;       for i in range(n_per_z):**

**&#x20;           row = [**

**&#x20;               lhs_block[i, 0], lhs_block[i, 1], float(z_val),**

**&#x20;               lhs_block[i, 2], lhs_block[i, 3], lhs_block[i, 4], lhs_block[i, 5]**

**&#x20;           ]**

**&#x20;           struct_list.append(row)**

**&#x20;           is_train_unit.append(i < (n_per_z - 2))  # 每叶片水平严格 10 训练 + 2 测试**

**&#x20;   param_names = ["D_imp", "B_imp", "Z_blade", "uneven_mod", "tongue_gap", "H_evap", "fin_pitch"]**

**&#x20;   fixed_consts = {**

**&#x20;       "V_plenum_L": 6.8,     # 固定混风腔容积 [L]**

**&#x20;       "L_plenum_mm": 195.0,  # 固定混风腔基准声程 [mm]**

**&#x20;       "A_vent_cm2": 185.0,   # 固定本体吹面主法兰面积 [cm^2]**

**&#x20;       "t_wall_mm": 2.5,      # 固定 PP-TD20 壳体基准壁厚 [mm]**

**&#x20;       "eta_struct": 0.05,    # 固定壳体标称滞回阻尼因子 [-]**

**&#x20;       "unbalance": 0.60,     # 固定合格叶轮标称残余动不平衡 [-]**

**&#x20;   }**

**&#x20;   return np.array(struct_list, dtype=np.float64), np.array(is_train_unit, dtype=bool), param_names, fixed_consts**

**# =====================================================================**

**# 2. 标准声学算子：IEC 61672 A计权 & 窄带 -> 1/3倍频程精确积分矩阵**

**# =====================================================================**

**def build_acoustic_operators(df=4.0, f_min=20.0, f_max=10000.0):**

**&#x20;   freqs_nb = np.arange(f_min, f_max + df \* 0.5, df, dtype=np.float64)**

**&#x20;   f2 = freqs_nb \*\* 2**

**&#x20;   ra_num = (12194.0 \*\* 2) \* (f2 \*\* 2)**

**&#x20;   ra_den = (f2 + 20.6 \*\* 2) \* np.sqrt((f2 + 107.7 \*\* 2) \* (f2 + 737.9 \*\* 2)) \* (f2 + 12194.0 \*\* 2)**

**&#x20;   a_weight_db = 20.0 \* np.log10(ra_num / ra_den) + 2.00**

**&#x20;   freqs_oct = np.array([**

**&#x20;       25, 31.5, 40, 50, 63, 80, 100, 125, 160, 200, 250, 315, 400, 500,**

**&#x20;       630, 800, 1000, 1250, 1600, 2000, 2500, 3150, 4000, 5000, 6300, 8000, 10000**

**&#x20;   ], dtype=np.float64)**

**&#x20;   f_low = freqs_oct \* (10.0 \*\* (-1.0 / 20.0))**

**&#x20;   f_high = freqs_oct \* (10.0 \*\* (1.0 / 20.0))**

**&#x20;   bin_lo = freqs_nb[None, :] - 0.5 \* df**

**&#x20;   bin_hi = freqs_nb[None, :] + 0.5 \* df**

**&#x20;   overlap = np.maximum(0.0, np.minimum(bin_hi, f_high[:, None]) - np.maximum(bin_lo, f_low[:, None]))**

**&#x20;   w_oct = overlap / df**

**&#x20;   return freqs_nb, freqs_oct, a_weight_db, w_oct**

**# =====================================================================**

**# 3. 有限加筋壳板模态声振耦合子程序 (刚度-阻尼-质量三区统一导纳)**

**# =====================================================================**

**def compute_panel_vibroacoustics(Lx, Ly, R_curv, c_arch, D_eff, m_eff, E_h, eta_s, freqs_nb):**

**&#x20;   c0, rho0 = 343.0, 1.20**

**&#x20;   k0 = 2.0 \* np.pi \* freqs_nb / c0**

**&#x20;   omega = 2.0 \* np.pi \* freqs_nb**

**&#x20;   S_panel = Lx \* Ly**

**&#x20;   tau_ac_res = np.zeros_like(freqs_nb)**

**&#x20;   tau_hydro_res = np.zeros_like(freqs_nb)**

**&#x20;   f11_val = 250.0**

**&#x20;   for p in range(1, 5):**

**&#x20;       for q in range(1, 5):**

**&#x20;           kp = (p + 0.25) \* np.pi / Lx**

**&#x20;           kq = (q + 0.25) \* np.pi / Ly**

**&#x20;           kpq2 = kp \*\* 2 + kq \*\* 2**

**&#x20;           kpq = np.sqrt(kpq2)**

**&#x20;           curv_term = c_arch \* (E_h / (m_eff \* (R_curv \*\* 2))) \* ((kq \*\* 4) / (kpq2 \*\* 2)) if R_curv > 0 else 0.0**

**&#x20;           omega_pq = np.sqrt((D_eff / m_eff) \* (kpq2 \*\* 2) + curv_term)**

**&#x20;           f_pq = omega_pq / (2.0 \* np.pi)**

**&#x20;           if p == 1 and q == 1:**

**&#x20;               f11_val = f_pq**

**&#x20;           if f_pq > 3500.0:**

**&#x20;               continue**

**&#x20;           ratio_k = k0 / (kpq + 1e-9)**

**&#x20;           is_odd_p, is_odd_q = (p % 2 == 1), (q % 2 == 1)**

**&#x20;           if is_odd_p and is_odd_q:**

**&#x20;               sig_sub = (32.0 \* (k0 \*\* 2) \* S_panel / (np.pi \*\* 5 \* p \*\* 2 \* q \*\* 2)) + 0.18 \* (ratio_k \*\* 2)**

**&#x20;           elif is_odd_p ^ is_odd_q:**

**&#x20;               sig_sub = 0.12 \* (ratio_k \*\* 4)**

**&#x20;           else:**

**&#x20;               sig_sub = 0.05 \* (ratio_k \*\* 6)**

**&#x20;           sig_sup = 1.0 / np.sqrt(np.maximum(0.22, 1.0 - (1.0 / np.maximum(1.01, ratio_k)) \*\* 2))**

**&#x20;           sigma_pq = np.where(ratio_k < 0.95, np.minimum(0.85, sig_sub), np.minimum(2.2, sig_sup))**

**&#x20;           J2_ac = (16.0 / (np.pi \*\* 4 \* p \*\* 2 \* q \*\* 2)) if (is_odd_p and is_odd_q) else (0.25 / (np.pi \*\* 4 \* p \*\* 2 \* q \*\* 2))**

**&#x20;           J2_hydro = 1.0 / ((p \* q) \*\* 1.35 \* (1.0 + 0.15 \* kpq \* 0.04))**

**&#x20;           eta_rad = (rho0 \* c0 \* sigma_pq) / (omega \* m_eff + 1e-9)**

**&#x20;           eta_tot = eta_s + eta_rad**

**&#x20;           r_f = freqs_nb / f_pq**

**&#x20;           prefactor = (4.0 \* (rho0 \* c0) \*\* 2) / ((m_eff \* omega_pq) \*\* 2)**

**&#x20;           modal_dyn = (r_f \*\* 2) / ((1.0 - r_f \*\* 2) \*\* 2 + eta_tot \*\* 2)**

**&#x20;           tau_ac_res += prefactor \* J2_ac \* sigma_pq \* modal_dyn**

**&#x20;           tau_hydro_res += prefactor \* J2_hydro \* sigma_pq \* modal_dyn**

**&#x20;   stiff_gate = ((freqs_nb / f11_val) \*\* 4) / (1.0 + (freqs_nb / f11_val) \*\* 4)**

**&#x20;   f_crit = (c0 \*\* 2 / (2.0 \* np.pi)) \* np.sqrt(m_eff / D_eff)**

**&#x20;   sigma_forced = np.where(freqs_nb < f_crit, 0.55 + 0.45 \* (freqs_nb / f_crit), 1.25)**

**&#x20;   tau_forced = stiff_gate \* sigma_forced / (1.0 + (omega \* m_eff / (2.0 \* rho0 \* c0)) \*\* 2)**

**&#x20;   return S_panel \* (tau_ac_res + tau_forced), S_panel \* tau_hydro_res, f11_val**

**# =====================================================================**

**# 4. 预计算单台裸 HVAC 的几何声振基底 (含 Parseval 边频总声能守恒)**

**# =====================================================================**

**def precompute_unit_vibroacoustics(g7, fixed_consts, freqs_nb, max_order=135):**

**&#x20;   D_imp, B_imp, Z_f, uneven_mod, tongue_gap, H_evap, fin_pitch = g7**

**&#x20;   Z = int(round(Z_f))**

**&#x20;   V_plenum_L = fixed_consts["V_plenum_L"]**

**&#x20;   L_plenum_mm = fixed_consts["L_plenum_mm"]**

**&#x20;   A_vent_cm2 = fixed_consts["A_vent_cm2"]**

**&#x20;   t_wall = fixed_consts["t_wall_mm"]**

**&#x20;   eta_struct = fixed_consts["eta_struct"]**

**&#x20;   unbalance = fixed_consts["unbalance"]**

**&#x20;   c0, rho0 = 343.0, 1.20**

**&#x20;   D_m, H_ev_m = D_imp \* 1e-3, H_evap \* 1e-3**

**&#x20;   # --- (A) 严格满足 Parseval 能量守恒的不等距叶片阶次谱 ---**

**&#x20;   b_idx = np.arange(Z, dtype=np.float64)**

**&#x20;   theta_b = 2.0 \* np.pi \* b_idx / Z + uneven_mod \* np.sin(2.0 \* 2.0 \* np.pi \* b_idx / Z) \\**

**&#x20;             + 0.45 \* uneven_mod \* np.cos(3.0 \* 2.0 \* np.pi \* b_idx / Z)**

**&#x20;   orders = np.arange(1, max_order + 1, dtype=np.float64)**

**&#x20;   c_order = np.abs(np.mean(np.exp(-1j \* np.outer(orders, theta_b)), axis=1)) \*\* 2**

**&#x20;   tongue_gain = (0.08 / tongue_gap) \*\* 1.35**

**&#x20;   mask_1 = (orders >= 0.5 \* Z) & (orders < 1.5 \* Z)**

**&#x20;   mask_2 = (orders >= 1.5 \* Z) & (orders <= 2.5 \* Z)**

**&#x20;   sears_1 = np.exp(-0.5 \* ((orders - Z) / (0.32 \* Z)) \*\* 2)**

**&#x20;   sears_2 = np.exp(-0.5 \* ((orders - 2.0 \* Z) / (0.35 \* Z)) \*\* 2)**

**&#x20;   w_bpf1_raw = np.where(mask_1, c_order \* sears_1, 0.0)**

**&#x20;   w_bpf2_raw = np.where(mask_2, c_order \* sears_2, 0.0)**

**&#x20;   w_bpf1 = tongue_gain \* 1.00 \* (w_bpf1_raw / (np.sum(w_bpf1_raw) + 1e-12))**

**&#x20;   w_bpf2 = tongue_gain \* 0.22 \* (w_bpf2_raw / (np.sum(w_bpf2_raw) + 1e-12))**

**&#x20;   # --- (B) 混风腔三维声模态本征矩阵预计算 ---**

**&#x20;   V_m3 = V_plenum_L \* 1e-3**

**&#x20;   Lx_cav = (L_plenum_mm \* 1e-3) + 0.25 \* (H_ev_m - 0.050)**

**&#x20;   cross_area = V_m3 / Lx_cav**

**&#x20;   Ly_cav = np.sqrt(cross_area \* 1.25)**

**&#x20;   Lz_cav = cross_area / Ly_cav**

**&#x20;   A_evap_face = cross_area \* 1.12**

**&#x20;   f_lmn_list, w_lmn_list = [], []**

**&#x20;   for l in range(4):**

**&#x20;       for m in range(4):**

**&#x20;           for n in range(4):**

**&#x20;               if (l + m + n) == 0:**

**&#x20;                   continue**

**&#x20;               f_val = 0.5 \* c0 \* np.sqrt((l / Lx_cav) \*\* 2 + (m / Ly_cav) \*\* 2 + (n / Lz_cav) \*\* 2)**

**&#x20;               if f_val <= 8500.0:**

**&#x20;                   f_lmn_list.append(f_val)**

**&#x20;                   w_lmn_list.append(0.16 / ((l + m + n) \*\* 1.3))**

**&#x20;   f_lmn_arr = np.array(f_lmn_list, dtype=np.float64)**

**&#x20;   w_lmn_arr = np.array(w_lmn_list, dtype=np.float64)**

**&#x20;   rf_cav_sq = (freqs_nb[None, :] / f_lmn_arr[:, None]) \*\* 2**

**&#x20;   cav_num = w_lmn_arr[:, None] \* rf_cav_sq**

**&#x20;   cav_den_base = (1.0 - rf_cav_sq) \*\* 2**

**&#x20;   eta_cav_0 = 0.055 + 0.025 \* (H_evap / 50.0)**

**&#x20;   static_sum = 0.35 + np.sum(cav_num / (cav_den_base + (eta_cav_0 \*\* 2) \* rf_cav_sq), axis=0)**

**&#x20;   cav_ref_median = float(np.median(static_sum))**

**&#x20;   expansion_loss_db = -10.0 \* np.log10(1.0 + 0.25 \* (cross_area / (A_vent_cm2 \* 1e-4) - 1.0) \*\* 2)**

**&#x20;   # --- (C) 蒸发器 Delany-Bazley 多孔高频吸声插入损失 ---**

**&#x20;   flow_res = 4200.0 \* ((1.5 / fin_pitch) \*\* 1.8)**

**&#x20;   x_db = np.maximum(1e-3, rho0 \* freqs_nb / flow_res)**

**&#x20;   alpha_evap = (2.0 \* np.pi \* freqs_nb / c0) \* 0.189 \* (x_db \*\* (-0.595)) \* (freqs_nb / 1000.0) \*\* 1.12**

**&#x20;   il_evap_db = np.clip(-8.686 \* alpha_evap \* H_ev_m, -16.5, 0.0)**

**&#x20;   # --- (D) 三子系统结构声振模态 + BLDC 电机定子结构导纳 ---**

**&#x20;   E_pp, rho_pp, nu_pp = 2.6e9, 1060.0, 0.38**

**&#x20;   h_m = t_wall \* 1e-3**

**&#x20;   D_flat = E_pp \* (h_m \*\* 3) / (12.0 \* (1.0 - nu_pp \*\* 2))**

**&#x20;   D_eff = 4.4 \* D_flat**

**&#x20;   m_eff = 1.18 \* rho_pp \* h_m**

**&#x20;   E_h = E_pp \* h_m**

**&#x20;   R_scroll = 0.68 \* D_m \* (1.0 + 1.15 \* tongue_gap)**

**&#x20;   S_tau_sc_ac, S_tau_sc_hy, f11_scroll = compute_panel_vibroacoustics(**

**&#x20;       2.05 \* R_scroll, 1.90 \* R_scroll, R_curv=2.2 \* R_scroll, c_arch=0.04,**

**&#x20;       D_eff=D_eff, m_eff=m_eff, E_h=E_h, eta_s=eta_struct, freqs_nb=freqs_nb**

**&#x20;   )**

**&#x20;   S_tau_sc_ac \*= 2.4**

**&#x20;   S_tau_sc_hy \*= 2.4**

**&#x20;   S_tau_box_ac, \_, f11_box = compute_panel_vibroacoustics(**

**&#x20;       H_ev_m + Lx_cav \* 0.85, Ly_cav \* 1.05, R_curv=0.0, c_arch=0.0,**

**&#x20;       D_eff=D_eff \* 1.15, m_eff=m_eff, E_h=E_h, eta_s=eta_struct, freqs_nb=freqs_nb**

**&#x20;   )**

**&#x20;   S_tau_box_ac \*= 3.2**

**&#x20;   m_imp_rot = 0.26 + 0.17 \* ((D_imp / 150.0) \*\* 2) \* (B_imp / 65.0) \* (Z / 41.0)**

**&#x20;   k_mount_plate = 4.6e5 \* ((0.11 / R_scroll) \*\* 1.7)**

**&#x20;   f_mount = (1.0 / (2.0 \* np.pi)) \* np.sqrt(k_mount_plate / m_imp_rot)**

**&#x20;   r_m_grid = freqs_nb / f_mount**

**&#x20;   trans_mount_grid = (r_m_grid \*\* 2 + 0.12) / ((1.0 - r_m_grid \*\* 2) \*\* 2 + 0.07 \*\* 2)**

**&#x20;   scroll_mob_norm = np.clip(S_tau_sc_hy / (np.median(S_tau_sc_hy) + 1e-12), 0.25, 12.0)**

**&#x20;   em_struct_gain_lin = (0.82 \* trans_mount_grid + 0.18) \* scroll_mob_norm**

**&#x20;   A_ref = A_vent_cm2 \* 1e-4**

**&#x20;   return {**

**&#x20;       "orders": orders,**

**&#x20;       "w_bpf1": w_bpf1,**

**&#x20;       "w_bpf2": w_bpf2,**

**&#x20;       "f_lmn_arr": f_lmn_arr,**

**&#x20;       "rf_cav_sq": rf_cav_sq,**

**&#x20;       "cav_num": cav_num,**

**&#x20;       "cav_den_base": cav_den_base,**

**&#x20;       "eta_cav_0": eta_cav_0,**

**&#x20;       "cav_ref_median": cav_ref_median,**

**&#x20;       "expansion_loss_db": expansion_loss_db,**

**&#x20;       "V_m3": V_m3,**

**&#x20;       "il_evap_db": il_evap_db,**

**&#x20;       "gain_shell_ac_lin": (S_tau_sc_ac + S_tau_box_ac) / A_ref,**

**&#x20;       "gain_scroll_hydro_lin": S_tau_sc_hy / A_ref,**

**&#x20;       "em_struct_gain_lin": em_struct_gain_lin,**

**&#x20;       "f_mount": f_mount,**

**&#x20;       "f11_scroll": f11_scroll,**

**&#x20;       "f11_box": f11_box,**

**&#x20;       "eta_struct": eta_struct,**

**&#x20;       "unbalance": unbalance,**

**&#x20;       "A_evap_face": A_evap_face,**

**&#x20;   }**

**# =====================================================================**

**# 5. 工况级求解 (稳定分支连续插值求根 + 完整声振多路径耦合)**

**# =====================================================================**

**def generate_frozen_plan_a_spectrum(g7, fixed_consts, unit_ac, mode_id, N_rpm, P_in, freqs_nb, a_weight_db, w_oct, rng):**

**&#x20;   D_imp, B_imp, Z_f, uneven_mod, tongue_gap, H_evap, fin_pitch = g7**

**&#x20;   Z = int(round(Z_f))**

**&#x20;   A_vent_cm2 = fixed_consts["A_vent_cm2"]**

**&#x20;   rho0, c0, r_mic = 1.20, 343.0, 1.0**

**&#x20;   D_m, B_m, H_ev_m = D_imp \* 1e-3, B_imp \* 1e-3, H_evap \* 1e-3**

**&#x20;   u_tip = np.pi \* D_m \* N_rpm / 60.0**

**&#x20;   # --- Step 1: 加密流量网格 + 稳定右分支亚网格线性插值精确求根 ---**

**&#x20;   mode_area_ratio = [1.00, 1.12, 0.68, 0.54][mode_id]**

**&#x20;   mode_turn_zeta  = [2.10, 2.45, 3.20, 4.10][mode_id]**

**&#x20;   A_mode = (A_vent_cm2 \* 1e-4) \* mode_area_ratio**

**&#x20;   a_eq = np.sqrt(A_mode / np.pi)**

**&#x20;   blade_pitch_mm = np.pi \* D_imp / Z**

**&#x20;   pitch_dev = (blade_pitch_mm - 11.5) / 11.5**

**&#x20;   bd_excess = np.maximum(0.0, (B_imp / D_imp) - 0.44)**

**&#x20;   q_grid = np.linspace(0.001, 0.45, 1000)**

**&#x20;   phi_grid = q_grid / (np.pi \* D_m \* B_m \* u_tip + 1e-9)**

**&#x20;   phi_bep = 0.155 \* (1.0 - 0.55 \* (tongue_gap - 0.08) - 0.25 \* bd_excess)**

**&#x20;   slip_loss = 1.45 \* (pitch_dev \*\* 2)**

**&#x20;   blockage_loss = 4.2 \* np.maximum(0.0, -pitch_dev) \* (phi_grid / phi_bep) \*\* 2**

**&#x20;   uneven_loss = 1.80 \* (uneven_mod \*\* 2)**

**&#x20;   psi_fan = (1.00 \* (0.08 / tongue_gap) \*\* 0.13 - slip_loss - uneven_loss) \\**

**&#x20;             - 16.5 \* (phi_grid - phi_bep) \*\* 2 - blockage_loss \\**

**&#x20;             - 0.18 \* np.exp(-((phi_grid - 0.04) / 0.035) \*\* 2)**

**&#x20;   dp_fan = 0.5 \* rho0 \* (u_tip \*\* 2) \* psi_fan**

**&#x20;   u_evap_grid = q_grid / unit_ac["A_evap_face"]**

**&#x20;   u_out_grid = q_grid / A_mode**

**&#x20;   dp_evap = 22.0 \* (H_evap / 48.0) \* ((1.5 / fin_pitch) \*\* 1.6) \* (u_evap_grid \*\* 1.75)**

**&#x20;   dp_local = mode_turn_zeta \* (0.5 \* rho0 \* u_out_grid \*\* 2)**

**&#x20;   dp_sys = dp_evap + dp_local - P_in**

**&#x20;   f_bal = dp_fan - dp_sys**

**&#x20;   crossings = np.where((f_bal[:-1] >= 0.0) & (f_bal[1:] < 0.0))[0]**

**&#x20;   if len(crossings) > 0:**

**&#x20;       i0 = crossings[-1]**

**&#x20;       frac = f_bal[i0] / (f_bal[i0] - f_bal[i0 + 1] + 1e-12)**

**&#x20;       Q_m3s = q_grid[i0] + frac \* (q_grid[i0 + 1] - q_grid[i0])**

**&#x20;       phi = phi_grid[i0] + frac \* (phi_grid[i0 + 1] - phi_grid[i0])**

**&#x20;       dp_internal = max(12.0, dp_fan[i0] + frac \* (dp_fan[i0 + 1] - dp_fan[i0]))**

**&#x20;   else:**

**&#x20;       idx = int(np.argmin(np.abs(f_bal)))**

**&#x20;       Q_m3s, phi, dp_internal = q_grid[idx], phi_grid[idx], max(12.0, dp_fan[idx])**

**&#x20;   Q_m3h = Q_m3s \* 3600.0**

**&#x20;   eta_fan = np.clip(**

**&#x20;       0.62 - 3.8 \* (phi - phi_bep) \*\* 2 - 0.85 \* (tongue_gap - 0.065) \*\* 2**

**&#x20;       - 0.55 \* (pitch_dev \*\* 2) - 0.85 \* (uneven_mod \*\* 2) - 0.45 \* (bd_excess \*\* 1.5),**

**&#x20;       0.22, 0.65**

**&#x20;   )**

**&#x20;   shaft_power_W = (Q_m3s \* dp_internal) / eta_fan**

**&#x20;   # --- Step 2: 内部流场状态级联 + Howe-Bechert 偏流涡声阻尼 ---**

**&#x20;   stall_index = np.maximum(0.0, (phi_bep - phi) / phi_bep)**

**&#x20;   D_scroll = (0.08 / tongue_gap) \*\* 0.75 \* (0.20 + 1.25 \* stall_index \*\* 1.5 + 0.8 \* bd_excess)**

**&#x20;   D_post_evap = D_scroll \* np.exp(-0.045 \* H_evap / fin_pitch)**

**&#x20;   u_evap = Q_m3s / unit_ac["A_evap_face"]**

**&#x20;   u_out = Q_m3s / A_mode**

**&#x20;   M_out = u_out / c0**

**&#x20;   u_flap = u_out \* np.sqrt(mode_turn_zeta / 2.0)**

**&#x20;   M_flap = u_flap / c0**

**&#x20;   st_lip_modes = (2.0 \* np.pi \* unit_ac["f_lmn_arr"] \* a_eq) / (u_flap + 0.5)**

**&#x20;   eta_flow_modes = (c0 \* (2.2 \* A_mode) \* (4.0 \* M_flap)) / (**

**&#x20;       4.0 \* np.pi \* unit_ac["f_lmn_arr"] \* unit_ac["V_m3"] \* (1.0 + (0.035 \* st_lip_modes) \*\* 2)**

**&#x20;   ) + 1.80 \* M_flap**

**&#x20;   eta_cav_tot = unit_ac["eta_cav_0"] + eta_flow_modes**

**&#x20;   cav_dyn_sum = 0.35 + np.sum(**

**&#x20;       unit_ac["cav_num"] / (unit_ac["cav_den_base"] + (eta_cav_tot[:, None] \*\* 2) \* unit_ac["rf_cav_sq"]),**

**&#x20;       axis=0**

**&#x20;   )**

**&#x20;   tf_plenum_flow_db = np.clip(**

**&#x20;       unit_ac["expansion_loss_db"] + 10.0 \* np.log10(cav_dyn_sum / unit_ac["cav_ref_median"]),**

**&#x20;       -11.5, 6.5**

**&#x20;   )**

**&#x20;   # --- Step 3: 内部气动宽频声功率 + 近场水动力壁压谱 ---**

**&#x20;   blade_broad_penalty = 2.8 \* np.maximum(0.0, pitch_dev) \*\* 1.3 + 1.4 \* np.maximum(0.0, -pitch_dev) + 14.0 \* (uneven_mod \*\* 2)**

**&#x20;   Lw_broad_total = 37.2 + 10.0 \* np.log10(Q_m3s + 1e-6) + 20.0 \* np.log10(dp_internal) \\**

**&#x20;                    + 3.8 \* (stall_index \*\* 1.2) + 1.5 \* D_post_evap + blade_broad_penalty**

**&#x20;   W_broad_int = 10.0 \*\* (Lw_broad_total / 10.0)**

**&#x20;   st_imp = freqs_nb \* D_m / (u_tip + 1e-6)**

**&#x20;   shape_db = -11.5 \* np.log10(1.0 + (st_imp / 2.1) \*\* 2.3) - 7.5 \* np.log10(1.0 + (0.32 / (st_imp + 0.02)) \*\* 2)**

**&#x20;   turb_hump = (5.5 \* stall_index + 2.0 \* D_post_evap) \* np.exp(**

**&#x20;       -0.5 \* ((np.log10(freqs_nb) - np.log10(4.5 \* N_rpm / 60.0 + 110.0)) / 0.25) \*\* 2**

**&#x20;   )**

**&#x20;   f_fin = 0.22 \* u_evap / (fin_pitch \* 1e-3) \* 0.45 + 950.0**

**&#x20;   fin_bump = 2.6 \* np.log10(1.0 + u_evap) \* np.exp(-0.5 \* ((freqs_nb - f_fin) / 700.0) \*\* 2)**

**&#x20;   lip_jet_bump = 2.2 \* np.log10(1.0 + 0.15 \* u_out) \* np.exp(**

**&#x20;       -0.5 \* ((np.log10(freqs_nb) - np.log10(0.35 \* u_out / (2.0 \* a_eq) + 350.0)) / 0.35) \*\* 2**

**&#x20;   )**

**&#x20;   raw_shape_lin = 10.0 \*\* ((shape_db + turb_hump + fin_bump + lip_jet_bump) / 10.0)**

**&#x20;   W_broad_aero_bins = W_broad_int \* (raw_shape_lin / np.sum(raw_shape_lin))**

**&#x20;   mach_tip = u_tip / c0**

**&#x20;   hydro_boost = 0.35 \* ((0.08 / np.maximum(0.025, mach_tip)) \*\* 1.4) \* (1.0 + 1.5 \* D_scroll)**

**&#x20;   hydro_env = 1.0 / (1.0 + (st_imp / 0.95) \*\* 3.2)**

**&#x20;   W_hydro_wall_bins = W_broad_int \* hydro_boost \* (hydro_env / np.sum(hydro_env))**

**&#x20;   # --- Step 4: 干草堆湍流散射展宽 + 稀疏活跃阶次快速合成 + BLDC 12x/24x/36x 电磁阶次 ---**

**&#x20;   df = freqs_nb[1] - freqs_nb[0]**

**&#x20;   f_shaft = N_rpm / 60.0**

**&#x20;   f_bpf = Z \* f_shaft**

**&#x20;   A_eye = 0.25 \* np.pi \* ((0.76 \* D_m) \*\* 2)**

**&#x20;   u_eye = Q_m3s / A_eye**

**&#x20;   lambda_turb = 0.16 \* D_m**

**&#x20;   df_hay_1 = (u_eye / (np.pi \* lambda_turb)) \* (1.0 + 1.2 \* stall_index) + 1.2 \* f_shaft**

**&#x20;   df_hay_2 = 1.85 \* df_hay_1**

**&#x20;   dp_cap_ref = max(15.0, 0.26 \* 0.5 \* rho0 \* (u_tip \*\* 2))**

**&#x20;   Tu_inflow = 0.07 + 0.24 \* stall_index + 0.12 \* bd_excess + 0.05 \* (np.abs(P_in) / dp_cap_ref)**

**&#x20;   alpha_scat_1 = 1.0 - np.exp(-4.5 \* (Tu_inflow \*\* 1.3))**

**&#x20;   alpha_scat_2 = 1.0 - np.exp(-14.0 \* (Tu_inflow \*\* 1.3))**

**&#x20;   W_tonal_base = W_broad_int \* 0.145 \* (1.0 + 0.8 \* stall_index) \* ((Z / 41.0) \*\* 0.35)**

**&#x20;   w_coherent_orders = (1.0 - alpha_scat_1) \* unit_ac["w_bpf1"] + (1.0 - alpha_scat_2) \* unit_ac["w_bpf2"]**

**&#x20;   f_orders = unit_ac["orders"] \* f_shaft**

**&#x20;   active = (f_orders <= (freqs_nb[-1] - 20.0)) & (w_coherent_orders > 1e-6)**

**&#x20;   sigma_bin = 1.10 \* df**

**&#x20;   if np.any(active):**

**&#x20;       kernels = np.exp(-0.5 \* ((freqs_nb[None, :] - f_orders[active][:, None]) / sigma_bin) \*\* 2)**

**&#x20;       kernels /= (np.sum(kernels, axis=1, keepdims=True) + 1e-12)**

**&#x20;       W_tonal_aero_bins = W_tonal_base \* np.sum(w_coherent_orders[active][:, None] \* kernels, axis=0)**

**&#x20;   else:**

**&#x20;       W_tonal_aero_bins = np.zeros_like(freqs_nb)**

**&#x20;   W_scat_1 = W_tonal_base \* np.sum(unit_ac["w_bpf1"]) \* alpha_scat_1**

**&#x20;   W_scat_2 = W_tonal_base \* np.sum(unit_ac["w_bpf2"]) \* alpha_scat_2**

**&#x20;   hay_prof_1 = 1.0 / ((1.0 + ((freqs_nb - f_bpf) / df_hay_1) \*\* 2) \*\* 1.5)**

**&#x20;   hay_prof_1 /= (np.sum(hay_prof_1) + 1e-12)**

**&#x20;   hay_prof_2 = 1.0 / ((1.0 + ((freqs_nb - 2.0 \* f_bpf) / df_hay_2) \*\* 2) \*\* 1.5) if (2.0 \* f_bpf < 9800.0) else np.zeros_like(freqs_nb)**

**&#x20;   hay_prof_2 /= (np.sum(hay_prof_2) + 1e-12)**

**&#x20;   W_haystack_bins = W_scat_1 \* hay_prof_1 + W_scat_2 \* hay_prof_2**

**&#x20;   W_mech_struct_bins = np.zeros_like(freqs_nb)**

**&#x20;   for h_ord, h_scale in [(1.0, 1.0), (2.0, 0.22)]:**

**&#x20;       f_h = h_ord \* f_shaft**

**&#x20;       r_m = f_h / unit_ac["f_mount"]**

**&#x20;       trans_mount = (r_m \*\* 2) / ((1.0 - r_m \*\* 2) \*\* 2 + 0.065 \*\* 2)**

**&#x20;       Lw_mech_h = 24.0 + 40.0 \* np.log10(N_rpm / 2000.0 + 1e-6) + 10.0 \* np.log10(**

**&#x20;           h_scale \* (unit_ac["unbalance"] \*\* 2) \* trans_mount + 1e-9**

**&#x20;       )**

**&#x20;       line_k = np.exp(-0.5 \* ((freqs_nb - f_h) / sigma_bin) \*\* 2)**

**&#x20;       W_mech_struct_bins += (10.0 \*\* (Lw_mech_h / 10.0)) \* (line_k / (np.sum(line_k) + 1e-12))**

**&#x20;   omega_m = 2.0 \* np.pi \* f_shaft**

**&#x20;   T_em = shaft_power_W / (omega_m + 1e-6)**

**&#x20;   F_em_norm = (0.035 + 0.85 \* T_em) / 0.25**

**&#x20;   W_em_struct_bins = np.zeros_like(freqs_nb)**

**&#x20;   for em_ord, em_rel_db in [(12.0, 0.0), (24.0, -3.5), (36.0, -7.5)]:**

**&#x20;       f_em = em_ord \* f_shaft**

**&#x20;       if f_em < (freqs_nb[-1] - 20.0):**

**&#x20;           Lw_em_base = 29.5 + em_rel_db + 16.0 \* np.log10(F_em_norm + 0.05) + 10.0 \* np.log10(N_rpm / 1500.0 + 1e-6)**

**&#x20;           line_em = np.exp(-0.5 \* ((freqs_nb - f_em) / sigma_bin) \*\* 2)**

**&#x20;           line_em /= (np.sum(line_em) + 1e-12)**

**&#x20;           W_em_struct_bins += (10.0 \*\* (Lw_em_base / 10.0)) \* line_em \* unit_ac["em_struct_gain_lin"]**

**&#x20;   # --- Step 5: 多分流口与箱体首阶模态部分相干相位干涉 -> 1.0 m 声压级 ---**

**&#x20;   mode_port_cfg = [**

**&#x20;       (0.94, 15.0, 42.0, 0.16),**

**&#x20;       (0.56, 15.0, 72.0, 0.38 + 0.25 \* (H_ev_m - 0.050)),**

**&#x20;       (0.58, 68.0, 78.0, 0.21 + 0.30 \* (D_m - 0.150)),**

**&#x20;       (0.76, 38.0, 55.0, 0.26),**

**&#x20;   ][mode_id]**

**&#x20;   w1, ang1, ang2, delta_d12 = mode_port_cfg**

**&#x20;   w2 = 1.0 - w1**

**&#x20;   def calc_single_port_rad_lin(area_p, angle_deg):**

**&#x20;       a_p = np.sqrt(area_p / np.pi)**

**&#x20;       ka_p = 2.0 \* np.pi \* freqs_nb \* a_p / c0**

**&#x20;       lip_flow_abs_db = -10.0 \* np.log10(1.0 + (3.2 \* M_out) / (0.08 + ka_p \*\* 2))**

**&#x20;       rad_db = 10.0 \* np.log10((ka_p \*\* 2) / (0.60 + ka_p \*\* 2) + 0.045) + lip_flow_abs_db**

**&#x20;       di_db = 10.0 \* np.log10(1.0 + (0.65 \* ka_p \*\* 2) / (1.0 + 0.12 \* ka_p \*\* 2))**

**&#x20;       shield_db = -10.0 \* np.log10(1.0 + 0.42 \* (ka_p \* np.sin(np.deg2rad(angle_deg))) \*\* 2)**

**&#x20;       return 10.0 \*\* ((rad_db + di_db + shield_db) / 10.0)**

**&#x20;   G_p1 = w1 \* calc_single_port_rad_lin(w1 \* A_mode, ang1)**

**&#x20;   G_p2 = w2 \* calc_single_port_rad_lin(w2 \* A_mode, ang2)**

**&#x20;   k0 = 2.0 \* np.pi \* freqs_nb / c0**

**&#x20;   f_coh_port = 2100.0 / (1.0 + 15.0 \* M_out)**

**&#x20;   gamma_12 = 0.88 \* np.exp(-((freqs_nb / f_coh_port) \*\* 1.6))**

**&#x20;   G_vent_port = G_p1 + G_p2 + 2.0 \* gamma_12 \* np.sqrt(G_p1 \* G_p2) \* np.cos(k0 \* delta_d12)**

**&#x20;   G_vent_eff = (10.0 \*\* ((tf_plenum_flow_db + unit_ac["il_evap_db"]) / 10.0)) \* G_vent_port**

**&#x20;   G_shell_eff = (10.0 \*\* ((0.5 \* tf_plenum_flow_db) / 10.0)) \* unit_ac["gain_shell_ac_lin"]**

**&#x20;   r1_box = freqs_nb / unit_ac["f11_box"]**

**&#x20;   phi_shell = np.arctan2(-unit_ac["eta_struct"] \* r1_box, 1.0 - r1_box \*\* 2)**

**&#x20;   gamma_vs = 0.65 \* np.exp(-((freqs_nb / 520.0) \*\* 2))**

**&#x20;   G_coupled_ac = np.maximum(**

**&#x20;       1e-12,**

**&#x20;       G_vent_eff + G_shell_eff + 2.0 \* gamma_vs \* np.sqrt(G_vent_eff \* G_shell_eff) \* np.cos(k0 \* 0.17 + phi_shell)**

**&#x20;   )**

**&#x20;   W_rad_broad = (W_broad_aero_bins + W_haystack_bins) \* G_coupled_ac \\**

**&#x20;                 + W_hydro_wall_bins \* unit_ac["gain_scroll_hydro_lin"]**

**&#x20;   W_rad_tonal = W_tonal_aero_bins \* G_coupled_ac + W_mech_struct_bins + W_em_struct_bins**

**&#x20;   geo_1m_db = -10.0 \* np.log10(2.0 \* np.pi \* (r_mic \*\* 2)) + 0.10**

**&#x20;   air_abs_db = -1.2e-8 \* (freqs_nb \*\* 1.75) \* r_mic**

**&#x20;   prop_1m_lin = 10.0 \*\* ((geo_1m_db + air_abs_db) / 10.0)**

**&#x20;   chamber_floor_lin = (10.0 \*\* (-14.0 / 10.0)) \* (df / 4.0)**

**&#x20;   p2_broad_clean = W_rad_broad \* prop_1m_lin + chamber_floor_lin**

**&#x20;   p2_tonal_clean = W_rad_tonal \* prop_1m_lin**

**&#x20;   p2_haystack_only = (W_haystack_bins \* G_coupled_ac) \* prop_1m_lin**

**&#x20;   p2_em_only = W_em_struct_bins \* prop_1m_lin**

**&#x20;   prom_mask = (freqs_nb >= 100.0) & (freqs_nb <= 8000.0)**

**&#x20;   tonal_prom_db = float(np.max(10.0 \* np.log10(1.0 + p2_tonal_clean[prom_mask] / (p2_broad_clean[prom_mask] + 1e-12))))**

**&#x20;   n_avg = 40.0**

**&#x20;   welch_ripple = rng.gamma(shape=n_avg, scale=1.0 / n_avg, size=freqs_nb.shape)**

**&#x20;   p2_total_lin = p2_broad_clean \* welch_ripple + p2_tonal_clean**

**&#x20;   spec_nb_db = 10.0 \* np.log10(p2_total_lin + 1e-12)**

**&#x20;   spec_nb_dba = spec_nb_db + a_weight_db**

**&#x20;   p2_total_a = 10.0 \*\* (spec_nb_dba / 10.0)**

**&#x20;   spec_oct_db = 10.0 \* np.log10(p2_total_lin @ w_oct.T + 1e-12)**

**&#x20;   spec_oct_dba = 10.0 \* np.log10(p2_total_a @ w_oct.T + 1e-12)**

**&#x20;   oaspl_db = 10.0 \* np.log10(np.sum(p2_total_lin) + 1e-12)**

**&#x20;   oaspl_dba = 10.0 \* np.log10(np.sum(p2_total_a) + 1e-12)**

**&#x20;   return {**

**&#x20;       "op": np.array([N_rpm, P_in, Q_m3h, dp_internal, shaft_power_W, mode_id], dtype=np.float32),**

**&#x20;       "nb_db": spec_nb_db.astype(np.float32),**

**&#x20;       "nb_dba": spec_nb_dba.astype(np.float32),**

**&#x20;       "oct_db": spec_oct_db.astype(np.float32),**

**&#x20;       "oct_dba": spec_oct_dba.astype(np.float32),**

**&#x20;       "oaspl": np.array([oaspl_db, oaspl_dba], dtype=np.float32),**

**&#x20;       "tonal_prom_db": np.float32(tonal_prom_db),**

**&#x20;       "broad_gt_dba": (10.0 \* np.log10(p2_broad_clean + 1e-12) + a_weight_db).astype(np.float32),**

**&#x20;       "tonal_gt_dba": (10.0 \* np.log10(p2_tonal_clean + 1e-12) + a_weight_db).astype(np.float32),**

**&#x20;       "haystack_gt_dba": (10.0 \* np.log10(p2_haystack_only + 1e-12) + a_weight_db).astype(np.float32),**

**&#x20;       "em_gt_dba": (10.0 \* np.log10(p2_em_only + 1e-12) + a_weight_db).astype(np.float32),**

**&#x20;   }**

**# =====================================================================**

**# 6. 主程序：7档转速 x 3档动态背压规范网格 -> 5,040 条冻结数据库**

**# =====================================================================**

**def build_frozen_plan_a_1m_db(n_per_z=12, save_path="hvac_frozen_plan_a_1m_db.npz"):**

**&#x20;   t0 = time.time()**

**&#x20;   rng = np.random.default_rng(2026)**

**&#x20;   struct_7d, is_train_unit, param_names, fixed_consts = sample_plan_a_structures(n_per_z=n_per_z, seed=2026)**

**&#x20;   freqs_nb, freqs_oct, a_weight_db, w_oct = build_acoustic_operators(df=4.0)**

**&#x20;   nominal_speeds = np.array([1000.0, 1530.0, 2060.0, 2600.0, 3130.0, 3660.0, 4200.0])**

**&#x20;   n_units = len(struct_7d)**

**&#x20;   unit_ids, is_train_sample, ops_list = [], [], []**

**&#x20;   nb_db_list, nb_dba_list, oct_db_list, oct_dba_list = [], [], [], []**

**&#x20;   oaspl_list, prom_list = [], []**

**&#x20;   broad_gt_list, tonal_gt_list, hay_gt_list, em_gt_list, modal_freqs_list = [], [], [], [], []**

**&#x20;   for u_id in range(n_units):**

**&#x20;       unit_ac = precompute_unit_vibroacoustics(struct_7d[u_id], fixed_consts, freqs_nb)**

**&#x20;       modal_freqs_list.append([unit_ac["f_mount"], unit_ac["f11_scroll"], unit_ac["f11_box"]])**

**&#x20;       D_m_unit = struct_7d[u_id, 0] \* 1e-3**

**&#x20;       for mode_id in range(4):**

**&#x20;           for s_nom in nominal_speeds:**

**&#x20;               N_rpm = s_nom + rng.uniform(-8.0, 8.0)**

**&#x20;               u_tip_curr = np.pi \* D_m_unit \* N_rpm / 60.0**

**&#x20;               dp_dyn_cap = min(120.0, 0.26 \* (0.5 \* 1.20 \* (u_tip_curr \*\* 2)))**

**&#x20;               p_in_levels = [**

**&#x20;                   0.0,**

**&#x20;                   -0.50 \* dp_dyn_cap \* rng.uniform(0.96, 1.04),**

**&#x20;                   -1.00 \* dp_dyn_cap \* rng.uniform(0.96, 1.04),**

**&#x20;               ]**

**&#x20;               for P_in in p_in_levels:**

**&#x20;                   res = generate_frozen_plan_a_spectrum(**

**&#x20;                       struct_7d[u_id], fixed_consts, unit_ac, mode_id, N_rpm, P_in,**

**&#x20;                       freqs_nb, a_weight_db, w_oct, rng**

**&#x20;                   )**

**&#x20;                   unit_ids.append(u_id)**

**&#x20;                   is_train_sample.append(is_train_unit[u_id])**

**&#x20;                   ops_list.append(res["op"])**

**&#x20;                   nb_db_list.append(res["nb_db"])**

**&#x20;                   nb_dba_list.append(res["nb_dba"])**

**&#x20;                   oct_db_list.append(res["oct_db"])**

**&#x20;                   oct_dba_list.append(res["oct_dba"])**

**&#x20;                   oaspl_list.append(res["oaspl"])**

**&#x20;                   prom_list.append(res["tonal_prom_db"])**

**&#x20;                   broad_gt_list.append(res["broad_gt_dba"])**

**&#x20;                   tonal_gt_list.append(res["tonal_gt_dba"])**

**&#x20;                   hay_gt_list.append(res["haystack_gt_dba"])**

**&#x20;                   em_gt_list.append(res["em_gt_dba"])**

**&#x20;   ops_arr = np.stack(ops_list)**

**&#x20;   oaspl_arr = np.stack(oaspl_list)**

**&#x20;   prom_arr = np.array(prom_list, dtype=np.float32)**

**&#x20;   modal_arr = np.array(modal_freqs_list, dtype=np.float32)**

**&#x20;   np.savez_compressed(**

**&#x20;       save_path,**

**&#x20;       param_names=np.array(param_names),**

**&#x20;       z_blade_levels=np.array([37, 39, 41, 43, 45], dtype=np.int32),**

**&#x20;       struct_params_7d=struct_7d.astype(np.float32),**

**&#x20;       struct_modal_freqs=modal_arr,**

**&#x20;       is_train_unit=is_train_unit,**

**&#x20;       is_train_sample=np.array(is_train_sample),**

**&#x20;       unit_ids=np.array(unit_ids, dtype=np.int32),**

**&#x20;       operating_points=ops_arr,**

**&#x20;       freqs_nb=freqs_nb.astype(np.float32),**

**&#x20;       freqs_oct=freqs_oct.astype(np.float32),**

**&#x20;       spec_nb_db=np.stack(nb_db_list),**

**&#x20;       spec_nb_dba=np.stack(nb_dba_list),**

**&#x20;       spec_oct_db=np.stack(oct_db_list),**

**&#x20;       spec_oct_dba=np.stack(oct_dba_list),**

**&#x20;       oaspl=oaspl_arr,**

**&#x20;       tonal_prominence_db=prom_arr,**

**&#x20;       broad_gt_dba=np.stack(broad_gt_list),**

**&#x20;       tonal_gt_dba=np.stack(tonal_gt_list),**

**&#x20;       haystack_gt_dba=np.stack(hay_gt_list),**

**&#x20;       em_gt_dba=np.stack(em_gt_list),**

**&#x20;   )**

**&#x20;   dt = time.time() - t0**

**&#x20;   print(f"最终封版数据库生成完毕: {save_path} (耗时 {dt:.2f} s)")**

**&#x20;   print(f"样本规模: {len(unit_ids)} 条 ({n_units} 台总成 x 4 模式 x 7 转速 x 3 背压; 训练 {sum(is_train_sample)} / 测试 {len(unit_ids)-sum(is_train_sample)})")**

**&#x20;   print(f"连续流量范围: {ops_arr[:, 2].min():.1f} \~ {ops_arr[:, 2].max():.1f} m^3/h | 轴功率: {ops_arr[:, 4].min():.1f} \~ {ops_arr[:, 4].max():.1f} W")**

**&#x20;   print(f"1.0 m 总声压级: {oaspl_arr[:, 1].min():.1f} \~ {oaspl_arr[:, 1].max():.1f} dBA | 单音突显度: {prom_arr.min():.1f} \~ {prom_arr.max():.1f} dB")**

**if \_\_name\_\_ == "\_\_main\_\_":**

**&#x20;   build_frozen_plan_a_1m_db()**