# V5.0-L 实施说明：多物理场降阶数据 5.0

> 对应方案：《HVAC_V50_多物理场高保真噪声数据生成方案》。
> 本仓库实现的是方案中的 **V5-L（低成本物理增强）**；V5-M（三维 RANS + 全周 URANS）与 V5-H（LES/IDDES 锚点）未执行，因为本机没有可用的 CAD、OpenFOAM/Fluent 算例与独立高保真锚点。ANSYS 仅安装 Optics，COMSOL 未启动/未建模。因此本版本不声称“高保真 CFD/FEA 数据”。

## 1. 交付边界

| 项目 | V5.0-L 本次 | 方案要求/说明 |
|---|---|---|
| 几何 | 参数化可制造叶型 + 蜗壳面积律 + 芯体 REV；`geometry.h5` 保存中弧线/上下表面 | 方案 §4；真实 CAD/测绘仍缺 |
| 平均流 | 一维/准三维速度三角形、Euler 功、几何损失、支路阻力、稳定工作点 | 方案 §5；非三维 RANS |
| 非定常纯音 | 尾迹对流—扩散 + Sears 蜗舌响应 + 相干复传递 | 方案 §6.3；非 URANS |
| 宽频 | Goody 壁压谱 + Amiet 型尾缘/前缘、涡脱落、芯体、电机；单一声学效率闭合 | 方案 §7/§11.2；非 LES |
| 声学传递 | 平面波 TMM + 粘热芯体 + 高阶模态 + 腔体 Green 函数 + 1.2 kHz 以上扩散场 | 方案 §8；非声学 FEM/BEM |
| 结构 | 等效简支板模态 + 辐射效率 + 共同腔压激励 | 方案 §9；非结构 FE/模态试验 |
| 相干/互谱 | 纯音复幅值聚类求和；宽频按机理不相干功率；提供 CSD 验证函数 | 方案 §10；未使用 CFD 互谱 |
| 数据集 | 117×30=3510 + A/B 60；`fidelity=L_rom`；逐频点掩码 | 方案 §13 |
| 验证 | 代码/数值验证 + 数据一致性审计；无实测确认 | 方案 §14；物理确认仍缺 |

**数据来源标记**：`data_origin = physics_hybrid_synthetic`，`fidelity = L_rom`，`solver_status = reduced_order_closure`。不是 `measured`，不是 `numerical_simulation`。

## 2. 实现结构

```
src/v50/
  configs/platform.py       SI、冻结 DOE、30 工况、名义电机、LabA、闭合
  geometry/impeller.py      Hermite 中弧线、厚度、弦长/稠度/堵塞/最小间隙
  geometry/volute.py        收集流量面积律、蜗舌/蜗壳尺寸
  geometry/core.py          louver-fin/多孔介质 REV、Darcy-Forchheimer 拟合
  geometry/assembly.py      进出口流路、模式门、腔体/端口位置
  aero/meanline.py          速度三角形、功传递、损失、风机静压
  aero/system.py            支路阻力、暖风/旁通压差平衡、风机—系统交点、电机—热工作点
  motor/dc_motor.py         绕组热平衡、动态 ODE 诊断
  unsteady/wake.py          尾迹谐波、Sears 响应、蜗舌偶极子体积速度
  unsteady/broadband.py     Goody/Amiet 型、涡脱落、芯体、电机宽频
  acoustics/duct.py         TMM、活塞辐射、高阶模态
  acoustics/core_impedance.py 粘热狭缝二端口 + 稳态流动阻力
  acoustics/network.py      腔体 Green 函数、端口/结构复传递、扩散场混合
  structure/plate.py        等效板模态与辐射
  coupling/sources.py       纯音聚类、互谱/相干验证
  coupling/response.py      相干纯音 + 宽频 PSD 合成
  measurement/metrics.py    虚拟仪器、Welch、A/Z、1/3 倍频程、BPF
  multifidelity/anchors.py  V5-M/H 锚点接口（无锚点时拒绝外推）
  dataset/bbd.py            3510 条驱动、HDF5/清单/划分
  dataset/unseen.py         HVAC-NEW-A/B 60 条
  audit/verify.py           代码/数值验证
  audit/audit_dataset.py    数据一致性审计
```

## 3. 关键方程与闭合

### 3.1 叶型与几何

中弧线以极坐标 `r(ξ)` 线性、`θ(ξ)` 三次 Hermite 表示；端点切向满足进/出口金属角 `β1, β2`（从反向切线量起，`β2>90°` 为前弯）。法向厚度为带有限尾缘的椭圆分布：

$$t(\xi)=t_{max}\left[0.15+0.85\sqrt{1-(2\xi-1)^2}\right].$$

由采样曲线计算弦长、弧长、稠度、最小相邻叶片间隙、曲率半径；由 CAD 截面计算堵塞率：

$$B_2=\frac{Z t_{max}}{\pi D_2\sin\beta_2},\qquad B_1=\frac{Z t_{max}}{\pi D_1\sin\beta_1}.$$

默认包角 15°（几何族参数，不是 DOE 因子）；13 套叶轮均通过 `passage_min>0`、`B_2<0.40`、`chord/span∈[1.0,2.4]` 检查。真实实物 CAD、尾缘圆角、轴向端隙仍需补充。

### 3.2 工作点

速度三角形：`c_m=Q/A`，`w_θ2=-c_m2/tanβ2`，`c_θ2=U2+w_θ2`。有效 Euler 功：

$$\Delta p_{t}=\rho\,\eta_w\,(U_2c_{\theta2}-U_1c_{\theta1})-\sum\Delta p_{loss},$$

$$\Delta p_{s}=\Delta p_t-(1-\eta_d)\tfrac12\rho c_2^2.$$

`η_w` 含单次标定的 `eta_w0=0.59`、入射/扩散/堵塞/流量因子；损失含入射、叶片摩擦、扩散、蜗壳、出口动能与杂项。扭矩 `T=ρQ(r2 cθ2_eff−r1 cθ1)+T_disk`。系统侧：滤芯 Darcy-Forchheimer、蒸发器/暖风芯 louver-fin 摩擦、暖风/旁通压差平衡、模式门局部损失、出口损失；单次 `system_scale=1.76` 闭合未建模转弯/泄漏。

风机—系统交点用 bracketing + `brentq`，只接受 `d(Δp_fan−Δp_sys)/dQ<0` 的稳定根；无交点记录拒绝。电机侧：

$$V=K_e\Omega+R(T_w)I+V_{brush},\quad K_tI=T_{aero}+T_{fric},$$

$$T_w=T_{amb}+R_{th}(Q)I^2R(T_w),\quad R(T_w)=R_{20}[1+\alpha_{Cu}(T_w-20)].$$

### 3.3 纯音

边界层：`Re_c=w2 c/ν`，`δ=0.37cRe_c^{-0.2}`，`θ=0.036cRe_c^{-0.2}`，`C_f=0.0592Re_c^{-0.2}`。尾迹初值由尾缘阻力与分离因子给出；对流—扩散：

$$w(x)=\sqrt{w_0^2+4\nu_{eff}x/U_c},\qquad \Delta u(x)=\Delta u_0 w_0/w(x).$$

高斯尾迹的周期谐波（RMS）：

$$|\hat u_j|=\frac{\sqrt2\,\Delta u\,w\sqrt{\pi}}{s_b}\exp\left[-\left(\frac{\pi j w}{s_b}\right)^2\right],\qquad \phi_j=-\omega_j x/U_c.$$

蜗舌响应用归一化 Sears 形式 `S(σ)=J0(σ)−iJ1(σ)`，`σ=π f c_t/U_t`；蜗舌压力 `p_j=½ρU_t û_j S C_tongue`，偶极子体积速度 `q_j=F_j/(iωρl_t)`。`C_tongue=2.0` 为单次相关面积/相干闭合；转速相似律 `W_ac/P_shaft∝(U2/U2_ref)^2`。

### 3.4 宽频

Goody 型壁压谱（形状 `x²/(1+x²)^{5/2}`，`x=2πfδ/U_e`）与 Amiet 型尾缘辐射效率 `(kδ)²/(1+(kδ)²)`；前缘湍流用 `(kc)²/(1+(kc)²)^{5/3}`；蜗舌涡脱落与芯体噪声用 Strouhal 峰值 log-normal；电机用电刷/换向宽频。总宽频声功率：

$$W_{bb}=\eta_{bb}\,P_{shaft}\,(U_2/U_{2,ref})^2,\qquad \eta_{bb}=5\times10^{-7},$$

按固定机理比例 0.62/0.05/0.13/0.15/0.05 分配；这是显式半经验闭合，不是 LES 谱。

### 3.5 声学与结构

- 平面波 TMM：`[p;q]` 状态，`Z_c=ρc/A`；粘热狭缝：`ρ_eff=ρ0/(1−F_v)`、`K_eff=γp0/[1+(γ−1)F_t]`、`k=ω√(ρ_eff/K_eff)`；叠加稳态流动阻力 `R_flow=Δp/Q`。
- 腔体 Green 函数：矩形腔模态 + 零阶柔度 + 端口导纳反馈；1.2 kHz 以上与扩散场/SEA 闭合混合。
- 端口：活塞辐射阻抗 + 高阶矩形模态；出口/进口/壳体三路径复传递。
- 壳体：等效简支板 16 模态、均匀内压耦合、辐射效率 `σ=0.5(ka)²/(1+(ka)²)`；与内部声学共享同一腔压，保留相干。
- 纯音在麦克风处复相加；宽频按机理功率相加；`spectra_fidelity_mask` 在 >10 kHz 标 0（unresolved）。

### 3.6 虚拟测量

固定 LabA：0.5 m/30°、传声器入射/DAW 抗混叠/风罩响应、13 dB(A) 背景、14.5 dB(A) 自噪声；`S_obs=|H_mic|²S_phys+S_bg+S_self`（独立项功率相加）。所有标签从同一 `S_obs` 导出；`spectra_physical_Pa2.npy` 保存仪器前理想值。

## 4. 标定闭合

| 闭合 | 值 | 标定点 | 不确定度 |
|---|---:|---|---|
| `eta_w0` | 0.59 | 中心 I13_B5 C1 P08：Q≈570 m³/h、Δp≈450 Pa、P_shaft≈140 W | 形状/绝对 ±10–15% |
| `system_scale` | 1.76 | 同一点系统压降 | ±10% |
| `eta_diffuser` | 0.90 | 蜗壳扩压恢复假设 | ±5% |
| `C_tongue` | 2.0 | 蜗舌相关面积/相干 | 因子 2（±6 dB） |
| `eta_bb` | 5e-7 | 宽频声功率/轴功 | 因子 3（±5 dB） |
| 转速律指数 | 2 | 风机噪声相似律 | ±1 |

这些不是实测标定值；`uncertainty.csv` 给出各模块假设。

## 5. 数据文件

主数据目录 `data/v50/v50_L_rom/`：

| 文件 | 形状/内容 |
|---|---|
| `designs.csv` | 117 行；冻结 DOE + 实际弦长/稠度/堵塞/最小间隙/蜗壳尺寸 + CAD/电机/材料 ID |
| `runs.csv` | 3510 行；工况、工作点、31 带、BPF、`data_origin/fidelity/solver_status`、模块保真度 |
| `runs_reference.csv` | 3510 行；无测量误差工作点、部件压降、尾迹、声源功率、纯音参考 |
| `design_summary.csv` | C1 主工况 6 挡汇总 |
| `freq_Hz.npy` | (4996,)，20–20000 Hz，4 Hz |
| `spectra_measured_dB.npy` | (3510, 4996) float32，虚拟仪器输出 |
| `spectra_virtual_instrument_dB.npy` | 同上的别名 |
| `spectra_physical_Pa2.npy` | (3510, 4996) float32，仪器前逐频点均方声压 |
| `spectra_fidelity_mask.npy` | (3510, 4996) uint8；1=closure（≤10 kHz），0=unresolved（>10 kHz） |
| `sources.h5` | 逐算例声源总功率、粗频轴 |
| `operators.h5` | 传递算子复现说明 |
| `geometry.h5` | 117 套叶型中弧线/上下表面/厚度 |
| `case_manifest.jsonl` | 3510 行；输入哈希、版本、模块保真度、验证状态 |
| `split.json` | 原基座留组 + 留叶轮 + 留工况组 + 联合留组 + unseen |
| `uncertainty.csv` | 模块不确定度假设 |
| `metadata.json` | 来源、闭合、限制、声明 |

`TO_full_*` 用内部 16–22.5 kHz 频轴计算，覆盖 20 Hz/20 kHz 边缘带；`TO_*` 用 20–20 kHz 输出谱计算，边缘带为截断值，字段字典会注明。两者在非边缘带一致。

## 6. 验证与审计

```powershell
python -m src.v50.audit.verify --out data\v50\v50_L_rom
python -m src.v50.audit.audit_dataset data\v50\v50_L_rom
```

`validation/verification.json` 覆盖：REV 阻力参数回收、TMM 行列式、相干/CSD 干涉、Welch 1 Pa RMS、A 计权、13 套几何、30 个中心工况电压/压力残差、BPF 合成纯音、板模态。`validation/audit_report.json` 覆盖：频率轴/谱形状/有限性、OASPL/倍频程/BPF 重构、风机—系统压力平衡、电机电压平衡、源功率/轴功、几何/划分/清单/掩码。**这些是代码/数值验证与内部一致性，不是物理确认。**

### 6.1 本次实际运行结果

| 项目 | 主数据 | A/B |
|---|---:|---:|
| 记录数 | 3510（117×30） | 60（2×30） |
| 拒绝 | 0 | 0 |
| 验证检查 | 10/10 通过 | 10/10 通过 |
| 数据审计 | 35/35 通过 | 35/35 通过 |
| OASPL_dBA 范围 | 42.0–71.7 | 42.6–71.1 |
| BPF 检出率 | 50.6% | 53.3% |
| BPF 突出度中位数 | 6.58 dB | 6.84 dB |
| 转速范围 | 1076–4177 r/min | 1132–4072 r/min |
| 风量范围 | 87.7–594.4 m³/h | 92.6–589.8 m³/h |
| 源功率/轴功 | 4.37e-8–6.52e-7 | 4.81e-8–6.20e-7 |
| 风机效率 | 0.426–0.577 | — |
| 限功率/限流记录 | 192 / 156 | — |

- BPF 检出率是启发式门限的结果，不是按目标调参；方案 §10/§14 明确不把固定检出率作为目标。
- `analysis/compare_grigg_v50.py` 的速度斜率对照：Grigg 数字化曲线 55.4 dB/decade，V5 C3 中位曲线 51.2 dB/decade，差 −4.2 dB/decade。**这是趋势对照，不是物理确认**；两者设备、距离、模式不同。
- COMSOL 6.4 Acoustics Module 验证例 `open_pipe.mph` 的 Study 1（法兰管+阻抗边界）与 Study 3（无法兰管+阻抗边界）均收敛（7.1 s / 4.1 s）。该检查仅验证外部求解器可运行与管道声学工作流，不验证本 HVAC 模型，也未参与标定。记录见 `validation/comsol_verification.json`。

### 6.2 数据复杂度与 MLP 可学习性（实测探针）

用 `analysis/mlp_probe_v50.py` 与 `analysis/compare_mlp_v41_v50.py` 在公开特征上做普通 MLP（128–64–ReLU，Adam，早停）回归，结果在 `results/v50_complexity/`。

| 指标 | V5.0-L | V4.1 trim6 |
|---|---:|---:|
| 谱形粗糙度（二阶差分 std，20–10 kHz） | 0.227 dB | 0.926 dB |
| 每谱 >6 dB 局部峰数（中位） | 3 | 237 |
| 谱形 PCA rank95 / rank99 | 9 / 55 | 21 / ≥121 |
| 达到 1 dB 谱形重构 RMSE 所需主成分 | 28 | 28 |
| 同一输入换 seed 重生成 | 逐位相同（max diff 0.0 dB） | 含隐藏潜变量，非逐位可比 |

| MLP 任务 | OASPL_dBA MAE | 31 带平均 MAE | BPF 突出度 MAE |
|---|---:|---:|---:|
| V5 随机 80/20 | 0.14 dB | 0.20 dB | 0.95 dB |
| V5 留基座（9 折） | 0.12 dB | 0.17 dB | 0.85 dB |
| V5 留叶轮（13 折） | 0.19 dB | 0.25 dB | 1.45 dB |
| V5 训练主库→A/B | 0.10 dB | 0.16 dB | 0.84 dB |
| V5 无工作点、留叶轮 | 0.33 dB | 0.39 dB | 1.58 dB |
| V5 全谱 624 点（随机划分） | — | 0.20 dB（全谱） | — |
| V4.1 随机 80/20 | 0.63 dB | 0.73 dB | 0.55 dB |
| V4.1 留基座（9 折） | 1.65 dB | 2.42 dB | 1.27 dB |
| V4.1 留叶轮（13 折） | 1.28 dB | 1.71 dB | 1.21 dB |

结论：

- 普通 MLP **可以轻易拟合** V5.0-L 的总级与 1/3 倍频程；总级甚至接近线性（Ridge MAE 0.12 dB，MLP 0.14 dB）。唯一明显非线性的目标是 BPF 突出度（Ridge 2.22 dB vs MLP 0.95 dB）。
- 从公开特征到标签几乎是确定性的：`cond_id + design_id` 已解释 100% 的 OASPL/BPF 方差（无重复、无测量噪声），换 seed 重生成逐位相同。因此不存在“不可约噪声”意义上的拟合下限。
- 与 V4.1 相比，V5-L 的总级/频带**更容易**拟合（V4.1 有隐藏潜变量与随机谱纹理）；V5-L 的谱更光滑、更低秩，但 BPF 对几何更敏感，留叶轮时误差略大。
- 这组数字衡量的是“均值函数可学习性”，**不是物理真实度**。谱光滑、低秩恰恰说明当前 V5-L 没有真实湍流/测量统计的随机细结构；不能据此宣称比 V4.1 更接近实测。
- 若目标是让 MLP 不再轻易拟合，应依据方案 §13.2 增加**有物理来源**的变异性（样件公差、重复装夹、实测重复、V5-M/H 锚点与模型形式误差），而不是人为加大随机 dB 扰动。

数据侧证据：`spectra_fidelity_mask.npy` 在 >10 kHz 全为 0（unresolved）；`TO_full_20000Hz` 因此包含未解析闭合内容，使用时必须结合掩码与 `high_frequency_note`。

## 7. 未完成与下一步

1. 获取真实叶轮/蜗壳/芯体 CAD 或测绘；补齐叶型中弧线、尾缘圆角、端隙、蜗壳截面与蜗舌三维曲面、材料/支承参数。
2. 在 OpenFOAM/COMSOL/ANSYS 中建立中心几何的稳态 RANS 与全周滑网 URANS；至少完成三网格/三时间步收敛，提取蜗舌/叶片壁压与阶次载荷。
3. 建立蒸发器/暖风芯 REV 与粘热/散射二端口，最好用阻抗管或独立 FEM 校核。
4. 建立壳体/支承 FE 模态与模态试验；建立声学腔体/开口 FEM/BEM。
5. 执行 6–12 个 LES/IDDES 代表工况作为宽带锚点；按方案 §11.2 做 `z_H=ρz_M+δ` 的配对修正，并在独立锚点验证。
6. 获取至少一组同平台 HVAC 实测（3–6 转速、不同蜗舌/叶轮），按方案 §14.4 做物理确认；在此之前不得宣称绝对精度。
7. 只有在上述工作完成后，才把数据标记升级为 `numerical_simulation` 或含高保真锚点的 `physics_hybrid_synthetic`，并更新 `fidelity`/`solver_status`/`spectra_fidelity_mask`。

## 8. 复现

```powershell
# 主数据（约 10–15 min，单机 CPU）
python -m src.v50.dataset.bbd --out data\v50\v50_L_rom

# A/B
python -m src.v50.dataset.unseen --out data\v50\v50_L_rom_unseen_ab

# 验证/审计
python -m src.v50.audit.verify --out data\v50\v50_L_rom
python -m src.v50.audit.audit_dataset data\v50\v50_L_rom
```

随机种子 2026（主数据）/2027（A/B）；所有闭合参数在 `metadata.json` 与 `case_manifest.jsonl` 中可追溯。改变闭合参数会改变绝对声级，必须重新生成并重新审计。
