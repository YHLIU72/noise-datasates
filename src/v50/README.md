# V5.0-L 多物理场降阶噪声数据生成器

本目录实现 V5.0 技术方案的 **V5-L（低成本物理增强）** 路径：参数化几何、一维/准三维平均流、电机—热—负载工作点、尾迹—蜗舌非定常载荷、粘热/多模态声学传递、壳体模态辐射、相干/互谱合成与虚拟测量链。

> **数据性质**：输出是 `physics_hybrid_synthetic` 的降阶合成数据，`fidelity = L_rom`。
> **不是实测、不是 CFD/FEA、不是时域录音。** V5-M（RANS/URANS）与 V5-H（LES/IDDES 锚点）需要 CAD、外部求解器和独立验证，本次未执行。
> 每个记录、每个模块都有独立的保真度字段；10 kHz 以上在 `spectra_fidelity_mask.npy` 中标记为 `0 = unresolved`。

## 1. 目录

| 目录 | 作用 |
|---|---|
| `configs/` | SI 单位、冻结 BBD、30 工况、名义电机、LabA、保真度词表、源闭合 |
| `geometry/` | Bézier/Hermite 叶型、蜗壳面积律、换热器 REV、流路/腔体布局 |
| `aero/` | 速度三角形、Euler 功、损失闭合、系统阻力、风机—系统交点、电机工作点 |
| `motor/` | 预留的动态电机/热模型接口（稳态求解在 `aero/system.py`） |
| `unsteady/` | 尾迹对流—扩散、Sears 蜗舌响应、Goody/Amiet 型宽频源 |
| `acoustics/` | 平面波 TMM、粘热芯体二端口、高阶模态、腔体 Green 函数、端口辐射 |
| `structure/` | 等效壳体板的模态响应与辐射 |
| `coupling/` | 相干纯音聚类、宽频功率谱、同一谱上的标签合成 |
| `measurement/` | 虚拟仪器、A/Z 计权、1/3 倍频程、BPF 指标 |
| `multifidelity/` | V5-M/H 锚点接口与保真度插值占位（当前无锚点，不伪造） |
| `dataset/` | 3510 条 BBD 驱动、A/B 未见结构驱动、HDF5/清单导出 |
| `audit/` | 代码/数值验证、数据一致性审计 |

## 2. 物理链

1. **几何**：叶型中弧线由端点半径、进/出口金属角与包角确定；法向厚度为带有限尾缘的椭圆分布；由 CAD 截面计算弦长、稠度、进出口堵塞率与最小通道间隙。蜗壳用收集流量面积律生成。蒸发器/暖风芯/滤芯用 REV 几何与 louver-fin/多孔介质压降闭合。
2. **工作点**：速度三角形 → 有效 Euler 功（单次标定的功传递闭合 `eta_w0`）→ 几何损失（入射、摩擦、扩散、蜗壳、出口动能）→ 风机静压曲线；与支路阻力（滤芯、蒸发器、暖风/旁通压差平衡、模式门、出口）联立求稳定交点；再与有刷直流电机电压/转矩/绕组热平衡联立求转速、电流、功率。无交点或超限时记录拒绝，不裁剪样本。
3. **纯音**：叶轮出口尾迹由边界层动量厚度与尾缘阻力生成，按对流—扩散模型传播到蜗舌；用归一化 Sears 响应 `J0(σ) − iJ1(σ)` 求蜗舌非定常压力/偶极子体积速度；与腔体/端口/壳体复传递相干叠加。转速波动给出物理线宽。
4. **宽频**：Goody 壁压谱 + Amiet 型尾缘辐射、前缘湍流、蜗舌涡脱落、芯体流动噪声、电机/电刷噪声；用单一声学效率闭合 `eta_bb` 与固定机理分配，按 `W_ac/P_shaft ∝ (U2/U2_ref)^2` 的风机相似律缩放。
5. **声学传递**：腔体模态 Green 函数 + 端口 TMM（含粘热芯体、流动阻力、模式门局部损失、活塞辐射阻抗）+ 矩形管道高阶模态；1.2 kHz 以上用扩散场/SEA 闭合，避免虚假单模态放大。
6. **结构**：等效简支板模态、均匀内压耦合、模态辐射效率；与内部声学共享同一腔体压力，保留相干相位。
7. **测量**：固定 LabA 传声器入射/DAW 抗混叠/风罩响应，叠加不相干背景与自噪声；所有标签（OASPL、31 个 1/3 倍频程、BPF）从同一线性谱导出。

## 3. 运行

在仓库根目录：

```powershell
# 主数据：117 × 30 = 3510 条
python -m src.v50.dataset.bbd --out data\v50\v50_L_rom

# 未见结构 A/B：2 × 30 = 60 条，同一名义电机
python -m src.v50.dataset.unseen --out data\v50\v50_L_rom_unseen_ab

# 代码/数值验证（写出 validation/verification.json）
python -m src.v50.audit.verify --out data\v50\v50_L_rom

# 数据一致性审计（写出 validation/audit_report.json）
python -m src.v50.audit.audit_dataset data\v50\v50_L_rom

# 快速冒烟
python -m src.v50.dataset.bbd --out data\v50\_smoke --limit 60
```

依赖：Python 3.10+、NumPy、SciPy、pandas、h5py。

## 4. 输出

| 文件 | 内容 |
|---|---|
| `designs.csv` | 117 行：冻结 DOE + 实际叶型/蜗壳几何 + CAD/材料/电机 ID |
| `runs.csv` | 3510 行：工况、工作点、声学标签、31 带、BPF 指标、来源/保真度字段 |
| `runs_reference.csv` | 无测量误差的工作点、部件压降、尾迹、声源功率、纯音参考（仅审计） |
| `design_summary.csv` | C1 主工况 6 挡汇总 |
| `freq_Hz.npy` | 20–20000 Hz，4 Hz，4996 点 |
| `spectra_measured_dB.npy` | 虚拟仪器输出，dB re 20 µPa/bin |
| `spectra_virtual_instrument_dB.npy` | 同一数组的无歧义别名 |
| `spectra_physical_Pa2.npy` | 虚拟仪器前的理想观测点逐频点均方声压 |
| `spectra_fidelity_mask.npy` | uint8；1=closure（≤10 kHz），0=unresolved（>10 kHz） |
| `sources.h5` | 逐算例声源总功率与粗频轴 |
| `operators.h5` | 传递算子/几何复现所需的频率轴与说明 |
| `geometry.h5` | 117 套叶型中弧线/上下表面/厚度 |
| `case_manifest.jsonl` | 每条记录的输入哈希、求解器版本、模块保真度、验证状态 |
| `split.json` | 原基座留组 + 留叶轮 + 留工况组 + 联合留组 |
| `uncertainty.csv` | 各模块标准不确定度假设 |
| `metadata.json` | 数据来源、闭合、限制、版本、声明 |

## 5. 标定闭合（仅一次，非逐设计）

| 闭合 | 默认 | 依据 | 影响 |
|---|---:|---|---|
| `AeroClosures.eta_w0` | 0.59 | 中心设计最高挡工作点（Q≈570 m³/h，Δp≈450 Pa，P_shaft≈140 W） | 风机压升/扭矩绝对水平 |
| `AeroClosures.system_scale` | 1.76 | 同一点系统压降闭合 | 工作点流量 |
| `AeroClosures.eta_diffuser` | 0.90 | 蜗壳扩压恢复假设 | 出口动能损失 |
| `SourceClosures.C_tongue` | 2.0 | 蜗舌相关面积/相干闭合 | BPF 绝对级 |
| `SourceClosures.eta_bb` | 5e-7 | 宽频声功率/轴功比假设 | 宽频绝对级 |
| 风机相似律 | `(U2/U2_ref)^2` | 风机噪声相似律 | 声功率随转速的斜率 |

这些量在 `metadata.json`、`uncertainty.csv` 中逐项列出；它们不是实测标定值。

## 6. 本次生成结果（2026-12-13）

- 主数据：3510 条（117×30），0 拒绝；A/B：60 条，0 拒绝。
- 验证：10/10 通过；数据审计：35/35 通过（主数据与 A/B）。
- OASPL_dBA 42.0–71.7；BPF 检出率 50.6%，突出度中位数 6.58 dB；源功率/轴功 4.4e-8–6.5e-7；风机效率 0.426–0.577；限功率/限流 192/156 条。
- 速度斜率对照（非物理确认）：Grigg 数字化曲线 55.4 dB/decade，V5 C3 中位 51.2 dB/decade。
- COMSOL 6.4 `open_pipe.mph` 的 Study 1/3 收敛（7.1 s/4.1 s），仅作外部求解器与管道声学工作流检查。
- MLP 可学习性探针（`analysis/mlp_probe_v50.py`、`analysis/compare_mlp_v41_v50.py`，结果在 `results/v50_complexity/`）：普通 MLP 在随机划分、留基座、留叶轮和 A/B 上对总级/31 带的 MAE 约 0.1–0.4 dB，BPF 突出度约 0.8–1.6 dB；总级接近线性，BPF 是主要非线性目标。该数据当前是确定性的、没有测量/样件随机变异，因此**不是**一个“MLP 难以拟合”的数据集。详见 `docs/14_v50_implementation.md` §6.2。

## 7. 验证与限制

- `audit/verify.py` 覆盖：REV 阻力参数回收、管道 TMM 行列式、相干/互谱干涉、Welch 1 Pa RMS、A 计权、13 套几何可制造性、30 个中心工况电压/压力残差、BPF 合成纯音、板模态。
- `audit/audit_dataset.py` 覆盖：频率轴/谱形状/有限性、OASPL/倍频程/BPF 重构残差、风机—系统压力平衡、电机电压平衡、源功率/轴功范围、几何/划分/清单/掩码一致性。
- **未完成**：真实 CAD/测绘、芯体微几何、电机电磁结构、材料/台架边界；OpenFOAM/ANSYS/COMSOL 的 RANS/URANS/LES/FEA 算例；网格/时间收敛；与实测的物理确认；V5-M/V5-H 锚点。任何绝对精度声明都必须等这些工作完成。
- 由于没有高保真锚点，本包不做“多保真修正”，不把插值样本标成直接求解。`multifidelity/` 仅保留接口与拒绝外推的策略。
