# V5.0-L 数据审查结果总结

- 审查日期：2026-12-13
- 数据版本：`5.0.0-L`（V5-L 降阶物理合成）
- 数据目录：`data/v50/v50_L_rom/`、`data/v50/v50_L_rom_unseen_ab/`
- 代码：`src/v50/`
- 相关提交：`f1aca6a`（数据与代码）、`a2e78f8`（复杂度/MLP 探针）
- 审查性质：**代码/数值验证 + 数据一致性审计 + 可学习性探针**；不是物理确认，也不是实测复核。
- 路径说明：本文中的仓库路径除特别注明外均相对仓库根目录。

---

## 0. 审查结论（TL;DR）

| 维度 | 结论 | 等级 |
|---|---|---|
| 文件完整性 | 主数据 24/24、A/B 23/23 文件齐全 | ✅ 通过 |
| 数据一致性 | 35/35 审计项通过（主数据与 A/B 均为 35/35） | ✅ 通过 |
| 代码/数值验证 | 10/10 通过 | ✅ 通过 |
| 来源与保真度标注 | `physics_hybrid_synthetic` / `L_rom` / `reduced_order_closure` 完整 | ✅ 通过 |
| V5.0 符合性 | 执行 V5-L；V5-M/V5-H 未执行 | ⚠️ 有条件通过 |
| 物理确认 | 无同平台实测对比 | ❌ 未执行 |
| ML 拟合难度 | 普通 MLP 可轻易拟合 | ⚠️ 低 |
| 建议用途 | 降阶 ROM 数据集、可复现实验、敏感性/消融、流程验证 | ✅ 可用 |
| 不建议用途 | 宣称实测/CFD/FEA/高保真；作为“MLP 难以拟合”的基准 | ❌ 禁止 |

**一句话结论：** 这版数据是**内部一致、来源标注完整、可复现的 V5-L 降阶合成数据集**；它不是实测、不是 CFD/FEA、不是 V5-M/V5-H 高保真数据库，也不是一个统计上困难到普通 MLP 无法拟合的数据集。

---

## 1. 审查对象与方法

### 1.1 审查对象

| 对象 | 内容 |
|---|---|
| 主数据 | `data/v50/v50_L_rom/`：117 配置 × 30 工况 = 3510 条 |
| 未见结构 | `data/v50/v50_L_rom_unseen_ab/`：HVAC-NEW-A/B × 30 = 60 条 |
| 代码 | `src/v50/`：几何、平均流/电机、尾迹/宽频、声学/结构、相干合成、虚拟仪器、数据驱动、审计 |
| 文档 | `docs/14_v50_implementation.md`、`docs/15_field_dictionary_v50.md`、`src/v50/README.md` |
| 验证/审计 | `data/v50/v50_L_rom/validation/`、`data/v50/v50_L_rom_unseen_ab/validation/` |
| 复杂度/ML 探针 | `analysis/mlp_probe_v50.py`、`analysis/compare_mlp_v41_v50.py`、`results/v50_complexity/` |

### 1.2 审查方法

1. **代码走查**：逐模块核对方案第 3–13 节的 V5-L 要求。
2. **数据审计**：`python -m src.v50.audit.audit_dataset`，35 项检查。
3. **代码/数值验证**：`python -m src.v50.audit.verify`，10 项检查。
4. **可学习性探针**：公开特征 + 普通 MLP，随机划分、留基座、留叶轮、A/B、无工作点、全谱。
5. **外部趋势对照**：Grigg 数字化曲线的速度斜率（仅趋势）。
6. **外部求解器冒烟**：COMSOL 6.4 `open_pipe.mph` Study 1/3（仅管道声学工作流，不是 HVAC 验证）。

### 1.3 审查边界

- 没有真实 HVAC 样机的实测数据，无法做方案 §14.2 的整机频谱物理确认。
- 没有 V5-M/V5-H 的 RANS/URANS/LES/FEA/CAA 算例，无法验证高保真锚点或做多保真修正。
- 本审查的所有“通过”仅表示**代码/数值/内部一致性**，不表示物理精度。

---

## 2. 交付物与规模

| 文件 | 行/形状 | 说明 |
|---|---|---|
| `runs.csv` | 3510 × 128 | 工况、工作点、声学标签、31 带、BPF、来源/保真度字段 |
| `designs.csv` | 117 × 78 | 冻结 DOE、实际叶型/蜗壳几何、材料/电机/CAD/零件 ID |
| `runs_reference.csv` | 3510 × 51 | 无测量误差工作点、部件压降、尾迹、声源功率、纯音参考（仅审计） |
| `design_summary.csv` | 117 × 49 | C1 主工况 6 挡汇总 |
| `freq_Hz.npy` | (4996,) | 20–20000 Hz，4 Hz |
| `spectra_measured_dB.npy` | (3510, 4996) float32 | 虚拟仪器输出，dB re 20 µPa/bin |
| `spectra_virtual_instrument_dB.npy` | (3510, 4996) | 同一数组的别名 |
| `spectra_physical_Pa2.npy` | (3510, 4996) float32 | 虚拟仪器前逐频点均方声压 |
| `spectra_fidelity_mask.npy` | (3510, 4996) uint8 | 1=closure（≤10 kHz），0=unresolved（>10 kHz） |
| `sources.h5` | (3510, 5, 256) | 5 类宽频机制源功率谱（粗频轴） |
| `operators.h5` | (3510, 512) | 出口/进口/壳体/芯体复传递与腔体阻抗（512 点） |
| `geometry.h5` | 117 × 257 × 2 | 叶型中弧线/上下表面/厚度 |
| `case_manifest.jsonl` | 3510 行 | 输入哈希、版本、模块保真度、验证状态 |
| `split.json` | — | 基座留组、留叶轮、留工况组、联合留组、unseen |
| `uncertainty.csv` | 8 行 | 各模块标准不确定度假设（`U-V5L-001`） |
| `metadata.json` | — | 来源、闭合、限制、版本、声明 |

A/B 包为 60 条记录、2 个设计，文件结构与主数据一致。

---

## 3. 数据质量与一致性

### 3.1 审计结果：35/35 通过

主数据与 A/B 均运行同一审计脚本，均为 **35/35 通过**。关键残差：

| 检查项 | 结果 | 最大残差/说明 |
|---|---|---:|
| OASPL 由谱重构 | 通过 | 5.0e-5 dB |
| A 计权 OASPL 重构 | 通过 | 5.0e-5 dB |
| 31 个 1/3 倍频程重构 | 通过 | 5.2e-5 dB |
| `TO_full_*` 与 `TO_*` 非边缘带一致 | 通过 | 1.0e-4 dB |
| BPF 指标重构 | 通过 | 6.6e-3 dB |
| BPF 频率 = 叶片数 × rpm/60 | 通过 | 3.2e-3 Hz |
| 风机静压 = 系统压降 | 通过 | 0.0 Pa（稳定交点） |
| 电机电压平衡 | 通过 | 6.4e-5 V |
| 纯音检出标志一致 | 通过 | 0 条不一致 |
| 频率轴 | 通过 | 4996 点，20–20000 Hz，4 Hz |
| 谱形状/有限性 | 通过 | (n, 4996)，全部有限 |
| 物理谱非负 | 通过 | min ≥ 0 |
| 掩码 | 通过 | >10 kHz 全 0，≤10 kHz 全 1 |
| 工况完整性 | 通过 | 每设计 30/30 |
| 重复记录 | 通过 | 0 条 |
| 划分互斥/覆盖 | 通过 | train/val/test/unseen 互斥且覆盖全部设计 |
| manifest 数量/来源 | 通过 | 3510 行，64 字符输入哈希，`fidelity=L_rom` |
| 几何可制造性 | 通过 | `passage_min > 0`，`0 < B2 < 0.40` |
| HDF5 结构 | 通过 | sources/operators/geometry 维度匹配 |
| 不确定度表 | 通过 | 8 个模块条目 |

### 3.2 代码/数值验证：10/10 通过

| 检查 | 结果 |
|---|---|
| REV 阻力参数回收（Darcy-Forchheimer） | 通过，`invK=2e7`、`CF=300`，残差 5.7e-14 |
| 无损管道 TMM 行列式 | 通过，最大误差 1.1e-16 |
| 相干/互谱两源干涉 | 通过，同相 4、反相 0 |
| Welch 1 Pa RMS + 31 带能量积分 | 通过，LZ=93.9794 dB，频带能量误差 0 |
| A 计权 1 kHz | 通过，0.00014 dB |
| 13 套叶型几何 | 通过，最小通道间隙 2.77 mm |
| 活塞辐射阻抗 | 通过，实部非负 |
| 中心设计 30 工况工作点 | 通过，电压残差 3.6e-15 V、压力残差 6.3e-8 Pa |
| BPF 合成纯音指标 | 通过，突出度 50 dB、检出 true |
| 等效板模态 | 通过，f11=76.97 Hz |

### 3.3 统计范围

| 指标 | 主数据（3510） | A/B（60） |
|---|---:|---:|
| 设计数 | 117 | 2 |
| OASPL_dBA | 41.97–71.68（中位 62.42） | 42.55–71.09 |
| BPF 启发式检出率 | 50.6% | 53.3% |
| BPF 突出度中位数 | 6.58 dB | 6.84 dB |
| 转速 | 1076–4177 r/min | 1132–4072 r/min |
| 风量 | 87.7–594.4 m³/h | 92.6–589.8 m³/h |
| 源功率/轴功 | 4.37e-8–6.52e-7 | 4.81e-8–6.20e-7 |
| 风机效率 | 0.426–0.577 | — |
| 限功率 / 限流记录 | 192 / 156 | — |
| 拒绝记录 | 0 | 0 |

### 3.4 来源与可追溯性

每条 `runs.csv` 记录包含：

- `data_origin = physics_hybrid_synthetic`
- `fidelity = L_rom`
- `solver_status = reduced_order_closure`
- `uncertainty_id = U-V5L-001`
- 逐模块保真度：`aero_fidelity`、`tone_fidelity`、`broadband_fidelity`、`transfer_fidelity`、`structure_fidelity`、`motor_fidelity`、`measurement_fidelity`
- `geometry_hash`、`motor_id`、`cond_version`

每条 `case_manifest.jsonl` 记录包含输入哈希、求解器版本、模块保真度、`f_max_resolved_Hz=10000`、验证状态。SHA256 清单：`data/v50/checksums_v50_dataset.txt`（24 个文件）、`data/v50/checksums_v50_unseen_ab.txt`（23 个文件）。

---

## 4. 与 V5.0 方案的符合性

### 4.1 三层体系：执行的是 V5-L

| 层级 | 是否执行 | 说明 |
|---|---|---|
| **V5-L** | ✅ 本次执行 | 1D/准 3D 平均流 + 损失闭合 + 尾迹输运 + TMM/模态 + 板壳模态；可在个人笔记本运行 |
| **V5-M** | ❌ 未执行 | 三维稳态 RANS + 全周滑网 URANS + FEM/模态声学 |
| **V5-H** | ❌ 未执行 | LES/IDDES 宽带锚点 + CAA/BEM + 结构 FE |

方案第 17 节本身也明确列出：真实 CAD、OpenFOAM/ANSYS/COMSOL 算例、网格/时间收敛、LES/CAA/FEA、实测标定均未完成。因此本次交付只能定位为 V5-L。

### 4.2 逐项符合性

| 方案要求 | 本次实现 | 状态 |
|---|---|---|
| §4 参数化叶型、弦长/稠度/堵塞/最小间隙、蜗壳面积律、芯体 REV | `geometry/`、`geometry.h5` | ✅ 参数化虚拟平台，不是实物 CAD/测绘 |
| §5 速度三角形、Euler 功、损失、支路阻力、风机—系统稳定交点、电机+热平衡 | `aero/`、`motor/` | ✅ 1D 降阶，不是 3D RANS |
| §6.3 尾迹对流—扩散 + 蜗舌非定常载荷 | `unsteady/wake.py`、Sears 响应、`C_tongue` | ✅ 机理模型，不是 URANS |
| §7 宽频声源 | Goody/Amiet 型 + 5 类机制 + `eta_bb` | ⚠️ 半经验闭合，不是 LES/FW–H |
| §8 声学传递 | TMM + 粘热芯体 + 高阶模态 + 腔体 Green 函数 | ⚠️ >1.2 kHz 用扩散场/SEA 闭合；不是声学 FEM/BEM |
| §9 结构 | 等效简支板 16 模态 + 辐射效率 | ⚠️ 不是结构 FE/模态试验 |
| §10 相干/互谱 | 纯音复幅值相干叠加；宽频按机理不相干功率相加 | ⚠️ 只实现对对角 CSD；没有完整互谱矩阵 |
| §10.3 4 Hz / 31 带 / BPF 指标 | ✅ | ⚠️ 直接生成平滑 PSD；没有时域波形/Welch 随机实现 |
| §10.4 物理谱 + 虚拟仪器 | `spectra_physical_Pa2.npy` + `spectra_virtual_instrument_dB.npy` | ✅ 背景/自噪声固定，无随机抽样 |
| §13 数据接口/保真度/清单/划分 | ✅ | ⚠️ mask 只有 0/1 两级；`operators.h5` 只存 512 点 |
| §13.2 样件公差/装配变异/重复测量 | ❌ 未实现 | 每个 design+cond 只有一条确定性记录 |
| §14 物理确认 | ❌ 未做 | 只有代码/数值验证 + 内部审计 |
| §11 V5-M/H 锚点与多保真修正 | ❌ 未做 | 无锚点时拒绝外推 |

### 4.3 V5-L 内部的主要简化

1. **宽频源不相干相加**：`P_psd += psd * (power_transfer_out + power_transfer_in)`，没有跨源互谱；只有纯音路径保留相干相位。位置：`src/v50/coupling/response.py:86`。
2. **芯体用管道面积替换**：`evap_eff = replace(flow.evap, area_m2=flow.outlet_duct_area_m2)`，避免把芯体当成突扩腔；代价是失去芯体横截面突变的高阶散射。位置：`src/v50/acoustics/network.py:133`。
3. **1.2 kHz 以上扩散场混合**：用 SEA/扩散场闭合替代单模态放大；避免虚假窄峰，但不是完整高阶模态传播。位置：`src/v50/acoustics/network.py:193`。
4. **等效板结构**：16 模态简支板，不是实际壳体 FE 或模态试验。位置：`src/v50/structure/plate.py:33`。
5. **二值保真度掩码**：只有 0/1，不是方案建议的四级 `direct_resolved/interpolated/closure/unresolved`。位置：`src/v50/dataset/bbd.py:47`、`:400`。
6. **512 点算子归档**：`operators.h5` 存 512 点复传递，不是完整 4 Hz 算子/模态基。位置：`src/v50/dataset/bbd.py:598`。
7. **>10 kHz 未解析**：`f_unresolved_above=10000`；`TO_full_20000Hz` 由内部 16–22.5 kHz 频轴计算，因此包含 unresolved 闭合内容。位置：`src/v50/dataset/bbd.py:62`、`:280`、`:400`。
8. **无样件/测量随机变异**：代码中唯一的 `rng` 未被使用；没有公差、重复装夹、Welch 随机段或样件间差异。位置：`src/v50/dataset/bbd.py:169`。
9. **无高保真锚点**：`multifidelity/anchors.py` 在无锚点时 `raise`，拒绝外推。位置：`src/v50/multifidelity/anchors.py:29`。
10. **COMSOL 只跑了教程**：`open_pipe.mph` Study 1/3 收敛（7.1 s/4.1 s），不是 HVAC 几何，也未参与标定。

### 4.4 符合性结论

- 按方案第 3 节的 **V5-L 分支、数据接口、来源与保真度标记**：架构上符合。
- 按方案第 5–9 节的 **三维 RANS/URANS/LES/CAA/FEA 高保真求解**：不符合，也未声称符合。
- 按方案 §13.2 的 **样件公差/装配/重复测量随机性**：不符合；这是当前数据统计上过于干净的直接原因。

---

## 5. 数据复杂度评估

### 5.1 规模与结构

| 维度 | 数值 |
|---|---|
| 设计因子 | 5 个：`b2_mm`、`D1_D2`、`beta2_deg`、`tongue_gap_ratio`、`evap_thk_mm` |
| 配置 / 工况 / 记录 | 117 × 30 = 3510 |
| 输出谱 | 4996 点；20–10 kHz 为 closure 频带（2496 点） |
| 标签 | OASPL、31 带、6 阶 BPF + 电机换向纯音、BPF 突出度/峰值/背景/积分级 |
| 机制 | 5 类宽频 + 1 类尾迹纯音 + 电机纯音 + 3 条传递路径 |

### 5.2 谱形复杂度（20–10 kHz，减去每谱均值）

| 指标 | V5.0-L | V4.1 trim6 |
|---|---:|---:|
| 谱形粗糙度（二阶差分 std） | **0.227 dB** | 0.926 dB |
| 每谱 >6 dB 局部峰数（中位） | **3** | 237 |
| 谱形 PCA rank95 / rank99 | **9 / 55** | 21 / ≥121 |
| 达到 1 dB 重构 RMSE 所需主成分 | 28 | 28 |
| 原始谱 PCA rank95 / rank99 | 1 / 2 | 2 / 8 |

V5 的谱**比 V4.1 更光滑、更低秩**。V4.1 的高秩主要来自随机谱纹理；V5 的复杂在方程里，不在数据熵里。

### 5.3 方差分解

| 标签 | 工况解释方差 | 设计解释方差 | 工况内设计 std（中位） |
|---|---:|---:|---:|
| `OASPL_dBA` | **99.5%** | 0.04% | **0.57 dB**（0.18–1.29） |
| `BPF_prominence_dB` | 14.4% | **57.2%** | **4.75 dB**（2.0–8.3） |

- 总级主要由转速/工况决定；几何设计只带来亚 dB 到 1 dB 多的差异。
- **BPF 突出度才是几何→噪声的主信号**；若研究问题是“几何映射”，应以 BPF/纯音为主标签。

### 5.4 确定性

将中心设计 `I13_B5` 的 30 个工况用不同 seed（999）重新生成，与主数据逐位比较：

```
max |ΔS| = 0.0 dB
bit-identical = True
```

当前数据没有不可约噪声；给定 `design_id + cond_id`，输出唯一确定。

---

## 6. MLP 可学习性评估

### 6.1 测试设置

- 仅使用 `runs.csv` + `designs.csv` 的公开特征；**不使用** `runs_reference.csv`。
- MLP：128–64–ReLU、Adam、早停；目标：OASPL、31 个 1/3 倍频程、BPF 突出度。
- 对照：Ridge 线性基线、工况均值基线、V4.1 同特征同模型。

### 6.2 结果

| 任务 | OASPL_dBA MAE | 31 带平均 MAE | BPF 突出度 MAE |
|---|---:|---:|---:|
| V5 随机 80/20 | **0.14 dB** | **0.20 dB** | **0.95 dB** |
| V5 留基座（9 折） | 0.12 dB | 0.17 dB | 0.85 dB |
| V5 留叶轮（13 折） | 0.19 dB | 0.25 dB | 1.45 dB |
| V5 训练主库 → A/B | 0.10 dB | 0.16 dB | 0.84 dB |
| V5 无工作点、留叶轮 | 0.33 dB | 0.39 dB | 1.58 dB |
| V5 全谱 624 点（随机划分） | — | **0.20 dB（全谱）** | — |
| V4.1 随机 80/20 | 0.63 dB | 0.73 dB | 0.55 dB |
| V4.1 留基座（9 折） | 1.65 dB | 2.42 dB | 1.27 dB |
| V4.1 留叶轮（13 折） | 1.28 dB | 1.71 dB | 1.21 dB |

线性基线：

| 模型 | OASPL MAE | BPF MAE |
|---|---:|---:|
| Ridge（V5） | **0.12 dB** | 2.22 dB |
| MLP（V5） | 0.14 dB | **0.95 dB** |

### 6.3 解释

- **总级几乎线性**：Ridge 甚至优于 MLP；转速/工况主导。
- **BPF 突出度是唯一明显非线性的目标**：MLP 0.95 dB vs Ridge 2.22 dB。
- **V5 比 V4.1 更容易拟合总级/频带**；V4.1 的隐藏潜变量和随机谱纹理增加了不可约误差。
- **A/B 是插值型新组合**，不是跨平台泛化；0.10 dB 的 OASPL 误差不能证明强泛化。
- 这组数字衡量的是“均值函数可学习性”，**不是物理真实度**。

---

## 7. 主要问题与风险

| 优先级 | 问题 | 影响 | 建议 |
|---|---|---|---|
| **P0** | 无同平台实测物理确认 | 不能宣称绝对精度或“比 V4.1 更真实” | 获取 3–6 转速实测；按 §14.4 对齐工况/测点 |
| **P0** | V5-M/V5-H 未执行 | 数据库不是高保真 CFD/FEA | 明确发布为 V5-L；不要用 `numerical_simulation` 标签 |
| **P1** | 无样件公差/装配/重复测量变异 | 数据确定性，无不可约噪声；MLP 极易拟合 | 按 §13.2 加入部件级公差与重复测量 |
| **P1** | 宽频 CSD 只有对角项 | 多源宽带相干/干涉缺失 | 有 CFD 压力场后补互谱/SPOD；当前明确标为不相干 |
| **P1** | >10 kHz 未解析；`TO_full_20000Hz` 含 unresolved | 高频标签不可当高保真 | 使用掩码；或在发布版中截断高频带 |
| **P2** | 芯体面积替换/扩散场混合/等效板 | 传递与结构细节简化 | 用阻抗管/FEM/模态试验替换 |
| **P2** | `operators.h5` 仅 512 点；mask 仅 0/1 | 审计/复现能力受限 | 存完整 4 Hz 算子或按需低秩基；扩展四级掩码 |
| **P2** | COMSOL 仅跑 `open_pipe` 教程 | 外部求解器验证不覆盖 HVAC | 建 HVAC 中心几何 RANS/声学先导 |
| **P3** | 文档/字段字典歧义 | 高频使用误解 | 已在 `docs/15` 增补高频注意；发布时保留 |

---

## 8. 使用建议

### 8.1 作为机器学习数据集

- **输入特征**：`designs.csv` 结构参数 + 工况设定 + 工作点观测量（`rpm_meas`、`Q_meas_m3h`、`dP_fan_static_Pa`、`I_meas_A` 等）。
- **预测标签**：`OASPL_dB/A`、`TO_*`（31 带）、`BPF_prominence_dB`/`BPF_tone_SPL_dB`。
- **不要作为输入**：`runs_reference.csv`、`spectra_physical_Pa2.npy`（若目标是从观测谱预测）。
- **高频**：>10 kHz 必须按 `spectra_fidelity_mask.npy` 加权或截断。
- **划分**：至少报告留基座、留叶轮、A/B 三组结果；随机 80/20 只能作为插值参考。
- **结论表述**：不要写“普通 MLP 无法拟合”；当前结果正好相反。

### 8.2 作为论文/发布数据

- 发布标签建议：`dataset-v5.0-L`。
- 必须保留：`data_origin`、`fidelity`、`solver_status`、`uncertainty_id`、逐模块 `*_fidelity`、manifest、掩码。
- 必须声明：不是实测、不是 CFD/FEA、>10 kHz 未解析、无物理确认。
- 若论文需要“高保真”或“复杂数据”：先完成 P0/P1 项，否则结论只能限于 V5-L 虚拟平台。

### 8.3 下一步升级路线

1. **V5-L-v2（低成本、但统计上更真实）**：按 §13.2 加入叶片厚度/端隙/蜗舌加工/芯体孔隙率/绕组温度公差；每设计 2–3 个样件 + 重复装夹；生成真实 Welch 随机段。这会产生不可约方差，使 MLP 不再轻易达到 0.1 dB。
2. **V5-M 先导**：中心叶轮 I13/B5 + 3 个间隙，做稳态 RANS 性能图与全周 URANS 蜗舌/叶片壁压；先做三网格/三时间步收敛。
3. **V5-H 锚点**：6–12 个 LES/IDDES 代表工况，校正壁压互谱/宽带；独立 2–4 个保留锚点。
4. **物理确认**：同平台 HVAC 台架 3–6 转速，至少一组不同蜗舌/叶轮；记录风量、全压、电流、实际 RPM、窄带 SPL。
5. **多保真修正**：按 §11.2 的 `z_H=ρz_M+δ` 做配对修正；在独立锚点验证后再更新 `fidelity`/`solver_status`/mask。

---

## 9. 审查结论与放行建议

| 项目 | 结论 |
|---|---|
| 数据完整性 | 通过 |
| 内部一致性 | 通过 |
| 代码/数值验证 | 通过 |
| 来源/保真度标注 | 通过 |
| V5.0 完整符合性 | 不通过（仅 V5-L） |
| 物理确认 | 未执行 |
| ML 难度 | 低 |
| **放行建议** | **可作为 V5-L 降阶合成数据集发布/使用；不得标为实测、CFD/FEA 或高保真** |

**放行条件：**

1. 所有对外材料保留 `physics_hybrid_synthetic` / `L_rom` / `reduced_order_closure` 标签。
2. 高频标签必须结合 `spectra_fidelity_mask.npy` 和 `high_frequency_note`。
3. 论文/报告不得使用“MLP 无法拟合”“高保真 CFD 数据”“实测验证”等表述。
4. 若需升级为 V5-M/V5-H，必须完成相应的 CAD、网格/时间收敛、独立锚点和物理确认，并重新审查。

---

## 附录 A：文件与校验

| 内容 | 路径 |
|---|---|
| 主数据 | `data/v50/v50_L_rom/` |
| A/B 数据 | `data/v50/v50_L_rom_unseen_ab/` |
| 对外小表包 | `data/deliverable/dataset_v50_public/`、`data/deliverable/dataset_v50_unseen_ab/` |
| 主数据校验 | `data/v50/checksums_v50_dataset.txt`（24 文件） |
| A/B 校验 | `data/v50/checksums_v50_unseen_ab.txt`（23 文件） |
| 验证/审计 | `data/v50/v50_L_rom/validation/` |
| MLP 探针 | `analysis/mlp_probe_v50.py`、`analysis/compare_mlp_v41_v50.py` |
| 探针结果 | `results/v50_complexity/probe.json`、`mlp_compare.json`、`determinism.json`、`mlp_no_op_group_cv.json` |
| 实施说明 | `docs/14_v50_implementation.md` |
| 字段字典 | `docs/15_field_dictionary_v50.md` |

## 附录 B：复现命令

```powershell
# 主数据（3510 条）
python -m src.v50.dataset.bbd --out data\v50\v50_L_rom

# A/B（60 条）
python -m src.v50.dataset.unseen --out data\v50\v50_L_rom_unseen_ab

# 代码/数值验证
python -m src.v50.audit.verify --out data\v50\v50_L_rom

# 数据审计
python -m src.v50.audit.audit_dataset data\v50\v50_L_rom

# 复杂度 / MLP 探针
python analysis\mlp_probe_v50.py
python analysis\compare_mlp_v41_v50.py

# 外部趋势对照
python analysis\compare_grigg_v50.py --data data\v50\v50_L_rom --out data\v50\v50_L_rom\validation\external_trends.json
```

---

**审查人：** AI assistant（Copilot SDK in VS Code）
**审查日期：** 2026-12-13
**下次审查触发条件：** 加入样件公差/重复测量、完成 V5-M 先导或 V5-H 锚点、获得同平台实测、或修改任何闭合参数后重新生成数据。
