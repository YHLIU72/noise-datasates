# V5.0-L 验证与审计摘要

本目录记录 **代码/数值验证** 与 **数据一致性审计**，不是物理确认。

## 结果

| 项目 | 结果 |
|---|---|
| `verification.json` | 10/10 通过 |
| `audit_report.json` | 35/35 通过 |
| `external_trends.json` | V5 C3 速度斜率 51.2 dB/decade vs Grigg 数字化曲线 55.4 dB/decade |
| `comsol_verification.json` | COMSOL 6.4 `open_pipe.mph` Study 1/3 收敛（7.1 s / 4.1 s） |

## 覆盖内容

- REV 阻力参数回收、TMM 行列式、相干/互谱干涉、Welch 1 Pa RMS、A 计权。
- 13 套叶型可制造性、30 个中心工况电压/压力残差、BPF 合成纯音、板模态。
- 频率轴/谱形状/有限性、OASPL/31 带/BPF 重构、风机—系统压力平衡、电机电压平衡。
- 源功率/轴功范围、几何/划分/清单/掩码/HDF5 一致性。

## 未覆盖

- 与真实 HVAC 样机的绝对声级/频谱对比。
- RANS/URANS/LES/FEA 网格与时间收敛。
- 芯体微几何、电机电磁、材料/支承/台架边界。
- V5-M/V5-H 高保真锚点或多保真修正。

在没有上述证据前，不得把本数据表述为实测、CFD/FEA 或“已验证绝对精度”。
