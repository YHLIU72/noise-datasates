# 汽车 HVAC 裸总成噪声数据库 v4.0

本仓库包含真实汽车 HVAC 噪声实测数据、实测资料复核记录，以及 v4.0 参考数据生成器。两类数据分别标注来源，便于复核和使用。

## 真实实测噪声数据

实测资料来自 Grigg 等人在独立汽车 HVAC 总成上的实验。论文报告了声学室内、距总成 1 m 的多转速测量。本仓库从论文图 5(b) 的全内循环、吹脚、后侧曲线提取了 1,000 至 4,000 rpm 共七个转速点的 A 计权声级。CSV 保留读数、原图像素位置、读图误差余量和 DOI，复读脚本核对出版社 PNG 的 SHA-256。数值属于论文实测曲线的数字化读数，读图误差与原试验的仪器不确定度分别处理。[论文 DOI](https://doi.org/10.3390/app11219811)

## v4.0 生成数据库的来源

完整 v4.0 参考库包含 60 台参数化虚拟总成、每台 84 个工况，共 5,040 条**模型生成的合成记录**。这部分不是实测记录。它用于算法开发、敏感性分析和仿真域预训练。针对具体样机的绝对声级预测还需配对试验标定。

v4.0 参考模型包含气动工作点求解、六个互斥声源分量、窄带与 1/3 倍频程能量计算，并按总成划分训练、选模和测试数据。完整假设、方程、字段、适用范围和诊断结果见[方案](02_v4完整方案.md)。文献和验证设计见[实测文献与验证报告](03_实测文献与验证.md)。

## 84 工况与入口压力/流量表

[下载 Excel 表](metadata/汽车HVAC_60台总成_84工况_入口压力和流量.xlsx)。工作簿包含 60 台参数化虚拟总成的结构参数、84 个工况定义，以及 5,040 条逐台逐工况的入口表压、绝对压力和气流量（m³/s、L/s）。

压力与流量是 v4.0 未校准模型的计算结果，不是实测值；此表不包含噪声声级或频谱。汽车 HVAC 论文曲线的真实实测读数仍单独列于 grigg_fig5b.csv。

## 获取完整数据

完整 ZIP 数据库约 271 MiB，作为本仓库 GitHub Releases 中 v4.0 版本的 v4_synthetic_5040.zip 附件发布。ZIP 内含 v4_reference_full/manifest.json、公共频轴及 60 个样机分片。可从[项目 Releases 页面](https://github.com/YHLIU72/noise-datasates/releases)下载。GitHub 单个 Release 附件上限为 2 GiB。[GitHub Releases 文档](https://docs.github.com/en/repositories/releasing-projects-on-github/about-releases)

发布包 SHA-256：

~~~text
E629A2DCB1DC395C194CCD7262CE27C8B1C1983A7F482A81B6F465A18B432CFE
~~~

下载后可在 PowerShell 中执行以下命令核对：

~~~powershell
Get-FileHash .\v4_synthetic_5040.zip -Algorithm SHA256
~~~

README、报告、代码和 CSV 保存在本仓库 Git 历史中。完整数据库 ZIP 作为 Release 附件提供下载。

## 复现

需要 Python、NumPy 和 SciPy。数字化论文图还需要 Pillow。

~~~text
python -m pip install numpy scipy pillow
python hvac_v4.py --check
python hvac_v4.py v4_reference_full --full
python check_v4.py v4_reference_full v4_checks_local.json
python audit_v3.py v3_original.md --quick
~~~

解压 Release 数据后，先查看 v4_reference_full/manifest.json。样机分片是 NumPy NPZ 文件，可通过 numpy.load(..., allow_pickle=False) 读取。样本键、字段定义和完整示例见[方案第 5 节](02_v4完整方案.md)。

数字化读数可按论文原图复核。下载出版方图 5 的原始 PNG 后运行：

~~~text
python digitize_grigg.py applsci-11-09811-g005.png grigg_fig5b_repeat.csv
~~~

## 主要文件

| 文件 | 内容 |
|---|---|
| 01_v3审查.md | 原稿理论、公式、经验系数、代码及运行结果审查 |
| 02_v4完整方案.md | v4.0 理论、假设、数据字段、适用范围和复现步骤 |
| 03_实测文献与验证.md | 汽车 HVAC 实测文献、读图对照及验证设计 |
| hvac_v4.py | v4.0 参考数据生成器 |
| check_v4.py、v4_checks.json | 全库数值检查及已保存结果 |
| audit_v3.py、v3_diagnostics.json | v3.0 诊断工具与结果 |
| v3_original.md、v3_parameter_index.csv | 审查输入原稿及参数索引 |
| grigg_fig5b.csv、digitize_grigg.py | 真实实测曲线读数与复读脚本 |
| 实测转速趋势对照.png | 公开实测与 v4.0 转速增量对照图 |

本仓库尚未指定软件或数据再分发许可。
