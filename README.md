# 汽车 HVAC 裸总成噪声数据库与频谱生成器

本仓库包含公开论文中的汽车 HVAC 噪声实测曲线读数、实测资料复核记录、v4.0 合成参考数据库，以及 v4.1–v4.3 频谱生成器修订。实测与模型合成内容分别标注来源。

## 真实实测噪声数据

实测资料来自 Grigg 等人在独立汽车 HVAC 总成上的实验。论文报告了声学室内、距总成 1 m 的多转速测量。本仓库从论文图 5(b) 的全内循环、吹脚、后侧曲线提取了 1,000 至 4,000 rpm 共七个转速点的 A 计权声级。CSV 保留读数、原图像素位置、读图误差余量和 DOI，复读脚本核对出版社 PNG 的 SHA-256。数值属于论文实测曲线的数字化读数，读图误差与原试验的仪器不确定度分别处理。[论文 DOI](https://doi.org/10.3390/app11219811)

## v4.0 合成数据库的来源

完整 v4.0 参考库包含 60 台参数化虚拟总成、每台 84 个工况，共 5,040 条**模型生成的合成记录**。这部分不是实测记录。它用于算法开发、敏感性分析和仿真域预训练。针对具体样机的绝对声级预测还需配对试验标定。

v4.0 参考模型包含气动工作点求解、六个互斥声源分量、窄带与 1/3 倍频程能量计算，并按总成划分训练、选模和测试数据。完整假设、方程、字段、适用范围和诊断结果见[方案](02_v4完整方案.md)。文献和验证设计见[实测文献与验证报告](03_实测文献与验证.md)。

`hvac_v4.py` 包含 v4.1 八个声源分量和气动转频、Strouhal 涡流带等频谱修订；`hvac_v42.py` 在其上增加结构纹理、共享场景背景和逐记录观测起伏。v4.2 已按固定种子生成并核查完整的 5,040 条本地参考记录。GitHub Releases 中现有 ZIP 和压力/流量工作簿仍是六分量 v4.0，尚未包含 v4.2 数据；下方命令可重新生成 v4.2。可查看[同工况频谱前后对照图](figures/v41_spectrum_comparison.png)。图中 v4.1 曲线是模型生成示例，不是实测数据。

## v4.2 频域合成数据

`hvac_v42.py` 在 v4.1 的八个设备声源分量上加入总成固定纹理、统一室内背景谱和逐记录频谱起伏。频率间隔仍为 4 Hz，输出频率点 20–10,000 Hz。程序不生成时域录音，不执行 CFD 或声学求解。背景水平是相对训练组低转速设备频带中位数设定的合成先验，目标结构的绝对声级仍未校准。

生成预览和示例图：

~~~text
python hvac_v42.py v4_2_preview --preview
~~~

生成完整 60 台、5,040 个工况：

~~~text
python hvac_v42.py v4_2_reference_full --full
~~~

`v4_2_reference_full` 中的 `unit_000.npz` 至 `unit_059.npz` 保存清洁设备分量、含背景观测谱和声级字段。`background.npz` 保存共享的绝对背景谱，`axes.npz` 保存 4 Hz 频率轴，`manifest.json` 保存参数、随机种子、来源标记和背景标定规则。所有记录标记为频域合成，不标记为实测。

导出便于表格软件查看的结构、84 个名义工况和 5,040 条逐台工况表：

~~~text
python export_v42_tables.py v4_2_reference_full
~~~

命令会在数据目录中写出 `units_60.csv`、`conditions_84.csv` 和 `records_5040.csv`。记录表中的压力与流量是模型计算值；窄带谱仍保存在配套 NPZ 分片中。

## v4.3 麦克风采集链路频谱

`hvac_v43.py` 将 v4.2 的八个设备声源分量和共享背景谱接入 **B&K 4190 + 2669** 典型频响与组合自噪声，再加入理想 48 kHz、±5 V、24 位 ADC 量化底噪及频域 Welch 近似。设备声使用 0° 自由场响应，房间背景使用随机入射响应。输出保留麦克风电压折算声压谱和自由场校正声压谱，并单独保存 HVAC、背景、自噪声及 ADC 的贡献。

v4.3 是**基于真实设备规格的频域合成，不是麦克风真实录音或实测声压数据**。响应和自噪声曲线是厂家典型图的近似读数；手册的 17 dB Lin、15 dB(A) 综合自噪声参考值用于曲线整体归一。没有特定麦克风序列号、采集卡和目标总成的实测标定。完整假设、字段和限制见[《v4.3 麦克风采集链路方案》](04_v43_麦克风采集链路.md)。

预览四个工况：

~~~powershell
python -B hvac_v43.py "C:\Users\26586\Documents\Codex\v4_2_reference_full_final" "C:\Users\26586\Documents\Codex\v4_3_preview_run1" --preview --seed 20261207
~~~

生成完整 60 台、5,040 条记录并附带预览：

~~~powershell
python -B hvac_v43.py "C:\Users\26586\Documents\Codex\v4_2_reference_full_final" "C:\Users\26586\Documents\Codex\v4_3_full_run1" --full --with-preview --seed 20261207
~~~

输出目录保存原样本键和工况参数、麦克风电压谱、等效输入声压谱、校正声压谱、A/Z 计权频谱、1/3 倍频程数据、频响曲线、自噪声、背景和诊断结果。输出目录须为新路径，程序不会覆盖已有文件。完整变量定义见输出 `manifest.json` 和方案文档。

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

### v4.3 麦克风链路数据库

完整 v4.3 数据库作为[GitHub Release v4.3 附件](https://github.com/YHLIU72/noise-datasates/releases/download/v4.3/v4_3_microphone_chain_5040.zip)提供下载，压缩包约 659 MB，包含 60 台虚拟总成、5,040 个工况及采集链路曲线、清单和预览图。该库是**基于 B&K 4190/2669 典型规格的频域合成数据，不是实际麦克风录音或实测总成数据**；公开论文的真实实测曲线仍单独保存在 `grigg_fig5b.csv`。

v4.3 ZIP 的 SHA-256：

~~~text
6bee5de065b05e64e44416ec1b984043b0e2c62b937a47bb004172d0ff28df90
~~~

下载后可核对：

~~~powershell
Get-FileHash .\v4_3_microphone_chain_5040.zip -Algorithm SHA256
~~~

README、报告、代码和 CSV 保存在本仓库 Git 历史中。完整数据库 ZIP 作为 Release 附件提供下载。

## 复现

需要 Python、NumPy 和 SciPy。数字化论文图还需要 Pillow。

~~~text
python -m pip install numpy scipy pillow matplotlib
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
| 02_v4完整方案.md | v4.1 频谱修订方案；已发布数据库仍为 v4.0 |
| 03_实测文献与验证.md | 汽车 HVAC 实测文献、读图对照及验证设计 |
| hvac_v4.py | v4.1 频谱生成器与数据生成代码 |
| hvac_v42.py | v4.2 设备纹理、共享背景和测量起伏生成器 |
| hvac_v43.py | v4.3 B&K 4190/2669 麦克风和 24 位 ADC 频域链路生成器 |
| 04_v43_麦克风采集链路.md | v4.3 方程、来源、输出字段及复现命令 |
| export_v42_tables.py | v4.2 总成、工况和逐条记录 CSV 导出 |
| check_v4.py、v4_checks.json | 全库数值检查及已保存结果 |
| audit_v3.py、v3_diagnostics.json | v3.0 诊断工具与结果 |
| v3_original.md、v3_parameter_index.csv | 审查输入原稿及参数索引 |
| grigg_fig5b.csv、digitize_grigg.py | 真实实测曲线读数与复读脚本 |
| 实测转速趋势对照.png | 公开实测与 v4.0 转速增量对照图 |
| figures/v41_spectrum_comparison.png | v4.0 与 v4.1 同工况合成频谱对照图 |

本仓库尚未指定软件或数据再分发许可。
