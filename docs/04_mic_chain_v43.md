# 汽车 HVAC v4.3 麦克风采集链路频谱

## 目的与数据属性

v4.3 从 v4.2 的八个设备声源分量和共享环境背景谱出发，频域合成一个后侧 1 m 测点的 B&K 4190 + 2669 + 理想 24 位 ADC 采集链路。输出仍是 20–10,000 Hz、4 Hz 间隔、2,496 个频点；完整版本对应原 60 台虚拟总成和每台 84 个工况，共 5,040 条记录。

**v4.3 是基于真实设备规格和典型曲线的频域合成，不是麦克风实录，也不是目标样机的标定测量。** 麦克风序列号响应、前置放大器实测噪声、采集卡真实输入噪声、房间背景和总成声压均未取得配对实测数据。数值只能作为带仪器链路先验的模拟谱使用。

## 采集链路

### 灵敏度与频响

4190 标称灵敏度取 50 mV/Pa；2669 的典型负载衰减取 −0.2 dB，因此本模型使用

\[
S_\mathrm{eff}=0.050\times10^{-0.2/20}=0.04886\ \mathrm{V/Pa}.
\]

总成直达声采用 4190 带保护网的 0° 自由场典型响应；房间背景采用随机入射典型响应。两条曲线以 250 Hz 参考灵敏度为基准，在对数频率轴上插值。低频再乘 1.5 Hz 一阶高通幅值项；20 Hz 处约 −0.024 dB，不实施论文后处理的 150 Hz 高通。响应锚点是手册典型曲线的近似读图，不替代出厂校准表。

在每一频格的电压均方域中合成：

\[
V_k^2=S_\mathrm{eff}^2\left(P_{d,k}^2H_{ff,k}^2+P_{b,k}^2H_{ri,k}^2+P_{m,k}^2\right)+V_{q,k}^2,
\]

其中设备声压能量为 \(P_d^2\)，房间背景能量为 \(P_b^2\)，组合自噪声输入等效声压能量为 \(P_m^2\)，\(H_{ff}\) 和 \(H_{ri}\) 分别为自由场与随机入射响应的幅值传递函数。报告用麦克风等效输入声压 \(P_\mathrm{eq,k}^2=V_k^2/S_\mathrm{eff}^2\)，以及自由场校正声压 \(P_\mathrm{report,k}^2=V_k^2/(S_\mathrm{eff}^2H_{ff,k}^2)\)。

### 4190 + 2669 自噪声

程序将 B&K 手册图 4.16 的 1/3 倍频程曲线近似读数（dB SPL/带）转成 Pa²/带，再除以各带实际宽度形成 Pa²/Hz 密度，并按频带分配到 4 Hz 格。由于图形读数有数字化误差，生成前对整条密度曲线施加一个很小的对数频率倾斜和总比例系数，使 20 Hz–20 kHz 的积分与手册表 4.4 的 17.0 dB Lin、15.0 dB(A) 一致。该处理只复核厂家整体参考值，不代表特定 4190/2669 样机的校准结果。完整近似读数和校正曲线写入输出文件。

### ADC 与 Welch 频谱近似

ADC 采用 48 kHz、±5 V、理想 24 位量化。只加入理想均匀量化白噪声，不模拟模拟前端噪声、失真、削波或抖动。频域窗展宽使用归一功率核 \([1/6,2/3,1/6]\)；宽带能量按 22 次等效平均生成均值为 1 且相邻频格相关的 Gamma 起伏，阶次线只做窗核展宽。设置等效参考记录 3 s、12,000 点段长、50% 重叠。该步骤是 Welch 估计的频域近似，不生成时域样本，也不表示逐点复现了 SciPy Welch 窗的精确旁瓣。

### 频格宽度与计权

频率标签每 4 Hz 一格。用于功率积分时，20 Hz 和 10 kHz 两个边界格按 2 Hz 有效宽度处理，其余格按 4 Hz 处理，和 v4.2 的频域投影一致。A/Z 计权、1/3 倍频程带级和 20–10,000 Hz 总级都从同一组频格能量计算。输出保留设备声与“4190+2669 自噪声及 ADC 底噪”的各带级差。

## 输出文件

完整目录含：

- `unit_000.npz` 至 `unit_059.npz`：逐台 84 个工况，保存原 v4.2 `sample_keys` 和 `operating`，以及麦克风电压谱、麦克风等效声压谱、自由场校正声压谱、设备分量、房间背景、自噪声、ADC 底噪、A/Z 窄带与倍频程结果。
- `axes.npz`：频率轴和倍频程轴。
- `instrument_curves_4190.csv`：0° 自由场和随机入射响应曲线。
- `self_noise_4190_2669.csv`、`self_noise_chart_approximation.csv`：自噪声密度、每格能量和图读近似值。
- `background_input_v42.npz`：本次实际使用的 v4.2 共享背景输入。
- `manifest.json`、`diagnostics.json`：来源标记、设备参数、随机种子、计算假设和诊断结果。
- `figures/`：四个 unit 000 预览工况图；吹面 2,600 rpm 图包含三次独立随机观测。

主要记录字段为 `mic_voltage_v2_nb`、`mic_equiv_p2_nb`、`report_p2_nb`、`device_component_report_p2_nb`、`background_report_p2_nb`、`mic_noise_report_p2_nb`、`adc_report_p2_nb`、`spec_nb_Z_db`、`spec_nb_A_db`、`spec_oct_window_Z_db`、`spec_oct_window_A_db`、`oaspl_20_10000_db_ZA` 和 `device_to_instrument_delta_oct_Z_db`。NPZ 读取时使用 `numpy.load(path, allow_pickle=False)`。

## 运行

预览四个工况：

```powershell
python -B hvac_generator_v43.py "C:\Users\26586\Documents\Codex\v42_reference_full_final" "C:\Users\26586\Documents\Codex\v4_3_preview_run1" --preview --seed 20261207
```

生成完整库并附带预览图：

```powershell
python -B hvac_generator_v43.py "C:\Users\26586\Documents\Codex\v42_reference_full_final" "C:\Users\26586\Documents\Codex\v4_3_full_run1" --full --with-preview --seed 20261207
```

输出目录必须尚不存在，以免覆盖已有数据。代码需要 NumPy、SciPy 和 Matplotlib。

## 依据

- [B&K 4190 产品规格](https://www.hbkworld.com/en/products/transducers/acoustic/microphone-cartridges/free-field/4190)
- [B&K 麦克风手册第 4 章](https://www.bksv.com/media/doc/be1373.pdf)：4190 典型响应、自噪声图 4.16 和表 4.4 综合自噪声参考值。
- [B&K 2669 产品资料](https://www.bksv.com/media/doc/bp1422.pdf)
- [汽车 HVAC 测量论文](https://www.fan2025.org/archives/fan2015/papers/fp-pdf-92-MINARD.pdf)：汽车 HVAC 噪声测量中使用 4190/2669 设备组合的资料；论文后处理采用的 150 Hz 高通不用于本数据。
- [SciPy Welch 文档](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.welch.html)：窗、分段与重叠概念的参考。
