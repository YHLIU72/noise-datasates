# HVAC V4.1 BBD 物理约束合成数据生成器

仅为未标定的 physics_synthetic 降阶模型，不是实测或 CFD/FEA 数据。
Python 3.10+ 推荐；安装 `pip install numpy pandas scipy`（SciPy >= 1.7）。
两个 Python 文件放在同一目录，运行：

```bash
python hvac_study_v41bbd.py --out v41_dataset --seed 2026
python hvac_study_v41bbd.py --out v41_no_wake --seed 2026 --kv 0 --kl 0
python hvac_study_v41bbd.py --out v41_weak --seed 2026 --kv 0.25 --kl 0.15
python hvac_study_v41bbd.py --out v41_strong --seed 2026 --kv 1 --kl 0.75
```
`--no_clean` 不保存理想自由场谱；`--tone_trim` 默认 0，不能为追求某个相关系数或中位数任意调整。使用不同输出目录。保持 seed 一致可进行耦合模块配对对照（若出现拒绝，随机流可能错位，需按 design_id+cond_id 关联）。`--kv` 与 `--kl` 可设置负值作为替代闭合方向的压力测试，不是已验证的物理系数。

正式规模目标 117×30=3510；遇到不合理工作点会拒绝并记录，不能填造。先检查 metadata.json、rejections.csv、每个配置的条件完整性。内部 truth 字段用于审计，不用于预测模型特征。`BPF_tone_SPL_dB` 是局部背景估计后积分的近似值；未检出为 NaN，不能填 0 dB。`BPF_tone_expected_SPL_dB` 是内部独立基频分量经传递及测量频响后的期望级，不含噪声估计误差。

固定 LabA，中心配置匹配一个虚拟电机，同一电机参数共享。叶轮/基座共享隐藏参数，保留装配残差。若实际基座共用壳体，应进一步将相关壳体属性按零件 ID 共享；该包假定九个基座分别为虚拟基座件。仅针对 BBD 外层入口测试，不推荐直接运行底层通用 LHS 主程序。
