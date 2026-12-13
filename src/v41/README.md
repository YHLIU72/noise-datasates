# V4.1 BBD 物理约束合成数据生成器（主线）

仅为未标定的 `physics_synthetic` 降阶模型，不是实测或 CFD/FEA 数据。
Python 3.10+ 推荐；安装 `pip install numpy pandas scipy`（SciPy >= 1.7）。

| 文件 | 作用 |
|---|---|
| `hvac_generator_v41.py` | 物理降阶模型（八声源分量 + 尾迹耦合），被下面两个脚本 import |
| `hvac_study_v41_bbd.py` | 数据集驱动：117 配置 × 30 工况 = 3510 条 |
| `hvac_audit_v41.py` | 全库审计（能量闭合、BPF 检出率等） |
| `hvac_audit_v41_full.txt`、`hvac_audit_v41_smoke.txt` | 已保存的审计输出 |

## 运行（在仓库根目录执行）

```powershell
# 主数据：尾迹耦合开 + tone_trim = 6 dB
python src\v41\hvac_study_v41_bbd.py --out data\v41\v41_coupled_trim6 --seed 2026 --kv 0.5 --kl 0.35 --tone_trim 6

# 消融对照（同一 seed，按 design_id + cond_id 配对）
python src\v41\hvac_study_v41_bbd.py --out data\v41\v41_nocoupled    --seed 2026 --kv 0 --kl 0
python src\v41\hvac_study_v41_bbd.py --out data\v41\v41_coupled_trim0 --seed 2026 --kv 0.5 --kl 0.35
python src\v41\hvac_study_v41_bbd.py --out data\v41\v41_coupled_trim4 --seed 2026 --kv 0.5 --kl 0.35 --tone_trim 4

# 审计
python src\v41\hvac_audit_v41.py data\v41\v41_coupled_trim6

# 两套未见结构 HVAC-NEW-A/B（physics_synthetic，不是实测）
python src\v41\hvac_study_v41_unseen.py --out data\v41\v41_unseen_hvac_new_ab
```

`--no_clean` 不保存理想自由场谱；`--tone_trim` 默认 0，不能为追求某个相关系数或中位数任意调整。保持 seed 一致可做耦合模块配对对照（若出现拒绝，随机流可能错位，需按 `design_id + cond_id` 关联）。`--kv` 与 `--kl` 可设负值作为替代闭合方向的压力测试，不是已验证的物理系数。

未见结构脚本按与主数据相同的 V4.1 物理降阶模型生成两套结构各 30 个工况的模拟记录及 4 Hz 窄带谱。输入表未指定的总成尺寸、电机与材料属性沿用 BBD 基准 `FIXED` 参数和中心参考电机；请勿把输出当成实测、CFD/FEA 或时域录音。

正式规模目标 117×30=3510；遇到不合理工作点会拒绝并记录，不能填造。先检查 metadata.json、rejections.csv、每个配置的条件完整性。内部 truth 字段用于审计，不用于预测模型特征。`BPF_tone_SPL_dB` 是局部背景估计后积分的近似值；未检出为 NaN，不能填 0 dB。`BPF_tone_expected_SPL_dB` 是内部独立基频分量经传递及测量频响后的期望级，不含噪声估计误差。

固定 LabA，中心配置匹配一个虚拟电机，同一电机参数共享。叶轮/基座共享隐藏参数，保留装配残差。若实际基座共用壳体，应进一步将相关壳体属性按零件 ID 共享；该包假定九个基座分别为虚拟基座件。仅针对 BBD 外层入口测试，不推荐直接运行底层通用 LHS 主程序。
