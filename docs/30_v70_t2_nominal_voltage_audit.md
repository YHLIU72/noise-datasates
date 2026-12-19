# V7.0 T2 `V_supply_command_V` 隐藏电压波动审计

## 结论

**用户的发现是真的。** V7.0 的 `runs.csv::V_supply_command_V` 写入了
`round(名义电压 + 每次仿真隐藏的 V_supply_jitter_V, 3)`，而
`tools/benchmark_v70_grouped.py` 的 T2 特征列把它当成了“名义控制指令”输入。
这不是目标泄漏（没有使用标签构造特征），而是**T2 的隐藏仿真输入泄漏**：
T2 只应看到名义结构/控制指令，但模型看到了实际物理求解中使用的逐 run
隐含电压偏移，预测时没有可观测对应量。

## 代码与数据证据

1. `src/v70/dataset/worker.py:149-154`：
   ```python
   jitter = 0.0
   if latent:
       jitter = registry.draw_normal(..., "run.voltage_jitter_V")
   cond_eff = dict(cond)
   cond_eff["V_set"] = float(cond["V_set"]) + float(jitter)
   ```
   随后 `build_flow` / `build_geometry_graph` / `solve_operating_point_v6` / `build_case`
   都使用 `cond_eff["V_set"]` 作为实际物理求解电压。
2. `src/v70/dataset/worker.py:323-325` 调用
   `observe_run_inputs(seed, run_seed_key, op, cond_eff, ...)`，把含 jitter 的
   `cond_eff` 当作传感器模型的 `cond` 传入；`src/v51/measurement/sensors.py:53`
   的 `V_supply_command_V=round(float(cond["V_set"]),3)` 因此写入的是 jittered 电压。
3. `src/v70/dataset/worker.py:395` 将 `sensor_obs["V_supply_command_V"]` 写入
   `runs.csv`。`runs_reference.csv` 同时记录了 nominal `V_set_command_V`、
   `V_supply_jitter_V` 和实际 `V_supply_actual_V`，三者满足
   `V_supply_command_V = round(V_set_command_V + V_supply_jitter_V, 3)`。
4. `tools/benchmark_v70_grouped.py:33` 的 T2 特征为
   `DESIGN + blend_door, blower_level, V_supply_command_V, FOOT, DEF, FRE`；
   原始 `results/v70_audit/mlp/T2_det_level_fixed.json` 的 `features` 也明确包含
   `V_supply_command_V`。

**V7.0 `v70_main` 实测统计（3510 行）：**

- `V_supply_jitter_V` SD **0.0433 V**，范围 **[−0.0999, +0.0999] V**；只有 **26/3510** 行命令值恰好等于名义电压；同一 `cond_id` 下有 77–91 个不同的 `V_supply_command_V` 值（名义值应只有 1 个）。
- 其它 T2 特征（`blend_door/blower_level/mode/intake/FOOT/DEF/FRE`）在每个 `cond_id` 下唯一，只有 `V_supply_command_V` 被 jitter 污染。
- 在 `v70_unit` / `v70_repeat` 的同一 `design_id×cond_id` 重复单元内（可分离 jitter 与设计/工况），jitter 与确定性 EOSPL 残差的斜率约 **3.03 / 2.55 dB/V**，相关 R² **0.104 / 0.430**。即 jitter 是实际影响声级达约 0.1–0.3 dB 量级的隐藏物理输入，不是纯噪声。

V7.1 的 `src/v71/dataset/worker.py` 已修复：`observe_run_inputs` 现在传入名义 `cond`（而不是 `cond_eff`），并增加了 `src/v71/tests/test_v71_integration.py` 回归断言（`V_supply_command_V == round(CONDITIONS[cond_id].V_set,3)`）。V7.0 冻结数据/Release 未修改。

## 控制实验（不重生成数据）

- 新开关：`tools/benchmark_v70_grouped.py --nominal-command-voltage`。在特征构造阶段只把 `V_supply_command_V` 替换为按 `cond_id` 从公开 V51 `CONDITIONS` 映射得到的名义 `V_set`（按传感器记录口径 `round(...,3)`）；不使用 `runs_reference.csv` 作为特征。
- 标签、`split`/分组、随机种子、fold、训练/验证/测试行、MLP/ExtraTrees 的候选网格、最大迭代次数、标准化/目标变换、验证选参再 train+val 重拟合协议全部保持不变（逐文件 `split_identical=True` 验证通过）。
- 只重跑 `mlp` 与 `extra`（`T2_line_fixed_pilot` 原预算只有 `mlp`，没有 ExtraTrees；原 `pca_mlp/ridge/rf` 未重跑，仍为旧污染结果，不能与新结果混比）。
- 输出在 `results/v70_audit/mlp_nominal_voltage/`，原 `results/v70_audit/mlp/` 未改动。汇总见同目录 `summary.json`、`summary.md`。

## 旧（污染）→ 新（名义电压）测试 MAE

单位：dB（`det_level`/`full_level`/`line` 为 dB；`bands_det` 为 20 带平均 dB）。

| 文件（目标/策略） | 模型 | 旧均值 [min,max] | 新均值 [min,max] | Δ（新−旧） |
|---|---|---:|---:|---:|
| `T2_det_level_fixed`（3 seeds） | MLP | 0.4278 [0.4236, 0.4317] | **0.4466** [0.4434, 0.4514] | **+0.0188** |
| 同上 | ExtraTrees | 0.2796 [0.2795, 0.2797] | **0.3074** [0.3072, 0.3077] | **+0.0278** |
| `T2_full_level_fixed`（3 seeds） | MLP | 0.4375 [0.4288, 0.4439] | **0.4637** [0.4553, 0.4701] | **+0.0262** |
| 同上 | ExtraTrees | 0.2837 [0.2831, 0.2841] | **0.3376** [0.3370, 0.3383] | **+0.0539** |
| `T2_bands_det_fixed`（3 seeds，20 带） | MLP | 0.6810 [0.6646, 0.6942] | **0.6874** [0.6799, 0.6995] | **+0.0065** |
| 同上 | ExtraTrees | 0.6849 [0.6843, 0.6857] | **0.6874** [0.6869, 0.6879] | **+0.0025** |
| `T2_det_level_base_pilot`（9 folds，1 seed） | MLP | 0.4424 [0.3610, 0.5296] | **0.4517** [0.3662, 0.5393] | +0.0093 |
| 同上 | ExtraTrees | 0.2573 [0.2236, 0.2947] | **0.2783** [0.2434, 0.3078] | +0.0210 |
| `T2_det_level_impeller_pilot`（13 folds，1 seed） | MLP | 0.7119 [0.3365, 1.0339] | **0.7450** [0.3282, 1.1037] | +0.0331 |
| 同上 | ExtraTrees | 0.4280 [0.2526, 0.7003] | **0.4350** [0.2355, 0.7118] | +0.0069 |
| `T2_det_level_condition_pilot`（5 folds，1 seed） | MLP | 1.7829 [1.3303, 2.4351] | **2.1867** [1.0362, 5.0425] | +0.4038 |
| 同上 | ExtraTrees | 1.6275 [0.7203, 3.0414] | **1.5962** [0.7226, 3.0539] | −0.0313 |
| `T2_line_fixed_pilot`（1 seed，621 bin，仅 MLP） | MLP | 0.6487 | **0.6629** | +0.0142 |

### 如何解读

1. **泄漏真实存在，但在这套合成数据上的固定协议分数影响很小（约 0.002–0.054 dB）**。旧 T2 结果确实偏乐观：名义电压下 MLP 的 `det_level` 从 0.4278→0.4466（+4.4%），ExtraTrees 从 0.2796→0.3074（+9.9%）；`full_level` ExtraTrees 从 0.2837→0.3376（+19%）。旧分数不应再作为“名义控制指令 T2”的主结果引用。
2. **不改变“普通 MLP 够不够”的基本判断**：固定协议下名义 T2：
   - `det_level`：MLP 0.4466 dB、ExtraTrees 0.3074 dB；
   - `full_level`：MLP 0.4637 dB、ExtraTrees 0.3376 dB；
   - 20 带 `bands_det`：MLP 0.6874 dB、ExtraTrees 0.6874 dB（打平）；
   - base/impeller 分组 pilot 也仍是亚 dB（MLP 0.45/0.75；ExtraTrees 0.28/0.44）。
   ExtraTrees 在单输出总级任务上仍明显优于 MLP；MLP 不是“完全不行”，旧结果只被隐藏 jitter 小幅抬高。
3. **条件外推 pilot 的 +0.4038 dB 不要当作泄漏收益**：它由 5 个条件折中的 1 折（`C5_VENT_REC_HOT`）驱动——名义电压下 MLP 的验证集选中了 `[64,64]`（旧为 `[128,128,128]`），该折 test MAE 5.0425 对旧 2.4351；其余 4 折多为略有改善/相近。只有 1 seed、5 folds，属于小样本与选参不稳定性；ExtraTrees 在同 pilot 反而略好（−0.0313 dB）。结论仍是条件外推显著更难（1.6–2.2 dB），且需要多 seed 正式实验才能引用。
4. **T1 也含同一列**：T1 特征表同样使用 `V_supply_command_V`；虽然 T1 另有 `V_motor_meas_V` 等可观测工作点列，这次按要求只重跑了 T2 的 MLP/ExtraTrees。旧 T1/旧 `pca_mlp`/Ridge/RF 输出仍带原污染列，不能与新 T2 数字混合比较。

## 复现命令

```powershell
# 名义电压 MLP/ExtraTrees 重跑（输出到 mlp_nominal_voltage，不覆盖旧结果）
python tools\benchmark_v70_grouped.py --lib data\v70_candidate\v70.0_candidate\v70_main --task T2 --target det_level --policy fixed --models mlp extra --nominal-command-voltage --out results\v70_audit\mlp_nominal_voltage\T2_det_level_fixed.json
python tools\benchmark_v70_grouped.py --lib data\v70_candidate\v70.0_candidate\v70_main --task T2 --target full_level --policy fixed --models mlp extra --nominal-command-voltage --out results\v70_audit\mlp_nominal_voltage\T2_full_level_fixed.json
python tools\benchmark_v70_grouped.py --lib data\v70_candidate\v70.0_candidate\v70_main --task T2 --target bands_det --policy fixed --models mlp extra --nominal-command-voltage --out results\v70_audit\mlp_nominal_voltage\T2_bands_det_fixed.json
# base/impeller/condition pilots 加 --seeds 2026；line pilot 用 --models mlp
python analysis\compare_t2_nominal_voltage.py
```

**注：V7.0 数据未重新生成、未修改；V7.1 四库也未在本轮生成。V7.1 生成器已修复，未来用 `src/v71` 生成的 `runs.csv` 中 `V_supply_command_V` 为名义电压；V7.0 Release 数据中的该列仍是旧值，使用 V7.0 数据做 T2 评测时必须按本审计的方法替换或在 `runs_reference.csv` 中读取名义值仅作审计对照，不能直接把旧 `V_supply_command_V` 当名义指令。**
