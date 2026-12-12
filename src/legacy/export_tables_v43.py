"""Organize the v4.3 microphone-chain database into human-readable tables.

Outputs (into OUTDIR):
  README.md
  字段与假设说明.xlsx           multi-sheet workbook of field dictionary, geometry,
                                generation parameters and modelling assumptions
  结构参数_units_geometry.csv    one row per assembly (60) with structural parameters
  conditions_train.csv          condition-level table per split
  conditions_validation.csv
  conditions_test.csv
  octave_train.csv              long-format octave-band table per split
  octave_validation.csv
  octave_test.csv

Run:
  python export_tables_v43.py            # defaults: v43_reference_full -> v43_tables
  python export_tables_v43.py SRC OUT
"""
from __future__ import annotations

import json
import math
from pathlib import Path
import sys

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
sys.path.insert(0, str(HERE))
import hvac_generator_v4 as v41  # noqa: E402

GEOM_NAMES = list(v41.NAMES)
OP_NAMES = list(v41.OP_NAMES)
MODES = list(v41.MODES)
SPEEDS = list(v41.SPEEDS)
OCT_HZ = list(v41.OCT_NOMINAL)
PRESSURE_FRACTIONS = (0.0, 0.5, 1.0)

# Dictionary describing the condition-level columns.
CONDITION_FIELD_DICT = [
    ("unit", "总成编号 (0-59)", "-"),
    ("split", "数据划分 (train/validation/test)", "-"),
    ("sample_key_unit", "源 v4.2 记录 key 的总成编号", "-"),
    ("mode_index", "送风模式索引", "0=face,1=face_foot,2=foot,3=defrost"),
    ("mode_name", "送风模式名称", "-"),
    ("speed_index", "转速档位索引 (0-6)", "-"),
    ("nominal_rpm", "该档位名义转速", "rpm"),
    ("pressure_index", "入口压力水平索引 (0-2)", "0=自由,1=半堵,2=全堵"),
    ("pressure_fraction", "入口压力占风机压头比例", "-"),
    ("rpm", "实际转速 (含抖动)", "rpm"),
    ("Pin_Pa", "入口静压 (表压)", "Pa"),
    ("Q_m3s", "体积流量", "m^3/s"),
    ("dp_fan_total_Pa", "风机总压升", "Pa"),
    ("dp_core_Pa", "核心部件压降", "Pa"),
    ("dp_other_incl_exit_Pa", "其他含出口压降", "Pa"),
    ("Pshaft_W", "轴功率", "W"),
    ("eta_total", "总效率", "-"),
    ("phi", "流量系数", "-"),
    ("residual_Pa", "工作点求解残差", "Pa"),
    ("dR_dQ_Pa_s_m3", "系统阻力对流量导数", "Pa·s/m^3"),
    ("oaspl_Z_db", "20–10000 Hz 总声压级 (Z 计权)", "dB SPL"),
    ("oaspl_A_db", "20–10000 Hz 总声压级 (A 计权)", "dB(A)"),
    ("closure_Z", "Z 计权窄带/总级闭合相对误差", "-"),
    ("closure_A", "A 计权窄带/总级闭合相对误差", "-"),
    ("closure_oct_Z", "Z 计权倍频程/总级闭合相对误差", "-"),
    ("closure_oct_A", "A 计权倍频程/总级闭合相对误差", "-"),
]

OCTAVE_FIELD_DICT = [
    ("unit", "总成编号 (0-59)", "-"),
    ("split", "数据划分", "-"),
    ("mode_name", "送风模式", "-"),
    ("nominal_rpm", "名义转速", "rpm"),
    ("pressure_index", "入口压力水平索引", "-"),
    ("band_center_Hz", "倍频程/三分之一? 此处为名义中心频率", "Hz"),
    ("window_Z_dB", "报告倍频程 (窗口内) Z 计权级", "dB SPL"),
    ("window_A_dB", "报告倍频程 (窗口内) A 计权级", "dB(A)"),
    ("full_Z_dB", "完整倍频程 Z 计权级", "dB SPL"),
    ("full_A_dB", "完整倍频程 A 计权级", "dB(A)"),
    ("device_window_Z_dB", "仅 HVAC 设备贡献 (窗口) Z 计权级", "dB SPL"),
    ("instrument_window_Z_dB", "仅仪器 (麦克风自噪声+ADC) (窗口) Z 计权级", "dB SPL"),
    ("device_to_instrument_delta_Z_dB", "设备级减仪器级 (窗口) Z 计权差", "dB"),
]


def _flatten(name: str, obj, prefix: str = "") -> list[tuple[str, str, str]]:
    """Flatten nested dict/list into (section, key, value) rows."""
    rows: list[tuple[str, str, str]] = []
    if isinstance(obj, dict):
        for k, val in obj.items():
            rows.extend(_flatten(name, val, f"{prefix}{k}."))
    elif isinstance(obj, (list, tuple)):
        txt = ", ".join(str(x) for x in obj)
        rows.append((name, prefix.rstrip("."), txt))
    else:
        rows.append((name, prefix.rstrip("."), obj))
    return rows


def build_condition_frame(unit_npz: dict, split: str) -> pd.DataFrame:
    keys = unit_npz["sample_keys"]
    operating = unit_npz["operating"]
    oaspl = unit_npz["oaspl_20_10000_db_ZA"]
    closure = unit_npz["level_closure_relative_ZA_and_octave"]
    df = pd.DataFrame({
        "unit": keys[:, 0].astype(int),
        "split": split,
        "sample_key_unit": keys[:, 0].astype(int),
        "mode_index": keys[:, 1].astype(int),
        "mode_name": [MODES[m] for m in keys[:, 1]],
        "speed_index": keys[:, 2].astype(int),
        "nominal_rpm": [SPEEDS[s] for s in keys[:, 2]],
        "pressure_index": keys[:, 3].astype(int),
        "pressure_fraction": [PRESSURE_FRACTIONS[p] for p in keys[:, 3]],
    })
    for j, name in enumerate(OP_NAMES):
        df[name] = operating[:, j]
    df["oaspl_Z_db"] = oaspl[:, 0]
    df["oaspl_A_db"] = oaspl[:, 1]
    df["closure_Z"] = closure[:, 0]
    df["closure_A"] = closure[:, 1]
    df["closure_oct_Z"] = closure[:, 2]
    df["closure_oct_A"] = closure[:, 3]
    return df


def build_octave_frame(unit_npz: dict, split: str) -> pd.DataFrame:
    keys = unit_npz["sample_keys"]
    win_z = unit_npz["spec_oct_window_Z_db"]
    win_a = unit_npz["spec_oct_window_A_db"]
    full_z = unit_npz["spec_oct_full_Z_db"]
    full_a = unit_npz["spec_oct_full_A_db"]
    dev_z = unit_npz["device_oct_window_Z_db"]
    inst_z = unit_npz["instrument_oct_window_Z_db"]
    delta = unit_npz["device_to_instrument_delta_oct_Z_db"]
    n_rec, n_band = win_z.shape
    base = pd.DataFrame({
        "unit": np.repeat(keys[:, 0].astype(int), n_band),
        "split": split,
        "mode_name": np.repeat([MODES[m] for m in keys[:, 1]], n_band),
        "nominal_rpm": np.repeat([SPEEDS[s] for s in keys[:, 2]], n_band),
        "pressure_index": np.repeat(keys[:, 3].astype(int), n_band),
        "band_center_Hz": np.tile(np.array(OCT_HZ, dtype=float), n_rec),
        "window_Z_dB": win_z.reshape(-1),
        "window_A_dB": win_a.reshape(-1),
        "full_Z_dB": full_z.reshape(-1),
        "full_A_dB": full_a.reshape(-1),
        "device_window_Z_dB": dev_z.reshape(-1),
        "instrument_window_Z_dB": inst_z.reshape(-1),
        "device_to_instrument_delta_Z_dB": delta.reshape(-1),
    })
    return base


def build_units_frame(models: list) -> pd.DataFrame:
    rows = []
    for model in models:
        geom = model["geometry"]
        row = {"unit": int(model["unit"]), "split": model["split"],
               "accepted_conditions": int(model["accepted"]),
               "rejected_conditions": len(model.get("rejected", []))}
        for name, value in zip(GEOM_NAMES, geom):
            row[name] = float(value)
        rows.append(row)
    return pd.DataFrame(rows)


def write_assumptions_workbook(path: Path, m43: dict, m42: dict,
                               units_df: pd.DataFrame) -> None:
    with pd.ExcelWriter(path, engine="openpyxl") as writer:
        # 1. Overview
        overview = [
            ("字段", "值"),
            ("版本 (version)", m43["version"]),
            ("来源 (provenance)", m43["provenance"]),
            ("数据种类 (data_kind)", m43["data_kind"]),
            ("是否实测 (experimental_data)", m43["experimental_data"]),
            ("是否测量数据 (measurement_data)", m43["measurement_data"]),
            ("标定状态 (calibration_status)", m43["calibration_status"]),
            ("输出范围 (output_scope)", m43["output_scope"]),
            ("源数据库版本 (source_database_version)", m43["source_database_version"]),
            ("随机种子 (seed)", m43["seed"]),
            ("随机种子流 (random_seed_streams)", json.dumps(m43["random_seed_streams"], ensure_ascii=False)),
            ("频率网格 (grid)", json.dumps(m43["grid"], ensure_ascii=False)),
            ("总记录数 (records)", m43["summary"]["accepted"]),
            ("总成数 (units)", m43["summary"]["units"]),
            ("每台工况数", m43["summary"]["conditions_per_unit"]),
            ("源分量 (source_components)", ", ".join(m43["source_components"])),
            ("送风模式 (mode_names)", ", ".join(m43["mode_names"])),
            ("工况字段 (operating_fields)", ", ".join(m43["operating_fields"])),
            ("几何字段 (geometry_fields)", ", ".join(m43["geometry_fields"])),
        ]
        pd.DataFrame(overview[1:], columns=["字段", "值"]).to_excel(
            writer, sheet_name="数据概览", index=False)

        # 2. Condition field dictionary
        pd.DataFrame(CONDITION_FIELD_DICT, columns=["列名", "含义", "单位/取值"]).to_excel(
            writer, sheet_name="工况字段字典", index=False)

        # 3. Octave field dictionary
        pd.DataFrame(OCTAVE_FIELD_DICT, columns=["列名", "含义", "单位"]).to_excel(
            writer, sheet_name="倍频程字段字典", index=False, startrow=0)
        # append note
        note = pd.DataFrame([["注", "spec_oct_* 频带数量为 %d，中心频率见 自噪声/倍频程 表" % len(OCT_HZ)]],
                            columns=["列名", "含义"])
        note.to_excel(writer, sheet_name="倍频程字段字典", index=False,
                      startrow=len(OCTAVE_FIELD_DICT) + 1)

        # 4. Geometry per unit
        units_df.to_excel(writer, sheet_name="结构参数_60台", index=False)

        # 5. v4.2 generation parameters
        rows = []
        for key, val in m42.get("parameters", {}).items():
            rows.append(["parameters", key, val])
        for key, val in m42.get("observation_model", {}).items():
            rows.append(["observation_model", key, val])
        for key, val in m42.get("background", {}).items():
            rows.append(["background", key, json.dumps(val, ensure_ascii=False) if isinstance(val, (list, dict)) else val])
        pd.DataFrame(rows, columns=["分组", "参数", "值"]).to_excel(
            writer, sheet_name="v4.2生成参数与假设", index=False)

        # 6. v4.1 base model note + v4.2 top-level
        base_rows = [
            ("base_model", m42.get("base_model")),
            ("v4.2 provenance", m42.get("provenance")),
            ("v4.2 calibration_status", m42.get("calibration_status")),
            ("v4.2 seed", m42.get("seed")),
            ("v4.2 random_seed_streams", json.dumps(m42.get("random_seed_streams"), ensure_ascii=False)),
            ("speed_levels_rpm", json.dumps(m42.get("speed_levels_rpm"), ensure_ascii=False)),
            ("pressure_fractions", json.dumps(m42.get("pressure_fractions"), ensure_ascii=False)),
            ("v4.2 grid", json.dumps(m42.get("grid"), ensure_ascii=False)),
            ("v4.1 base params (来自 Params 默认值)", "见 v4.1 BaseModel_Full_Params 工作表"),
        ]
        pd.DataFrame(base_rows, columns=["字段", "值"]).to_excel(
            writer, sheet_name="v4.2来源与种子", index=False)

        # 7. Instrument chain (flattened)
        flat = _flatten("instrument_chain", m43["instrument_chain"])
        pd.DataFrame(flat, columns=["分组", "字段", "值"]).to_excel(
            writer, sheet_name="v4.3仪器链", index=False)

        # 8. Self-noise band table
        sn = m43["instrument_chain"]["self_noise"]
        sn_meta = {k: v for k, v in sn.items() if k not in ("band_levels_dB_SPL", "band_centers_Hz")}
        meta_rows = [["self_noise_meta", k, json.dumps(v, ensure_ascii=False) if isinstance(v, (list, dict)) else v]
                     for k, v in sn_meta.items()]
        pd.DataFrame(meta_rows, columns=["分组", "字段", "值"]).to_excel(
            writer, sheet_name="自噪声与倍频程", index=False)
        band_df = pd.DataFrame({
            "band_center_Hz": sn["band_centers_Hz"],
            "chart_level_dB_SPL": sn["band_levels_dB_SPL"],
        })
        band_df.to_excel(writer, sheet_name="自噪声与倍频程", index=False,
                         startrow=len(meta_rows) + 1)

        # 9. ADC + Welch
        rows = _flatten("adc", m43["instrument_chain"]["adc"]) + \
               _flatten("welch", m43["instrument_chain"]["welch_approximation"])
        pd.DataFrame(rows, columns=["分组", "字段", "值"]).to_excel(
            writer, sheet_name="ADC与Welch", index=False)

        # 10. References
        ref_rows = [[k, v] for k, v in m43["instrument_chain"]["references"].items()]
        pd.DataFrame(ref_rows, columns=["条目", "链接/说明"]).to_excel(
            writer, sheet_name="参考文献", index=False)

        # 11. v4.1 base Params defaults
        params_default = []
        try:
            from dataclasses import fields
            for f in fields(v41.Params):
                val = getattr(v41.Params(), f.name)
                params_default.append([f.name, json.dumps(val, ensure_ascii=False) if isinstance(val, (list, tuple, dict)) else val])
        except Exception as exc:  # pragma: no cover
            params_default.append(["error", str(exc)])
        pd.DataFrame(params_default, columns=["参数", "默认值"]).to_excel(
            writer, sheet_name="v4.1基础模型参数", index=False)


def build_readme(dest: Path, m43: dict, units_df: pd.DataFrame,
                 split_counts: dict) -> str:
    lines = []
    lines.append("# v4.3 数据整理说明\n")
    lines.append("本文件夹由 `export_tables_v43.py` 从 `%s` 自动整理生成，"
                 "包含按 **训练/验证/测试** 划分的表格化数据、结构参数表、"
                 "字段与假设说明工作簿。\n" % m43["provenance"])
    lines.append("> ⚠️ 数据性质：%s。%s\n" % (m43["data_kind"], m43["calibration_status"]))
    lines.append("> 输出范围：%s\n" % m43["output_scope"])

    lines.append("## 一、文件夹内容\n")
    lines.append("| 文件 | 说明 |")
    lines.append("|------|------|")
    lines.append("| `README.md` | 本说明文档 |")
    lines.append("| `字段与假设说明.xlsx` | 多工作表：数据概览、字段字典、结构参数、生成参数与假设、仪器链、自噪声、ADC/Welch、参考文献、v4.1 基础参数 |")
    lines.append("| `结构参数_units_geometry.csv` | 60 台总成的结构与几何参数（每行一台） |")
    lines.append("| `conditions_train.csv` | 训练集工况级主表（%d 条） |" % split_counts.get("train", 0))
    lines.append("| `conditions_validation.csv` | 验证集工况级主表（%d 条） |" % split_counts.get("validation", 0))
    lines.append("| `conditions_test.csv` | 测试集工况级主表（%d 条） |" % split_counts.get("test", 0))
    lines.append("| `octave_train.csv` | 训练集倍频程长表 |")
    lines.append("| `octave_validation.csv` | 验证集倍频程长表 |")
    lines.append("| `octave_test.csv` | 测试集倍频程长表 |")
    lines.append("")

    lines.append("## 二、数据规模\n")
    lines.append("- 总成数：%d 台" % m43["summary"]["units"])
    lines.append("- 每台工况：%d 个（4 送风模式 × 7 转速 × 3 压力水平）" % m43["summary"]["conditions_per_unit"])
    lines.append("- 记录总数：%d 条" % m43["summary"]["accepted"])
    lines.append("- 数据划分：train=%d，validation=%d，test=%d\n" %
                 (split_counts.get("train", 0), split_counts.get("validation", 0),
                  split_counts.get("test", 0)))

    lines.append("## 三、conditions_*.csv 列说明\n")
    lines.append("| 列名 | 含义 | 单位/取值 |")
    lines.append("|------|------|-----------|")
    for name, desc, unit in CONDITION_FIELD_DICT:
        lines.append("| `%s` | %s | %s |" % (name, desc, unit))
    lines.append("")

    lines.append("## 四、octave_*.csv 列说明（长格式）\n")
    lines.append("每行对应「一条记录 × 一个倍频程中心频率」，共 %d 个频带。\n" % len(OCT_HZ))
    lines.append("| 列名 | 含义 | 单位 |")
    lines.append("|------|------|------|")
    for name, desc, unit in OCTAVE_FIELD_DICT:
        lines.append("| `%s` | %s | %s |" % (name, desc, unit))
    lines.append("")

    lines.append("## 五、结构参数（结构参数_units_geometry.csv）\n")
    lines.append("| 列名 | 含义 |")
    lines.append("|------|------|")
    geom_desc = {
        "D_imp_mm": "叶轮直径 (mm)",
        "B_imp_mm": "叶轮宽度 (mm)",
        "Z_blade": "叶片数",
        "uneven_mod_rad": "叶片不均匀度调制 (rad)",
        "tongue_gap_over_D": "蜗舌间隙/叶轮直径",
        "H_evap_mm": "蒸发器高度 (mm)",
        "fin_pitch_mm": "翅片间距 (mm)",
    }
    for name in GEOM_NAMES:
        lines.append("| `%s` | %s |" % (name, geom_desc.get(name, name)))
    lines.append("")
    lines.append("> 另含 `accepted_conditions`、`rejected_conditions` 两列，表示该台生成/被拒的工况数。\n")

    lines.append("## 六、默认参数与关键假设\n")
    lines.append("完整清单见 `字段与假设说明.xlsx` 的工作表。要点：\n")
    ic = m43["instrument_chain"]
    lines.append("- **麦克风**：%s" % ic["microphone"])
    lines.append("- **前置放大器**：%s" % ic["preamplifier"])
    lines.append("- **有效灵敏度**：%s V/Pa（标称 50 mV/Pa，加载衰减 %s dB）" %
                 (ic["effective_sensitivity_V_per_Pa"], ic["loaded_sensitivity_attenuation_dB"]))
    lines.append("- **测量点**：%s m，%s" % (ic["measurement_point_m"], ic["microphone_orientation"]))
    adc = ic["adc"]
    lines.append("- **ADC**：%d 位，采样率 %s Hz，峰值范围 ±%s V；%s" %
                 (adc["resolution_bits"], adc["sample_rate_Hz"],
                  adc["input_peak_range_V"][1], adc["model"]))
    wl = ic["welch_approximation"]
    lines.append("- **Welch 近似**：时长 %s s，段长 %s 点（%s s），重叠 %s，有效平均 %s；%s" %
                 (wl["record_duration_s"], wl["segment_samples"], wl["segment_duration_s"],
                  wl["overlap_fraction"], wl["effective_averages"], wl["limitation"]))
    sn = ic["self_noise"]
    lines.append("- **自噪声基准**：Lin %s dB / A %s dB（%s–%s Hz），%s" %
                 (sn["reference_Lin_dB_SPL"], sn["reference_A_dB_SPL"],
                  sn["reference_integral_range_Hz"][0], sn["reference_integral_range_Hz"][1],
                  sn["chart_reading_status"]))
    lines.append("- **网格**：%s" % json.dumps(m43["grid"], ensure_ascii=False))
    lines.append("- **随机种子**：seed=%s，种子流=%s" % (m43["seed"], json.dumps(m43["random_seed_streams"], ensure_ascii=False)))
    lines.append("")

    lines.append("## 七、数据来源链\n")
    lines.append("`hvac_generator_v4.py`(v4.1 八声源物理源模型) → `hvac_generator_v42.py`(v4.2 频域合成，加纹理/背景/观测起伏) "
                 "→ `hvac_generator_v43.py`(v4.3 麦克风+前放+ADC+Welch 采集链路)。本表数据为最终 v4.3 采集链路输出。\n")

    lines.append("## 八、注意事项\n")
    lines.append("1. 全部为**频域合成**数据，非实测、非标定到具体样机；绝对声级未与实际总成配对校准。")
    lines.append("2. 窄带频谱（2496 点，4 Hz 间隔）体积大，未放入 CSV；原始 `unit_XXX.npz` 中保留全部 22 个字段。")
    lines.append("3. `spec_oct_window_*` 为 20 Hz–10 kHz 内可报告倍频程；`spec_oct_full_*` 为完整倍频程。")
    lines.append("4. `closure_*` 为能量闭合相对误差，越小越好（本数据量级约 1e-6 或更小）。")
    lines.append("5. CSV 使用 UTF-8-BOM 编码，Excel 可直接打开无乱码。\n")
    return "\n".join(lines)


def main() -> None:
    src = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "data" / "legacy" / "v43_reference_full"
    out = Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / "data" / "legacy" / "v43_tables"
    if not (src / "manifest.json").is_file():
        raise SystemExit(f"未找到 v4.3 数据: {src}")
    out.mkdir(parents=True, exist_ok=True)

    m43 = json.loads((src / "manifest.json").read_text(encoding="utf-8"))
    v42_dir = ROOT / "data" / "legacy" / "v42_reference_full"
    m42 = json.loads((v42_dir / "manifest.json").read_text(encoding="utf-8")) if (v42_dir / "manifest.json").is_file() else {}

    units_df = build_units_frame(m43["models"])
    units_df.to_csv(out / "结构参数_units_geometry.csv", index=False, encoding="utf-8-sig")

    cond_by_split: dict[str, list[pd.DataFrame]] = {"train": [], "validation": [], "test": []}
    oct_by_split: dict[str, list[pd.DataFrame]] = {"train": [], "validation": [], "test": []}

    for model in m43["models"]:
        uid = int(model["unit"])
        split = model["split"]
        with np.load(src / model["file"], allow_pickle=False) as d:
            cond_by_split[split].append(build_condition_frame(d, split))
            oct_by_split[split].append(build_octave_frame(d, split))

    split_counts = {}
    for split in ("train", "validation", "test"):
        cond = pd.concat(cond_by_split[split], ignore_index=True)
        octv = pd.concat(oct_by_split[split], ignore_index=True)
        cond.to_csv(out / f"conditions_{split}.csv", index=False, encoding="utf-8-sig")
        octv.to_csv(out / f"octave_{split}.csv", index=False, encoding="utf-8-sig")
        split_counts[split] = len(cond)
        print(f"{split}: conditions={len(cond)}, octave_rows={len(octv)}", flush=True)

    write_assumptions_workbook(out / "字段与假设说明.xlsx", m43, m42, units_df)
    (out / "README.md").write_text(build_readme(out, m43, units_df, split_counts), encoding="utf-8")
    print("done ->", out.resolve())


if __name__ == "__main__":
    main()
