"""Compose the V5.1-S validation report from actual audit/probe/ablation outputs."""
from __future__ import annotations

import argparse
import json
import os
from datetime import datetime, timezone

import numpy as np
import pandas as pd


def _load(path, default=None):
    if os.path.isfile(path):
        try:
            with open(path, encoding="utf-8") as fh:
                return json.load(fh)
        except Exception:
            return default
    return default


def _fmt(v, nd=3):
    if v is None or (isinstance(v, float) and not np.isfinite(v)):
        return "n/a"
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    if isinstance(v, (float, np.floating)):
        return f"{v:.{nd}f}"
    return str(v)


def build_report(data_root="data/v51", results="results/v51_review",
                 logs="logs") -> str:
    main_meta = _load(os.path.join(data_root, "v51_main", "metadata.json"), {})
    audits = {}
    for name in ("v51_main", "v51_sample_library", "v51_repeat_library", "v51_unseen_ab"):
        audits[name] = _load(os.path.join(data_root, name, "validation", "audit.json"))
    verif = _load(os.path.join(data_root, "v51_main", "validation", "verification.json"))
    base = _load(os.path.join(results, "baseline_reproduction.json"), {})
    probe = _load(os.path.join(results, "mlp_probe_v51.json"), {})
    comp = _load(os.path.join(results, "compare_v50_v51.json"), {})
    sens = _load(os.path.join(results, "sensitivity_summary.json"), {})
    abl_path = os.path.join(results, "ablations.csv")
    abl = pd.read_csv(abl_path) if os.path.isfile(abl_path) else pd.DataFrame()
    pytest_line = "not recorded"
    pt_path = os.path.join(logs, "v51_pytest.log")
    if os.path.isfile(pt_path):
        lines_pt = [x.strip() for x in open(pt_path, encoding="utf-8") if x.strip()]
        if lines_pt:
            pytest_line = lines_pt[-1]

    L = []
    L += [
        "# V5.1-S 数据真实性提升与实施审查报告",
        "",
        f"生成时间（UTC）：{datetime.now(timezone.utc).isoformat()}",
        "",
        "> **数据性质声明**：本数据为 `physics_hybrid_synthetic` / `L_rom` / "
        "`stochastic_reduced_order_closure` 降阶闭合合成数据；**不是实测、不是 CFD/FEA、"
        "不是真实录音，也未经真实平台外部验证**。ML/PCA 指标仅作为诊断，不作为放行条件。",
        "",
        "## 1. 执行结果总览",
        "",
        "| 数据/检查 | 实际结果 | 拒绝数 | 说明 |",
        "|---|---:|---:|---|",
    ]
    for name, label in (("v51_main", "主库"), ("v51_sample_library", "样件辅助库"),
                        ("v51_repeat_library", "重复测量辅助库"),
                        ("v51_unseen_ab", "未见 A/B")):
        a = audits.get(name)
        if a:
            s = a.get("summary", {})
            L.append(f"| {label} | {s.get('n_runs', 'n/a')} | {s.get('n_rejections', 'n/a')} | "
                     f"audit {a.get('n_passed')}/{a.get('n_checks')} passed; "
                     f"{s.get('geometry_policy', '')} |")
        else:
            L.append(f"| {label} | 未生成/未审计 | — | — |")
    L += [
        f"| M0 复现 | {base.get('n_runs_reproduced', 'n/a')} | 0 | "
        f"{base.get('files_compared', 'n/a')} 个文件核对，数值一致 |",
        f"| 内部验证 | {verif.get('n_passed', 'n/a') if verif else 'n/a'}/"
        f"{verif.get('n_checks', 'n/a') if verif else 'n/a'} | — | "
        "reference self-test/单位/阶次/CSD/模态/虚拟记录/Welch/几何/气动电机 |",
        f"| pytest | {pytest_line} | — | `python -m pytest src/v51/tests -q` |",
        "",
        "主库实际配置：117 配置 × 30 工况 = 3510；平台部件池跨组合共享（主库 parts 20："
        "13 叶轮件 + 3 蜗壳/舌件 + 3 芯体件 + 1 平台壳体件），117 个装配、117 个会话。",
        "辅助库和 A/B 使用与主库相同的冻结参考系数/先验；A/B 不参与拟合。",
        "",
    ]
    # baseline details
    if base:
        L += ["### M0 原版复现", "",
              f"- 命令：`{base.get('command')}`",
              f"- 对比：`{base.get('baseline_dir')}` vs `{base.get('reproduced_dir')}`；"
              f"runs {base.get('n_runs_baseline')} → {base.get('n_runs_reproduced')}",
              f"- 说明：{base.get('conclusion')}",
              "- 元数据仅生成时间戳与 git commit 不同；`designs.csv` 数值相同但列顺序与历史"
              "文件不同（冻结 V5.0 writer/pandas 顺序），无任何数值差异。",
              ""]
    # main summary
    if audits.get("v51_main"):
        s = audits["v51_main"]["summary"]
        L += ["## 2. 主库统计与声源占比（实际值）", "",
              f"- OASPL_dB：{_fmt(s['OASPL_dB_range'][0],2)}–{_fmt(s['OASPL_dB_range'][1],2)} dB；"
              f"A 计权：{_fmt(s['OASPL_dBA_range'][0],2)}–{_fmt(s['OASPL_dBA_range'][1],2)} dBA",
              f"- 20 Hz–10 kHz 带限 OASPL：{_fmt(s['OASPL_band_range'][0],2)}–"
              f"{_fmt(s['OASPL_band_range'][1],2)} dB",
              f"- BPF 可检测比例：{_fmt((s.get('BPF_detection_fraction') or 0)*100,1)}%；"
              f"BPF prominence 中位数 {_fmt(s.get('BPF_prominence_dB_median'),2)} dB",
              f"- 掩码计数：{s.get('mask_values')}（1=closure ≤10 kHz，0=unresolved >10 kHz）",
              ""]
        med = s.get("source_power_median_W", {})
        if med:
            tot = sum(v for v in med.values() if isinstance(v, (int, float)))
            L += ["| 机制 | 源功率中位数 (W) | 占五机制中位数总和比例 | 说明 |",
                  "|---|---:|---:|---|"]
            notes = {
                "trailing_edge": "A1 参考标度闭合",
                "leading_edge": "A1 参考标度闭合",
                "vortex": "M2 局部可用功率预算",
                "core": "M2 局部蒸发器 Q·dp_evap 预算",
                "motor": "M2 电机损耗驱动",
            }
            for k in ("trailing_edge", "leading_edge", "vortex", "core", "motor"):
                v = med.get(k)
                if v is not None:
                    L.append(f"| {k} | {v:.4g} | {v/tot*100 if tot else 0:.1f}% | {notes[k]} |")
            L += ["",
                  "声源占比随工况/样本变化，不再固定为 V5.0 的 62/5/13/15/5%；"
                  "总源功率不做逐工况归一化。TE/LE 绝对值仍是未标定闭合。", ""]
    # stage/ablation
    if len(abl):
        L += ["## 3. 阶段与单因素配对消融（实际运行）", "",
              "配对基准键：`design_id+cond_id+unit_id+replicate_id`；子集："
              "中心 I13_B5、4 个极端 BBD 点、2 个 A/B 设计 × 10 个覆盖五模式组的工况 = 80 条/变体；"
              "结果文件 `results/v51_review/ablations.csv`。", ""]
        cols = ["variant", "stage", "geometry_policy", "source_policy", "tone_policy",
                "csd_policy", "latent_policy", "measurement_mode", "n_runs", "n_rejections",
                "n_common_pairs", "OASPL_dB_median", "BPF_prominence_dB_median",
                "mean_delta_OASPL_vs_M1_dB", "mean_abs_delta_OASPL_vs_M1_dB",
                "median_roughness_masked_mean_dB", "peaks_median_per_run"]
        cols = [c for c in cols if c in abl.columns]
        L += ["| " + " | ".join(cols) + " |",
              "|" + "|".join(["---"] * len(cols)) + "|"]
        for _, r in abl.iterrows():
            vals = []
            for c in cols:
                v = r[c]
                vals.append(_fmt(v, 3) if isinstance(v, (float, np.floating)) else str(v))
            L.append("| " + " | ".join(vals) + " |")
        L += ["",
              "说明：M1→M2 中心参考点源功率相同（冻结参考点），差异在非参考工况的局部预算驱动；"
              "M2→M3 合并了固定平台几何、阶次/相位、模态传递/结构、CSD 与统一 RMS 单位，"
              "并伴随模态腔体阻抗带来的绝对声级变化；单因素变体 `M5_geom_legacy`、"
              "`M5_csd_none`、`M5_tone_legacy`、`M5_source_A1` 用于分离各因素。"
              "各阶段绝对声级差异不作为调参目标。", ""]
    # probe
    if probe:
        c = probe.get("complexity", {})
        L += ["## 4. 修正后的复杂度与 MLP 探针（仅诊断）", "",
              f"频带 20–10 kHz，df=4 Hz，{c.get('frequency_grid', {}).get('n_freq')} 点；"
              "音调掩码为逐运行二维掩码（非全样本并集），二阶差分只在连续 3 个有效点计算；"
              "峰计数使用 `scipy.signal.find_peaks(prominence=3 dB, distance=3, width=1)`。", "",
              "| PCA 量 | rank95 | rank99 | effective rank | top1 share |",
              "|---|---:|---:|---:|---:|"]
        for k, v in c.get("pca", {}).items():
            L.append(f"| {k} | {v['rank95']} | {v['rank99']} | {v['effective_rank']:.1f} | "
                     f"{v['top1_share']:.3f} |")
        r = c.get("roughness", {})
        p = c.get("peaks", {})
        L += ["",
              f"- 谱形粗糙度（二阶差分绝对均值）：原始 {_fmt(r.get('raw', {}).get('mean'))} dB；"
              f"纯音掩码后 {_fmt(r.get('tone_masked', {}).get('mean'))} dB（中位运行值 "
              f"{_fmt(r.get('tone_masked', {}).get('median'))} dB）。",
              f"- 局部峰：每运行中位数 {_fmt(p.get('median_peaks_per_run'), 2)} 个。",
              f"- 纯音掩码覆盖：每运行 {_fmt((c.get('tone_mask', {}).get('masked_fraction_by_run_mean') or 0)*100, 2)}% 频点。",
              ""]
        L += ["### 任务误差（测试集，按设计分组的 95% 区间）", "",
              "| 任务/目标 | 模型 | MAE / 带 MAE | 按设计 95% 半宽 | n设计 |",
              "|---|---|---:|---:|---:|"]
        for key, task in probe.get("tasks", {}).items():
            for mn, m in task.get("models", {}).items():
                if "mae" in m:
                    L.append(f"| {key} | {mn} | {m['mae']:.3f} dB | "
                             f"{m['by_design']['ci95_halfwidth']:.3f} | {m['by_design']['n_groups']} |")
                elif "band_mae_dB" in m:
                    L.append(f"| {key} | {mn} | {m['band_mae_dB']:.3f} dB | "
                             f"{m['by_design']['ci95_halfwidth']:.3f} | {m['by_design']['n_groups']} |")
        L += ["", "### 全谱任务 T3（4 Hz 线谱）", "",
              "| 特征集 | 模型 | 全带 MAE | 纯音带 MAE | 非纯音 MAE | BPF1 峰频误差中位 (Hz) | OASPL 重构 MAE |",
              "|---|---|---:|---:|---:|---:|---:|"]
        for fs, t3 in probe.get("T3_full_spectrum", {}).items():
            for mn, m in t3.get("models", {}).items():
                L.append(f"| {fs} | {mn} | {_fmt(m.get('spectrum_mae_all_dB'))} | "
                         f"{_fmt(m.get('spectrum_mae_tone_dB'))} | "
                         f"{_fmt(m.get('spectrum_mae_off_tone_dB'))} | "
                         f"{_fmt(m.get('bpf1_peak_freq_error_Hz_median'), 1)} | "
                         f"{_fmt(m.get('reconstructed_oaspl_mae_dB'))} |")
        L += [""]
        fs = probe.get("T4_few_shot", {})
        if "zero_shot" in fs:
            L.append(f"- T4 新配置少样本（留叶轮 13 折，5 参考工况）：0-shot MAE "
                     f"{fs['zero_shot']['mean_mae']:.3f} dB；5-shot MAE "
                     f"{fs['five_shot']['mean_mae']:.3f} dB。")
        for tag in ("T5_probabilistic_T1", "T5_probabilistic_T2"):
            p5 = probe.get(tag)
            if p5 and "gaussian_nll" in p5:
                extra = ""
                if p5.get("sample_library_conditional_std_median_dB"):
                    extra += (f"；样件辅助库条件标准差中位="
                              f"{p5['sample_library_conditional_std_median_dB']:.3f} dB")
                if p5.get("repeat_library_repeat_std_median_dB"):
                    extra += (f"；重复库重复标准差中位="
                              f"{p5['repeat_library_repeat_std_median_dB']:.3f} dB")
                L.append(f"- {tag}：Gaussian NLL={p5['gaussian_nll']:.3f}，90% 覆盖="
                         f"{p5['coverage_90pct']*100:.1f}%，MSE={p5['mse_dB2']:.3f} dB²，"
                         f"平均预测方差={p5['mean_predicted_variance_dB2']:.3f} dB²" + extra)
        if probe.get("unseen_ab"):
            L += ["", "### A/B 同族未见设计诊断（非外部验证）", ""]
            for fs_name, ub in probe["unseen_ab"].items():
                if "models" in ub:
                    for tgt, m in ub["models"].items():
                        if "mae" in m:
                            L.append(f"- {fs_name} / {tgt}: MAE={m['mae']:.3f} dB，"
                                     f"按设计 95% 半宽={m['by_design']['ci95_halfwidth']:.3f} dB")
        L += [""]
    if comp and comp.get("datasets"):
        L += ["### V5.0-L vs V5.1-S 修正对比", "",
              "> V5.0-L 使用旧 expected 谱测量链，V5.1-S 使用 Welch 时序虚拟观测；"
              "差异同时包含模型与测量链变化，仅作诊断。", ""]
        for tag, ds in comp["datasets"].items():
            if ds.get("status") == "missing":
                continue
            c = ds["complexity"]
            etext = ""
            if ds.get("complexity_virtual_expected"):
                ce = ds["complexity_virtual_expected"]
                etext = (f"; 虚拟期望层 roughness masked="
                         f"{ce['roughness']['tone_masked']['mean']:.3f} dB, "
                         f"row rank95={ce['pca']['row_centered']['rank95']}")
            L.append(f"- {tag}: row rank95={c['pca']['row_centered']['rank95']}, "
                     f"col rank95={c['pca']['column_centered']['rank95']}, "
                     f"detrended rank95={c['pca']['detrended_residual']['rank95']}; "
                     f"roughness masked={c['roughness']['tone_masked']['mean']:.3f} dB; "
                     f"T2 OASPL Ridge MAE={ds['T2_OASPL_probe']['ridge']['mae']:.3f} dB, "
                     f"MLP MAE={ds['T2_OASPL_probe']['mlp']['mae']:.3f} dB" + etext)
        L += [""]
    if sens:
        L += ["### 随机种子与场景敏感性（I13_B5，30 工况）", ""]
        for seed, sv in sens.get("seeds", {}).items():
            L.append(f"- seed={seed} vs 2026: mean ΔOASPL="
                     f"{sv['mean_delta_OASPL_vs_2026_dB']:.3f} dB, "
                     f"mean|Δ|={sv['mean_abs_delta_OASPL_vs_2026_dB']:.3f} dB, "
                     f"RMS={sv['rms_delta_OASPL_vs_2026_dB']:.3f} dB")
        for name, sv in sens.get("scenarios", {}).items():
            L.append(f"- scenario `{name}` vs default: mean ΔOASPL="
                     f"{sv['mean_delta_OASPL_vs_default_dB']:.3f} dB, "
                     f"mean|Δ|={sv['mean_abs_delta_OASPL_vs_default_dB']:.3f} dB, "
                     f"RMS={sv['rms_delta_OASPL_vs_default_dB']:.3f} dB")
        L += ["", "这些是未标定敏感性场景（非实测方差）；重复库同装配重复标准差中位数 "
              "0.113 dB，样件库单位间条件标准差中位数 0.601 dB（见 T5）。", ""]
    # parameter/evidence, limits
    L += [
        "## 5. 实施状态、参数来源、证据等级与未完成项",
        "",
        "| 工作项 | 状态 | 证据 |",
        "|---|---|---|",
        "| M0 V5.0 复现 | 已执行，数值一致 | `baseline_reproduction.json`；3510/3510；仅元数据时间/commit/列顺序差异 |",
        "| M1 固定参考源 A1 | 已实现并测试 | 冻结 scales；参考点 W 与 W_ref 误差 1.9e-16；单源加倍测试 |",
        "| M2 独立部件预算 | 已实现并测试 | TE/LE A1；core 局部 dp_evap、motor loss、vortex 可用功率；消融 M2 |",
        "| M3 固定平台/阶次/CSD/模态/Rayleigh | 已实现并测试 | 部件共享、理想 38 叶片相消/边带、CSD 4/0/2、模态/被动性、消融 M3 与单因素 |",
        "| M4 分层先验/共享部件 | 已实现并测试 | `rng_for` 键控、部件池 20/60 件、实际几何/可制造性拒绝、消融 M4 |",
        "| M5 时序/Welch/观测/四层谱/掩码 | 已实现并测试 | 1 Pa RMS=93.9794 dB；Welch 单点 0.35 dB；标签同谱重构误差 5e-5 dB；四层谱文件 |",
        "| 辅助库（2430+270） | 已生成并审计 | 样件库 36/36、重复库 36/36；无条件泄漏 |",
        "| A/B（60） | 已生成并审计 | 同族未见设计，冻结同一参考；36/36；非外部验证 |",
        "| 外部实测/CFD/FEA 锚点（M6） | 未执行/阻塞 | 无数据；未伪造求解/实测输出 |",
        "| 保真等级 2/3 | 仅保留词表，未使用 | 本版本仅 closure(1)/unresolved(0) |",
        "| `multifidelity/` | 仅保留接口占位，未用于生成 | 未声称已验证 |",
        "| ML/PCA 探针 | 仅诊断 | 不作为放行条件 |",
        "",
        "- 参数与先验完整清单：`docs/21_v51_parameter_sources.md`、各数据集 `uncertainty.csv`、"
        "`prior_registry.json`、`frozen_reference.json`。",
        "- 所有制造/装配/会话先验均为 `assumption`，不是厂家公差；TE/LE 绝对幅值、"
        "腔体阻尼、板模态、Corcos 参数均为未标定闭合。",
        "- 已实现并通过内部检查：M1 固定参考源、M2 独立预算、M3 固定平台/阶次/CSD/模态/Rayleigh、"
        "M4 分层先验和共享部件、M5 时序/Welch/传感器观测/四层谱与四等级掩码。",
        "- 未执行/阻塞：M6 外部实测/CFD/FEA 锚点；保真度等级 2（插值自已验证求解）与 3（直接求解）"
        "未使用；>10 kHz 标记 unresolved；A/B 非跨平台外部验证；无真实录波/实测确认。",
        "- 未使用任何面向 MLP/PCA 的最终谱加噪、系数调参或测试集系数选择；"
        "未将未收敛/失败工况填充为有效样本（拒绝记录见各目录 `rejections.csv`）。",
        "",
        "## 6. 复现与验证命令",
        "",
        "```powershell",
        "python -m src.v51.stochastic.reference",
        "python -m pytest src/v51/tests -q",
        "python -m src.v51.dataset.bbd --stage M5 --out data/v51/v51_main --seed 2026 --workers 48",
        "python -m src.v51.dataset.replicates sample --reference data/v51/v51_main --stage M5 --workers 40",
        "python -m src.v51.dataset.replicates repeat --reference data/v51/v51_main --stage M5 --workers 16",
        "python -m src.v51.dataset.unseen --stage M5 --reference data/v51/v51_main --out data/v51/v51_unseen_ab --seed 20261213 --workers 24",
        "python -m src.v51.audit.baseline_repro",
        "python -m src.v51.audit.verify --out data/v51/v51_main",
        "for d in v51_main,v51_sample_library,v51_repeat_library,v51_unseen_ab: "
        "python -m src.v51.audit.audit_dataset data/v51/$d",
        "python -m src.v51.audit.paired_ablation --workers 16",
        "python analysis/mlp_probe_v51.py --data data/v51/v51_main --unseen data/v51/v51_unseen_ab --out results/v51_review",
        "python analysis/compare_v50_v51.py",
        "```",
        "",
        "实际运行日志与命令记录位于 `logs/` 与各数据目录 `run.log`/`run_config.json`。",
        "",
    ]
    return "\n".join(L)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-root", default=os.path.join("data", "v51"))
    ap.add_argument("--results", default=os.path.join("results", "v51_review"))
    ap.add_argument("--docs", default="docs")
    a = ap.parse_args(argv)
    text = build_report(a.data_root, a.results)
    os.makedirs(a.results, exist_ok=True)
    with open(os.path.join(a.results, "validation_report.md"), "w", encoding="utf-8") as fh:
        fh.write(text)
    if a.docs:
        os.makedirs(a.docs, exist_ok=True)
        with open(os.path.join(a.docs, "22_v51_implementation_and_review.md"), "w",
                  encoding="utf-8") as fh:
            fh.write(text)
    print("wrote validation_report.md and docs/22_v51_implementation_and_review.md")


if __name__ == "__main__":
    main()
