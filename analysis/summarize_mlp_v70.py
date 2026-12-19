"""Summarize V7 fair-baseline and PCA-oracle JSONs into one markdown/JSON report.

Diagnostic only: ML accuracy must never be used to tune physical closures.
"""
from __future__ import annotations

import argparse
import collections
import glob
import json
import os

import numpy as np


def _mean(v):
    v = [x for x in v if x is not None and np.isfinite(x)]
    return float(np.mean(v)) if v else None


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--mlp-dir", default=os.path.join("results", "v70_audit", "mlp"))
    ap.add_argument("--out-md", default=os.path.join("results", "v70_audit", "mlp", "mlp_summary.md"))
    ap.add_argument("--out-json", default=os.path.join("results", "v70_audit", "mlp", "mlp_summary.json"))
    ap.add_argument("--version-label", default="V7.0")
    ap.add_argument("--library-label", default="v70_main")
    a = ap.parse_args(argv)
    bench, oracle = [], []
    for fn in sorted(glob.glob(os.path.join(a.mlp_dir, "*.json"))):
        if os.path.basename(fn) in ("mlp_summary.json",):
            continue
        d = json.load(open(fn, encoding="utf-8"))
        if "rows" not in d or "task" not in d:
            continue
        if "pca_oracle" in os.path.basename(fn):
            for t in d["targets"]:
                rows = [r for r in d["rows"] if r["target"] == t]
                if not rows:
                    continue
                rec = dict(file=os.path.basename(fn), task=d["task"], policy=d["policy"],
                           target=t, n_folds=len(rows), n_targets=int(rows[0]["n_targets"]),
                           r_eff=float(rows[0]["rank"]["r_eff"]),
                           n_keff_90=rows[0]["rank"].get("n_keff_90"),
                           pca_cumvar=rows[0]["rank"].get("cumvar", {}),
                           direct_ridge_test_mae_dB=_mean([r["direct_ridge"]["test_metrics"]["mae_dB"] for r in rows]),
                           pca_oracle={k: dict(oracle_test_mae_dB=_mean([r["pca_oracle"][k]["oracle_test_mae_dB"] for r in rows
                                                                         if r.get("pca_oracle") and k in r["pca_oracle"]]))
                                       for k in ("8", "16", "32", "64", "128")} if rows[0].get("pca_oracle") else {},
                           )
                oracle.append(rec)
        else:
            agg = collections.defaultdict(list)
            extra = {}
            for r in d["rows"]:
                tm = r["test_metrics"]
                agg[r["model"]].append(tm)
            models = {}
            for m, items in agg.items():
                models[m] = dict(
                    mae_dB=_mean([x["mae_dB"] for x in items]),
                    rmse_dB=_mean([x["rmse_dB"] for x in items]),
                    design_macro_mae_dB=_mean([x.get("design_macro_mae_dB") for x in items]),
                    convergence_warnings=int(sum(x.get("convergence_warnings", 0)
                                                 for r in d["rows"] if r["model"] == m
                                                 for x in [r.get("fit_diagnostic", {})])),
                    n_items=len(items),
                )
            r0 = d["rows"][0]
            if r0.get("pca_oracle_test"):
                extra["pca_oracle_test"] = {k: v["oracle_test_mae_dB"] for k, v in r0["pca_oracle_test"].items()}
            extra["target_rank"] = r0.get("target_rank_diagnostics")
            if d.get("target") == "line":
                extra["tone_window_mae_dB"] = _mean([r["test_metrics"].get("tone_window_mae_dB") for r in d["rows"]])
                extra["wideband_nontone_mae_dB"] = _mean([r["test_metrics"].get("wideband_nontone_mae_dB") for r in d["rows"]])
                extra["w1_conditional_mae_dB"] = _mean([r["test_metrics"].get("w1_conditional_mae_dB") for r in d["rows"]])
                extra["peak_conditional_median_Hz"] = _mean([r["test_metrics"].get("peak_conditional_median_Hz") for r in d["rows"]])
            bench.append(dict(file=os.path.basename(fn), task=d["task"], target=d["target"],
                              policy=d["policy"], seeds=d.get("seeds"),
                              models_included=d.get("models_included"), n_rows=len(d["rows"]),
                              models=models, extra=extra))
    lines = [f"# {a.version_label} P0-05 fair baseline / PCA-oracle summary (diagnostic only)", "",
             f"These are synthetic-data diagnostics on `{a.library_label}`; **never use them to tune physical closures**. "
             "Protocol: 11-dim T2 / 19-dim T1 features, in-fold standardization, validation-selected hyperparameters, "
             "train+val refit, single test evaluation. `line` is observed 20–2500 Hz 4 Hz level (621 bins). "
             "Pilots are marked `pilot` and are not formal full-protocol results.", ""]
    lines += ["## Benchmark runs", "", "| file | task | target | policy | models | n_rows | mean test MAE (dB) | notes |", "|---|---|---|---|---|---:|---|---|"]
    for b in bench:
        mm = ", ".join(f"{k}={v['mae_dB']:.3f}" for k, v in b["models"].items() if v["mae_dB"] is not None)
        note = []
        ex = b["extra"]
        if ex.get("pca_oracle_test"):
            note.append("PCA-oracle " + ", ".join(f"K{k}={v:.3f}" for k, v in ex["pca_oracle_test"].items() if k in ("8", "16", "32", "64", "128")))
        if b["target"] == "line":
            note.append(f"tone={ex.get('tone_window_mae_dB'):.2f}, wide={ex.get('wideband_nontone_mae_dB'):.2f}, "
                        f"W1cond={ex.get('w1_conditional_mae_dB'):.2f}, peak_err_med={ex.get('peak_conditional_median_Hz'):.1f} Hz")
        if "pilot" in b["file"]:
            note.append("PILOT (1 seed or single-split)")
        lines.append(f"| {b['file']} | {b['task']} | {b['target']} | {b['policy']} | {mm} | {b['n_rows']} | "
                     f"{min(v['mae_dB'] for v in b['models'].values() if v['mae_dB'] is not None):.3f} | {'; '.join(note)} |")
    lines += ["", "## PCA-oracle / effective rank", "",
              "| file | task | policy | target | n_folds | n_targets | r_eff | PCA-oracle MAE (dB) K=8/16/32/64/128 | direct Ridge test MAE |",
              "|---|---|---|---|---:|---:|---:|---|---:|"]
    for o in oracle:
        orc = o["pca_oracle"]
        orcs = "/".join(f"{orc[k]['oracle_test_mae_dB']:.3f}" if k in orc and orc[k]["oracle_test_mae_dB"] is not None else "-"
                        for k in ("8", "16", "32", "64", "128"))
        lines.append(f"| {o['file']} | {o['task']} | {o['policy']} | {o['target']} | {o['n_folds']} | {o['n_targets']} | "
                     f"{o['r_eff']:.2f} | {orcs} | {o['direct_ridge_test_mae_dB']:.3f} |")
    lines += ["", "## Key observations (E2, diagnostic)", "",
              "- Read the numbers from the tables above for this library/version; older hard-coded prose numbers "
              "must not be carried over between versions.",
              "- Fair nonlinear models (MLP, RF, ExtraTrees) predict T1/T2 deterministic-band OASPL well "
              "in-distribution; Ridge on T2 (design+condition only) is much worse because the latent realization "
              "and physics are nonlinear, while Ridge on T1 (with observed rpm/Q/etc.) improves substantially.",
              "- Held-out condition groups are harder than fixed-split in-distribution results; base/impeller "
              "group holdouts are intermediate. Pilot rows use one seed (and one fold per group) and are not formal "
              "full-protocol estimates.",
              "- 20-band deterministic spectra are nearly low-rank in design/condition space: a small number of "
              "PCA components reconstructs them with low oracle MAE; this measures low label rank, not model skill.",
              "- 621-bin line spectra: overall per-bin MLP error can look modest while tone-window / W1 / peak "
              "metrics are much harder; conditional W1/peak metrics use observed rpm and are not blind T2 predictions.",
              "- All of this is on synthetic data whose labels are generated by the same reduced-order model family; "
              "it does not measure real-world learnability or physical accuracy. Never tune physics from ML metrics.", ""]
    os.makedirs(a.mlp_dir, exist_ok=True)
    with open(a.out_md, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    with open(a.out_json, "w", encoding="utf-8") as fh:
        json.dump(dict(benchmark=bench, pca_oracle=oracle,
                       note="diagnostic only; pilots marked; never tune physics from ML accuracy"),
                  fh, ensure_ascii=False, indent=2, default=str)
    print("wrote", a.out_md, a.out_json)


if __name__ == "__main__":
    main()
