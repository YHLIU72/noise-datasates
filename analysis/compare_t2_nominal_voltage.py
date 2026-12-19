"""Compare original V7.0 T2 MLP/ExtraTrees scores with nominal-voltage rerun.

Original (legacy) results are in results/v70_audit/mlp and used
runs.csv V_supply_command_V = nominal V_set + hidden per-run voltage jitter.
The corrected rerun is in results/v70_audit/mlp_nominal_voltage and replaces
V_supply_command_V by the public nominal V_set mapped from cond_id
(src.v51.configs.platform.CONDITIONS, rounded to 3 decimals), keeping labels,
splits, seeds and training grids identical.

Diagnostic only; never used to tune physical closures.
"""
from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

OLD = Path("results/v70_audit/mlp")
NEW = Path("results/v70_audit/mlp_nominal_voltage")
OUT = NEW / "summary.json"
OUT_MD = NEW / "summary.md"
ORDER = [
    "T2_det_level_fixed.json",
    "T2_full_level_fixed.json",
    "T2_bands_det_fixed.json",
    "T2_det_level_base_pilot.json",
    "T2_det_level_impeller_pilot.json",
    "T2_det_level_condition_pilot.json",
    "T2_line_fixed_pilot.json",
]


def _rows(j):
    out = []
    for r in j["rows"]:
        out.append(dict(model=r["model"], seed=int(r["seed"]), fold=r["fold"],
                        param=str(r["param"]), pca_dim=r["pca_dim"],
                        n_train=int(r["n_train"]), n_val=int(r["n_val"]),
                        n_test=int(r["n_test"]), val=r["val_mae_dB"],
                        test=r["test_metrics"]["mae_dB"],
                        rmse=r["test_metrics"]["rmse_dB"]))
    return pd.DataFrame(out)


def main():
    tasks = []
    for fn in ORDER:
        op, np_ = OLD / fn, NEW / fn
        if not np_.exists():
            continue
        oj = json.loads(op.read_text(encoding="utf-8"))
        nj = json.loads(np_.read_text(encoding="utf-8"))
        o, n = _rows(oj), _rows(nj)
        models = sorted(set(n.model.unique()))
        entry = dict(file=fn, task=nj["task"], target=nj["target"],
                     policy=nj["policy"], seeds=nj.get("seeds"),
                     command_voltage_policy=nj.get("command_voltage_policy"),
                     old_file=str(op), new_file=str(np_), models={})
        for m in models:
            oo, nn = o[o.model == m], n[n.model == m]
            entry["models"][m] = dict(
                old=dict(n_rows=int(len(oo)), mean_mae_dB=float(oo.test.mean()),
                         sd_mae_dB=float(oo.test.std(ddof=0)),
                         min_mae_dB=float(oo.test.min()),
                         max_mae_dB=float(oo.test.max()),
                         mean_val_mae_dB=float(oo.val.mean()),
                         params=sorted(oo.param.unique().tolist()),
                         per_seed=oo.groupby("seed").test.mean().round(6).to_dict()),
                new=dict(n_rows=int(len(nn)), mean_mae_dB=float(nn.test.mean()),
                         sd_mae_dB=float(nn.test.std(ddof=0)),
                         min_mae_dB=float(nn.test.min()),
                         max_mae_dB=float(nn.test.max()),
                         mean_val_mae_dB=float(nn.val.mean()),
                         params=sorted(nn.param.unique().tolist()),
                         per_seed=nn.groupby("seed").test.mean().round(6).to_dict()),
                delta_new_minus_old_mean_mae_dB=float(nn.test.mean() - oo.test.mean()),
                split_identical=bool(
                    len(oo) == len(nn) and
                    (oo[["seed", "fold", "n_train", "n_val", "n_test"]].reset_index(drop=True) ==
                     nn[["seed", "fold", "n_train", "n_val", "n_test"]].reset_index(drop=True)).all().all()),
            )
        tasks.append(entry)

    # jitter statistics (audit only; not used as model input)
    lib = Path("data/v70_candidate/v70.0_candidate/v70_main")
    R = pd.read_csv(lib / "runs.csv")
    T = pd.read_csv(lib / "runs_reference.csv")
    from src.v51.configs.platform import CONDITIONS
    nom = {int(c["cond_id"]): round(float(c["V_set"]), 3) for c in CONDITIONS}
    j = T["V_supply_jitter_V"].astype(float)
    cmd = R["V_supply_command_V"].astype(float)
    nominal = R["cond_id"].astype(int).map(nom).astype(float)
    jitter_stats = dict(
        n_runs=int(len(R)), nominal_conditions=len(nom),
        jitter_sd_V=float(j.std(ddof=0)), jitter_min_V=float(j.min()),
        jitter_max_V=float(j.max()),
        n_runs_command_equals_nominal=int((np.abs(cmd - nominal) < 1e-9).sum()),
        max_abs_command_minus_nominal_V=float((cmd - nominal).abs().max()),
        within_cond_unique_command_min=int(R.groupby("cond_id").V_supply_command_V.nunique().min()),
        within_cond_unique_command_max=int(R.groupby("cond_id").V_supply_command_V.nunique().max()),
        formula="V_supply_command_V = round(V_set_nominal + V_supply_jitter_V, 3)",
    )
    summary = dict(
        generated_utc=datetime.now(timezone.utc).isoformat(),
        library="data/v70_candidate/v70.0_candidate/v70_main",
        issue=("V7.0 runs.csv V_supply_command_V is nominal V_set + per-run hidden "
               "latent voltage jitter (worker.py cond_eff passed to observe_run_inputs). "
               "T2 has no operating-point observations, so this column exposed a hidden "
               "simulation input unavailable at prediction time. It is hidden-input/feature "
               "leakage, not target leakage."),
        correction=("For the audit rerun only, V_supply_command_V is replaced by the "
                    "public nominal V_set mapped by cond_id from V51 CONDITIONS rounded to "
                    "3 decimals; labels, split columns, seeds, folds, feature dims and "
                    "model/training grids are unchanged. No data were regenerated. "
                    "Only models mlp and extra were rerun (line pilot: mlp was the only "
                    "MLP/Extra-family model in the original budget)."),
        jitter_stats=jitter_stats,
        tasks=tasks,
    )
    OUT.write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")

    lines = [
        "# V7.0 T2 nominal-voltage leakage audit: MLP / ExtraTrees rerun",
        "",
        "Original V7.0 `runs.csv` wrote `V_supply_command_V = round(nominal V_set + hidden "
        "per-run voltage jitter, 3)`; the T2 baseline used it as an 11th feature. The rerun "
        "replaces that column by the public nominal V_set mapped from `cond_id` (V51 "
        "CONDITIONS, 3 decimals). Labels, splits, seeds, folds and training grids are "
        "unchanged; only `mlp` and `extra` were rerun. Diagnostic only — never tune physics.",
        "",
        f"Jitter in `v70_main`: SD {jitter_stats['jitter_sd_V']:.4f} V, range "
        f"[{jitter_stats['jitter_min_V']:.4f}, {jitter_stats['jitter_max_V']:.4f}] V; "
        f"only {jitter_stats['n_runs_command_equals_nominal']}/{jitter_stats['n_runs']} "
        "runs have command == nominal; within-condition unique command values "
        f"{jitter_stats['within_cond_unique_command_min']}–{jitter_stats['within_cond_unique_command_max']}.",
        "",
        "| File | Model | Old contaminated test MAE dB (mean [min, max]) | Nominal-voltage test MAE dB (mean [min, max]) | Δ (new−old) dB | Old params → new params | Split identical |",
        "|---|---|---:|---:|---:|---|---|",
    ]
    for e in tasks:
        for m, d in e["models"].items():
            o, n = d["old"], d["new"]
            lines.append(
                f"| {e['file']} | {m} | {o['mean_mae_dB']:.4f} [{o['min_mae_dB']:.4f}, {o['max_mae_dB']:.4f}] | "
                f"{n['mean_mae_dB']:.4f} [{n['min_mae_dB']:.4f}, {n['max_mae_dB']:.4f}] | "
                f"{d['delta_new_minus_old_mean_mae_dB']:+.4f} | {o['params']} → {n['params']} | "
                f"{d['split_identical']} |")
    lines += [
        "",
        "Notes: `T2_bands_det_fixed` is multi-output 20-band MAE; `T2_line_fixed_pilot` is the "
        "621-bin pilot where original budget had only `mlp` (no ExtraTrees). The condition-policy "
        "pilot has only 5 held-out condition groups and one seed; its MLP mean change is dominated "
        "by one fold/hyperparameter selection change, so do not interpret it as precision.",
    ]
    OUT_MD.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("wrote", OUT, OUT_MD)
    print("\n".join(lines))


if __name__ == "__main__":
    main()
