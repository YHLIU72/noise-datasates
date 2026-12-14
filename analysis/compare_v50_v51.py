#!/usr/bin/env python
"""Compare V5.0-L and V5.1-S with the corrected complexity/probe definitions."""
from __future__ import annotations

import argparse
import json
import os
import sys
from datetime import datetime, timezone

import numpy as np
import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if REPO not in sys.path:
    sys.path.insert(0, REPO)

from analysis.mlp_probe_v51 import (  # noqa: E402
    complexity_metrics, load_dataset, target_matrix,
    _fit_predict_linear, _fit_predict_mlp, reg_metrics,
)


def compare_features(data):
    R = data["R"].reset_index(drop=True)
    D = data["D"].drop_duplicates("design_id").set_index("design_id")
    design_cols = ["b2_mm", "D1_D2", "beta2_deg", "tongue_gap_ratio",
                   "evap_thk_mm", "D2_mm", "blade_count", "blade_thk_mm",
                   "evap_area_cm2", "heater_thk_mm", "case_wall_mm",
                   "case_rib_factor"]
    M = R.join(D[[c for c in design_cols if c in D.columns]], on="design_id")
    mode = M["mode"].astype(str).map({"VENT": 0.0, "FOOT": 1.0, "DEF": 2.0})
    intake = M["intake"].astype(str).map({"REC": 0.0, "FRE": 1.0})
    vsup = M["V_supply_command_V"] if "V_supply_command_V" in M.columns else M["V_supply_V"]
    cols = ["blend_door", "blower_level"] + [c for c in design_cols if c in M.columns]
    X = np.column_stack([mode.to_numpy(), intake.to_numpy(),
                         vsup.to_numpy(), M[cols].astype(float).to_numpy()])
    return np.asarray(X, float)


def scalar_probe(data, feature_set="T2_design_command"):
    R = data["R"]
    X = compare_features(data)
    y = target_matrix(data, "OASPL_dB")
    tr = np.asarray((R["split"].astype(str) == "train").to_numpy(), bool).copy()
    te = np.asarray((R["split"].astype(str) == "test").to_numpy(), bool).copy()
    out = {}
    groups = R.loc[te, "design_id"].to_numpy()
    for name, fn in (("ridge", _fit_predict_linear), ("mlp", _fit_predict_mlp)):
        pred, _ = fn(X[tr], y[tr], X[te])
        out[name] = reg_metrics(y[te], pred, groups)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--v50", default=os.path.join("data", "v50", "v50_L_rom"))
    ap.add_argument("--v51", default=os.path.join("data", "v51", "v51_main"))
    ap.add_argument("--out", default=os.path.join("results", "v51_review"))
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    dirs = {"v50": a.v50, "v51": a.v51}
    result = dict(generated_utc=datetime.now(timezone.utc).isoformat(),
                  comparison_note=(
                      "V5.0-L uses legacy expected-spectrum measurement; V5.1-S uses "
                      "Welch time-series virtual observation.  Differences combine "
                      "both model/physics and measurement changes and are diagnostic "
                      "only; no metric was used to tune either dataset."),
                  datasets={})
    for tag, d in dirs.items():
        if not os.path.isfile(os.path.join(d, "runs.csv")):
            result["datasets"][tag] = dict(status="missing")
            continue
        data = load_dataset(d)
        comp = complexity_metrics(data)
        probe = scalar_probe(data)
        R = data["R"]
        comp_exp = None
        pv_path = os.path.join(d, "spectra_virtual_expected_Pa2.npy")
        if os.path.isfile(pv_path):
            Pv = np.load(pv_path).astype(np.float64)
            data_exp = dict(data)
            data_exp["Y_db"] = 10.0 * np.log10(np.maximum(Pv / 2e-5 ** 2, 1e-300))
            try:
                comp_exp = complexity_metrics(data_exp)
            except Exception:
                comp_exp = None
        result["datasets"][tag] = dict(
            dir=d, n_runs=int(len(R)), complexity=comp,
            complexity_virtual_expected=comp_exp, T2_OASPL_probe=probe,
            summary=dict(
                OASPL_dB_mean=float(R.OASPL_dB.mean()),
                OASPL_dB_std=float(R.OASPL_dB.std()),
                BPF_prominence_dB_median=float(R.BPF_prominence_dB.median()),
                BPF_detection_fraction=float(R.BPF_tone_detected.astype(bool).mean()),
            ),
        )
    # flat comparison rows for CSV
    rows = []
    for tag, ds in result["datasets"].items():
        if ds.get("status") == "missing":
            continue
        c = ds["complexity"]
        for pca_name, p in c["pca"].items():
            rows.append(dict(dataset=tag, metric=f"pca_{pca_name}_rank95", value=p["rank95"]))
            rows.append(dict(dataset=tag, metric=f"pca_{pca_name}_effective_rank",
                             value=p["effective_rank"]))
        rows.append(dict(dataset=tag, metric="roughness_raw_mean_dB",
                         value=c["roughness"]["raw"]["mean"]))
        rows.append(dict(dataset=tag, metric="roughness_masked_mean_dB",
                         value=c["roughness"]["tone_masked"]["mean"]))
        rows.append(dict(dataset=tag, metric="peaks_median_per_run",
                         value=c["peaks"]["median_peaks_per_run"]))
        rows.append(dict(dataset=tag, metric="tone_mask_fraction",
                         value=c["tone_mask"]["masked_fraction_by_run_mean"]))
        for model, m in ds["T2_OASPL_probe"].items():
            rows.append(dict(dataset=tag, metric=f"T2_OASPL_{model}_mae_dB",
                             value=m["mae"]))
    pd.DataFrame(rows).to_csv(os.path.join(a.out, "compare_v50_v51.csv"), index=False)
    with open(os.path.join(a.out, "compare_v50_v51.json"), "w", encoding="utf-8") as fh:
        json.dump(result, fh, ensure_ascii=False, indent=2, default=str)
    lines = ["# V5.0-L vs V5.1-S corrected comparison", "",
             f"Generated: {result['generated_utc']}", "",
             "Diagnostic comparison only; V5.0 used legacy expected spectra while "
             "V5.1-S uses Welch time-series observation.", ""]
    for tag, ds in result["datasets"].items():
        if ds.get("status") == "missing":
            lines.append(f"- {tag}: missing")
            continue
        c = ds["complexity"]
        lines += [f"## {tag}", "",
                  f"- runs={ds['n_runs']}",
                  f"- PCA row-centered rank95={c['pca']['row_centered']['rank95']}, "
                  f"column-centered={c['pca']['column_centered']['rank95']}, "
                  f"detrended={c['pca']['detrended_residual']['rank95']}",
                  f"- roughness raw={c['roughness']['raw']['mean']:.3f} dB, "
                  f"tone-masked={c['roughness']['tone_masked']['mean']:.3f} dB",
                  f"- median peaks/run={c['peaks']['median_peaks_per_run']:.2f}",
                  f"- T2 OASPL Ridge MAE={ds['T2_OASPL_probe']['ridge']['mae']:.3f} dB, "
                  f"MLP MAE={ds['T2_OASPL_probe']['mlp']['mae']:.3f} dB"]
        if ds.get("complexity_virtual_expected"):
            ce = ds["complexity_virtual_expected"]
            lines.append(f"- virtual-expected layer roughness masked="
                         f"{ce['roughness']['tone_masked']['mean']:.3f} dB, "
                         f"row rank95={ce['pca']['row_centered']['rank95']}")
        lines.append("")
    with open(os.path.join(a.out, "compare_v50_v51.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    print("wrote comparison to", a.out)
    return result


if __name__ == "__main__":
    main()
