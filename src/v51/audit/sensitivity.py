"""Summarize seed/scenario sensitivity runs for V5.1-S."""
from __future__ import annotations

import argparse
import json
import os
from datetime import datetime, timezone

import numpy as np
import pandas as pd


def _load_center(path):
    R = pd.read_csv(os.path.join(path, "runs.csv"))
    R = R[(R.design_id == "I13_B5")].copy()
    R["cond_id"] = R["cond_id"].astype(int)
    T = pd.read_csv(os.path.join(path, "runs_reference.csv"))
    T = T[(T.design_id == "I13_B5")].copy()
    T["cond_id"] = T["cond_id"].astype(int)
    return R.set_index("cond_id"), T.set_index("cond_id")


def _summary(R, T):
    src = [c for c in T.columns if c.startswith("source_") and c.endswith("_W")]
    tot = T[src].sum(axis=1)
    out = dict(
        n=len(R),
        OASPL_mean=float(R.OASPL_dB.mean()), OASPL_std=float(R.OASPL_dB.std()),
        OASPL_min=float(R.OASPL_dB.min()), OASPL_max=float(R.OASPL_dB.max()),
        BPF_prominence_median=float(R.BPF_prominence_dB.median()),
        BPF1_SPL_median=float(R.BPF1_SPL_dB.median()),
        source_fraction_median={
            c.replace("source_", "").replace("_W", ""): float((T[c] / np.maximum(tot, 1e-30)).median())
            for c in src
        },
    )
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--main", default=os.path.join("data", "v51", "v51_main"))
    ap.add_argument("--root", default=os.path.join("data", "v51"))
    ap.add_argument("--out", default=os.path.join("results", "v51_review",
                                                  "sensitivity_summary.json"))
    a = ap.parse_args(argv)
    baseR, baseT = _load_center(a.main)
    res = dict(generated_utc=datetime.now(timezone.utc).isoformat(),
               design="I13_B5", conditions=int(len(baseR)),
               baseline=dict(seed=2026, scenario="default",
                             summary=_summary(baseR, baseT)))
    # seeds
    seeds = {}
    for seed in (2027, 2028):
        d = os.path.join(a.root, f"sensitivity_seed_{seed}")
        if os.path.isfile(os.path.join(d, "runs.csv")):
            R, T = _load_center(d)
            common = baseR.index.intersection(R.index)
            diff = (R.loc[common, "OASPL_dB"] - baseR.loc[common, "OASPL_dB"])
            seeds[str(seed)] = dict(summary=_summary(R, T),
                                    n_common=int(len(common)),
                                    mean_delta_OASPL_vs_2026_dB=float(diff.mean()),
                                    mean_abs_delta_OASPL_vs_2026_dB=float(diff.abs().mean()),
                                    rms_delta_OASPL_vs_2026_dB=float(np.sqrt((diff ** 2).mean())))
    res["seeds"] = seeds
    # scenarios
    scen = {}
    for name, dirname in (("all_sigma_zero", "sensitivity_all_sigma_zero"),
                          ("sensitivity_rpm", "sensitivity_rpm"),
                          ("low_uncertainty", "sensitivity_low_uncertainty")):
        d = os.path.join(a.root, dirname)
        if os.path.isfile(os.path.join(d, "runs.csv")):
            R, T = _load_center(d)
            common = baseR.index.intersection(R.index)
            diff = (R.loc[common, "OASPL_dB"] - baseR.loc[common, "OASPL_dB"])
            scen[name] = dict(summary=_summary(R, T),
                              n_common=int(len(common)),
                              mean_delta_OASPL_vs_default_dB=float(diff.mean()),
                              mean_abs_delta_OASPL_vs_default_dB=float(diff.abs().mean()),
                              rms_delta_OASPL_vs_default_dB=float(np.sqrt((diff ** 2).mean())))
    res["scenarios"] = scen
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    with open(a.out, "w", encoding="utf-8") as fh:
        json.dump(res, fh, ensure_ascii=False, indent=2, default=str)
    print("wrote", a.out)
    return res


if __name__ == "__main__":
    main()
