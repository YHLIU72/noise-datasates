"""Run paired stage and single-factor ablations for V5.1-S.

Produces stage comparison rows in results/v51_review/ablations.csv.  The paired
subset contains the centre I13_B5, extreme BBD corners, and the two sealed A/B
designs, all at 10 conditions covering the five condition groups.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from datetime import datetime

import numpy as np
import pandas as pd

from ..configs.fidelity import flags_for_stage
from ..configs.platform import UNSEEN
from ..dataset.common import make_designs
from ..dataset.study import StudyConfig, V51Study

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
if REPO not in sys.path:
    sys.path.insert(0, REPO)

ABLATION_MAIN_DESIGNS = ["I13_B5", "I01_B1", "I04_B9", "I08_B5", "I10_B9", "I13_B9"]
ABLATION_COND_IDS = [1, 2, 5, 8, 12, 16, 21, 26, 29, 30]
VARIANTS = [
    dict(name="M1", stage="M1", geometry_policy=None, flag_overrides=None),
    dict(name="M2", stage="M2", geometry_policy=None, flag_overrides=None),
    dict(name="M3", stage="M3", geometry_policy=None, flag_overrides=None),
    dict(name="M4", stage="M4", geometry_policy=None, flag_overrides=None),
    dict(name="M5", stage="M5", geometry_policy=None, flag_overrides=None),
    dict(name="M5_geom_legacy", stage="M5", geometry_policy="legacy_v50", flag_overrides=None),
    dict(name="M5_csd_none", stage="M5", geometry_policy=None,
         flag_overrides={"csd_policy": "none"}),
    dict(name="M5_tone_legacy", stage="M5", geometry_policy=None,
         flag_overrides={"tone_policy": "legacy_cluster"}),
    dict(name="M5_source_A1", stage="M5", geometry_policy=None,
         flag_overrides={"source_policy": "reference_scaled_a1"}),
]


def _ablation_specs():
    main = {d["design_id"]: d for d in make_designs()}
    specs = []
    for did in ABLATION_MAIN_DESIGNS:
        d = main[did]
        specs.append(dict(
            design_id=d["design_id"], impeller_id=d["impeller_id"],
            base_id=d["base_id"], split=d["split"], b2_mm=d["b2_mm"],
            D1_D2=d["D1_D2"], beta2_deg=d["beta2_deg"],
            tongue_gap_ratio=d["tongue_gap_ratio"], evap_thk_mm=d["evap_thk_mm"],
        ))
    for name, c in UNSEEN.items():
        specs.append(dict(
            design_id=name, impeller_id=c["impeller_id"], base_id=c["base_id"],
            split="unseen", b2_mm=c["b2_mm"], D1_D2=c["D1_D2"],
            beta2_deg=c["beta2_deg"], tongue_gap_ratio=c["tongue_gap_ratio"],
            evap_thk_mm=c["evap_thk_mm"],
        ))
    return specs


def _spectral_stats(out_dir):
    from analysis.mlp_probe_v51 import (
        second_diff_stats, peak_stats, tone_mask, pca_summary,
    )
    f = np.load(os.path.join(out_dir, "freq_Hz.npy")).astype(float)
    Y = np.load(os.path.join(out_dir, "spectra_virtual_instrument_dB.npy")).astype(float)
    R = pd.read_csv(os.path.join(out_dir, "runs.csv"))
    band = (f >= 20.0) & (f <= 10000.0)
    freq = f[band]
    Yb = Y[:, band]
    mask = tone_mask(freq, R.rpm_meas.to_numpy(float))
    rough = second_diff_stats(Yb, valid=~mask)
    peaks = peak_stats(Yb, freq)
    row = Yb - Yb.mean(axis=1, keepdims=True)
    pca = pca_summary(row) if len(Yb) >= 2 else dict(rank95=np.nan, effective_rank=np.nan)
    return dict(roughness_masked_mean_dB=float(rough["mean"]),
                roughness_masked_median_dB=float(rough["median"]),
                peaks_median_per_run=float(peaks["median_peaks_per_run"]),
                pca_row_rank95=int(pca["rank95"]),
                pca_row_effective_rank=float(pca["effective_rank"]))


def _summarize_variant(name, vc, out_dir):
    R = pd.read_csv(os.path.join(out_dir, "runs.csv"))
    T = pd.read_csv(os.path.join(out_dir, "runs_reference.csv"))
    Rej = pd.read_csv(os.path.join(out_dir, "rejections.csv"))
    s = _spectral_stats(out_dir)
    fl = flags_for_stage(vc["stage"], vc.get("flag_overrides"))
    if vc.get("geometry_policy"):
        fl["geometry_policy"] = vc["geometry_policy"]
    row = dict(
        variant=name, stage=vc["stage"],
        geometry_policy=str(R.geometry_policy.iloc[0]),
        source_policy=str(R.source_policy.iloc[0]),
        transfer_policy=str(R.transfer_policy.iloc[0]),
        tone_policy=fl["tone_policy"], csd_policy=fl["csd_policy"],
        latent_policy=fl["latent_policy"], sensor_policy=fl["sensor_policy"],
        measurement_mode=str(R.measurement_mode.iloc[0]),
        n_runs=int(len(R)), n_rejections=int(len(Rej)),
        OASPL_dB_mean=float(R.OASPL_dB.mean()),
        OASPL_dB_median=float(R.OASPL_dB.median()),
        OASPL_dB_std=float(R.OASPL_dB.std()),
        OASPL_dBA_median=float(R.OASPL_dBA.median()),
        OASPL_band_dB_median=float(R.OASPL_resolved_band_dB.median()),
        BPF_prominence_dB_median=float(R.BPF_prominence_dB.median()),
        BPF_detection_fraction=float(R.BPF_tone_detected.astype(bool).mean()),
        BPF1_SPL_dB_median=float(R.BPF1_SPL_dB.median()),
        **s,
    )
    src_cols = [c for c in T.columns if c.startswith("source_") and c.endswith("_W")]
    for c in src_cols:
        row[f"median_{c}"] = float(T[c].median())
    totals = T[src_cols].sum(axis=1)
    for c in src_cols:
        row[f"fraction_{c.replace('source_', '').replace('_W', '')}"] = float(
            (T[c] / np.maximum(totals, 1e-30)).median())
    # paired difference vs M1 will be filled by caller
    return row


def run_ablations(out_root: str, results_dir: str, workers: int = 24,
                  seed: int = 2026, force: bool = False, run: bool = True):
    specs = _ablation_specs()
    os.makedirs(out_root, exist_ok=True)
    os.makedirs(results_dir, exist_ok=True)
    logs = []
    dirs = {}
    for vc in VARIANTS:
        name = vc["name"]
        out = os.path.join(out_root, name)
        dirs[name] = out
        if run and (force or not os.path.isfile(os.path.join(out, "runs.csv"))):
            t0 = time.time()
            cfg = StudyConfig(
                out_dir=out, stage=vc["stage"], seed=seed, scenario="default",
                role="ablation", library="ablation", design_specs=specs,
                cond_ids=list(ABLATION_COND_IDS), units=[1], replicates=[0],
                workers=workers, verbose=True,
                geometry_policy_override=vc["geometry_policy"],
                flag_overrides=vc["flag_overrides"],
            )
            V51Study(cfg).run()
            logs.append(dict(variant=name, elapsed_s=time.time() - t0,
                             out_dir=out))
        else:
            logs.append(dict(variant=name, skipped=True, out_dir=out))
    rows = []
    frames = {}
    for vc in VARIANTS:
        name = vc["name"]
        out = dirs[name]
        if not os.path.isfile(os.path.join(out, "runs.csv")):
            rows.append(dict(variant=name, status="missing"))
            continue
        rows.append(_summarize_variant(name, vc, out))
        R = pd.read_csv(os.path.join(out, "runs.csv"))
        frames[name] = R.set_index(
            ["design_id", "cond_id", "unit_id", "replicate_id"])[
            ["OASPL_dB", "OASPL_dBA", "BPF_prominence_dB"]]
    # paired comparison on the intersection of all available variants
    common = None
    for name, df in frames.items():
        keys = set(df.index)
        common = keys if common is None else (common & keys)
    common = sorted(common) if common else []
    base_key = "M1" if "M1" in frames else (sorted(frames)[0] if frames else None)
    for row in rows:
        name = row.get("variant")
        if name not in frames or "delta_OASPL_vs_M1_dB" in row:
            pass
        if name not in frames or base_key is None:
            continue
        df = frames[name].loc[common]
        n_common = len(common)
        row["n_common_pairs"] = int(n_common)
        if base_key in frames:
            b = frames[base_key].loc[common]
            dO = df.OASPL_dB.to_numpy() - b.OASPL_dB.to_numpy()
            row["mean_delta_OASPL_vs_M1_dB"] = float(np.mean(dO))
            row["rms_delta_OASPL_vs_M1_dB"] = float(np.sqrt(np.mean(dO ** 2)))
            row["mean_abs_delta_OASPL_vs_M1_dB"] = float(np.mean(np.abs(dO)))
        # previous variant delta
        idx = [x["variant"] for x in rows].index(name)
        prev = None
        for j in range(idx - 1, -1, -1):
            if rows[j].get("variant") in frames:
                prev = rows[j]["variant"]
                break
        if prev and prev != name:
            p = frames[prev].loc[common]
            row[f"mean_delta_OASPL_vs_{prev}_dB"] = float(
                np.mean(df.OASPL_dB.to_numpy() - p.OASPL_dB.to_numpy()))
            row[f"rms_delta_OASPL_vs_{prev}_dB"] = float(
                np.sqrt(np.mean((df.OASPL_dB.to_numpy() - p.OASPL_dB.to_numpy()) ** 2)))
    out_df = pd.DataFrame(rows)
    out_df.to_csv(os.path.join(results_dir, "ablations.csv"), index=False)
    with open(os.path.join(results_dir, "ablations_detail.json"), "w",
              encoding="utf-8") as fh:
        json.dump(dict(generated_utc=datetime.now().isoformat(),
                       conditions=ABLATION_COND_IDS,
                       designs=[s["design_id"] for s in specs],
                       variants=VARIANTS, logs=logs,
                       paired_keys_count=len(common),
                       rows=rows), fh, ensure_ascii=False, indent=2, default=str)
    print(f"ablations: {len(rows)} variants, {len(common)} paired common keys -> "
          f"{os.path.join(results_dir, 'ablations.csv')}", flush=True)
    return out_df


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-root", default=os.path.join("data", "v51", "ablations"))
    ap.add_argument("--results", default=os.path.join("results", "v51_review"))
    ap.add_argument("--workers", type=int, default=24)
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--no-run", action="store_true",
                    help="only summarise existing ablation directories")
    a = ap.parse_args(argv)
    run_ablations(a.out_root, a.results, workers=a.workers, seed=a.seed,
                  force=a.force, run=not a.no_run)


if __name__ == "__main__":
    main()
