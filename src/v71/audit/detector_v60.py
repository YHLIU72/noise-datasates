"""V7 BPF local-excess detector with training-fold control thresholds.

Re-derives detection thresholds on V7 no-aero paired control spectra for the
primary split and group-held-out folds.  Does not reuse V5.1 thresholds.
Also reports control false positives and synthetic tone injection hit rates.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import os
import sys

import numpy as np
import pandas as pd

from ...v51.measurement.metrics import add_tone
from ..kernel import PREF, level
from ..measurement.metrics import bpf_local_score


FLOOR_DB = float(10.0 * np.log10(2.0))  # 3.0103 dB conservative floor


def _scores_for_matrix(f, L_db, rpm, Z=38):
    """Compute local BPF1 score/bg/W1 for every row of an observed dB matrix."""
    n = len(L_db)
    scores = np.full(n, np.nan)
    excess = np.full(n, np.nan)
    bg = np.full(n, np.nan)
    w1 = np.full(n, np.nan)
    for i in range(n):
        P = 10.0 ** (np.asarray(L_db[i], float) / 10.0) * PREF ** 2
        fb = Z * float(rpm[i]) / 60.0
        m = bpf_local_score(f, P, fb, float(rpm[i]) / 60.0, 4.0)
        scores[i] = m["local_score_dB"]
        excess[i] = m["local_excess_Pa2"]
        bg[i] = m["local_background_Pa2"]
        w1[i] = m["W1_Pa2"]
    return scores, excess, bg, w1


def _threshold(train_scores):
    tr = train_scores[np.isfinite(train_scores)]
    if len(tr) < 5:
        return FLOOR_DB
    q = float(np.quantile(tr, 0.99, method="higher"))
    return float(max(FLOOR_DB, q))


def _injection_rows(f, L_ctrl, rpm, bg, test_idx, threshold, fold_type, fold,
                    max_runs=None, Z=38):
    idx = np.asarray(test_idx, int)
    if max_runs is not None and len(idx) > max_runs:
        pick = np.linspace(0, len(idx) - 1, max_runs).round().astype(int)
        idx = idx[pick]
    rows = []
    for snr in (0.0, 6.0, 12.0, 20.0):
        hits = 0
        n = 0
        for i in idx:
            if not np.isfinite(bg[i]) or bg[i] <= 0:
                continue
            P = 10.0 ** (np.asarray(L_ctrl[i], float) / 10.0) * PREF ** 2
            fb = Z * float(rpm[i]) / 60.0
            power = float(bg[i]) * 10.0 ** (snr / 10.0)
            add_tone(P, float(f[0]), 4.0, fb, power, 0.0)
            sc = bpf_local_score(f, P, fb, float(rpm[i]) / 60.0, 4.0)["local_score_dB"]
            hits += int(np.isfinite(sc) and sc > threshold)
            n += 1
        rows.append(dict(fold_type=fold_type, fold=str(fold), snr_dB=float(snr),
                         n=int(n), hits=int(hits),
                         hit_rate=float(hits / max(n, 1))))
    return rows


def run_detector(lib_dir: str, out_dir: str):
    os.makedirs(out_dir, exist_ok=True)
    R = pd.read_csv(os.path.join(lib_dir, "runs.csv"))
    T = pd.read_csv(os.path.join(lib_dir, "runs_reference.csv"))
    f = np.load(os.path.join(lib_dir, "freq_Hz.npy")).astype(float)
    Lobs = np.load(os.path.join(lib_dir, "spectra_observed_dB.npy"))
    Lctrl = np.load(os.path.join(lib_dir, "spectra_control_no_aero_dB.npy"))
    split = json.load(open(os.path.join(lib_dir, "split.json"), encoding="utf-8"))
    n = len(R)
    rpm = R.rpm_meas.to_numpy(float)
    c_score, c_exc, c_bg, c_w1 = _scores_for_matrix(f, Lctrl, rpm)
    o_score, o_exc, o_bg, o_w1 = _scores_for_matrix(f, Lobs, rpm)

    print(f"BPF detector scoring: n={n} finite_control={int(np.isfinite(c_score).sum())} "
          f"finite_observed={int(np.isfinite(o_score).sum())}", flush=True)

    folds = []
    # primary design split
    tr = np.flatnonzero(R.split.astype(str).to_numpy() == "train")
    te = np.flatnonzero(R.split.astype(str).to_numpy() == "test")
    va = np.flatnonzero(R.split.astype(str).to_numpy() == "val")
    folds.append(dict(fold_type="design_split", fold="train->test",
                      held_out="split.test", train=tr, test=te, val=va,
                      injection=False))
    # group folds from split.json (design-id or run-id lists)
    for ftype in ("leave_impeller_out", "leave_base_out"):
        for fd in split.get(ftype, []):
            tr_ids = fd.get("train", [])
            te_ids = fd.get("test", [])
            if not isinstance(tr_ids, list) or not isinstance(te_ids, list):
                continue
            tr_mask = R.design_id.astype(str).isin([str(x) for x in tr_ids]).to_numpy()
            te_mask = R.design_id.astype(str).isin([str(x) for x in te_ids]).to_numpy()
            folds.append(dict(fold_type=ftype, fold=str(fd.get("held_out")),
                              held_out=str(fd.get("held_out")),
                              train=np.flatnonzero(tr_mask), test=np.flatnonzero(te_mask),
                              val=np.array([], dtype=int), injection=True))
    # condition-group folds (run-id based)
    for fd in split.get("leave_condition_group_out", []):
        tr_ids = fd.get("train", [])
        te_ids = fd.get("test", [])
        if not isinstance(tr_ids, list) or not isinstance(te_ids, list):
            continue
        # train is a complement run list; guard size
        tr_set = set(map(int, tr_ids))
        te_set = set(map(int, te_ids))
        tr_mask = R.run_id.astype(int).isin(tr_set).to_numpy()
        te_mask = R.run_id.astype(int).isin(te_set).to_numpy()
        folds.append(dict(fold_type="leave_condition_group_out",
                          fold=str(fd.get("held_out")),
                          held_out=str(fd.get("held_out")),
                          train=np.flatnonzero(tr_mask), test=np.flatnonzero(te_mask),
                          val=np.array([], dtype=int), injection=True))

    threshold_rows = []
    injection_rows = []
    primary_threshold = None
    for fi, fd in enumerate(folds):
        tr, te = fd["train"], fd["test"]
        if len(tr) < 5 or len(te) < 1:
            threshold_rows.append(dict(
                fold_type=fd["fold_type"], fold=fd["fold"], held_out=fd["held_out"],
                n_train=int(len(tr)), n_test=int(len(te)), threshold_dB=np.nan,
                train_control_p99_dB=np.nan, train_control_fp_rate=np.nan,
                test_control_fp_rate=np.nan, test_observed_detect_rate=np.nan,
                val_control_fp_rate=np.nan, val_observed_detect_rate=np.nan,
                note="insufficient fold points"))
            continue
        th = _threshold(c_score[tr])
        if fd["fold_type"] == "design_split":
            primary_threshold = th
        tr_c = c_score[tr]
        te_c = c_score[te]
        tr_o = o_score[tr]
        te_o = o_score[te]
        val = fd.get("val", np.array([], dtype=int))
        val_c = c_score[val] if len(val) else np.array([])
        val_o = o_score[val] if len(val) else np.array([])
        threshold_rows.append(dict(
            fold_type=fd["fold_type"], fold=fd["fold"], held_out=fd["held_out"],
            n_train=int(len(tr)), n_test=int(len(te)),
            threshold_dB=float(th),
            train_control_p99_dB=float(np.quantile(tr_c[np.isfinite(tr_c)], 0.99,
                                                   method="higher")) if np.isfinite(tr_c).any() else np.nan,
            train_control_fp_rate=float(np.mean(tr_c > th)),
            test_control_fp_rate=float(np.mean(te_c > th)),
            test_observed_detect_rate=float(np.mean(te_o > th)),
            val_control_fp_rate=(float(np.mean(val_c > th)) if len(val_c) else np.nan),
            val_observed_detect_rate=(float(np.mean(val_o > th)) if len(val_o) else np.nan),
            train_observed_detect_rate=float(np.mean(tr_o > th)),
            threshold_hit_floor=bool(th <= FLOOR_DB + 1e-12),
            note=("design-split threshold=99th percentile control score, floor 10log10(2); "
                  "control spectra are paired V7 no-aero realizations"),
        ))
        if fd.get("injection"):
            injection_rows.extend(_injection_rows(
                f, Lctrl, rpm, c_bg, te, th, fd["fold_type"], fd["fold"],
                max_runs=(None if fd["fold_type"] == "design_split" else 120)))
        if fi == 0:
            injection_rows.extend(_injection_rows(
                f, Lctrl, rpm, c_bg, te, th, fd["fold_type"], fd["fold"],
                max_runs=None))
    if primary_threshold is None:
        primary_threshold = _threshold(c_score[tr])
    # candidate labels using the primary training fold threshold
    cand = pd.DataFrame(dict(
        run_id=R.run_id.astype(int),
        design_id=R.design_id,
        impeller_id=R.impeller_id,
        base_id=R.base_id,
        cond_id=R.cond_id,
        split=R.split,
        unit_id=R.unit_id,
        replicate_id=R.replicate_id,
        rpm_meas=rpm,
        BPF_Hz=38.0 * rpm / 60.0,
        control_local_score_dB=c_score,
        observed_local_score_dB=o_score,
        observed_local_excess_dB=np.where(o_exc > 0, level(np.maximum(o_exc, 1e-300)), np.nan),
        observed_BPF_W1_dB=np.where(c_w1 > 0, level(np.maximum(o_w1, 1e-300)), np.nan),
        control_BPF_W1_dB=np.where(c_w1 > 0, level(np.maximum(c_w1, 1e-300)), np.nan),
        threshold_primary_dB=float(primary_threshold),
        candidate_detected=(o_score > primary_threshold),
        candidate_control_positive=(c_score > primary_threshold),
        fixed_floor_detected=np.asarray(R.BPF_tone_detected, bool)
        if "BPF_tone_detected" in R else np.zeros(n, bool),
        net_tone_excess_dB=np.where(o_score > primary_threshold,
                                    np.asarray(o_exc, float), np.nan),
    ))
    cand.to_csv(os.path.join(out_dir, "candidate_labels.csv"), index=False)
    th_df = pd.DataFrame(threshold_rows)
    th_df.to_csv(os.path.join(out_dir, "fold_thresholds.csv"), index=False)
    inj_df = pd.DataFrame(injection_rows)
    inj_df.to_csv(os.path.join(out_dir, "injections.csv"), index=False)
    # summary
    prim = th_df[th_df.fold_type == "design_split"].iloc[0].to_dict()
    inj_prim = inj_df[inj_df.fold_type == "design_split"]
    summary = dict(
        release_id="v71.0_candidate",
        generated_utc=datetime.now(timezone.utc).isoformat(),
        library_dir=os.path.abspath(lib_dir),
        method=("Order-centred 5-bin local excess around BPF1 with sidebands "
                "+/-1X, +/-2X excluded; threshold=max(10log10(2), 99th percentile "
                "of training-fold paired no-aero control score). W1 is separate "
                "BPF +/-1.5% total energy; net tone excess is separate from W1."),
        n_runs=int(n), threshold_floor_dB=FLOOR_DB,
        primary_threshold_dB=float(primary_threshold),
        primary_metrics={k: (float(v) if isinstance(v, (int, float, np.floating, np.integer)) else v)
                         for k, v in prim.items()},
        primary_injections=inj_prim.to_dict(orient="records"),
        n_fold_thresholds=int(len(th_df)),
        fold_threshold_summary=dict(
            min_dB=float(th_df.threshold_dB.min()),
            max_dB=float(th_df.threshold_dB.max()),
            median_dB=float(th_df.threshold_dB.median()),
            test_control_fp_rate_min=float(th_df.test_control_fp_rate.min()),
            test_control_fp_rate_max=float(th_df.test_control_fp_rate.max()),
            test_observed_detect_rate_min=float(th_df.test_observed_detect_rate.min()),
            test_observed_detect_rate_max=float(th_df.test_observed_detect_rate.max()),
        ),
        note=("V7 thresholds are re-derived on V7 no-aero control spectra per fold; "
              "V5.1 fixed thresholds are not reused. Control false positives and "
              "injections are synthetic self-consistency diagnostics, not hardware "
              "detector validation. Observed spectra include V51 Lab instrument "
              "response/background and measurement variance."),
        limitations=[
            "Paired control removes aerodynamic tones but retains mechanical rotor/motor tones and V7 broadband/measurement model.",
            "This is a synthetic detector audit, not experimental success rate.",
            "A/B/unseen libraries are not used to fit thresholds.",
        ],
    )
    with open(os.path.join(out_dir, "detector_summary.json"), "w", encoding="utf-8") as fh:
        json.dump(summary, fh, ensure_ascii=False, indent=2, default=str)
    return summary


def main(argv=None):
    ap = argparse.ArgumentParser(description="V7.1 BPF detector fold-threshold audit")
    ap.add_argument("--library-dir",
                    default=os.path.join("data", "v71_candidate", "v71.0_candidate", "v71_main"))
    ap.add_argument("--out", default=os.path.join("results", "v71_audit", "detector"))
    a = ap.parse_args(argv)
    s = run_detector(a.library_dir, a.out)
    print("primary threshold dB:", s["primary_threshold_dB"])
    print("primary metrics:", s["primary_metrics"])
    print("primary injections:", s["primary_injections"])
    print("fold summary:", s["fold_threshold_summary"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
