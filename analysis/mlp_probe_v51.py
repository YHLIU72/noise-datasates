#!/usr/bin/env python
"""Corrected V5.1-S complexity audit and MLP probe (spec sections 11-12).

This is a diagnostic only.  No generated coefficient was tuned to any ML or
PCA metric.  All folds/features/targets are specified before fitting.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import warnings
from datetime import datetime, timezone

import numpy as np
import pandas as pd

from scipy.signal import find_peaks
from sklearn.decomposition import PCA
from sklearn.exceptions import ConvergenceWarning
from sklearn.impute import SimpleImputer
from sklearn.linear_model import Ridge
from sklearn.neural_network import MLPRegressor
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore", category=ConvergenceWarning)

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if REPO not in sys.path:
    sys.path.insert(0, REPO)

from src.v51.measurement.metrics import third_octave_bands  # noqa: E402

P_REF = 2e-5
BAND_MAX_HZ = 10000.0
DF = 4.0
RPM_ORDER_Z = 38
TONE_MASK_HALF_REL = 0.015
TONE_MASK_MIN_HZ = 2.0 * DF
PEAK_PROMINENCE_DB = 3.0
PEAK_DISTANCE_BINS = 3
PEAK_WIDTH_BINS = 1
PCA_SPECTRUM_COMPONENTS = 32
PCA_BAND_COMPONENTS = 6
RIDGE_ALPHA = 1.0
MLP_HIDDEN = (64, 32)
MLP_MAX_ITER = 120
SEED = 2026


# --------------------------------------------------------------------------
# data and complexity
# --------------------------------------------------------------------------
def load_dataset(directory: str) -> dict:
    f = np.load(os.path.join(directory, "freq_Hz.npy")).astype(float)
    Pd = np.load(os.path.join(directory, "spectra_virtual_instrument_dB.npy")).astype(np.float64)
    R = pd.read_csv(os.path.join(directory, "runs.csv"))
    D = pd.read_csv(os.path.join(directory, "designs.csv"))
    T = pd.read_csv(os.path.join(directory, "runs_reference.csv"))
    meta = json.load(open(os.path.join(directory, "metadata.json"), encoding="utf-8"))
    split_path = os.path.join(directory, "split.json")
    split = json.load(open(split_path, encoding="utf-8")) if os.path.isfile(split_path) else {}
    return dict(dir=directory, f=f, Y_db=Pd, R=R, D=D, T=T, meta=meta, split=split)


def band_names_to_10k():
    fc, _, _, nominal = third_octave_bands()
    return [nm for nm, f0 in zip(nominal, fc) if f0 <= BAND_MAX_HZ]


def tone_mask(freq: np.ndarray, rpm: np.ndarray, z: int = RPM_ORDER_Z,
              harmonics: int = 6, include_sidebands: bool = True) -> np.ndarray:
    """Per-run 2-D pure-tone mask: shape (n_run, n_freq)."""
    freq = np.asarray(freq, float)
    rpm = np.asarray(rpm, float)
    n = len(rpm)
    mask = np.zeros((n, len(freq)), bool)
    for j in range(1, harmonics + 1):
        fc = j * z * rpm / 60.0
        half = np.maximum(TONE_MASK_MIN_HZ, TONE_MASK_HALF_REL * fc)
        mask |= np.abs(freq[None, :] - fc[:, None]) <= half[:, None]
        if include_sidebands:
            x = rpm / 60.0
            for m in (-2, -1, 1, 2):
                fs = np.abs(j * z + m) * x
                halfs = np.maximum(TONE_MASK_MIN_HZ, TONE_MASK_HALF_REL * fs)
                ok = fs <= BAND_MAX_HZ
                mask[ok] |= (np.abs(freq[None, :] - fs[ok, None]) <= halfs[ok, None])
    return mask


def second_diff_stats(Y_db: np.ndarray, valid: np.ndarray | None = None) -> dict:
    """Mean absolute second difference only over 3 consecutive valid points."""
    d2 = np.abs(Y_db[:, 2:] - 2.0 * Y_db[:, 1:-1] + Y_db[:, :-2])
    if valid is None:
        m = np.ones_like(d2, bool)
    else:
        m = valid[:, 2:] & valid[:, 1:-1] & valid[:, :-2]
    c = m.sum(axis=1)
    r = np.divide((d2 * m).sum(axis=1), np.maximum(c, 1))
    r = r[c > 0]
    return dict(mean=float(np.mean(r)), median=float(np.median(r)),
                p05=float(np.percentile(r, 5)), p95=float(np.percentile(r, 95)),
                valid_triplets_mean=float(c.mean()))


def peak_stats(Y_db: np.ndarray, freq: np.ndarray) -> dict:
    counts = np.empty(len(Y_db), int)
    proms = []
    for i in range(len(Y_db)):
        pk, props = find_peaks(Y_db[i], prominence=PEAK_PROMINENCE_DB,
                               distance=PEAK_DISTANCE_BINS,
                               width=PEAK_WIDTH_BINS)
        counts[i] = len(pk)
        if len(pk):
            proms.extend(props["prominences"].tolist())
    return dict(median_peaks_per_run=float(np.median(counts)),
                mean_peaks_per_run=float(np.mean(counts)),
                p10=float(np.percentile(counts, 10)),
                p90=float(np.percentile(counts, 90)),
                median_prominence_dB=float(np.median(proms)) if proms else None,
                params=dict(prominence_dB=PEAK_PROMINENCE_DB,
                            distance_bins=PEAK_DISTANCE_BINS, width_bins=PEAK_WIDTH_BINS,
                            df_Hz=DF, band_Hz=[20.0, BAND_MAX_HZ]))


def pca_summary(X: np.ndarray, max_components: int | None = None) -> dict:
    """PCA summary from SVD of an already centered (or residual) matrix."""
    X = np.asarray(X, float)
    if X.shape[0] > X.shape[1] and max_components is None:
        # SVD still uses min(n,p); this branch documents the choice
        pass
    # economic SVD (n x p); p~2496, n~3510 is manageable
    U, s, Vt = np.linalg.svd(X, full_matrices=False)
    var = s ** 2
    tot = float(var.sum())
    if tot <= 0:
        return dict(rank95=0, rank99=0, effective_rank=0.0, top1_share=1.0)
    r = np.cumsum(var) / tot
    rank95 = int(np.searchsorted(r, 0.95) + 1)
    rank99 = int(np.searchsorted(r, 0.99) + 1)
    p = var / tot
    p = p[p > 0]
    eff = float(np.exp(-np.sum(p * np.log(p))))
    return dict(rank95=rank95, rank99=rank99, effective_rank=eff,
                top1_share=float(r[0]),
                n_components=int(np.sum(var > 1e-18 * tot)))


def complexity_metrics(data: dict) -> dict:
    f = data["f"]; R = data["R"]
    band = (f >= 20.0) & (f <= BAND_MAX_HZ)
    freq = f[band]
    Y = data["Y_db"][:, band]
    if not np.all(np.isfinite(Y)):
        raise ValueError("non-finite observed spectrum")
    mask = tone_mask(freq, R.rpm_meas.to_numpy(float))
    valid = ~mask
    # row-centered, column-centered, detrended residual PCA
    row = Y - Y.mean(axis=1, keepdims=True)
    col = Y - Y.mean(axis=0, keepdims=True)
    u = np.log10(freq / freq[0])
    B = np.column_stack([np.ones_like(u), u, u ** 2])
    coef = Y @ np.linalg.pinv(B).T  # (n, 3)
    detr = Y - coef @ B.T
    detr = detr - detr.mean(axis=1, keepdims=True)
    pca = dict(
        row_centered=pca_summary(row),
        column_centered=pca_summary(col),
        detrended_residual=pca_summary(detr),
    )
    rough_raw = second_diff_stats(Y)
    rough_masked = second_diff_stats(Y, valid=valid)
    peaks = peak_stats(Y, freq)
    return dict(
        frequency_grid=dict(df_Hz=DF, band_Hz=[20.0, BAND_MAX_HZ],
                            n_freq=int(len(freq)), full_f_max_Hz=float(f.max())),
        pca=pca,
        roughness=dict(raw=rough_raw, tone_masked=rough_masked),
        peaks=peaks,
        tone_mask=dict(rule="BPF harmonics 1..6 +/- relative half-width "
                            "max(2*df, 0.015*fc) plus +/-1..2 order sidebands",
                       masked_fraction_by_run_mean=float(mask.mean()),
                       masked_bins_total=int(mask.sum())),
        n_runs=int(len(Y)), n_designs=int(R.design_id.nunique()),
        n_conditions=int(R.cond_id.nunique()),
    )


# --------------------------------------------------------------------------
# features and model helpers
# --------------------------------------------------------------------------
def build_features(data: dict, feature_set: str) -> tuple[np.ndarray, list[str]]:
    R = data["R"].reset_index(drop=True)
    D = data["D"].drop_duplicates("design_id").set_index("design_id")
    design_cols = ["b2_mm", "D1_D2", "beta2_deg", "tongue_gap_ratio",
                   "evap_thk_mm", "D2_mm", "blade_count", "blade_thk_mm",
                   "evap_area_cm2", "heater_thk_mm", "case_wall_mm",
                   "case_rib_factor"]
    M = R.join(D[[c for c in design_cols if c in D.columns]], on="design_id")
    mode = M["mode"].astype(str).map({"VENT": 0.0, "FOOT": 1.0, "DEF": 2.0})
    intake = M["intake"].astype(str).map({"REC": 0.0, "FRE": 1.0})
    M = M.assign(_mode=mode, _intake=intake)
    if feature_set == "T1_observed_workpoint":
        cols = ["_mode", "_intake", "blend_door", "blower_level",
                "V_supply_command_V", "rpm_meas", "Q_meas_m3h",
                "dP_fan_total_meas_Pa", "dP_fan_static_meas_Pa", "I_meas_A",
                "V_motor_meas_V", "P_elec_W", "T_amb_C", "U2_tip_ms",
                "V_face_evap_ms", "V_outlet_main_ms"]
    elif feature_set == "T2_design_command":
        cols = ["_mode", "_intake", "blend_door", "blower_level",
                "V_supply_command_V"]
    else:
        raise ValueError(feature_set)
    cols += [c for c in design_cols if c in M.columns]
    X = M[cols].astype(float).to_numpy()
    if not np.all(np.isfinite(X)):
        raise ValueError(f"non-finite features in {feature_set}")
    return X, cols


def target_matrix(data: dict, target: str) -> np.ndarray:
    R = data["R"]
    if target in ("OASPL_dB", "OASPL_dBA", "BPF_prominence_dB", "BPF1_SPL_dB"):
        return R[target].astype(float).to_numpy()
    if target == "bands_31":
        names = band_names_to_10k()
        cols = [f"TO_{nm}Hz" for nm in names]
        return R[cols].astype(float).to_numpy()
    raise ValueError(target)


def _make_mlp(seed=SEED):
    return MLPRegressor(hidden_layer_sizes=MLP_HIDDEN, activation="relu",
                        solver="adam", alpha=1e-4, learning_rate_init=1e-3,
                        max_iter=MLP_MAX_ITER, early_stopping=False,
                        random_state=seed)


def _fit_predict_linear(Xtr, ytr, Xte, alpha=RIDGE_ALPHA):
    model = Pipeline([("scale", StandardScaler()),
                      ("model", Ridge(alpha=alpha))])
    model.fit(Xtr, ytr)
    return np.asarray(model.predict(Xte)), model


def _fit_predict_mlp(Xtr, ytr, Xte, seed=SEED):
    model = Pipeline([("scale", StandardScaler()), ("model", _make_mlp(seed))])
    model.fit(Xtr, ytr)
    return np.asarray(model.predict(Xte)), model


def _fit_predict_residual_mlp(Xtr, ytr, Xte, seed=SEED):
    base_pred_tr, _ = _fit_predict_linear(Xtr, ytr, Xtr)
    resid = ytr - base_pred_tr
    res_pred_te, _ = _fit_predict_mlp(Xtr, resid, Xte, seed=seed)
    base_pred_te, _ = _fit_predict_linear(Xtr, ytr, Xte)
    return base_pred_te + res_pred_te


def _fit_predict_pca_mlp(Xtr, ytr, Xte, n_components, seed=SEED):
    n_components = int(min(n_components, ytr.shape[1], Xtr.shape[0] - 1))
    pca = PCA(n_components=n_components, random_state=seed)
    scores = pca.fit_transform(ytr)
    pred_scores, _ = _fit_predict_mlp(Xtr, scores, Xte, seed=seed)
    return pca.inverse_transform(pred_scores), pca


def grouped_ci(values: np.ndarray, groups: np.ndarray) -> dict:
    s = pd.DataFrame({"v": np.asarray(values, float), "g": np.asarray(groups)})
    g = s.groupby("g")["v"].mean().dropna()
    if len(g) == 0:
        return dict(mean=np.nan, median=np.nan, std_across_groups=np.nan,
                    n_groups=0, ci95_halfwidth=np.nan)
    mean = float(g.mean()); std = float(g.std(ddof=1)) if len(g) > 1 else 0.0
    return dict(mean=mean, median=float(g.median()), std_across_groups=std,
                n_groups=int(len(g)),
                ci95_halfwidth=float(1.96 * std / np.sqrt(len(g))) if len(g) > 1 else 0.0)


def reg_metrics(y_true, pred, groups) -> dict:
    y_true = np.asarray(y_true, float); pred = np.asarray(pred, float)
    err = np.abs(y_true - pred)
    rmse = float(np.sqrt(np.mean((y_true - pred) ** 2)))
    return dict(mae=float(np.mean(err)), rmse=rmse,
                p50_abs=float(np.median(err)), p95_abs=float(np.percentile(err, 95)),
                max_abs=float(np.max(err)),
                by_design=grouped_ci(err, groups))


def eval_scalar_task(data, feature_set, target, split_col="split"):
    R = data["R"]
    X, cols = build_features(data, feature_set)
    y = target_matrix(data, target)
    tr0 = (R[split_col].astype(str) == "train").to_numpy()
    te0 = (R[split_col].astype(str) == "test").to_numpy()
    ok = np.asarray(np.isfinite(y), bool)
    if ok.ndim > 1:
        ok = ok.all(axis=1)
    tr = np.asarray(tr0, bool) & ok
    te = np.asarray(te0, bool) & ok
    if tr.sum() < 20 or te.sum() < 5:
        return dict(target=target, feature_set=feature_set,
                    status="insufficient_valid_rows", n_train=int(tr.sum()),
                    n_test=int(te.sum()))
    out = dict(target=target, feature_set=feature_set,
               n_train=int(tr.sum()), n_test=int(te.sum()),
               n_features=len(cols), models={})
    ytr, yte = y[tr], y[te]
    groups = R.loc[te, "design_id"].to_numpy()
    models = ["ridge", "mlp", "residual_mlp"]
    if len(ytr.shape) == 2 and ytr.shape[1] > 1:
        models.append("pca_mlp")
    for name in models:
        if name == "ridge":
            pred, _ = _fit_predict_linear(X[tr], ytr, X[te])
        elif name == "mlp":
            pred, _ = _fit_predict_mlp(X[tr], ytr, X[te])
        elif name == "residual_mlp":
            pred = _fit_predict_residual_mlp(X[tr], ytr, X[te])
        elif name == "pca_mlp":
            pred, _ = _fit_predict_pca_mlp(X[tr], ytr, X[te], PCA_BAND_COMPONENTS)
        if pred.ndim == 2:
            mae_bands = np.mean(np.abs(pred - yte), axis=1)
            out["models"][name] = dict(
                band_mae_dB=float(np.mean(mae_bands)),
                band_rmse_dB=float(np.sqrt(np.mean((pred - yte) ** 2))),
                by_design=grouped_ci(mae_bands, groups))
        else:
            out["models"][name] = reg_metrics(yte, pred, groups)
    return out


def eval_spectrum_task(data, feature_set):
    R = data["R"]; f = data["f"]
    band = (f >= 20.0) & (f <= BAND_MAX_HZ)
    freq = f[band]
    Y = data["Y_db"][:, band].astype(np.float64)
    X, cols = build_features(data, feature_set)
    tr = (R["split"].astype(str) == "train").to_numpy().copy()
    te = (R["split"].astype(str) == "test").to_numpy().copy()
    ytr, yte = Y[tr], Y[te]
    groups = R.loc[te, "design_id"].to_numpy()
    rpm_te = R.loc[te, "rpm_meas"].to_numpy(float)
    mask = tone_mask(freq, rpm_te)
    valid = np.ones_like(mask, bool)
    valid &= (freq >= 20.0)[None, :] & (freq <= BAND_MAX_HZ)[None, :]
    res = {}
    preds = {}
    preds["frequency_conditioned_ridge"], _ = _fit_predict_linear(X[tr], ytr, X[te])
    preds["pca_mlp"], _ = _fit_predict_pca_mlp(X[tr], ytr, X[te],
                                               PCA_SPECTRUM_COMPONENTS)
    for name, pred in preds.items():
        err = np.abs(pred - yte)
        mae_all = err[:, valid[0]].mean(axis=1)
        mae_tone = np.divide((err * (mask & valid)).sum(axis=1),
                             np.maximum((mask & valid).sum(axis=1), 1))
        mae_off = np.divide((err * (~mask & valid)).sum(axis=1),
                            np.maximum((~mask & valid).sum(axis=1), 1))
        # BPF1 peak frequency error within +/- 5% of expected BPF1
        f_true_peak, f_pred_peak = [], []
        tone_err_db = []
        for i in range(len(yte)):
            fc = RPM_ORDER_Z * rpm_te[i] / 60.0
            win = (freq >= 0.95 * fc) & (freq <= 1.05 * fc)
            if win.any():
                jt = np.where(win)[0][np.argmax(yte[i, win])]
                jp = np.where(win)[0][np.argmax(pred[i, win])]
                f_true_peak.append(freq[jt]); f_pred_peak.append(freq[jp])
            bandt = np.abs(freq - fc) <= max(TONE_MASK_MIN_HZ,
                                              TONE_MASK_HALF_REL * fc)
            if bandt.any():
                pt = 10.0 ** (yte[i, bandt] / 10.0)
                pp = 10.0 ** (pred[i, bandt] / 10.0)
                tone_err_db.append(abs(10.0 * np.log10(max(pt.sum(), 1e-30) /
                                                       max(pp.sum(), 1e-30))))
        # OASPL from predicted/true line spectra (same 20-10k band)
        true_oaspl = 10.0 * np.log10(np.maximum(
            np.sum(10.0 ** (yte / 10.0), axis=1), 1e-300))
        pred_oaspl = 10.0 * np.log10(np.maximum(
            np.sum(10.0 ** (pred / 10.0), axis=1), 1e-300))
        # fixed-frequency errors
        f_err = {}
        for f0 in (100.0, 500.0, 1000.0, 2000.0, 4000.0, 8000.0):
            k = int(np.argmin(np.abs(freq - f0)))
            f_err[f"{int(f0)}Hz_mae_dB"] = float(np.mean(np.abs(pred[:, k] - yte[:, k])))
        res[name] = dict(
            spectrum_mae_all_dB=float(np.mean(mae_all)),
            spectrum_mae_all_by_design=grouped_ci(mae_all, groups),
            spectrum_mae_tone_dB=float(np.mean(mae_tone)),
            spectrum_mae_off_tone_dB=float(np.mean(mae_off)),
            spectrum_mae_off_tone_by_design=grouped_ci(mae_off, groups),
            bpf1_peak_freq_error_Hz_median=float(np.median(np.abs(
                np.array(f_pred_peak) - np.array(f_true_peak)))) if f_true_peak else np.nan,
            bpf1_integrated_tone_error_dB_median=float(np.median(tone_err_db))
            if tone_err_db else np.nan,
            reconstructed_oaspl_mae_dB=float(np.mean(np.abs(true_oaspl - pred_oaspl))),
            fixed_frequency_errors=f_err,
            rmse_dB=float(np.sqrt(np.mean((pred - yte) ** 2))),
        )
    return dict(feature_set=feature_set, n_train=int(tr.sum()), n_test=int(te.sum()),
                n_freq=int(len(freq)), models=res)


# --------------------------------------------------------------------------
# few-shot, probabilistic, unseen
# --------------------------------------------------------------------------
def few_shot_task(data, seed=SEED):
    R = data["R"].reset_index(drop=True)
    X2, _ = build_features(data, "T2_design_command")
    y = target_matrix(data, "OASPL_dB")
    folds = data["split"].get("leave_impeller_out", [])
    if not folds:
        return dict(status="no_leave_impeller_folds")
    rows = []
    rng = np.random.default_rng(seed)
    for fold in folds:
        held = fold.get("held_out")
        test_designs = set(fold.get("test", []))
        if not test_designs:
            continue
        is_held = R.design_id.isin(test_designs).to_numpy()
        train_idx = np.where(~is_held)[0]
        test_idx_all = np.where(is_held)[0]
        ref_idx = []
        for did in sorted(test_designs):
            didx = np.where((R.design_id == did).to_numpy())[0]
            if len(didx) <= 5:
                continue
            ref_idx.extend(rng.choice(didx, size=5, replace=False).tolist())
        ref_set = set(ref_idx)
        eval_idx = np.array([i for i in test_idx_all if i not in ref_set])
        if len(eval_idx) == 0:
            continue
        p0, _ = _fit_predict_linear(X2[train_idx], y[train_idx], X2[eval_idx])
        p5, _ = _fit_predict_linear(X2[np.r_[train_idx, ref_idx]],
                                    y[np.r_[train_idx, ref_idx]], X2[eval_idx])
        rows.append(dict(held_out=held, n_test=int(len(eval_idx)),
                         mae_zero_shot_dB=float(np.mean(np.abs(y[eval_idx] - p0))),
                         mae_five_shot_dB=float(np.mean(np.abs(y[eval_idx] - p5)))))
    if not rows:
        return dict(status="no_folds")
    df = pd.DataFrame(rows)
    return dict(
        model="ridge", target="OASPL_dB", feature_set="T2_design_command",
        n_folds=len(df), folds=rows,
        zero_shot=dict(mean_mae=float(df.mae_zero_shot_dB.mean()),
                       median_mae=float(df.mae_zero_shot_dB.median()),
                       std_across_folds=float(df.mae_zero_shot_dB.std(ddof=1))
                       if len(df) > 1 else 0.0),
        five_shot=dict(mean_mae=float(df.mae_five_shot_dB.mean()),
                       median_mae=float(df.mae_five_shot_dB.median()),
                       std_across_folds=float(df.mae_five_shot_dB.std(ddof=1))
                       if len(df) > 1 else 0.0),
        note="5 reference conditions per held-out design; remaining 25 conditions evaluated.",
    )


def probabilistic_task(data, feature_set, seed=SEED):
    R = data["R"]
    X, _ = build_features(data, feature_set)
    y = target_matrix(data, "OASPL_dB")
    tr = (R["split"].astype(str) == "train").to_numpy()
    va = (R["split"].astype(str) == "val").to_numpy().copy()
    te = (R["split"].astype(str) == "test").to_numpy().copy()
    # mean model fit on train; variance network trained on validation residuals
    mean_val, mean_model = _fit_predict_mlp(X[tr], y[tr], X[va], seed=seed)
    mu_tr, _ = _fit_predict_mlp(X[tr], y[tr], X[tr], seed=seed)
    resid_tr = y[tr] - mu_tr
    # variance model trained on training residuals (in-sample residuals are
    # slightly optimistic; validation residuals are used for evaluation only)
    logvar_tr = np.log(np.maximum(resid_tr ** 2, 1e-4))
    lv_te, _ = _fit_predict_mlp(X[tr], logvar_tr, X[te], seed=seed + 1)
    mu_te, _ = _fit_predict_mlp(X[tr], y[tr], X[te], seed=seed)
    sigma2 = np.exp(np.clip(lv_te, -12, 12))
    err = y[te] - mu_te
    nll = float(np.mean(0.5 * (np.log(2 * np.pi * sigma2) + err ** 2 / sigma2)))
    z90 = 1.6448536269514722
    cover90 = float(np.mean(np.abs(err) <= z90 * np.sqrt(sigma2)))
    mse = float(np.mean(err ** 2))
    mean_var = float(np.mean(sigma2))
    out = dict(
        feature_set=feature_set, target="OASPL_dB",
        mean_model="mlp", variance_model="two_stage_mlp_on_squared_residuals",
        gaussian_nll=float(nll), coverage_90pct=float(cover90),
        mse_dB2=float(mse), mean_predicted_variance_dB2=float(mean_var),
        predictable_mse_lower_bound_dB2=float(max(mse - mean_var, 0.0)),
        note="Variance network uses training residuals; repeat-measurement "
             "variance should be estimated from repeat/sample libraries.",
    )
    # repeat / sample libraries if present
    for name, subdir in (("sample_library", os.path.join("data", "v51", "v51_sample_library")),
                         ("repeat_library", os.path.join("data", "v51", "v51_repeat_library"))):
        if os.path.isfile(os.path.join(subdir, "runs.csv")):
            Rs = pd.read_csv(os.path.join(subdir, "runs.csv"))
            if name == "sample_library" and {"design_id", "cond_id"}.issubset(Rs.columns):
                g = Rs.groupby(["design_id", "cond_id"])["OASPL_dB"]
                if len(g) and (g.size() > 1).any():
                    std = g.std().dropna()
                    out[f"{name}_conditional_std_median_dB"] = float(std.median())
                    out[f"{name}_conditional_std_mean_dB"] = float(std.mean())
            elif name == "repeat_library" and {"design_id", "cond_id", "replicate_id"}.issubset(Rs.columns):
                g = Rs.groupby(["design_id", "cond_id"])["OASPL_dB"]
                std = g.std().dropna()
                if len(std):
                    out[f"{name}_repeat_std_median_dB"] = float(std.median())
                    out[f"{name}_repeat_std_mean_dB"] = float(std.mean())
    return out


def eval_unseen(data_main, data_ab, feature_set):
    Xtr, _ = build_features(data_main, "T1_observed_workpoint"
                            if feature_set == "T1_observed_workpoint"
                            else "T2_design_command")
    Xab, _ = build_features(data_ab, feature_set)
    tr = (data_main["R"]["split"].astype(str) == "train").to_numpy()
    out = dict(feature_set=feature_set, n_train=int(tr.sum()),
               n_ab=int(len(Xab)), models={})
    groups = data_ab["R"]["design_id"].to_numpy()
    for target in ("OASPL_dB", "OASPL_dBA", "BPF_prominence_dB"):
        ytr_full = target_matrix(data_main, target)
        yab = target_matrix(data_ab, target)
        ok_tr = np.isfinite(ytr_full)
        ok_ab = np.isfinite(yab)
        tr_ok = tr & ok_tr
        if tr_ok.sum() < 20 or ok_ab.sum() < 5:
            continue
        pred, _ = _fit_predict_mlp(Xtr[tr_ok], ytr_full[tr_ok], Xab[ok_ab])
        out["models"][target] = reg_metrics(yab[ok_ab], pred, groups[ok_ab])
    # spectrum model (frequency-conditioned ridge on train)
    f = data_main["f"]
    band = (f >= 20.0) & (f <= BAND_MAX_HZ)
    freq = f[band]
    Ytr = data_main["Y_db"][:, band]
    Yab = data_ab["Y_db"][:, band]
    pred, _ = _fit_predict_linear(Xtr[tr], Ytr[tr], Xab)
    err = np.abs(pred - Yab)
    mask = tone_mask(freq, data_ab["R"].rpm_meas.to_numpy(float))
    mae_all = err.mean(axis=1)
    mae_off = np.divide((err * ~mask).sum(axis=1),
                        np.maximum((~mask).sum(axis=1), 1))
    out["models"]["spectrum_frequency_conditioned_ridge"] = dict(
        spectrum_mae_all_dB=float(mae_all.mean()),
        spectrum_mae_all_by_design=grouped_ci(mae_all, groups),
        spectrum_mae_off_tone_dB=float(mae_off.mean()),
        rmse_dB=float(np.sqrt(np.mean((pred - Yab) ** 2))))
    out["note"] = ("Same-family unseen A/B designs; not an external platform "
                   "validation and not a release acceptance criterion.")
    return out


def summarize_markdown(result: dict) -> str:
    lines = ["# V5.1-S corrected complexity and MLP probe", "",
             f"Generated: {result['generated_utc']}",
             f"Diagnostic only; no ML metric is a release gate.", "",
             "## Data", "",
             f"- Main directory: `{result['data']['main_dir']}`",
             f"- Runs: {result['data']['n_runs']}, designs: {result['data']['n_designs']}",
             f"- Spectrum band: 20-10 kHz, df = {result['probe_params']['df_Hz']} Hz, "
             f"{result['complexity']['frequency_grid']['n_freq']} bins",
             "", "## Complexity (corrected definitions)", "",
             "| PCA variant | rank95 | rank99 | effective rank | top1 share |",
             "|---|---:|---:|---:|---:|"]
    for k, v in result["complexity"]["pca"].items():
        lines.append(f"| {k} | {v['rank95']} | {v['rank99']} | "
                     f"{v['effective_rank']:.1f} | {v['top1_share']:.3f} |")
    r = result["complexity"]["roughness"]
    p = result["complexity"]["peaks"]
    lines += ["", f"- Roughness (second-difference abs mean): raw={r['raw']['mean']:.3f} dB, "
                  f"tone-masked={r['tone_masked']['mean']:.3f} dB (median run values "
                  f"{r['tone_masked']['median']:.3f} dB).",
              f"- Local peaks (prominence>{PEAK_PROMINENCE_DB} dB, distance={PEAK_DISTANCE_BINS}, "
              f"width={PEAK_WIDTH_BINS}): median {p['median_peaks_per_run']:.1f} per run.",
              f"- Tone mask: {result['complexity']['tone_mask']['masked_fraction_by_run_mean']*100:.2f}% "
              f"of bins per run (2-D per-run mask, not union).", "",
              "## Task results (test split)", ""]
    for task_name, task in result["tasks"].items():
        lines.append(f"### {task_name} ({task.get('feature_set')})")
        for model_name, m in task.get("models", {}).items():
            if "mae" in m:
                lines.append(f"- {model_name}: MAE={m['mae']:.3f} dB, "
                             f"by-design 95% CI half-width={m['by_design']['ci95_halfwidth']:.3f} dB, "
                             f"n_groups={m['by_design']['n_groups']}")
            elif "spectrum_mae_all_dB" in m:
                lines.append(f"- {model_name}: all-bin MAE={m['spectrum_mae_all_dB']:.3f} dB; "
                             f"tone MAE={m.get('spectrum_mae_tone_dB', float('nan')):.3f} dB; "
                             f"off-tone MAE={m.get('spectrum_mae_off_tone_dB', float('nan')):.3f} dB; "
                             f"BPF1 peak err={m.get('bpf1_peak_freq_error_Hz_median', float('nan')):.1f} Hz")
            elif "band_mae_dB" in m:
                lines.append(f"- {model_name}: band MAE={m['band_mae_dB']:.3f} dB")
        lines.append("")
    lines += ["## Few-shot and probabilistic diagnostics", ""]
    fs = result.get("T4_few_shot", {})
    if "zero_shot" in fs:
        lines.append(f"- T4 leave-impeller-out: zero-shot MAE={fs['zero_shot']['mean_mae']:.3f} dB; "
                     f"5-shot MAE={fs['five_shot']['mean_mae']:.3f} dB "
                     f"(folds={fs['n_folds']}).")
    for tag in ("T5_probabilistic_T1", "T5_probabilistic_T2"):
        p5 = result.get(tag)
        if p5:
            lines.append(f"- {tag}: NLL={p5['gaussian_nll']:.3f}, 90% coverage="
                         f"{p5['coverage_90pct']*100:.1f}%, MSE={p5['mse_dB2']:.3f}, "
                         f"mean predicted variance={p5['mean_predicted_variance_dB2']:.3f}"
                         + (f", sample-library conditional std median="
                            f"{p5.get('sample_library_conditional_std_median_dB'):.3f} dB"
                            if p5.get("sample_library_conditional_std_median_dB") else ""))
    if result.get("unseen_ab"):
        lines += ["", "## A/B unseen-family diagnostic (not external validation)", ""]
        for fs_name, ub in result["unseen_ab"].items():
            for tgt, m in ub.get("models", {}).items():
                if "mae" in m:
                    lines.append(f"- {fs_name} / {tgt}: MAE={m['mae']:.3f} dB; "
                                 f"by-design CI half-width={m['by_design']['ci95_halfwidth']:.3f} dB")
    lines += ["", "## Notes", "",
              "- MLP/PCA metrics are diagnostic only and were not used to tune coefficients.",
              "- 10-20 kHz bins are outside the high-fidelity closure band and are not scored here.",
              "- A/B are same-family unseen designs; they are not independent-platform validation."]
    return "\n".join(lines) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default=os.path.join("data", "v51", "v51_main"))
    ap.add_argument("--unseen", default=os.path.join("data", "v51", "v51_unseen_ab"))
    ap.add_argument("--out", default=os.path.join("results", "v51_review"))
    ap.add_argument("--seed", type=int, default=SEED)
    ap.add_argument("--fast", action="store_true",
                    help="smoke/fast mode (subsample rows for PCA/model fitting)")
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    data = load_dataset(a.data)
    if a.fast:
        # keep all runs for mask/peak stats? subsample deterministically for speed
        rng = np.random.default_rng(a.seed)
        keep = np.sort(rng.choice(len(data["R"]), size=min(600, len(data["R"])), replace=False))
        for k in ("R", "T"):
            data[k] = data[k].iloc[keep].reset_index(drop=True)
        data["Y_db"] = data["Y_db"][keep]
        # keep split column; split.json folds still reference design ids present
    result = dict(
        generated_utc=datetime.now(timezone.utc).isoformat(),
        data=dict(main_dir=a.data, n_runs=int(len(data["R"])),
                  n_designs=int(data["R"].design_id.nunique())),
        probe_params=dict(
            df_Hz=DF, band_Hz=[20.0, BAND_MAX_HZ],
            tone_mask_half_rel=TONE_MASK_HALF_REL, tone_mask_min_hz=TONE_MASK_MIN_HZ,
            peak_prominence_db=PEAK_PROMINENCE_DB,
            peak_distance_bins=PEAK_DISTANCE_BINS, peak_width_bins=PEAK_WIDTH_BINS,
            pca_spectrum_components=PCA_SPECTRUM_COMPONENTS,
            ridge_alpha=RIDGE_ALPHA, mlp_hidden=MLP_HIDDEN,
            mlp_max_iter=MLP_MAX_ITER, seed=int(a.seed),
            split_protocol="original train/val/test design split; preprocessing "
                           "and models fitted on train only; test runs never seen",
        ),
        complexity=complexity_metrics(data),
    )
    print("complexity done", flush=True)
    tasks = {}
    # T1/T2 scalar + bands
    for fs_name in ("T1_observed_workpoint", "T2_design_command"):
        for target in ("OASPL_dB", "OASPL_dBA", "BPF_prominence_dB",
                       "BPF1_SPL_dB", "bands_31"):
            key = f"{fs_name}::{target}"
            tasks[key] = eval_scalar_task(data, fs_name, target)
            print("done", key, flush=True)
    result["tasks"] = tasks
    # T3 spectrum
    t3 = {}
    for fs_name in ("T1_observed_workpoint", "T2_design_command"):
        t3[fs_name] = eval_spectrum_task(data, fs_name)
        print("done spectrum", fs_name, flush=True)
    result["T3_full_spectrum"] = t3
    result["T4_few_shot"] = few_shot_task(data, seed=a.seed)
    for fs_name in ("T1_observed_workpoint", "T2_design_command"):
        tag = "T5_probabilistic_T1" if fs_name.startswith("T1") else "T5_probabilistic_T2"
        try:
            result[tag] = probabilistic_task(data, fs_name, seed=a.seed)
        except Exception as exc:
            result[tag] = dict(status=f"{type(exc).__name__}:{exc}")
        print("done", tag, flush=True)
    # unseen A/B
    if a.unseen and os.path.isfile(os.path.join(a.unseen, "runs.csv")):
        try:
            ab = load_dataset(a.unseen)
            result["unseen_ab"] = {
                fs_name: eval_unseen(data, ab, fs_name)
                for fs_name in ("T1_observed_workpoint", "T2_design_command")
            }
        except Exception as exc:
            result["unseen_ab"] = dict(status=f"{type(exc).__name__}:{exc}")
    result["notes"] = [
        "Diagnostic only; no coefficient was tuned to ML/PCA metrics.",
        "A/B are same-family unseen designs, not external platform validation.",
        "10-20 kHz is not used for high-fidelity scoring.",
        "T5 variance network uses training residuals; sample/repeat libraries "
        "provide repeat-variance estimates when present.",
    ]
    with open(os.path.join(a.out, "mlp_probe_v51.json"), "w", encoding="utf-8") as fh:
        json.dump(result, fh, ensure_ascii=False, indent=2, default=str)
    with open(os.path.join(a.out, "mlp_probe_v51.md"), "w", encoding="utf-8") as fh:
        fh.write(summarize_markdown(result))
    print("wrote", os.path.join(a.out, "mlp_probe_v51.json"), flush=True)
    return result


if __name__ == "__main__":
    main()
