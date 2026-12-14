#!/usr/bin/env python
"""V6.0 candidate MLP / baseline probe (diagnostic only, not a release gate).

Compares same-information T1 (structure + condition + observable workpoint)
and T2 (structure + command only) on grouped train/test splits and reports:
scalar total levels, exact IEC 26-band levels, deterministic line spectrum
(20-2500 Hz), BPF W1 / net tone / broadband components, peak-position error,
data efficiency, conformal prediction interval coverage, leave-impeller/base
group folds, and same-family unseen A/B diagnostics.  No coefficient was
tuned to ML metrics.  V5.1 and V6 data are never mixed for fitting.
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
from sklearn.decomposition import PCA
from sklearn.ensemble import RandomForestRegressor
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import Ridge
from sklearn.neural_network import MLPRegressor
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore", category=ConvergenceWarning)

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if REPO not in sys.path:
    sys.path.insert(0, REPO)

P_REF = 2e-5
DF = 4.0
Z = 38
SEED = 2026
DET_MAX_HZ = 2500.0
IEC_LABELS = ["25", "31.5", "40", "50", "63", "80", "100", "125", "160",
              "200", "250", "315", "400", "500", "630", "800", "1000",
              "1250", "1600", "2000", "2500", "3150", "4000", "5000",
              "6300", "8000"]
IEC_COLS = [f"TO_IEC_{x}Hz" for x in IEC_LABELS]


def load_lib(directory: str):
    R = pd.read_csv(os.path.join(directory, "runs.csv"))
    D = pd.read_csv(os.path.join(directory, "designs.csv"))
    f = np.load(os.path.join(directory, "freq_Hz.npy")).astype(float)
    S = np.load(os.path.join(directory, "spectra_observed_dB.npy")).astype(np.float32)
    meta = json.load(open(os.path.join(directory, "metadata.json"), encoding="utf-8")) \
        if os.path.isfile(os.path.join(directory, "metadata.json")) else {}
    split_path = os.path.join(directory, "split.json")
    split = json.load(open(split_path, encoding="utf-8")) if os.path.isfile(split_path) else {}
    return dict(dir=directory, R=R, D=D, f=f, S=S, meta=meta, split=split)


DESIGN_COLS = [
    "b2_mm", "D1_D2", "beta2_deg", "tongue_gap_ratio", "evap_thk_mm",
    "D2_mm", "blade_count", "blade_thk_mm", "evap_area_cm2",
    "heater_thk_mm", "case_wall_mm", "case_rib_factor",
]


def build_features(data, feature_set: str):
    R = data["R"].reset_index(drop=True)
    D = data["D"].drop_duplicates("design_id").set_index("design_id")
    use_design = [c for c in DESIGN_COLS if c in D.columns]
    M = R.join(D[use_design], on="design_id")
    mode = M["mode"].astype(str).map({"VENT": 0.0, "FOOT": 1.0, "DEF": 3.0})
    intake = M["intake"].astype(str).map({"REC": 0.0, "FRE": 1.0})
    M = M.assign(_mode=mode, _intake=intake)
    if feature_set == "T1_observed_workpoint":
        cols = ["_mode", "_intake", "blend_door", "blower_level",
                "V_supply_command_V", "rpm_meas", "Q_meas_m3h",
                "dP_fan_total_meas_Pa", "dP_fan_static_meas_Pa",
                "I_meas_A", "V_motor_meas_V", "P_elec_W", "T_amb_C",
                "U2_tip_ms", "V_face_evap_ms", "V_outlet_main_ms"]
    elif feature_set == "T2_design_command":
        cols = ["_mode", "_intake", "blend_door", "blower_level",
                "V_supply_command_V"]
    else:
        raise ValueError(feature_set)
    cols += use_design
    X = M[cols].astype(float).to_numpy()
    if not np.all(np.isfinite(X)):
        raise ValueError(f"non-finite features in {feature_set}")
    return X, cols


def band_target(data):
    R = data["R"]
    miss = [c for c in IEC_COLS if c not in R.columns]
    if miss:
        raise ValueError(f"missing IEC26 columns: {miss}")
    return R[IEC_COLS].astype(float).to_numpy()


def scalar_target(data, target: str):
    if target not in data["R"].columns:
        raise ValueError(target)
    return data["R"][target].astype(float).to_numpy()


def make_mlp(hidden=(64, 32), max_iter=160, seed=SEED):
    return MLPRegressor(hidden_layer_sizes=hidden, activation="relu",
                        solver="adam", alpha=1e-4, learning_rate_init=1e-3,
                        max_iter=max_iter, early_stopping=False,
                        random_state=seed)


def fit_ridge(Xtr, ytr, Xte, alpha=1.0):
    m = Pipeline([("sc", StandardScaler()), ("m", Ridge(alpha=alpha))])
    m.fit(Xtr, ytr)
    return np.asarray(m.predict(Xte))


def fit_mlp(Xtr, ytr, Xte, hidden=(64, 32), max_iter=160, seed=SEED):
    m = Pipeline([("sc", StandardScaler()),
                  ("m", make_mlp(hidden, max_iter, seed))])
    m.fit(Xtr, ytr)
    return np.asarray(m.predict(Xte))


def fit_pca_mlp(Xtr, ytr, Xte, n_comp, hidden=(32, 16), seed=SEED):
    n_comp = int(min(n_comp, ytr.shape[1], Xtr.shape[0] - 1))
    pca = PCA(n_components=n_comp, random_state=seed)
    scores = pca.fit_transform(ytr)
    pred = fit_mlp(Xtr, scores, Xte, hidden=hidden, max_iter=120, seed=seed)
    return pca.inverse_transform(pred), pca


def fit_rf(Xtr, ytr, Xte, seed=SEED):
    m = RandomForestRegressor(n_estimators=80, min_samples_leaf=3,
                              n_jobs=-1, random_state=seed)
    m.fit(Xtr, ytr)
    return np.asarray(m.predict(Xte))


def grouped(values, groups):
    df = pd.DataFrame({"v": np.asarray(values, float), "g": np.asarray(groups)})
    g = df.groupby("g")["v"].mean().dropna()
    if len(g) == 0:
        return dict(mean=np.nan, median=np.nan, std_across_groups=np.nan,
                    n_groups=0, ci95_halfwidth=np.nan)
    sd = float(g.std(ddof=1)) if len(g) > 1 else 0.0
    return dict(mean=float(g.mean()), median=float(g.median()),
                std_across_groups=sd, n_groups=int(len(g)),
                ci95_halfwidth=float(1.96 * sd / np.sqrt(len(g))) if len(g) > 1 else 0.0)


def scalar_metrics(ytrue, pred, groups):
    ytrue = np.asarray(ytrue, float)
    pred = np.asarray(pred, float)
    err = np.abs(ytrue - pred)
    ok = np.isfinite(err)
    ytrue, pred, err, groups = ytrue[ok], pred[ok], err[ok], np.asarray(groups)[ok]
    return dict(n=int(len(err)),
                mae=float(np.mean(err)), rmse=float(np.sqrt(np.mean((ytrue - pred) ** 2))),
                p50_abs=float(np.median(err)), p95_abs=float(np.percentile(err, 95)),
                max_abs=float(np.max(err)), by_design=grouped(err, groups))


def eval_scalar(data, feature_set, target, split_col="split"):
    R = data["R"]
    X, cols = build_features(data, feature_set)
    y = scalar_target(data, target)
    tr = (R[split_col].astype(str) == "train").to_numpy() & np.isfinite(y)
    te = (R[split_col].astype(str) == "test").to_numpy() & np.isfinite(y)
    if tr.sum() < 30 or te.sum() < 10:
        return dict(target=target, feature_set=feature_set, status="insufficient")
    groups = R.loc[te, "design_id"].to_numpy()
    out = dict(target=target, feature_set=feature_set, n_train=int(tr.sum()),
               n_test=int(te.sum()), n_features=len(cols), models={})
    for name, fn in [
        ("ridge", lambda: fit_ridge(X[tr], y[tr], X[te])),
        ("random_forest", lambda: fit_rf(X[tr], y[tr], X[te])),
        ("mlp_s", lambda: fit_mlp(X[tr], y[tr], X[te], hidden=(32, 16), max_iter=160)),
        ("mlp_m", lambda: fit_mlp(X[tr], y[tr], X[te], hidden=(64, 32), max_iter=160)),
    ]:
        pred = fn()
        out["models"][name] = scalar_metrics(y[te], pred, groups)
    # conformal 90% interval: fit mean MLP on train, calibrate abs residual on val
    va = (R[split_col].astype(str) == "val").to_numpy() & np.isfinite(y)
    if va.sum() >= 15:
        mu_va = fit_mlp(X[tr], y[tr], X[va], hidden=(64, 32), max_iter=160)
        mu_te = fit_mlp(X[tr], y[tr], X[te], hidden=(64, 32), max_iter=160)
        q90 = float(np.quantile(np.abs(y[va] - mu_va), 0.90, method="higher"))
        cov = float(np.mean(np.abs(y[te] - mu_te) <= q90))
        out["conformal_mlp_m"] = dict(q90_halfwidth_dB=q90,
                                      coverage_90pct=cov,
                                      note="split conformal on validation residuals")
    return out


def eval_bands(data, feature_set):
    R = data["R"]
    X, cols = build_features(data, feature_set)
    Y = band_target(data)
    tr = (R["split"].astype(str) == "train").to_numpy()
    te = (R["split"].astype(str) == "test").to_numpy()
    groups = R.loc[te, "design_id"].to_numpy()
    out = dict(feature_set=feature_set, n_train=int(tr.sum()),
               n_test=int(te.sum()), n_features=len(cols), n_bands=len(IEC_COLS),
               models={})
    preds = {
        "ridge": fit_ridge(X[tr], Y[tr], X[te]),
        "mlp_s": fit_mlp(X[tr], Y[tr], X[te], hidden=(32, 16), max_iter=140),
        "pca_mlp": fit_pca_mlp(X[tr], Y[tr], X[te], 8)[0],
    }
    for name, pred in preds.items():
        err = np.abs(pred - Y[te])
        per_run = err.mean(axis=1)
        out["models"][name] = dict(
            band_mae_dB=float(err.mean()),
            band_rmse_dB=float(np.sqrt(np.mean((pred - Y[te]) ** 2))),
            per_run_mae_by_design=grouped(per_run, groups),
            per_band_mae_dB={nm: float(err[:, j].mean())
                             for j, nm in enumerate(IEC_LABELS)},
        )
    return out


def tone_masks(freq, rpm, harmonics=6):
    freq = np.asarray(freq, float)
    rpm = np.asarray(rpm, float)
    m = np.zeros((len(rpm), len(freq)), bool)
    rot = rpm / 60.0
    for j in range(1, harmonics + 1):
        fc = j * Z * rot
        half = np.maximum(2.0 * DF, 0.015 * fc)
        m |= np.abs(freq[None, :] - fc[:, None]) <= half[:, None]
    return m


def eval_spectrum(data, feature_set):
    R = data["R"]
    f = data["f"]
    sel = f <= DET_MAX_HZ + 1e-9
    freq = f[sel]
    Y = data["S"][:, sel].astype(np.float64)
    X, cols = build_features(data, feature_set)
    tr = (R["split"].astype(str) == "train").to_numpy()
    te = (R["split"].astype(str) == "test").to_numpy()
    groups = R.loc[te, "design_id"].to_numpy()
    rpm_te = R.loc[te, "rpm_meas"].to_numpy(float)
    out = dict(feature_set=feature_set, n_train=int(tr.sum()),
               n_test=int(te.sum()), n_freq=int(len(freq)),
               freq_range_Hz=[20.0, DET_MAX_HZ], n_features=len(cols), models={})
    preds = {
        "ridge": fit_ridge(X[tr], Y[tr], X[te]),
        "pca_mlp": fit_pca_mlp(X[tr], Y[tr], X[te], 32, hidden=(64, 32))[0],
    }
    mask = tone_masks(freq, rpm_te)
    rot = rpm_te / 60.0
    # BPF +/-1.5% windows for W1 reconstruction error
    for name, pred in preds.items():
        err = np.abs(pred - Y[te])
        mae_all = err.mean(axis=1)
        mae_off = np.divide((err * (~mask)).sum(axis=1),
                            np.maximum((~mask).sum(axis=1), 1))
        # BPF1 peak frequency error
        f_true, f_pred, w1_err = [], [], []
        for i in range(len(Y[te])):
            fc = float(Z * rot[i])
            win = (freq >= 0.95 * fc) & (freq <= 1.05 * fc)
            if win.any():
                jt = np.where(win)[0][np.argmax(Y[te][i, win])]
                jp = np.where(win)[0][np.argmax(pred[i, win])]
                f_true.append(freq[jt])
                f_pred.append(freq[jp])
            bw = np.abs(freq - fc) <= 0.015 * fc
            if bw.any():
                pt = np.sum(10.0 ** (Y[te][i, bw] / 10.0))
                pp = np.sum(10.0 ** (pred[i, bw] / 10.0))
                w1_err.append(abs(10.0 * np.log10(max(pt, 1e-30) / max(pp, 1e-30))))
        true_oaspl = 10.0 * np.log10(np.maximum(
            np.sum(10.0 ** (Y[te] / 10.0), axis=1), 1e-300))
        pred_oaspl = 10.0 * np.log10(np.maximum(
            np.sum(10.0 ** (pred / 10.0), axis=1), 1e-300))
        out["models"][name] = dict(
            spectrum_mae_dB=float(mae_all.mean()),
            spectrum_mae_by_design=grouped(mae_all, groups),
            spectrum_mae_off_tone_dB=float(mae_off.mean()),
            spectrum_rmse_dB=float(np.sqrt(np.mean((pred - Y[te]) ** 2))),
            bpf1_peak_freq_error_Hz_median=float(np.median(np.abs(
                np.asarray(f_pred) - np.asarray(f_true)))) if f_true else np.nan,
            bpf_w1_error_dB_median=float(np.median(w1_err)) if w1_err else np.nan,
            reconstructed_det_oaspl_mae_dB=float(np.mean(np.abs(
                true_oaspl - pred_oaspl))),
            fixed_frequency_mae_dB={
                f"{int(f0)}Hz": float(np.mean(np.abs(
                    pred[:, int(np.argmin(np.abs(freq - f0)))] -
                    Y[te][:, int(np.argmin(np.abs(freq - f0)))])))
                for f0 in (100.0, 250.0, 500.0, 1000.0, 2000.0)},
        )
    return out


def eval_data_efficiency(data, feature_set="T2_design_command"):
    R = data["R"]
    X, _ = build_features(data, feature_set)
    y = scalar_target(data, "OASPL_dBA")
    tr = np.where((R["split"].astype(str) == "train").to_numpy() & np.isfinite(y))[0]
    te = np.where((R["split"].astype(str) == "test").to_numpy() & np.isfinite(y))[0]
    rng = np.random.default_rng(SEED)
    groups = R.loc[te, "design_id"].to_numpy()
    rows = []
    for frac in (0.15, 0.3, 0.5, 1.0):
        sub = tr if frac == 1.0 else rng.choice(tr, size=max(60, int(round(frac * len(tr)))),
                                                replace=False)
        for name, pred in [("ridge", fit_ridge(X[sub], y[sub], X[te])),
                           ("mlp_s", fit_mlp(X[sub], y[sub], X[te], hidden=(32, 16), max_iter=140))]:
            m = scalar_metrics(y[te], pred, groups)
            rows.append(dict(fraction=frac, n_train=int(len(sub)), model=name,
                             mae_dB=m["mae"], rmse_dB=m["rmse"]))
    return rows


def eval_unseen(main, unseen, feature_set):
    Xtr, _ = build_features(main, feature_set)
    Xab, _ = build_features(unseen, feature_set)
    tr = (main["R"]["split"].astype(str) == "train").to_numpy()
    out = dict(feature_set=feature_set, n_train=int(tr.sum()),
               n_ab=int(len(Xab)), models={})
    groups = unseen["R"].design_id.to_numpy()
    for target in ("OASPL_dBA", "OASPL_deterministic_dBA", "BPF_W1_dB",
                   "BPF_tone_SPL_dB"):
        if target not in main["R"].columns or target not in unseen["R"].columns:
            continue
        ym = main["R"][target].astype(float).to_numpy()
        yu = unseen["R"][target].astype(float).to_numpy()
        ok_m = tr & np.isfinite(ym)
        ok_u = np.isfinite(yu)
        if ok_m.sum() < 30 or ok_u.sum() < 5:
            continue
        pred = fit_ridge(Xtr[ok_m], ym[ok_m], Xab[ok_u])
        out["models"][target] = dict(
            ridge=scalar_metrics(yu[ok_u], pred, groups[ok_u]))
        pred_m = fit_mlp(Xtr[ok_m], ym[ok_m], Xab[ok_u], hidden=(32, 16), max_iter=120)
        out["models"][target]["mlp_s"] = scalar_metrics(yu[ok_u], pred_m, groups[ok_u])
    # deterministic spectrum diagnostic
    f = main["f"]
    sel = f <= DET_MAX_HZ + 1e-9
    freq = f[sel]
    Ytr = main["S"][:, sel].astype(np.float64)
    Yu = unseen["S"][:, sel].astype(np.float64)
    pred = fit_ridge(Xtr[tr], Ytr[tr], Xab)
    out["models"]["spectrum_det_ridge"] = dict(
        mae_dB=float(np.mean(np.abs(pred - Yu))),
        mae_by_design=grouped(np.mean(np.abs(pred - Yu), axis=1), groups))
    out["note"] = ("Same-family V6 candidate unseen A/B diagnostic only; "
                   "not independent-platform experimental validation and not a gate.")
    return out


def eval_group_folds(main, feature_set="T1_observed_workpoint"):
    R = main["R"]
    y = scalar_target(data=main, target="OASPL_dBA")
    X, _ = build_features(main, feature_set)
    rows = []
    for ftype in ("leave_impeller_out", "leave_base_out"):
        for fd in main["split"].get(ftype, []):
            tr_ids, te_ids = fd.get("train", []), fd.get("test", [])
            if not isinstance(tr_ids, list) or not isinstance(te_ids, list):
                continue
            tr = R.design_id.astype(str).isin([str(x) for x in tr_ids]).to_numpy() & np.isfinite(y)
            te = R.design_id.astype(str).isin([str(x) for x in te_ids]).to_numpy() & np.isfinite(y)
            if tr.sum() < 100 or te.sum() < 10:
                continue
            pred = fit_ridge(X[tr], y[tr], X[te])
            rows.append(dict(fold_type=ftype, held_out=str(fd.get("held_out")),
                             n_test=int(te.sum()),
                             ridge_mae_dB=float(np.mean(np.abs(y[te] - pred)))))
    return rows


def run_probe(main_dir: str, out_dir: str, unseen_dir: str | None = None,
              unit_dir: str | None = None, repeat_dir: str | None = None):
    os.makedirs(out_dir, exist_ok=True)
    t0 = datetime.now(timezone.utc)
    main = load_lib(main_dir)
    result = dict(
        release_id="v60.0_candidate",
        generated_utc=t0.isoformat(),
        diagnostic_only=True, not_release_gate=True,
        data=dict(main_dir=os.path.abspath(main_dir),
                  n_runs=int(len(main["R"])),
                  n_designs=int(main["R"].design_id.nunique()),
                  n_conditions=int(main["R"].cond_id.nunique()),
                  spectrum_band_scored_Hz=[20.0, DET_MAX_HZ],
                  observed_qa="Virtual Welch with V51 Lab instrument/background; not measured"),
        tasks={}, data_efficiency=eval_data_efficiency(main),
        group_folds=eval_group_folds(main),
        notes=[
            "Diagnostic only; no MLP metric is a V6 release gate.",
            "T1 includes observable rpm/Q/pressure/power; T2 uses only structure/command, no latent truth.",
            "Deterministic line spectrum score uses 20-2500 Hz; 2.5-10 kHz statistical extension is not claimed as deterministic.",
            "BPF W1 and net tone excess are scored separately; W1 is total BPF +/-1.5% energy.",
            "No hyperparameter or physics closure coefficient was fitted to these diagnostics.",
        ],
    )
    for fs in ("T1_observed_workpoint", "T2_design_command"):
        for target in ("OASPL_dB", "OASPL_dBA", "OASPL_deterministic_dBA",
                       "BPF_W1_dB", "BPF_tone_SPL_dB"):
            if target not in main["R"].columns:
                continue
            result["tasks"][f"{fs}__{target}"] = eval_scalar(main, fs, target)
        result["tasks"][f"{fs}__iec26_bands"] = eval_bands(main, fs)
        result["tasks"][f"{fs}__spectrum_det"] = eval_spectrum(main, fs)
    if unseen_dir and os.path.isdir(unseen_dir):
        unseen = load_lib(unseen_dir)
        result["unseen_ab"] = {
            fs: eval_unseen(main, unseen, fs)
            for fs in ("T1_observed_workpoint", "T2_design_command")
        }
    for tag, path in (("unit_library", unit_dir), ("repeat_library", repeat_dir)):
        if path and os.path.isdir(path):
            R = pd.read_csv(os.path.join(path, "runs.csv"))
            if tag == "unit_library" and {"design_id", "cond_id"}.issubset(R.columns):
                g = R.groupby(["design_id", "cond_id"])["OASPL_dBA"]
                if (g.size() > 1).any():
                    sd = g.std().dropna()
                    result[f"{tag}_conditional_std_dBA"] = dict(
                        median=float(sd.median()), mean=float(sd.mean()))
            if tag == "repeat_library" and {"design_id", "cond_id", "replicate_id"}.issubset(R.columns):
                g = R.groupby(["design_id", "cond_id"])["OASPL_dBA"]
                sd = g.std().dropna()
                if len(sd):
                    result[f"{tag}_repeat_std_dBA"] = dict(
                        median=float(sd.median()), mean=float(sd.mean()))
    # compact markdown
    md = ["# V6.0 candidate MLP / baseline diagnostic", "",
          f"Generated: {result['generated_utc']}  ",
          f"Main: `{result['data']['main_dir']}`; runs={result['data']['n_runs']}, "
          f"designs={result['data']['n_designs']}.", "",
          "Diagnostic only; MLP accuracy is not a V6 release gate.", "",
          "## Scalar test-split metrics (MAE dB)", "",
          "| task | model | MAE | RMSE | by-design 95% CI half-width |",
          "|---|---|---:|---:|---:|"]
    for k, t in result["tasks"].items():
        for mn, m in t.get("models", {}).items():
            if "mae" in m:
                md.append(f"| {k} | {mn} | {m['mae']:.3f} | {m['rmse']:.3f} | "
                          f"{m['by_design']['ci95_halfwidth']:.3f} |")
    md += ["", "## Band / spectrum task summary", ""]
    for k, t in result["tasks"].items():
        if "n_bands" in t:
            for mn, m in t["models"].items():
                md.append(f"- {k} / {mn}: band MAE={m['band_mae_dB']:.3f} dB")
        if "n_freq" in t:
            for mn, m in t["models"].items():
                md.append(f"- {k} / {mn}: line MAE={m['spectrum_mae_dB']:.3f} dB, "
                          f"off-tone MAE={m['spectrum_mae_off_tone_dB']:.3f} dB, "
                          f"BPF1 peak err median={m['bpf1_peak_freq_error_Hz_median']:.2f} Hz, "
                          f"W1 err median={m['bpf_w1_error_dB_median']:.3f} dB")
    if "unseen_ab" in result:
        md += ["", "## Same-family unseen A/B diagnostic (not external validation)", ""]
        for fs, ub in result["unseen_ab"].items():
            for tgt, models in ub.get("models", {}).items():
                for mn, m in models.items():
                    if isinstance(m, dict) and "mae" in m:
                        md.append(f"- {fs} / {tgt} / {mn}: MAE={m['mae']:.3f} dB")
    with open(os.path.join(out_dir, "mlp_probe_v60.json"), "w", encoding="utf-8") as fh:
        json.dump(result, fh, ensure_ascii=False, indent=2, default=str)
    with open(os.path.join(out_dir, "mlp_probe_v60.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(md) + "\n")
    return result


def main(argv=None):
    ap = argparse.ArgumentParser(description="V6 candidate MLP/baseline diagnostic probe")
    ap.add_argument("--main-dir",
                    default=os.path.join("data", "v60_candidate", "v60.0_candidate", "v60_main"))
    ap.add_argument("--unseen-dir",
                    default=os.path.join("data", "v60_candidate", "v60.0_candidate", "v60_unseen"))
    ap.add_argument("--unit-dir",
                    default=os.path.join("data", "v60_candidate", "v60.0_candidate", "v60_unit"))
    ap.add_argument("--repeat-dir",
                    default=os.path.join("data", "v60_candidate", "v60.0_candidate", "v60_repeat"))
    ap.add_argument("--out-dir", default=os.path.join("results", "v60_audit", "mlp"))
    a = ap.parse_args(argv)
    r = run_probe(a.main_dir, a.out_dir, a.unseen_dir, a.unit_dir, a.repeat_dir)
    print("wrote", os.path.join(a.out_dir, "mlp_probe_v60.json"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
