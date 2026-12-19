"""PCA-oracle, effective-rank and tone/wideband diagnostics for V7 (P0-05).

Diagnostic only: these summaries describe the synthetic label geometry and
must never be used to tune physical closure coefficients.  Protocol matches
tools/benchmark_v70_grouped.py (same feature columns, grouped policies and
standardized-target PCA oracle).
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import benchmark_v70_grouped as b70  # noqa: E402

BANDS = b70.BANDS
BANDS_DET = b70.BANDS_DET


def target_matrix(R, lib, target):
    if target == "det_level":
        return R[["OASPL_deterministic_dBA"]].to_numpy(float), ["OASPL_deterministic_dBA"]
    if target == "full_level":
        return R[["OASPL_dBA"]].to_numpy(float), ["OASPL_dBA"]
    if target == "bands_det":
        return R[[f"TO_IEC_{x}Hz" for x in BANDS_DET]].to_numpy(float), BANDS_DET
    if target == "bands":
        return R[[f"TO_IEC_{x}Hz" for x in BANDS]].to_numpy(float), BANDS
    if target == "line":
        fr = np.load(lib / "freq_Hz.npy")
        S = np.load(lib / "spectra_observed_dB.npy", mmap_mode="r")
        sel = (fr >= 20.0) & (fr <= 2500.0)
        return np.asarray(S[:, sel], float), [float(x) for x in fr[sel]]
    raise ValueError(target)


def rank_diag(Y):
    Y = np.asarray(Y, float)
    if Y.shape[1] == 1:
        return dict(n_targets=1, r_eff=1.0, r_PR=1.0, cumvar={})
    Z = StandardScaler().fit_transform(Y)
    s = np.linalg.svd(Z - Z.mean(axis=0), compute_uv=False)
    e = s ** 2
    den = float(np.sum(e ** 2))
    r_eff = float((np.sum(e) ** 2) / den) if den > 0 else 0.0
    cum = np.cumsum(e) / max(float(np.sum(e)), 1e-300)
    return dict(n_targets=int(Y.shape[1]), r_eff=r_eff, r_PR=r_eff,
                n_keff_90=float(np.searchsorted(cum, 0.90) + 1),
                n_keff_99=float(np.searchsorted(cum, 0.99) + 1),
                cumvar={str(k): float(cum[min(k, len(cum)) - 1])
                        for k in (1, 2, 4, 8, 16, 32, 64, 128, 256)})


def pca_oracle(Ytr, Yte):
    Ytr = np.asarray(Ytr, float)
    Yte = np.asarray(Yte, float)
    if Ytr.shape[1] == 1:
        return {}
    ys = StandardScaler().fit(Ytr)
    Ztr = ys.transform(Ytr)
    Zte = ys.transform(Yte)
    out = {}
    for k in (8, 16, 32, 64, 128):
        kk = int(min(k, Ztr.shape[0], Ztr.shape[1]))
        p = PCA(n_components=kk, random_state=2026).fit(Ztr)
        rec = ys.inverse_transform(p.inverse_transform(p.transform(Zte)))
        out[str(k)] = dict(effective_k=kk,
                           train_explained_variance=float(p.explained_variance_ratio_.sum()),
                           oracle_test_mae_dB=float(np.mean(np.abs(rec - Yte))),
                           oracle_test_rmse_dB=float(np.sqrt(np.mean((rec - Yte) ** 2))))
    return out


def tone_energy_split(R, lib):
    fr = np.load(lib / "freq_Hz.npy")
    S = np.load(lib / "spectra_observed_dB.npy", mmap_mode="r")
    P = 10.0 ** (np.asarray(S, float) / 10.0)
    tone = np.zeros(len(fr), bool)
    for r in R.itertuples(index=False):
        fb = 38.0 * float(r.rpm_meas) / 60.0
        for k in range(1, 7):
            tone |= np.abs(fr - k * fb) <= max(8.0, 0.015 * k * fb)
    tot = P.sum(axis=1)
    return dict(median_tone_window_energy_fraction=float(
                    np.median(P[:, tone].sum(axis=1) / np.maximum(tot, 1e-300))),
                p05_tone_window_energy_fraction=float(
                    np.quantile(P[:, tone].sum(axis=1) / np.maximum(tot, 1e-300), 0.05)),
                p95_tone_window_energy_fraction=float(
                    np.quantile(P[:, tone].sum(axis=1) / np.maximum(tot, 1e-300), 0.95)),
                note="tone windows +/-1.5% around BPF harmonics 1..6 using observed rpm")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--lib", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--task", choices=["T1", "T2"], default="T2")
    ap.add_argument("--policy", choices=["fixed", "impeller", "base", "joint", "condition"],
                    default="fixed")
    ap.add_argument("--targets", nargs="+",
                    default=["det_level", "bands_det", "bands", "line"])
    a = ap.parse_args(argv)
    if a.out.exists():
        raise FileExistsError(a.out)
    R = pd.read_csv(a.lib / "runs.csv")
    D = pd.read_csv(a.lib / "designs.csv")
    X, cols = b70.features(R, D, a.task)
    rows = []
    for target in a.targets:
        Y, names = target_matrix(R, a.lib, target)
        for fold, tr, va, te in b70.groups_for(R, a.policy):
            b70.check_split(R, tr, va, te, a.policy)
            rd = rank_diag(Y[tr])
            oracle = pca_oracle(Y[tr], Y[te])
            # direct Ridge baseline (diagnostic; MLP/PCA-MLP live in benchmark_v70)
            best = None
            for alpha in (0.1, 1.0, 10.0):
                import warnings
                from sklearn.exceptions import ConvergenceWarning
                with warnings.catch_warnings(record=True) as ws:
                    warnings.simplefilter("always", ConvergenceWarning)
                    from sklearn.compose import TransformedTargetRegressor
                    from sklearn.linear_model import Ridge
                    from sklearn.pipeline import make_pipeline
                    reg = TransformedTargetRegressor(
                        regressor=make_pipeline(StandardScaler(), Ridge(alpha=alpha)),
                        transformer=StandardScaler())
                    reg.fit(X[tr], Y[tr] if Y.shape[1] > 1 else Y[tr, 0])
                pv = b70.y2d(reg.predict(X[va]))
                vm = float(np.mean(np.abs(pv - Y[va])))
                if best is None or vm < best[0]:
                    best = (vm, alpha)
                val_mae, alpha = best
            reg = TransformedTargetRegressor(
                regressor=make_pipeline(StandardScaler(), Ridge(alpha=alpha)),
                transformer=StandardScaler())
            reg.fit(X[np.r_[tr, va]], Y[np.r_[tr, va]] if Y.shape[1] > 1 else Y[np.r_[tr, va], 0])
            P = b70.y2d(reg.predict(X[te]))
            m = b70.metrics(Y[te], P, R.iloc[te], None)
            rows.append(dict(target=target, fold=fold, n_train=len(tr),
                             n_val=len(va), n_test=len(te), n_targets=Y.shape[1],
                             rank=rd, pca_oracle=oracle,
                             direct_ridge=dict(alpha=alpha, val_mae_dB=val_mae,
                                               test_metrics=m)))
    payload = dict(lib=str(a.lib), task=a.task, policy=a.policy,
                   features=cols, targets=a.targets,
                   tone_energy_split=tone_energy_split(R, a.lib),
                   note=("PCA-oracle/effective-rank diagnostic only; no physics tuning. "
                         "band targets are observed IEC levels; line target is observed "
                         "20-2500 Hz 4 Hz levels reconstructed from spectra_observed_dB"),
                   rows=rows)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(payload, ensure_ascii=False, indent=2, allow_nan=False),
                     encoding="utf-8")
    print(json.dumps({"out": str(a.out), "n_folds": len(rows),
                      "targets": a.targets}, ensure_ascii=False))


if __name__ == "__main__":
    main()
