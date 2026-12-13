#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Compare MLP fitability of V4.1 and V5.0-L with the *same* feature set.

The point is to test whether V5 is harder to fit, not to tune either model.
Common features avoid the V5-only derived geometry columns.
"""
from __future__ import annotations

import argparse
import json
import os
import warnings

import numpy as np
import pandas as pd
from sklearn.linear_model import Ridge
from sklearn.metrics import mean_absolute_error, r2_score
from sklearn.neural_network import MLPRegressor
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore")

NUM = ["b2_mm", "D1_D2", "beta2_deg", "tongue_gap_ratio", "evap_thk_mm",
       "blower_level", "V_supply_V", "blend_door"]
OP = ["rpm_meas", "Q_meas_m3h", "dP_fan_total_meas_Pa", "I_meas_A",
      "P_elec_W", "U2_tip_ms", "V_face_evap_ms", "V_outlet_main_ms",
      "hot_flow_fraction", "BPF_Hz_from_rpm"]


def load(data_dir):
    R = pd.read_csv(os.path.join(data_dir, "runs.csv"))
    D = pd.read_csv(os.path.join(data_dir, "designs.csv"))
    return R, D


def features(R, D):
    X = R.merge(D[["design_id"] + [c for c in NUM if c in D.columns]],
                on="design_id", how="left", suffixes=("", "_d"))
    cols = []
    F = pd.DataFrame(index=X.index)
    for c in NUM:
        if c in X.columns:
            F[c] = X[c]
    F["intake_FRE"] = (X["intake"] == "FRE").astype(float)
    for m in ["VENT", "FOOT", "DEF"]:
        F[f"mode_{m}"] = (X["mode"] == m).astype(float)
    for c in OP:
        if c in X.columns:
            v = X[c].astype(float)
            if v.isna().any():
                v = v.fillna(v.median())   # V4.1 has deliberately missing I_meas_A
            if c in ("rpm_meas", "Q_meas_m3h", "dP_fan_total_meas_Pa",
                     "I_meas_A", "P_elec_W"):
                v = np.log(np.clip(v, 1e-3, None))
            F["op_" + c] = v
    return F.to_numpy(float)


def target_and_names(R):
    to = [c for c in R.columns if c.startswith("TO_") and not c.startswith("TO_full_")]
    Y = pd.DataFrame({
        "OASPL_dB": R["OASPL_dB"], "OASPL_dBA": R["OASPL_dBA"],
        "BPF_prominence_dB": R["BPF_prominence_dB"],
    })
    for c in to:
        Y[c] = R[c]
    return Y.to_numpy(float), list(Y.columns)


def fit(Xtr, Ytr, Xte, seed=0):
    xs = StandardScaler().fit(Xtr)
    ys = StandardScaler().fit(Ytr)
    m = MLPRegressor(hidden_layer_sizes=(128, 64), activation="relu",
                     solver="adam", alpha=1e-4, batch_size=128,
                     learning_rate_init=1e-3, max_iter=500,
                     early_stopping=True, n_iter_no_change=25,
                     validation_fraction=0.12, random_state=seed)
    m.fit(xs.transform(Xtr), ys.transform(Ytr))
    return ys.inverse_transform(m.predict(xs.transform(Xte)))


def fit_ridge(Xtr, Ytr, Xte):
    xs = StandardScaler().fit(Xtr)
    ys = StandardScaler().fit(Ytr)
    m = Ridge(alpha=1.0).fit(xs.transform(Xtr), ys.transform(Ytr))
    return ys.inverse_transform(m.predict(xs.transform(Xte)))


def score(Y, P, names):
    d = {}
    for j, c in enumerate(names):
        d[c] = mean_absolute_error(Y[:, j], P[:, j])
    d["_mean_bands"] = float(np.mean([d[c] for c in names[3:]]))
    d["_r2_oaspla"] = float(r2_score(Y[:, names.index("OASPL_dBA")], P[:, names.index("OASPL_dBA")]))
    d["_r2_bpf"] = float(r2_score(Y[:, names.index("BPF_prominence_dB")], P[:, names.index("BPF_prominence_dB")]))
    return d


def evaluate(data_dir, label):
    R, D = load(data_dir)
    X = features(R, D)
    Y, names = target_and_names(R)
    rng = np.random.default_rng(0)
    idx = rng.permutation(len(X))
    nte = int(0.2 * len(X))
    te, tr = idx[:nte], idx[nte:]
    out = {"label": label, "n": len(X), "n_features": X.shape[1]}
    P = fit(X[tr], Y[tr], X[te])
    s = score(Y[te], P, names)
    Pr = fit_ridge(X[tr], Y[tr], X[te])
    sr = score(Y[te], Pr, names)
    out["random_split"] = dict(
        mlp_mae_oaspla=s["OASPL_dBA"], mlp_r2_oaspla=s["_r2_oaspla"],
        mlp_mae_bpf=s["BPF_prominence_dB"], mlp_r2_bpf=s["_r2_bpf"],
        mlp_mae_bands=s["_mean_bands"],
        ridge_mae_oaspla=sr["OASPL_dBA"], ridge_mae_bpf=sr["BPF_prominence_dB"],
        ridge_mae_bands=sr["_mean_bands"],
    )
    # group CV
    for gname, gcol in (("leave_base_out", "base_id"), ("leave_impeller_out", "impeller_id")):
        g = R[gcol].astype(str).to_numpy()
        rows = []
        for k in np.unique(g):
            m = g == k
            if m.sum() < 10 or (~m).sum() < 100:
                continue
            Pk = fit(X[~m], Y[~m], X[m])
            sk = score(Y[m], Pk, names)
            rows.append((sk["OASPL_dBA"], sk["BPF_prominence_dB"], sk["_mean_bands"]))
        rows = np.array(rows)
        out[gname] = dict(
            n_folds=int(len(rows)),
            mae_oaspla=float(rows[:, 0].mean()),
            mae_bpf=float(rows[:, 1].mean()),
            mae_bands=float(rows[:, 2].mean()),
        )
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--v41", default=os.path.join("data", "deliverable", "dataset_v41_public"))
    ap.add_argument("--v50", default=os.path.join("data", "v50", "v50_L_rom"))
    ap.add_argument("--out", default=os.path.join("results", "v50_complexity", "mlp_compare.json"))
    a = ap.parse_args(argv)
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    res = [evaluate(a.v41, "V4.1 trim6"), evaluate(a.v50, "V5.0-L")]
    with open(a.out, "w", encoding="utf-8") as fh:
        json.dump(res, fh, ensure_ascii=False, indent=2)
    print(json.dumps(res, ensure_ascii=False, indent=2))
    return res


if __name__ == "__main__":
    main()
