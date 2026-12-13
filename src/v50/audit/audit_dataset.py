#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Audit a generated V5.0-L dataset for internal consistency and provenance."""
from __future__ import annotations

import argparse
import json
import os

import numpy as np
import pandas as pd

from ..configs.platform import MOTOR, P_REF
from ..measurement.metrics import bpf_metrics, oaspl_from_bins, third_octave_from_bins


class Audit:
    def __init__(self):
        self.rows = []

    def add(self, check: str, passed: bool, detail="", max_error=None):
        self.rows.append(dict(check=check, passed=bool(passed), detail=str(detail),
                              max_error=(None if max_error is None else float(max_error))))

    def ok(self, check: str, detail="", max_error=None):
        self.add(check, True, detail, max_error)

    def fail(self, check: str, detail="", max_error=None):
        self.add(check, False, detail, max_error)


def _read_jsonl(path):
    with open(path, encoding="utf-8") as fh:
        return [json.loads(line) for line in fh if line.strip()]


def audit_dataset(out_dir: str) -> dict:
    a = Audit()
    req = ["freq_Hz.npy", "spectra_measured_dB.npy", "spectra_physical_Pa2.npy",
           "spectra_fidelity_mask.npy", "runs.csv", "runs_reference.csv",
           "designs.csv", "metadata.json", "case_manifest.jsonl", "split.json",
           "uncertainty.csv", "sources.h5", "operators.h5", "geometry.h5"]
    missing = [f for f in req if not os.path.exists(os.path.join(out_dir, f))]
    if missing:
        a.fail("required_files", f"missing: {missing}")
        return _finish(a, out_dir)
    a.ok("required_files", f"{len(req)} files present")

    f = np.load(os.path.join(out_dir, "freq_Hz.npy")).astype(float)
    S = np.load(os.path.join(out_dir, "spectra_measured_dB.npy")).astype(float)
    Pp = np.load(os.path.join(out_dir, "spectra_physical_Pa2.npy")).astype(float)
    M = np.load(os.path.join(out_dir, "spectra_fidelity_mask.npy"))
    R = pd.read_csv(os.path.join(out_dir, "runs.csv"))
    T = pd.read_csv(os.path.join(out_dir, "runs_reference.csv"))
    D = pd.read_csv(os.path.join(out_dir, "designs.csv"))
    meta = json.load(open(os.path.join(out_dir, "metadata.json"), encoding="utf-8"))
    man = _read_jsonl(os.path.join(out_dir, "case_manifest.jsonl"))
    split = json.load(open(os.path.join(out_dir, "split.json"), encoding="utf-8"))

    n = len(R)
    a.add("frequency_axis", len(f) == 4996 and abs(f[0] - 20.0) < 1e-9
          and abs(f[-1] - 20000.0) < 1e-9 and np.allclose(np.diff(f), 4.0),
          f"len={len(f)}, [{f[0]}, {f[-1]}]")
    a.add("spectrum_shape", S.shape == (n, 4996) and Pp.shape == (n, 4996),
          f"S={S.shape}, Pp={Pp.shape}, runs={n}")
    a.add("spectrum_finite", np.isfinite(S).all() and np.isfinite(Pp).all(),
          f"dB finite={np.isfinite(S).all()}, Pa2 finite={np.isfinite(Pp).all()}")
    a.add("spectrum_physical_nonnegative", np.all(Pp >= 0),
          f"min={float(Pp.min())}")
    a.add("mask_shape_values", M.shape == (n, 4996) and set(np.unique(M)).issubset({0, 1}),
          f"values={np.unique(M).tolist()}")
    hi = f > 10000.0
    a.add("mask_high_frequency_unresolved", bool(np.all(M[:, hi] == 0)),
          f"bins>10k unresolved={int(np.sum(M[:, hi] == 0))}/{int(M[:, hi].size)}")
    a.add("mask_low_frequency_closure", bool(np.all(M[:, ~hi] == 1)),
          f"bins<=10k closure={int(np.sum(M[:, ~hi] == 1))}/{int(M[:, ~hi].size)}")

    P_lin = 10.0 ** (S / 10.0) * P_REF ** 2
    err_oa, err_aa = [], []
    for i in range(n):
        LZ, LA = oaspl_from_bins(f, P_lin[i])
        err_oa.append(abs(LZ - R.OASPL_dB.iloc[i]))
        err_aa.append(abs(LA - R.OASPL_dBA.iloc[i]))
    a.add("oaspl_reconstruction", max(err_oa) < 0.01, f"max error={max(err_oa):.3e} dB",
          max(err_oa))
    a.add("oaspl_a_reconstruction", max(err_aa) < 0.01, f"max error={max(err_aa):.3e} dB",
          max(err_aa))

    fc, levels, bp, nominal = third_octave_from_bins(f, P_lin[0])
    to_err = []
    for i in range(n):
        _, lv, _, _ = third_octave_from_bins(f, P_lin[i])
        for nm, val in zip(nominal, lv):
            to_err.append(abs(float(val) - float(R[f"TO_{nm}Hz"].iloc[i])))
    a.add("third_octave_reconstruction", max(to_err) < 0.01,
          f"max error={max(to_err):.3e} dB", max(to_err))
    full_cols = [c for c in R.columns if c.startswith("TO_full_")]
    out_cols = [c for c in R.columns if c.startswith("TO_") and not c.startswith("TO_full_")]
    a.add("third_octave_column_count", len(full_cols) == 31 and len(out_cols) == 31,
          f"TO_full={len(full_cols)}, TO={len(out_cols)}")
    consistent_bands = [f"TO_full_{nm}Hz" for nm in nominal[1:-1]]
    to_full_err = []
    for c in consistent_bands:
        other = c.replace("TO_full_", "TO_")
        if other in R:
            to_full_err.append(float(np.max(np.abs(R[c] - R[other]))))
    a.add("to_full_vs_output_consistency", max(to_full_err) < 0.01,
          f"max error={max(to_full_err):.3e} dB", max(to_full_err))

    bpf_cols = ["BPF_prominence_dB", "BPF_peak_dB", "BPF_background_dB", "BPF_tone_SPL_dB"]
    bpf_err = []
    det_mismatch = 0
    for i in range(n):
        b = bpf_metrics(f, P_lin[i], float(R.BPF_Hz_from_rpm.iloc[i]))
        for c in bpf_cols:
            x, y = b[c], R[c].iloc[i]
            if np.isfinite(x) and np.isfinite(y):
                bpf_err.append(abs(float(x) - float(y)))
            elif not (np.isnan(x) and np.isnan(y)):
                bpf_err.append(np.inf)
        if bool(b["BPF_tone_detected"]) != bool(R.BPF_tone_detected.iloc[i]):
            det_mismatch += 1
    a.add("bpf_metrics_reconstruction", max(bpf_err) < 0.01,
          f"max error={max(bpf_err):.3e} dB", max(bpf_err))
    a.add("bpf_detected_consistency", det_mismatch == 0, f"mismatches={det_mismatch}")

    RD = R.merge(D[["design_id", "blade_count"]], on="design_id", how="left")
    err_fb = np.abs(RD.BPF_Hz_from_rpm - RD.rpm_meas * RD.blade_count / 60.0)
    a.add("bpf_frequency_from_rpm", float(err_fb.max()) < 1e-2,
          f"max error={float(err_fb.max()):.3e} Hz", err_fb.max())

    rp = np.abs(R.dP_fan_static_Pa - R.dP_system_est_Pa)
    a.add("fan_system_pressure_balance", float(rp.max()) < 0.1,
          f"max residual={float(rp.max()):.3e} Pa", rp.max())

    RT = R.merge(T[["run_id", "T_winding_C", "Q_true_m3h", "rpm_true",
                    "I_true_A", "P_el_true_W", "W_source_over_shaft", "eta_fan"]],
                 on="run_id", how="left")
    Rv = np.array([MOTOR.R_winding(t) for t in RT.T_winding_C])
    v_err = np.abs(RT.V_motor_meas_V - (MOTOR.Ke * 2 * np.pi * RT.rpm_meas / 60.0
                                        + Rv * RT.I_meas_A + MOTOR.V_brush))
    a.add("motor_voltage_balance", float(np.nanmax(v_err)) < 1e-3,
          f"max residual={float(np.nanmax(v_err)):.3e} V", np.nanmax(v_err))
    a.add("operating_point_consistency",
          bool(np.max(np.abs(RT.Q_meas_m3h - RT.Q_true_m3h)) < 1e-2
               and np.max(np.abs(RT.rpm_meas - RT.rpm_true)) < 1e-2
               and np.max(np.abs(RT.I_meas_A - RT.I_true_A)) < 1e-3),
          "Q/rpm/I match reference")

    a.add("source_power_ratio", bool(np.all(np.isfinite(T.W_source_over_shaft))
                                     and np.all(T.W_source_over_shaft > 0)
                                     and np.all(T.W_source_over_shaft < 1e-4)),
          f"min={T.W_source_over_shaft.min():.3e}, max={T.W_source_over_shaft.max():.3e}")
    a.add("fan_efficiency_range", bool(np.all((T.eta_fan > -0.2) & (T.eta_fan < 1.0))),
          f"[{T.eta_fan.min():.3f}, {T.eta_fan.max():.3f}]")
    a.add("hot_fraction_range", bool(np.all((R.hot_flow_fraction >= 0) & (R.hot_flow_fraction <= 1))),
          f"[{R.hot_flow_fraction.min():.3f}, {R.hot_flow_fraction.max():.3f}]")
    cold = R[R.cond_group.isin(["C1_VENT_REC_COLD", "C2_VENT_FRE_COLD", "C3_FOOT_REC_COLD"])]
    hot = R[R.cond_group.isin(["C4_DEF_FRE_HOT", "C5_VENT_REC_HOT"])]
    a.add("blend_logic", bool(np.all(cold.hot_flow_fraction < 1e-6) and np.all(hot.hot_flow_fraction > 0.9)),
          f"cold max={cold.hot_flow_fraction.max():.3f}, hot min={hot.hot_flow_fraction.min():.3f}")

    a.add("design_count", D.design_id.nunique() == D.design_id.size,
          f"n={D.design_id.nunique()}")
    a.add("geometry_valid", bool(np.all(D.geometry_ok)
                                 and np.all(D.passage_min_mm > 0)
                                 and np.all((D.outlet_blockage > 0) & (D.outlet_blockage < 0.40))),
          f"passage_min={D.passage_min_mm.min():.3f} mm, B2=[{D.outlet_blockage.min():.3f},{D.outlet_blockage.max():.3f}]")
    a.add("cad_hash_present", bool(D.cad_hash.notna().all() and D.cad_hash.astype(str).str.len().eq(16).all()),
          "16-char hashes")
    cond_counts = R.groupby("design_id").cond_id.nunique()
    a.add("condition_completeness", bool(np.all(cond_counts == 30)),
          f"min={int(cond_counts.min())}, max={int(cond_counts.max())}, designs={len(cond_counts)}")
    dup = R.duplicated(subset=["design_id", "cond_id"]).sum()
    a.add("no_duplicate_runs", int(dup) == 0, f"duplicates={int(dup)}")

    train = set(split["designs"].get("train", []))
    val = set(split["designs"].get("val", []))
    test = set(split["designs"].get("test", []))
    unseen = set(split["designs"].get("unseen", []))
    a.add("split_disjoint", not (train & val) and not (train & test) and not (val & test)
          and not (unseen & (train | val | test)),
          f"train={len(train)}, val={len(val)}, test={len(test)}, unseen={len(unseen)}")
    a.add("split_cover", len(train | val | test | unseen) == D.design_id.nunique(),
          f"covered={len(train | val | test | unseen)}, designs={D.design_id.nunique()}")

    a.add("manifest_count", len(man) == n, f"manifest={len(man)}, runs={n}")
    a.add("manifest_provenance", bool(all(len(m.get("input_hash", "")) == 64 for m in man)
                                      and all(m.get("fidelity") == "L_rom" for m in man)),
          "input hashes and fidelity")
    a.add("metadata_consistency", bool(meta.get("n_runs") == n
                                       and meta.get("n_designs") == D.design_id.nunique()
                                       and meta.get("data_origin") == "physics_hybrid_synthetic"
                                       and meta.get("fidelity") == "L_rom"),
          f"n_runs={meta.get('n_runs')}, n_designs={meta.get('n_designs')}")

    try:
        import h5py
        with h5py.File(os.path.join(out_dir, "sources.h5"), "r") as h:
            src_shape = h["source_psd_W_per_Hz"].shape
        with h5py.File(os.path.join(out_dir, "operators.h5"), "r") as h:
            op_shape = h["H_out"].shape
        with h5py.File(os.path.join(out_dir, "geometry.h5"), "r") as h:
            geom_n = h["camber_xy_m"].shape[0]
        a.add("hdf5_evidence", src_shape == (n, 5, 256) and op_shape == (n, 512)
              and geom_n == D.design_id.nunique(),
              f"source={src_shape}, operator={op_shape}, geometry={geom_n}")
    except Exception as exc:
        a.fail("hdf5_evidence", f"{type(exc).__name__}: {exc}")
    a.add("uncertainty_table", os.path.getsize(os.path.join(out_dir, "uncertainty.csv")) > 100,
          "uncertainty.csv non-empty")
    return _finish(a, out_dir)


def _finish(a: Audit, out_dir: str) -> dict:
    df = pd.DataFrame(a.rows)
    npass = int(df.passed.sum())
    result = dict(all_passed=bool(df.passed.all()), n_checks=len(df),
                  n_passed=npass, n_failed=len(df) - npass,
                  checks=df.to_dict(orient="records"))
    vdir = os.path.join(out_dir, "validation")
    os.makedirs(vdir, exist_ok=True)
    with open(os.path.join(vdir, "audit_checks.csv"), "w", encoding="utf-8") as fh:
        df.to_csv(fh, index=False)
    with open(os.path.join(vdir, "audit_report.json"), "w", encoding="utf-8") as fh:
        json.dump(result, fh, ensure_ascii=False, indent=2)
    return result


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("data_dir")
    a = ap.parse_args(argv)
    r = audit_dataset(a.data_dir)
    print(json.dumps({k: v for k, v in r.items() if k != "checks"},
                     ensure_ascii=False, indent=2))
    for c in r["checks"]:
        if not c["passed"]:
            print("FAIL:", c["check"], c["detail"])
    return 0 if r["all_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
