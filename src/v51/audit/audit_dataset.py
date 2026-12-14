"""Audit a generated V5.1-S dataset directory against the specification."""
from __future__ import annotations

import argparse
import json
import os
from datetime import datetime, timezone

import numpy as np
import pandas as pd

from ..configs.fidelity import V51_META
from ..configs.platform import CONDITIONS, P_REF
from ..measurement.metrics import (
    a_weight_db, bpf_metrics, oaspl_from_bins, third_octave_bands,
)
from ..dataset.common import _git_commit, _versions


def _read_jsonl(path):
    rows = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.strip():
                rows.append(json.loads(line))
    return rows


def audit_dataset(out_dir: str) -> dict:
    checks = []

    def add(name, ok, detail=""):
        checks.append(dict(check=name, passed=bool(ok), detail=str(detail)))

    required = [
        "designs.csv", "runs.csv", "runs_reference.csv", "rejections.csv",
        "parts.csv", "assemblies.csv", "sessions.csv", "uncertainty.csv",
        "case_manifest.jsonl", "split.json", "freq_Hz.npy",
        "spectra_nominal_expected_Pa2.npy", "spectra_actual_expected_Pa2.npy",
        "spectra_virtual_expected_Pa2.npy", "spectra_virtual_instrument_dB.npy",
        "spectra_measured_dB.npy", "spectra_fidelity_mask.npy", "sources.h5",
        "operators.h5", "geometry.h5", "frozen_reference.json",
        "prior_registry.json", "metadata.json", "run_config.json", "run.log",
    ]
    missing = [f for f in required if not os.path.isfile(os.path.join(out_dir, f))]
    add("required_files_exist", not missing, f"missing={missing}")

    meta = json.load(open(os.path.join(out_dir, "metadata.json"), encoding="utf-8"))
    R = pd.read_csv(os.path.join(out_dir, "runs.csv"))
    T = pd.read_csv(os.path.join(out_dir, "runs_reference.csv"))
    D = pd.read_csv(os.path.join(out_dir, "designs.csv"))
    Rej = pd.read_csv(os.path.join(out_dir, "rejections.csv"))
    parts = pd.read_csv(os.path.join(out_dir, "parts.csv"))
    asm = pd.read_csv(os.path.join(out_dir, "assemblies.csv"))
    ses = pd.read_csv(os.path.join(out_dir, "sessions.csv"))
    unc = pd.read_csv(os.path.join(out_dir, "uncertainty.csv"))
    split = json.load(open(os.path.join(out_dir, "split.json"), encoding="utf-8"))
    manifests = _read_jsonl(os.path.join(out_dir, "case_manifest.jsonl"))
    f = np.load(os.path.join(out_dir, "freq_Hz.npy"))
    Pn = np.load(os.path.join(out_dir, "spectra_nominal_expected_Pa2.npy"))
    Pa = np.load(os.path.join(out_dir, "spectra_actual_expected_Pa2.npy"))
    Pv = np.load(os.path.join(out_dir, "spectra_virtual_expected_Pa2.npy"))
    Pd = np.load(os.path.join(out_dir, "spectra_virtual_instrument_dB.npy"))
    Pm = np.load(os.path.join(out_dir, "spectra_measured_dB.npy"))
    M = np.load(os.path.join(out_dir, "spectra_fidelity_mask.npy"))

    add("counts_match_metadata", len(R) == meta["n_runs"] == len(T) == len(manifests),
        f"runs={len(R)} meta={meta['n_runs']} ref={len(T)} manifest={len(manifests)}")
    add("rejections_match_metadata", len(Rej) == meta["n_rejections"],
        f"rejections={len(Rej)} meta={meta['n_rejections']}")
    add("run_ids_unique_sequential",
        len(R) == R.run_id.nunique() and
        (len(R) == 0 or (R.run_id.min() == 0 and R.run_id.max() == len(R) - 1)),
        f"n={len(R)}")
    key_cols = ["design_id", "cond_id", "unit_id", "replicate_id"]
    add("record_keys_unique", not R.duplicated(key_cols).any(),
        f"duplicates={int(R.duplicated(key_cols).sum())}")

    meta_cols = dict(data_origin=V51_META["data_origin"],
                     model_version=V51_META["model_version"],
                     fidelity=V51_META["fidelity"],
                     solver_status=V51_META["solver_status"])
    bad_meta = {k: int((R[k].astype(str) != v).sum()) for k, v in meta_cols.items()}
    add("data_origin_and_version_labels", all(v == 0 for v in bad_meta.values()),
        f"bad={bad_meta}")
    add("metadata_claims_honest",
        meta["data_origin"] == "physics_hybrid_synthetic" and
        meta["model_version"] == "5.1-S" and meta["fidelity"] == "L_rom" and
        meta["solver_status"] == "stochastic_reduced_order_closure" and
        meta["claims"]["measured"] is False and meta["claims"]["cfd"] is False and
        meta["claims"]["fea"] is False and
        meta["frozen_reference"]["refit_on_this_dataset"] is False and
        len(meta["claims"]["unfinished_or_blocked"]) > 0,
        "synthetic/closure metadata and blocked items recorded")
    add("calibration_status", (R.calibration_status == "uncalibrated_closure_priors").all(),
        str(R.calibration_status.unique()[:3]))

    leak_cols = [c for c in R.columns if c in (
        "mic_r_actual_m", "mic_gain_bias_dB", "b2_actual_mm", "beta2_actual_deg",
        "blade_thk_actual_mm", "tongue_gap_mm_actual", "case_wall_actual_mm",
        "imbalance_kgm", "has_2x", "f2x_ratio", "hot_flow_fraction",
        "rpm_true", "Q_true_m3h", "P_shaft_W", "eta_fan", "dp_evap_true_Pa",
        "source_trailing_edge_W", "actual_geometry_hash", "assembly_hash")]
    add("no_audit_only_truth_in_runs_csv", not leak_cols, f"leaked={leak_cols}")
    ref_required = [
        "rpm_true", "Q_true_m3h", "dP_fan_static_true_Pa", "P_elec_true_W",
        "P_shaft_W", "eta_fan", "b2_actual_mm", "beta2_actual_deg",
        "blade_thk_actual_mm", "tongue_gap_mm_actual", "case_wall_actual_mm",
        "imbalance_kgm", "has_2x", "active_geometry_hash" if False else "actual_geometry_hash",
        "assembly_hash", "source_trailing_edge_W", "source_core_W",
        "source_motor_W", "W_source_over_shaft",
    ]
    ref_missing = [c for c in ref_required if c not in T.columns]
    add("reference_truth_fields_present", not ref_missing, f"missing={ref_missing}")
    obs_cols = ["rpm_meas", "Q_meas_m3h", "dP_fan_static_meas_Pa", "I_meas_A",
                "V_motor_meas_V", "P_elec_W", "V_supply_command_V"]
    add("observed_inputs_present", all(c in R.columns for c in obs_cols),
        f"missing={[c for c in obs_cols if c not in R.columns]}")
    if "obs_minus_true_rpm" in T.columns:
        obs_diff = T[["obs_minus_true_rpm", "obs_minus_true_Q_m3h",
                      "obs_minus_true_P_elec_W"]].abs().to_numpy().max()
        add("observed_vs_true_not_identical", obs_diff > 0, f"max_abs_diff={obs_diff:.4g}")
    if meta["measurement_mode"] == "virtual_time_series_welch":
        time_ok = (meta["time_series"]["fs_Hz"] == 51200.0 and
                   abs(meta["time_series"]["duration_s"] - 20.0) < 1e-9 and
                   meta["time_series"]["nperseg"] == 12800 and
                   meta["time_series"]["n_averages"] == 159 and
                   meta["time_series"]["welch_window"] == "hann")
        add("time_series_welch_configuration", time_ok,
            f"fs={meta['time_series']['fs_Hz']} dur={meta['time_series']['duration_s']} "
            f"nperseg={meta['time_series']['nperseg']} navg={meta['time_series']['n_averages']}")

    n, nf = len(R), len(f)
    shapes_ok = (Pn.shape == Pa.shape == Pv.shape == (n, nf) and
                 Pd.shape == Pm.shape == (n, nf) and M.shape == (n, nf))
    add("spectral_array_shapes", shapes_ok,
        f"freq={f.shape} layers={Pn.shape},{Pa.shape},{Pv.shape},{Pd.shape} mask={M.shape}")
    grid_ok = (np.isclose(f[0], 20.0) and np.isclose(f[-1], 20000.0) and
               np.allclose(np.diff(f), 4.0))
    add("frequency_grid_20_20000_4hz", grid_ok,
        f"f0={f[0]} f1={f[-1]} df={np.median(np.diff(f))} n={len(f)}")
    add("array_alias_identical", np.array_equal(Pd, Pm), "spectra_measured_dB alias")
    finite_nonneg = (np.all(np.isfinite(Pn)) and np.all(np.isfinite(Pa)) and
                     np.all(np.isfinite(Pv)) and np.all(np.isfinite(Pd)) and
                     np.all(Pn >= 0) and np.all(Pa >= 0) and np.all(Pv >= 0))
    add("spectral_arrays_finite_nonnegative", finite_nonneg,
        f"nominal min={float(np.min(Pn)):.3g} virtual_exp min={float(np.min(Pv)):.3g}")
    add("four_level_mask_definition",
        set(np.unique(M)).issubset({0, 1}) and
        np.all(M[:, f <= 10000.0] == 1) and np.all(M[:, f > 10000.0] == 0) and
        meta["mask"]["values"]["0"] == "unresolved" and
        meta["mask"]["values"]["1"] == "closure",
        f"values={sorted(set(np.unique(M).tolist()))} <=10k=1 >10k=0")

    # label reconstruction from the same observed spectrum
    rng = np.random.default_rng(123)
    sample_idx = np.unique(rng.integers(0, max(n, 1), size=min(120, max(n, 1))))
    max_err = dict(OASPL=0.0, OASPL_dBA=0.0, band=0.0, bpf_prom=0.0, bpf_spl=0.0, to=0.0)
    fc, _, _, nominal = third_octave_bands()
    for i in sample_idx:
        Pobs = (10.0 ** (Pd[i].astype(float) / 10.0)) * P_REF ** 2
        LZ, LA = oaspl_from_bins(f, Pobs)
        max_err["OASPL"] = max(max_err["OASPL"], abs(LZ - float(R.OASPL_dB.iloc[i])))
        max_err["OASPL_dBA"] = max(max_err["OASPL_dBA"],
                                   abs(LA - float(R.OASPL_dBA.iloc[i])))
        band = f <= 10000.0
        LZb, LA_b = oaspl_from_bins(f[band], Pobs[band])
        if "OASPL_resolved_band_dB" in R.columns:
            max_err["band"] = max(max_err["band"],
                                  abs(LZb - float(R.OASPL_resolved_band_dB.iloc[i])))
        fb = float(R.BPF_Hz_from_rpm.iloc[i])
        bm = bpf_metrics(f, Pobs, fb)
        max_err["bpf_prom"] = max(max_err["bpf_prom"],
                                  abs(bm["BPF_prominence_dB"] -
                                      float(R.BPF_prominence_dB.iloc[i]))
                                  if np.isfinite(bm["BPF_prominence_dB"]) else 0.0)
        max_err["bpf_spl"] = max(max_err["bpf_spl"],
                                 abs(bm["BPF_tone_SPL_dB"] - float(R.BPF1_SPL_dB.iloc[i]))
                                 if np.isfinite(bm["BPF_tone_SPL_dB"]) and
                                 np.isfinite(R.BPF1_SPL_dB.iloc[i]) else 0.0)
        # one isolated third-octave band at 1 kHz
        i1 = nominal.index("1000")
        fc2 = fc[i1]
        w = np.clip(np.minimum(f + 2.0, fc2 * 10 ** 0.05) -
                    np.maximum(f - 2.0, fc2 * 10 ** -0.05), 0.0, None) / 4.0
        to_re = 10.0 * np.log10(max(float(np.dot(w, Pobs)) / P_REF ** 2, 1e-300))
        max_err["to"] = max(max_err["to"], abs(to_re - float(R["TO_1000Hz"].iloc[i])))
    rec_ok = all(v < 0.05 for v in max_err.values())
    add("labels_reconstruct_from_same_observed_spectrum", rec_ok,
        f"max_errors_dB={ {k: round(v, 5) for k, v in max_err.items()} }")

    # BPF rpm/order relation
    if "BPF_Hz_from_rpm" in R.columns and "rpm_meas" in R.columns:
        err = np.abs(R.BPF_Hz_from_rpm - 38.0 * R.rpm_meas / 60.0)
        add("bpf_order_matches_observed_rpm", float(err.max()) < 0.01,
            f"max|BPF-38*rpm/60|={float(err.max()):.4g} Hz")
    # TO_full / edge definitions
    to_full = [c for c in R.columns if c.startswith("TO_full_")]
    to_out = [c for c in R.columns if c.startswith("TO_") and not c.startswith("TO_full_")]
    add("third_octave_columns_present", len(to_full) == len(to_out) and len(to_out) == 31,
        f"TO_full={len(to_full)} TO={len(to_out)}")
    add("oaspl_band_and_full_columns",
        all(c in R.columns for c in ("OASPL_resolved_band_dB",
                                     "OASPL_full_closure_dB",
                                     "OASPL_full_closure_dBA")),
        "band-limited and full-closure OASPL separated")
    # source budgets
    src_cols = [c for c in R.columns if False]
    src_ref = [c for c in T.columns if c.startswith("source_") and c.endswith("_W")]
    nonneg = all((T[c].dropna() >= 0).all() for c in src_ref)
    screen_ok = (T["W_source_over_shaft"] > 0).all() and (T["W_source_over_shaft"] < 1).all()
    add("source_power_nonnegative_and_bounded", nonneg and screen_ok,
        f"max W_source/P_shaft={float(T.W_source_over_shaft.max()):.3g}")
    if "source_core_W" in T.columns:
        add("core_uses_local_evap_budget",
            np.allclose(T.source_core_W / np.maximum(T.power_source_core_available_W, 1e-30),
                        meta["frozen_reference"]["etas"]["core"], rtol=1e-5),
            f"eta_core={meta['frozen_reference']['etas']['core']:.4g}")
    # traceability / manifests
    man_ok = (len(manifests) == n and
              all(m.get("status") == "accepted" and m.get("geometry_hash") and
                  m.get("input_hash") and m.get("dependency_versions") and
                  m.get("prior_registry_version") and m.get("frozen_reference_hash")
                  for m in manifests))
    add("manifest_traceability_complete", man_ok,
        f"manifest_lines={len(manifests)}")
    add("manifest_matches_runs",
        [m["run_id"] for m in manifests] == R.run_id.tolist() and
        [m["design_id"] for m in manifests] == R.design_id.tolist(),
        "run ordering matches")
    add("dependency_versions_recorded",
        bool(meta.get("dependency_versions")) and bool(meta.get("git_commit")),
        f"git={str(meta.get('git_commit'))[:10]} python={meta['dependency_versions'].get('python')}")
    # parts / assemblies / sessions
    if meta.get("latent_policy", meta.get("flags", {}).get("latent_policy")) == "hierarchical_priors":
        add("parts_and_assemblies_present",
            len(parts) > 0 and len(asm) > 0 and len(ses) > 0,
            f"parts={len(parts)} assemblies={len(asm)} sessions={len(ses)}")
        add("assemblies_sessions_in_runs",
            set(R.assembly_id).issubset(set(asm.assembly_id)) and
            set(R.session_key).issubset(set(ses.session_key)),
            f"run assemblies={R.assembly_id.nunique()} sessions={R.session_key.nunique()}")
        if len(parts):
            add("part_evidence_assumption",
                "assumption" in unc.astype(str).to_string(),
                f"uncertainty rows={len(unc)}")
        # shared impeller units across crossed base designs
        p_imp = parts.loc[parts.part_type == "impeller", "part_design_id"].nunique()
        add("part_pool_shared", p_imp <= max(D.impeller_id.nunique(), 1) * 3,
            f"unique impeller part designs={p_imp} for {D.impeller_id.nunique()} designs")
    # splits
    folds_ok = True
    fold_detail = []
    for key, folds in split.items():
        if not isinstance(folds, list):
            continue
        all_ids = (set(R.run_id) if key in ("leave_condition_group_out",
                                            "leave_condition_out", "leave_unit_out",
                                            "leave_session_out")
                   else set(D.design_id))
        for fold in folds:
            if not isinstance(fold, dict):
                continue
            test = fold.get("test", [])
            train = fold.get("train", [])
            if train == "complement":
                continue
            if not isinstance(train, list) or not isinstance(test, list):
                continue
            test_set, train_set = set(test), set(train)
            if test_set & train_set:
                folds_ok = False
                fold_detail.append(f"{key}:{fold.get('held_out')} overlap")
            if key in ("leave_condition_group_out", "leave_condition_out") and \
                    (test_set | train_set) != all_ids:
                folds_ok = False
                fold_detail.append(f"{key}:{fold.get('held_out')} incomplete")
    add("split_folds_disjoint", folds_ok, "; ".join(fold_detail)[:200] or "no overlap")
    add("ab_not_fitted_flag", split.get("a_b_fitted") is False,
        f"replicate_id_nunique={R.replicate_id.nunique()}")
    # uncertainty and parameter sources
    add("uncertainty_assumption_labelled",
        "assumption" in unc.evidence_level.astype(str).str.lower().unique().tolist() or
        "closure" in unc.evidence_level.astype(str).str.lower().unique().tolist(),
        f"levels={unc.evidence_level.astype(str).unique().tolist()[:6]}")
    add("parameter_source_table_referenced",
        "parameter_sources" in meta.get("prior_registry", {}),
        meta.get("prior_registry", {}).get("parameter_sources"))
    # HDF5 archive basic integrity
    try:
        import h5py
        with h5py.File(os.path.join(out_dir, "sources.h5"), "r") as h:
            src_shape = h["source_psd_W_per_Hz"].shape
        with h5py.File(os.path.join(out_dir, "operators.h5"), "r") as h:
            op_shape = h["H_out"].shape
        h5_ok = (src_shape[0] == n and len(src_shape) == 3 and
                 op_shape[0] == n and len(op_shape) == 2)
        add("hdf5_archives_consistent", h5_ok,
            f"sources={src_shape} operators={op_shape}")
    except Exception as exc:
        add("hdf5_archives_consistent", False, f"{type(exc).__name__}:{exc}")

    # summary stats (audit evidence, not pass criteria)
    summary = dict(
        n_runs=int(n), n_designs=int(len(D)), n_rejections=int(len(Rej)),
        n_parts=int(len(parts)), n_assemblies=int(len(asm)), n_sessions=int(len(ses)),
        role=meta.get("role"), stage=meta.get("stage"),
        measurement_mode=meta.get("measurement_mode"),
        geometry_policy=meta.get("geometry_policy"),
        source_policy=meta.get("source_policy"),
        OASPL_dB_range=[float(R.OASPL_dB.min()), float(R.OASPL_dB.max())],
        OASPL_dBA_range=[float(R.OASPL_dBA.min()), float(R.OASPL_dBA.max())],
        OASPL_band_range=[float(R.OASPL_resolved_band_dB.min()),
                          float(R.OASPL_resolved_band_dB.max())],
        BPF_detection_fraction=float(R.BPF_tone_detected.astype(bool).mean())
        if "BPF_tone_detected" in R.columns else None,
        BPF_prominence_dB_median=float(R.BPF_prominence_dB.median())
        if "BPF_prominence_dB" in R.columns else None,
        source_power_median_W={c.replace("source_", "").replace("_W", ""):
                               float(T[c].median()) for c in src_ref},
        mask_values={str(k): int((M == k).sum()) for k in np.unique(M)},
        nominal_expected_total_energy_median=float(np.median(Pn.sum(axis=1))),
        actual_expected_total_energy_median=float(np.median(Pa.sum(axis=1))),
        virtual_instrument_dB_range=[float(Pd.min()), float(Pd.max())],
        rejects_by_reason=Rej.reason.value_counts().to_dict() if len(Rej) else {},
    )
    result = dict(
        audited_dir=out_dir,
        generated_utc=datetime.now(timezone.utc).isoformat(),
        data_origin=meta.get("data_origin"), model_version=meta.get("model_version"),
        git_commit=_git_commit(), dependency_versions=_versions(),
        checks=checks, n_checks=len(checks),
        n_passed=sum(1 for c in checks if c["passed"]),
        all_passed=all(c["passed"] for c in checks),
        summary=summary,
    )
    vd = os.path.join(out_dir, "validation")
    os.makedirs(vd, exist_ok=True)
    with open(os.path.join(vd, "audit.json"), "w", encoding="utf-8") as fh:
        json.dump(result, fh, ensure_ascii=False, indent=2, default=str)
    return result


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("dir", nargs="?", default=os.path.join("data", "v51", "v51_main"))
    ap.add_argument("--json", default=None)
    a = ap.parse_args(argv)
    res = audit_dataset(a.dir)
    if a.json:
        os.makedirs(os.path.dirname(a.json) or ".", exist_ok=True)
        with open(a.json, "w", encoding="utf-8") as fh:
            json.dump(res, fh, ensure_ascii=False, indent=2, default=str)
    for c in res["checks"]:
        print(f"[{'PASS' if c['passed'] else 'FAIL'}] {c['check']}: {c['detail']}")
    print(f"V5.1-S dataset audit ({a.dir}): {res['n_passed']}/{res['n_checks']} passed")
    if not res["all_passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
