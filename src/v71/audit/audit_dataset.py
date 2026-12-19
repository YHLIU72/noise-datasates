"""Independent V7.1 candidate dataset auditor (schema, physics flags, ledger, metrics)."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import os
import sys

import h5py
import numpy as np
import pandas as pd

from ..configs import (
    F_DETERMINISTIC_MAX_HZ, F_STATISTICAL_MAX_HZ, F_OUTPUT_MAX_HZ,
    VALIDITY_DETERMINISTIC, VALIDITY_STATISTICAL, VALIDITY_UNRESOLVED_HF,
    VALIDITY_SEPARATION_FLAG, VALIDITY_INTERP_FLAG, VALIDITY_MODEL_FORM_FLAG,
    VALIDITY_ENERGY_OK,
)
from ..kernel import a_weight, PREF
from ..measurement.metrics import iec26_band_levels

LIBRARIES = {
    "v71_main": 3510,
    "v71_unit": 2430,
    "v71_repeat": 270,
    "v71_unseen": 60,
}

REQUIRED_FILES = [
    "designs.csv", "runs.csv", "runs_reference.csv", "rejects.csv",
    "freq_Hz.npy", "spectra_observed_dB.npy",
    "spectra_control_no_aero_dB.npy",
    "expected_psd_Pa2_Hz.h5", "expected_bin_Pa2.h5",
    "tone_table.parquet", "source_budget.h5", "validity_mask.npy",
    "diagnostics.parquet", "split.json", "case_manifest.jsonl",
    "metadata.json", "run_config.json", "parts.csv", "assemblies.csv",
    "sessions.csv", "uncertainty.csv", "parent_task_map_v6.csv",
    os.path.join("geometry", "graph_hashes.csv"),
    os.path.join("geometry", "platform.json"),
]

FORBIDDEN_RUNS_SUBSTRINGS = [
    "rpm_true", "Q_true", "dp_fan_static_true", "dp_fan_total_true",
    "dP_fan_static_true", "dP_fan_total_true", "acoustic_source_power_det_W",
    "acoustic_cavity_loss_det_W", "source_tongue_W", "source_trailing_edge_W",
    "source_leading_edge_W", "collector_mode", "collector_fallback_reason",
    "mass_residual", "thermal_residual", "voltage_residual",
    "system_balance_residual", "power_balance_rel", "BL_valid_fraction",
    "torque_Nm", "P_shaft_W", "T_winding_C", "actual_geometry_hash",
    "imbalance_kgm", "blade_beta_std_deg", "b2_actual_mm",
    "beta2_actual_deg", "tongue_gap_mm_actual",
]


class Audit:
    def __init__(self, root: str, expect_full: bool = False):
        self.root = os.path.abspath(root)
        self.expect_full = expect_full
        self.errors = []
        self.warnings = []
        self.libs = {}

    def err(self, lib, msg):
        self.errors.append(dict(library=lib, message=msg))

    def warn(self, lib, msg):
        self.warnings.append(dict(library=lib, message=msg))

    def check(self, cond, lib, msg):
        if not cond:
            self.err(lib, msg)
        return bool(cond)

    def run(self):
        if not os.path.isdir(self.root):
            self.err("root", f"missing directory {self.root}")
            return self.report()
        found = [d for d in LIBRARIES if os.path.isdir(os.path.join(self.root, d))]
        if not found:
            self.err("root", f"no V7 library directories under {self.root}")
        manifest_path = os.path.join(self.root, "manifest.json")
        manifest = None
        if os.path.isfile(manifest_path):
            try:
                manifest = json.load(open(manifest_path, encoding="utf-8"))
                self.check(manifest.get("data_origin") == "physics_hybrid_synthetic",
                           "release", "manifest data_origin mismatch")
                self.check(manifest.get("model_version") == "V7.1" or
                           manifest.get("physical_model_version") == "V7.1",
                           "release", "manifest V7.1 version missing")
                self.check(str(manifest.get("external_validation_status", "")).startswith("not_externally_validated"),
                           "release", "manifest external validation claim not explicit")
            except Exception as exc:
                self.err("release", f"manifest parse failed: {exc}")
        else:
            self.err("release", "manifest.json missing at release root")
        for lib in found:
            self.audit_library(lib)
        if self.expect_full:
            for lib, n in LIBRARIES.items():
                if lib not in found:
                    self.err(lib, f"required full library missing (target {n} tasks)")
                else:
                    li = self.libs.get(lib, {})
                    got = int(li.get("n_runs", 0)) + int(li.get("n_rejects", 0))
                    if got != n:
                        self.err(lib, f"expected {n} target tasks (accepted+rejected), "
                                      f"got {got} (accepted={li.get('n_runs')}, rejected={li.get('n_rejects')})")
                    if self.libs.get(lib, {}).get("n_runs", 0) == 0:
                        self.err(lib, "zero accepted runs")
        return self.report(manifest, found)

    def audit_library(self, lib):
        d = os.path.join(self.root, lib)
        info = {"n_runs": 0, "n_rejects": 0, "metrics": {}}
        self.libs[lib] = info
        for fn in REQUIRED_FILES:
            if not os.path.isfile(os.path.join(d, fn)):
                self.err(lib, f"missing required file {fn}")
        try:
            meta = json.load(open(os.path.join(d, "metadata.json"), encoding="utf-8"))
        except Exception as exc:
            self.err(lib, f"metadata.json unreadable: {exc}")
            return
        info["metadata"] = {k: meta.get(k) for k in
                            ("role", "n_runs", "n_designs", "n_rejections",
                             "data_origin", "model_version", "fidelity",
                             "calibration_status", "external_validation_status")}
        for k, want in [
            ("data_origin", "physics_hybrid_synthetic"),
            ("model_version", "V7.1"), ("fidelity", "L_rom_candidate"),
            ("calibration_status", "uncalibrated_closure_priors"),
            ("external_validation_status", "not_externally_validated"),
        ]:
            self.check(meta.get(k) == want, lib, f"metadata {k}={meta.get(k)!r} != {want!r}")
        self.check(meta.get("data_origin") == "physics_hybrid_synthetic", lib,
                   "metadata data_origin")
        flags_claim = meta.get("claims", {})
        self.check(flags_claim.get("synthetic_only") is True and
                   flags_claim.get("externally_validated") is False and
                   flags_claim.get("absolute_levels_calibrated") is False,
                   lib, "metadata claims block does not explicitly disclaim validation/calibration")
        # files and tables
        try:
            R = pd.read_csv(os.path.join(d, "runs.csv"))
            T = pd.read_csv(os.path.join(d, "runs_reference.csv"))
            D = pd.read_csv(os.path.join(d, "designs.csv"))
            rej = pd.read_csv(os.path.join(d, "rejects.csv"))
            diag = pd.read_parquet(os.path.join(d, "diagnostics.parquet"))
            tones = pd.read_parquet(os.path.join(d, "tone_table.parquet"))
            f = np.load(os.path.join(d, "freq_Hz.npy")).astype(float)
            SPL = np.load(os.path.join(d, "spectra_observed_dB.npy"))
            SPL_ctrl = np.load(os.path.join(d, "spectra_control_no_aero_dB.npy"))
            mask = np.load(os.path.join(d, "validity_mask.npy"))
        except Exception as exc:
            self.err(lib, f"table/array load failed: {exc}")
            return
        n = len(R)
        info["n_runs"] = n
        info["n_rejects"] = len(rej)
        # V7 rejection schema: full provenance keys + explicit traceback/reason class
        for c in ("parent_task_key", "unit_id", "replicate_id", "reason_class",
                  "traceback"):
            self.check(c in rej.columns, lib, f"rejects.csv missing V7 column {c}")
        if len(rej) and "parent_task_key" in rej.columns:
            self.check(rej.parent_task_key.astype(str).str.len().min() > 0, lib,
                       "rejects.csv empty parent_task_key")
            self.check(rej.parent_task_key.is_unique, lib,
                       "rejects.csv duplicate parent_task_key")
        # V7 parent task map
        try:
            pm = pd.read_csv(os.path.join(d, "parent_task_map_v6.csv"))
            self.check(set(pm.parent_task_key.astype(str)) >= set(R.parent_task_key.astype(str)),
                       lib, "parent_task_map_v6.csv does not cover all accepted V7 runs")
            if len(rej) and "parent_task_key" in rej.columns:
                self.check(set(pm.parent_task_key.astype(str)) >= set(rej.parent_task_key.astype(str)),
                           lib, "parent_task_map_v6.csv does not cover all V7 rejects")
            self.check(pm.v6_status.astype(str).isin(["accepted", "rejected", "missing"]).all(),
                       lib, "parent_task_map_v6.csv invalid v6_status")
            info["metrics"]["parent_map_v6_status_counts"] = (
                pm.v6_status.astype(str).value_counts().to_dict())
        except Exception as exc:
            self.err(lib, f"parent_task_map_v6.csv audit failed: {exc}")
        self.check(len(T) == n, lib, f"runs_reference rows {len(T)} != runs {n}")
        self.check(len(diag) == n, lib, f"diagnostics rows {len(diag)} != runs {n}")
        self.check(meta.get("n_runs") == n, lib,
                   f"metadata n_runs {meta.get('n_runs')} != runs.csv {n}")
        self.check(meta.get("n_rejections") == len(rej), lib,
                   f"metadata n_rejections {meta.get('n_rejections')} != rejects {len(rej)}")
        self.check(len(f) == 4996 and np.allclose(f[:5], [20, 24, 28, 32, 36]),
                   lib, "freq_Hz grid must be 20:4:20000 (4996 bins)")
        if n == 0:
            self.err(lib, "zero accepted runs")
            return
        self.check(SPL.shape == (n, len(f)), lib, f"observed spectra shape {SPL.shape}")
        self.check(SPL_ctrl.shape == (n, len(f)), lib, f"control spectra shape {SPL_ctrl.shape}")
        self.check(mask.shape == (n, len(f)) and mask.dtype == np.uint8, lib,
                   f"validity_mask shape/dtype {mask.shape}/{mask.dtype}")
        self.check(np.all(np.isfinite(SPL)), lib, "observed spectra contain NaN/Inf")
        self.check(np.all(np.isfinite(SPL_ctrl)), lib, "control spectra contain NaN/Inf")
        # keys
        key_cols = ["design_id", "cond_id", "unit_id", "replicate_id",
                    "assembly_hash", "session_key", "run_id"]
        for kc in key_cols:
            self.check(kc in R.columns, lib, f"runs.csv missing primary key column {kc}")
        self.check(R.run_id.is_unique, lib, "run_id not unique")
        self.check(len(diag.run_id.unique()) == n, lib, "diagnostics run_id not 1:1")
        if all(c in R.columns for c in key_cols):
            self.check(not R.duplicated(key_cols).any(), lib,
                       "duplicate composite primary key rows")
        # truth/latent isolation
        leaks = [c for c in R.columns if any(s in c for s in FORBIDDEN_RUNS_SUBSTRINGS)]
        self.check(not leaks, lib, f"runs.csv exposes hidden/reference fields: {leaks[:8]}")
        for col in ("rpm_true", "Q_true_m3h", "acoustic_source_power_det_W",
                    "collector_mode", "actual_geometry_hash"):
            self.check(col in T.columns, lib, f"runs_reference.csv missing expected truth column {col}")
        for col, want in [("data_origin", "physics_hybrid_synthetic"),
                          ("model_version", "V7.1"),
                          ("physical_model_version", "V7.1"),
                          ("fidelity", "L_rom_candidate"),
                          ("external_validation_status", "not_externally_validated")]:
            self.check(col in R.columns and (R[col].astype(str) == want).all(),
                       lib, f"runs.csv column {col} not uniformly {want}")
        self.check("validity_flags_global" in R.columns and "solver_residual" in R.columns,
                   lib, "runs.csv missing validity_flags_global or solver_residual")
        # provenance/roles
        self.check((R.library.astype(str) == meta.get("role")).all(), lib,
                   "runs.library does not match metadata.role")
        self.check((R.design_id.astype(str) == T.design_id.astype(str)).all(), lib,
                   "runs/reference design_id order mismatch")
        self.check((R.run_id.values == T.run_id.values).all(), lib,
                   "runs/reference run_id order mismatch")
        # split consistency
        try:
            sp = json.load(open(os.path.join(d, "split.json"), encoding="utf-8"))
            dd = {k: set(map(str, v)) for k, v in sp["designs"].items() if isinstance(v, list)}
            all_d = set(D.design_id.astype(str))
            for i, k1 in enumerate(dd):
                for k2 in list(dd)[i + 1:]:
                    self.check(not (dd[k1] & dd[k2]), lib,
                               f"split design partitions overlap: {k1}/{k2}")
            self.check(set().union(*dd.values()) == all_d if dd else len(all_d) == 0, lib,
                       "split design ids do not match designs.csv")
            rr = {k: set(map(int, v)) for k, v in sp["run_ids"].items() if isinstance(v, list)}
            for i, k1 in enumerate(rr):
                for k2 in list(rr)[i + 1:]:
                    self.check(not (rr[k1] & rr[k2]), lib,
                               f"split run partitions overlap: {k1}/{k2}")
            self.check(set().union(*rr.values()) == set(R.run_id.astype(int)) if rr else n == 0,
                       lib, "split run ids do not cover runs.csv")
            self.check(sp.get("a_b_fitted") is False, lib,
                       "split should state a_b_fitted=false")
            if meta.get("role") == "unseen":
                self.check("unseen" in dd and "unseen" in rr, lib,
                           "unseen library split should be explicitly partitioned as unseen/evaluation")
        except Exception as exc:
            self.err(lib, f"split.json invalid: {exc}")
        # masks
        fdet = f <= F_DETERMINISTIC_MAX_HZ + 1e-9
        fstat = (f > F_DETERMINISTIC_MAX_HZ + 1e-9) & (f <= F_STATISTICAL_MAX_HZ + 1e-9)
        fhf = f > F_STATISTICAL_MAX_HZ + 1e-9
        band_expect = np.zeros(len(f), dtype=np.uint8)
        band_expect[fdet] = VALIDITY_DETERMINISTIC
        band_expect[fstat] = VALIDITY_STATISTICAL
        band_expect[fhf] = VALIDITY_UNRESOLVED_HF
        self.check(np.all((mask & 0x07) == band_expect[None, :]), lib,
                   "validity mask deterministic/statistical/unresolved band bits mismatch")
        self.check(np.all((mask & VALIDITY_MODEL_FORM_FLAG) != 0), lib,
                   "validity mask model_form_unvalidated bit32 must be set for all candidate bins")
        self.check(bool(np.all(((mask & VALIDITY_ENERGY_OK) != 0) ==
                               T.acoustic_energy_ok.astype(bool).to_numpy()[:, None])), lib,
                   "validity mask energy_ok bit64 disagrees with runs_reference energy flag")
        fl = meta.get("flags", {})
        if fl.get("sector_resolved_sources", True) and fl.get("regime_routing", True):
            self.check(np.all((mask & 128) != 0), lib,
                       "validity mask V7 sector/regime bit128 must be set for all candidate bins")
        # V7 required runs/reference columns and energy ledger statuses
        v7_cols = ["parent_task_key", "energy_det_bb_status", "energy_tone_status",
                   "energy_mech_status", "energy_hf_status", "energy_full_status",
                   "energy_bb_power_in_det_W", "energy_bb_available_shaft_W",
                   "wake_deficit_ratio", "wake_momentum_residual_rel",
                   "source_goody_domain_fraction", "source_separated_fraction",
                   "sector_flow_cv", "csd_convention"]
        miss7 = [c for c in v7_cols if c not in R.columns]
        self.check(not miss7, lib, f"runs.csv missing V7 columns {miss7}")
        if not miss7:
            self.check(R.parent_task_key.is_unique and
                       (R.parent_task_key.astype(str).str.len() > 0).all(), lib,
                       "runs.csv parent_task_key empty/duplicate")
            self.check(R.energy_full_status.astype(str).eq(
                "INCOMPLETE_UNKNOWN_HF_TONE_RADIATION").all() and
                R.energy_hf_status.astype(str).eq("UNKNOWN_HF").all(), lib,
                "V7 full/HF energy status must remain explicit UNKNOWN/INCOMPLETE")
            self.check(R.energy_tone_status.astype(str).str.contains("UNKNOWN").all(),
                       lib, "V7 tone energy status must remain UNKNOWN (no fake PASS)")
            self.check(set(R.energy_det_bb_status.astype(str)) <=
                       {"PASS_BALANCE_AND_PASSIVE_BOUNDS", "UNKNOWN", "FAIL"}, lib,
                       "invalid energy_det_bb_status values")
            self.check("wake_model" in T.columns and "wake_branch_feasible" in T.columns,
                       lib, "runs_reference.csv missing wake_model/wake_branch_feasible")
            if "wake_model" in T.columns:
                v2 = T.wake_model.astype(str).eq("momentum_gaussian_v2")
                self.check(np.all(T.loc[v2, "wake_momentum_residual_rel"].astype(float) < 1e-6),
                           lib, "wake momentum residual >=1e-6 for momentum_gaussian_v2 runs")
                self.check(bool(T.wake_branch_feasible.astype(bool).all()), lib,
                           "accepted run with infeasible wake branch")
            if "wake_momentum_residual_rel" in R.columns:
                self.check(np.all(R.wake_momentum_residual_rel.astype(float) < 1e-6), lib,
                           "runs.csv wake momentum residual >=1e-6")
            self.check(np.all(np.isfinite(R.energy_bb_power_in_det_W.astype(float))) and
                       np.all(R.energy_bb_power_in_det_W.astype(float) >= 0), lib,
                       "energy ledger invalid power_in")
        for c in ("energy_bb_power_in_W", "energy_bb_cavity_dissipation_W",
                  "energy_bb_rad_total_W", "energy_bb_panel_struct_dissipation_W",
                  "energy_bb_duct_dissipation_balance_W", "energy_bb_passive_bounds_ok",
                  "energy_full_status", "wake_branch_feasible", "wake_model",
                  "wake_momentum_residual_rel",
                  "source_goody_domain_fraction", "source_separated_fraction"):
            self.check(c in T.columns, lib, f"runs_reference.csv missing V7 column {c}")
        if "energy_bb_power_in_W" in T.columns:
            self.check(np.all(np.isfinite(T.energy_bb_power_in_W.astype(float))) and
                       np.all(T.energy_bb_power_in_W.astype(float) >= 0), lib,
                       "reference energy_bb_power_in_W invalid")
            if "energy_det_bb_status" in R.columns:
                info["metrics"]["energy_det_bb_status_counts"] = (
                    R.energy_det_bb_status.astype(str).value_counts().to_dict())
                info["metrics"]["energy_full_status_counts"] = (
                    R.energy_full_status.astype(str).value_counts().to_dict())
                info["metrics"]["goody_domain_fraction_median"] = float(
                    np.nanmedian(R.source_goody_domain_fraction.astype(float)))
                info["metrics"]["separated_fraction_median"] = float(
                    np.nanmedian(R.source_separated_fraction.astype(float)))
        if "separator" in diag.columns:
            pass
        # cross-reference statuses / fallback flags
        fallback_ref = T.source_closure_status.astype(str).str.contains("fallback")
        fallback_row = R.source_closure_status.astype(str).str.contains("fallback")
        self.check((fallback_ref == fallback_row).all(), lib,
                   "fallback status mismatch between runs and reference")
        if fallback_ref.any():
            self.check(np.all((mask[fallback_ref.to_numpy()] & VALIDITY_MODEL_FORM_FLAG) != 0), lib,
                       "fallback runs not flagged with model-form bit32")
        # metrics recomputation from observed spectra (vectorized chunks)
        Pobs = 10.0 ** (SPL.astype(np.float64) / 10.0) * PREF ** 2
        sum_all = Pobs.sum(axis=1)
        oaspl_calc = 10.0 * np.log10(np.maximum(sum_all / PREF ** 2, 1e-300))
        aw = 10.0 ** (a_weight(f) / 10.0)
        oaspl_a_calc = 10.0 * np.log10(np.maximum((Pobs * aw[None, :]).sum(axis=1) / PREF ** 2, 1e-300))
        m_res = float(np.max(np.abs(R.OASPL_dB.to_numpy() - oaspl_calc)))
        m_a = float(np.max(np.abs(R.OASPL_dBA.to_numpy() - oaspl_a_calc))) if "OASPL_dBA" in R else np.nan
        self.check(m_res < 0.01, lib, f"OASPL_dB reconstruction max diff {m_res:.4g} dB")
        self.check(m_a < 0.01, lib, f"OASPL_dBA reconstruction max diff {m_a:.4g} dB")
        b10 = f <= F_STATISTICAL_MAX_HZ + 1e-9
        bdet = f <= F_DETERMINISTIC_MAX_HZ + 1e-9
        for col, sl in [("OASPL_resolved_band_dB", b10), ("OASPL_deterministic_dB", bdet)]:
            calc = 10.0 * np.log10(np.maximum(Pobs[:, sl].sum(axis=1) / PREF ** 2, 1e-300))
            err = float(np.max(np.abs(R[col].to_numpy() - calc))) if col in R else np.inf
            self.check(err < 0.01, lib, f"{col} reconstruction max diff {err:.4g} dB")
        # exact IEC26 26-band matrix recomputation
        nvec = np.arange(14, 40)
        fc = 10.0 ** (nvec / 10.0)
        lo = fc * 10.0 ** (-0.05)
        hi = fc * 10.0 ** (0.05)
        W = np.clip(np.minimum(f[None, :] + 2.0, hi[:, None]) -
                    np.maximum(f[None, :] - 2.0, lo[:, None]), 0.0, None) / 4.0
        band_pow = Pobs @ W.T
        band_lvl = 10.0 * np.log10(np.maximum(band_pow / PREF ** 2, 1e-300))
        iec_err = 0.0
        for j, nm in enumerate([
            "25", "31.5", "40", "50", "63", "80", "100", "125", "160", "200",
            "250", "315", "400", "500", "630", "800", "1000", "1250", "1600",
            "2000", "2500", "3150", "4000", "5000", "6300", "8000"]):
            col = f"TO_IEC_{nm}Hz"
            if col not in R.columns:
                self.err(lib, f"missing IEC26 column {col}")
                continue
            iec_err = max(iec_err, float(np.max(np.abs(R[col].to_numpy() - band_lvl[:, j]))))
        self.check(iec_err < 0.01, lib, f"IEC26 band reconstruction max diff {iec_err:.4g} dB")
        if "OASPL_IEC_25_8000_dB" in R.columns:
            calc_all = 10.0 * np.log10(np.maximum(band_pow.sum(axis=1) / PREF ** 2, 1e-300))
            err = float(np.max(np.abs(R["OASPL_IEC_25_8000_dB"].to_numpy() - calc_all)))
            self.check(err < 0.01, lib, f"OASPL_IEC_25_8000 reconstruction max diff {err:.4g} dB")
        info["metrics"].update(max_oaspl_reconstruction_error_dB=round(m_res, 5),
                               max_oaspl_a_error_dB=round(m_a, 5),
                               max_iec26_error_dB=round(iec_err, 5))
        # control spectra: removing aero tones should not leave strong BPF excess:
        # report only; detector script does the fold-specific threshold.
        # HDF5 expected arrays
        try:
            with h5py.File(os.path.join(d, "expected_psd_Pa2_Hz.h5"), "r") as h:
                self.check("physical_expected_psd_Pa2_Hz" in h and
                           h["physical_expected_psd_Pa2_Hz"].shape == (n, len(f)),
                           lib, "expected_psd dataset wrong shape/name")
                self.check("freq_Hz" in h and np.allclose(h["freq_Hz"][:], f),
                           lib, "expected_psd freq mismatch")
                Ppsd_ok = True
                for i0 in range(0, n, 256):
                    a = h["physical_expected_psd_Pa2_Hz"][i0:i0 + 256]
                    if not (np.all(np.isfinite(a)) and np.all(a >= 0)):
                        Ppsd_ok = False
                        break
                self.check(Ppsd_ok, lib, "expected PSD contains negative/NaN")
            with h5py.File(os.path.join(d, "expected_bin_Pa2.h5"), "r") as h:
                self.check("physical_expected_bin_Pa2" in h and
                           h["physical_expected_bin_Pa2"].shape == (n, len(f)),
                           lib, "expected_bin dataset wrong shape/name")
                Pbin_ok = True
                for i0 in range(0, n, 256):
                    a = h["physical_expected_bin_Pa2"][i0:i0 + 256]
                    if not (np.all(np.isfinite(a)) and np.all(a >= 0)):
                        Pbin_ok = False
                        break
                self.check(Pbin_ok, lib, "expected_bin contains negative/NaN")
        except Exception as exc:
            self.err(lib, f"expected h5 read failed: {exc}")
        # source budget
        try:
            with h5py.File(os.path.join(d, "source_budget.h5"), "r") as h:
                names = [x.decode() if isinstance(x, bytes) else str(x)
                         for x in h["source_class_names"][:]]
                want = ["tongue", "trailing_edge", "leading_edge", "filter",
                        "evaporator", "heater_branch", "damper_bypass"]
                self.check(names == want, lib, f"source_budget class names {names}")
                pw = h["source_power_by_class_det_W"][:]
                tot = h["source_power_total_det_W"][:]
                cav = h["cavity_loss_det_W"][:]
                shaft = h["shaft_power_W"][:]
                eok = h["energy_ok"][:].astype(bool)
                self.check(pw.shape == (n, 7), lib, f"source class power shape {pw.shape}")
                self.check(np.all(pw >= 0) and np.all(tot >= 0), lib, "negative source power")
                sumerr = float(np.max(np.abs(pw.sum(axis=1) - tot) /
                                      np.maximum(tot, 1e-300)))
                self.check(sumerr < 1e-3, lib,
                           f"source class sum vs total relative diff {sumerr:.4g}")
                self.check(np.all(eok == T.acoustic_energy_ok.astype(bool).to_numpy()), lib,
                           "source_budget energy_ok disagrees with reference")
                self.check(np.all(cav <= tot * (1 + 1e-4) + 1e-14), lib,
                           "cavity dissipation exceeds source power")
                self.check(np.all(tot <= shaft * (1 + 1e-4) + 1e-14), lib,
                           "acoustic source power exceeds shaft power")
                info["metrics"].update(max_source_class_sum_rel=round(sumerr, 8),
                                       energy_ok_fraction=float(eok.mean()))
                # V7 explicit ledger datasets/statuses
                for gname in ("energy_ledger_per_hz", "energy_ledger_integrated",
                              "energy_ledger_statuses"):
                    self.check(gname in h, lib,
                               f"source_budget.h5 missing V7 group {gname}")
                if "energy_ledger_per_hz" in h:
                    pin = h["energy_ledger_per_hz/bb_power_in_W_per_Hz"][:]
                    self.check(pin.shape == (n, 287), lib,
                               f"energy ledger per-Hz shape {pin.shape} != ({n},287)")
                    self.check(np.all(np.isfinite(pin)) and np.all(pin >= -1e-18), lib,
                               "energy ledger per-Hz power_in invalid")
                if "energy_ledger_integrated" in h:
                    gi = h["energy_ledger_integrated"]
                    ein = gi["bb_power_in_W"][:]
                    erad = gi["bb_rad_total_W"][:]
                    eloss = gi["bb_loss_total_W"][:]
                    eshaft = gi["available_shaft_W"][:]
                    self.check(np.all(np.isfinite(ein)) and np.all(ein >= 0) and
                               np.all(erad >= -1e-15) and np.all(eshaft > 0), lib,
                               "energy ledger integrated values invalid")
                    resid = np.abs(ein - erad - eloss)
                    self.check(np.all(resid <= 1e-12 + 1e-4 * np.maximum(ein, erad + eloss)), lib,
                               "energy ledger integrated residual exceeds tolerance")
                    self.check(np.all(ein <= eshaft * (1 + 1e-4) + 1e-12), lib,
                               "energy ledger source power exceeds available shaft work")
                    info["metrics"]["energy_ledger_max_rel_residual"] = float(
                        np.max(resid / np.maximum(ein, 1e-300)))
                    info["metrics"]["energy_ledger_power_in_median_W"] = float(np.median(ein))
                if "energy_ledger_statuses" in h:
                    gs = h["energy_ledger_statuses"]
                    for key, want_val in (
                            ("energy_hf_status", "UNKNOWN_HF"),
                            ("energy_full_status", "INCOMPLETE_UNKNOWN_HF_TONE_RADIATION")):
                        vals = [x.decode() if isinstance(x, bytes) else str(x)
                                for x in gs[key][:]]
                        self.check(all(v == want_val for v in vals), lib,
                                   f"energy ledger status {key} not uniformly {want_val}")
                    dvals = [x.decode() if isinstance(x, bytes) else str(x)
                             for x in gs["energy_det_bb_status"][:]]
                    info["metrics"]["energy_det_bb_status_counts"] = (
                        pd.Series(dvals).value_counts().to_dict())
                self.check("tone_power_ledger_json" in h and
                           len(h["tone_power_ledger_json"]) == n, lib,
                           "tone power ledger JSON missing/misaligned")
        except Exception as exc:
            self.err(lib, f"source_budget h5 read failed: {exc}")
        # tone table
        req_t = ["order_k", "f_Hz", "p_complex_re_Pa", "p_complex_im_Pa",
                 "p_rms_Pa", "source_class", "transfer_path", "validity",
                 "run_id", "design_id", "cond_id", "unit_id", "replicate_id"]
        try:
            miss = [c for c in req_t if c not in tones.columns]
            self.check(not miss, lib, f"tone_table missing columns {miss}")
            self.check(len(tones) > 0, lib, "tone_table empty")
            self.check(set(tones.run_id.astype(int).unique()) <= set(R.run_id.astype(int)),
                       lib, "tone_table contains unknown run_id")
            pc = tones.p_complex_re_Pa.to_numpy() + 1j * tones.p_complex_im_Pa.to_numpy()
            mag = np.abs(pc)
            self.check(np.allclose(mag, tones.p_rms_Pa.to_numpy(), rtol=1e-5, atol=1e-12),
                       lib, "tone |complex| != p_rms")
            spl_calc = 20.0 * np.log10(np.maximum(mag, 1e-12) / 2e-5)
            self.check(np.allclose(spl_calc, tones.tone_SPL_dB.to_numpy(), atol=1e-3),
                       lib, "tone SPL mismatch with p_rms")
            # aero tone order/frequency consistency using reference rpm
            rpm_map = dict(zip(T.run_id.astype(int), T.rpm_true.astype(float)))
            aero = tones[tones.source_class.astype(str).str.startswith("aero")].copy()
            if len(aero):
                rp = aero.run_id.astype(int).map(rpm_map)
                ferr = np.max(np.abs(aero.f_Hz.to_numpy() - aero.order_k.to_numpy() * rp.to_numpy() / 60.0))
                self.check(np.isfinite(ferr) and ferr < 1e-3, lib,
                           f"aero tone f(order,rpm) mismatch {ferr}")
                valid_orders = aero.order_k.astype(int).to_numpy() == (
                    aero.harmonic_m.fillna(0).astype(int).to_numpy() * 38 +
                    aero.sideband_s.fillna(0).astype(int).to_numpy())
                self.check(bool(np.all(valid_orders)), lib,
                           "aero tone order != m*38+s")
        except Exception as exc:
            self.err(lib, f"tone_table audit failed: {exc}")
        # energy/passivity + reference residuals
        try:
            for c in ("mass_residual", "collector_residual", "system_balance_residual",
                      "thermal_residual", "voltage_residual"):
                if c in T.columns:
                    val = T[c].astype(float).abs()
                    self.check(np.all(np.isfinite(val)) and float(val.max()) < 1e-6,
                               lib, f"{c} max {val.max():.3g} >= 1e-6")
            self.check(bool(T.acoustic_energy_ok.astype(bool).all()), lib,
                       "some accepted runs fail acoustic_energy_ok")
            self.check(bool(T.fan_system_slope_ok.astype(bool).all()), lib,
                       "some accepted runs fail fan-system slope stability")
            self.check(bool(T.motor_slope_ok.astype(bool).all()), lib,
                       "some accepted runs fail motor slope stability")
            # collector residual / mass conservation status
            if "collector_nonuniformity_cv" in T.columns:
                cv = T.collector_nonuniformity_cv.astype(float)
                info["metrics"]["collector_cv_median"] = float(np.nanmedian(cv))
                info["metrics"]["collector_stall_cell_fraction"] = float(
                    T.collector_stall_cell_flag.astype(bool).mean())
        except Exception as exc:
            self.err(lib, f"reference residual audit failed: {exc}")
        # expected vs observed rough comparison (measurement adds gain/background)
        try:
            with h5py.File(os.path.join(d, "expected_bin_Pa2.h5"), "r") as h:
                Pbin = h["physical_expected_bin_Pa2"][:]
            # deterministic observed band from spectra_observed_dB directly
            Pobs_det = Pobs[:, bdet].sum(axis=1)
            Pbin_det = Pbin[:, bdet].sum(axis=1)
            diff = 10.0 * np.log10(np.maximum(Pobs_det, 1e-30) / np.maximum(Pbin_det, 1e-30))
            info["metrics"]["observed_minus_expected_det_dB_median"] = float(np.nanmedian(diff))
            info["metrics"]["observed_minus_expected_det_dB_p05_p95"] = [
                float(np.nanquantile(diff, 0.05)), float(np.nanquantile(diff, 0.95))]
            self.check(np.all(np.isfinite(diff)) and
                       float(np.nanmedian(diff)) > -10 and float(np.nanmedian(diff)) < 15,
                       lib, f"observed-vs-expected median shift implausible: {np.nanmedian(diff):.2f} dB")
        except Exception as exc:
            self.warn(lib, f"expected/observed comparison unavailable: {exc}")
        # geometry and part/session integrity
        try:
            gp = pd.read_csv(os.path.join(d, "geometry", "graph_hashes.csv"))
            self.check(len(gp) == n and gp.run_id.astype(int).tolist() == R.run_id.astype(int).tolist(),
                       lib, "geometry graph_hashes.csv not aligned 1:1 with runs")
            self.check(gp.geometry_graph_hash.astype(str).str.len().min() >= 8, lib,
                       "empty geometry graph hash")
            self.check(gp.actual_geometry_hash.astype(str).str.len().min() >= 8, lib,
                       "empty actual geometry hash")
            parts = pd.read_csv(os.path.join(d, "parts.csv"))
            assys = pd.read_csv(os.path.join(d, "assemblies.csv"))
            sessions = pd.read_csv(os.path.join(d, "sessions.csv"))
            self.check(parts.part_id.is_unique if "part_id" in parts else len(parts) > 0,
                       lib, "parts.csv invalid")
            if "assembly_id" in assys:
                self.check(assys.assembly_id.is_unique, lib, "duplicate assembly_id")
            if "assembly_id" in R and "assembly_id" in assys:
                self.check(set(R.assembly_id.astype(str)) <= set(assys.assembly_id.astype(str)),
                           lib, "runs reference assembly_id absent from assemblies.csv")
            if "unit_id" in R and "assembly_id" in assys:
                self.check(assys.groupby("unit_id").size().min() >= 1 if len(assys) else False,
                           lib, "empty assembly table")
        except Exception as exc:
            self.err(lib, f"geometry/parts audit failed: {exc}")
        # role-specific checks
        role = meta.get("role")
        ntot = n + len(rej)
        target_ntot = {"main": 3510, "unit": 2430, "repeat": 270, "unseen": 60}.get(role)
        if role == "main":
            if self.expect_full:
                self.check(ntot == 3510, lib,
                           f"main library target 3510 tasks, got accepted+rejected={ntot}")
                self.check(D.design_id.nunique() == 117, lib,
                           "main designs.csv design count != 117 (target)")
                self.check(len(set(D.design_id.astype(str))) == 117, lib,
                           "main designs.csv missing target designs")
                if "split" in D.columns:
                    counts = D["split"].value_counts().to_dict()
                    self.check(counts.get("train") == 78 and counts.get("val") == 13 and
                               counts.get("test") == 26, lib,
                               f"main design split counts unexpected: {counts}")
            self.check((R.groupby("design_id")["unit_id"].nunique() == 1).all(), lib,
                       "main library should have one unit realization per design")
            self.check((R.groupby(["design_id", "cond_id"]).size() <= 1).all(), lib,
                       "main library duplicate accepted design/cond rows")
        elif role == "unit":
            if self.expect_full:
                self.check(ntot == 2430, lib,
                           f"unit library target 2430 tasks, got accepted+rejected={ntot}")
                self.check(R.cond_id.nunique() == 30, lib, "unit condition count != 30")
                self.check(R.design_id.nunique() == 27, lib, "unit design count != 27")
            usuf = R.unit_id.astype(str).str.extract(r"(_U\d+)$")[0]
            self.check(usuf.nunique() == 3, lib, "unit library expected 3 physical units")
            self.check((R.groupby("design_id")["unit_id"].nunique() <= 3).all(), lib,
                       "unit library should have at most 3 physical units per design")
            self.check((R.groupby(["design_id", "cond_id"]).size() <= 3).all(), lib,
                       "unit library duplicate accepted units per design/cond")
            self.check(not R.duplicated(["design_id", "cond_id", "unit_id"]).any(), lib,
                       "unit library duplicate design/cond/unit rows")
        elif role == "repeat":
            if self.expect_full:
                self.check(ntot == 270, lib,
                           f"repeat library target 270 tasks, got accepted+rejected={ntot}")
                self.check(R.design_id.nunique() == 9, lib, "repeat design count != 9")
                self.check(R.cond_id.nunique() == 6, lib, "repeat condition count != 6")
            self.check(R.replicate_id.nunique() == 5, lib, "repeat replicate count != 5")
            self.check((R.groupby(["design_id", "cond_id"]).size() <= 5).all(), lib,
                       "repeat library duplicate accepted replicates per design/cond")
            # repeatability statistics on cells with >=2 accepted replicates
            g = R.groupby(["design_id", "cond_id"]).agg(
                n=("OASPL_dBA", "size"),
                oaspl_mean=("OASPL_dBA", "mean"), oaspl_sd=("OASPL_dBA", "std"),
                w1_sd=("BPF_W1_dB", "std"))
            gm = g[g.n >= 2]
            self.check(len(gm) > 0 and gm.oaspl_sd.notna().all() and (gm.oaspl_sd > 0).all(),
                       lib, "repeat cells have zero/non-finite OASPL spread")
            if len(gm):
                info["metrics"]["repeat_within_cell_oaspl_sd_dB_median"] = float(gm.oaspl_sd.median())
                info["metrics"]["repeat_within_cell_oaspl_sd_dB_range"] = [
                    float(gm.oaspl_sd.min()), float(gm.oaspl_sd.max())]
            info["metrics"]["repeat_cells_with_5_accepted"] = int((g.n == 5).sum())
        elif role == "unseen":
            if self.expect_full:
                self.check(ntot == 60, lib,
                           f"unseen library target 60 tasks, got accepted+rejected={ntot}")
                self.check(R.design_id.nunique() == 2, lib, "unseen design count != 2")
                self.check(R.cond_id.nunique() == 30, lib, "unseen condition count != 30")
            # A/B must not be fitted; split role check in metadata/split note
            self.check(meta.get("flags", {}).get("unseen_fitted", False) is False,
                       lib, "unseen library must not be fitted or mixed")
        # collection summary
        usuf_all = R.unit_id.astype(str).str.extract(r"(_U\d+)$")[0]
        info["metrics"].update(
            design_count=int(R.design_id.nunique()), cond_count=int(R.cond_id.nunique()),
            unit_count=(int(usuf_all.nunique()) if usuf_all.notna().any() else int(R.unit_id.nunique())),
            replicate_count=int(R.replicate_id.nunique()),
            reject_count=int(len(rej)), accepted_plus_rejected=int(n + len(rej)),
            target_tasks=int(target_ntot) if target_ntot else None,
            oaspl_dba_median=float(R.OASPL_dBA.median()),
            oaspl_det_dba_median=float(R.OASPL_deterministic_dBA.median())
            if "OASPL_deterministic_dBA" in R else None,
            fallback_fraction=float(fallback_ref.mean()),
            spectral_range=[20.0, 20000.0],
            deterministic_range=[20.0, F_DETERMINISTIC_MAX_HZ],
        )
        # stored control spectrum relation (A-weighted OASPL shift when aero tones removed)
        Pctrl = 10.0 ** (SPL_ctrl.astype(np.float64) / 10.0) * PREF ** 2
        sp_ctrl = 10.0 * np.log10(np.maximum((Pctrl * aw[None, :]).sum(axis=1) / PREF ** 2, 1e-300))
        sp_obs = 10.0 * np.log10(np.maximum((Pobs * aw[None, :]).sum(axis=1) / PREF ** 2, 1e-300))
        info["metrics"]["control_minus_observed_OASPL_dBA_median"] = float(
            np.median(sp_ctrl - sp_obs))

    def report(self, manifest=None, found=None):
        return dict(
            release_id="v71.0_candidate", audit_utc=datetime.now(timezone.utc).isoformat(),
            root=self.root, expect_full=bool(self.expect_full),
            libraries_found=found or [], libraries=self.libs,
            n_errors=len(self.errors), n_warnings=len(self.warnings),
            errors=self.errors, warnings=self.warnings,
            status=("PASS" if not self.errors else "FAIL"),
            manifest_present=manifest is not None,
            limitations=[
                "Dataset audit validates schema, internal consistency and recorded physics screen flags.",
                "It does not establish external experimental/CFD/FEA validity or absolute calibration.",
            ],
        )


def main(argv=None):
    ap = argparse.ArgumentParser(description="Audit V7.1 candidate dataset")
    ap.add_argument("--root", default=os.path.join("data", "v71_candidate", "v71.0_candidate"))
    ap.add_argument("--out", default=os.path.join("results", "v71_audit", "dataset_audit.json"))
    ap.add_argument("--expect-full", action="store_true")
    ap.add_argument("--verbose", action="store_true")
    a = ap.parse_args(argv)
    au = Audit(a.root, a.expect_full)
    rep = au.run()
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with open(a.out, "w", encoding="utf-8") as fh:
        json.dump(rep, fh, ensure_ascii=False, indent=2, default=str)
    print(f"dataset audit status={rep['status']} errors={rep['n_errors']} "
          f"warnings={rep['n_warnings']} -> {a.out}")
    for lib, li in rep["libraries"].items():
        print(f"  {lib}: n_runs={li.get('n_runs')} rejects={li.get('n_rejects')} "
              f"metrics={json.dumps(li.get('metrics', {}), ensure_ascii=False)}")
    for e in rep["errors"][:30]:
        print("  ERROR", e["library"], e["message"])
    for w in rep["warnings"][:20]:
        print("  WARN ", w["library"], w["message"])
    return 0 if rep["n_errors"] == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
