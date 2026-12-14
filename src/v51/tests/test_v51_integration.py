"""End-to-end traceability and regression tests for V5.1-S datasets."""
from __future__ import annotations

import json
import os

import numpy as np
import pandas as pd
import pytest

from ..configs.platform import P_REF
from ..dataset.common import make_designs
from ..dataset.study import StudyConfig, V51Study, _cfg_dict
from ..dataset.worker import worker_init, worker_task
from ..measurement.metrics import bpf_metrics, oaspl_from_bins
from ..structure.rayleigh import modal_properties
from ..dataset.worker import _simulate_nominal  # noqa: F401


def _run_single(tmp_path, stage="M5", role="main"):
    out = tmp_path / f"run_{stage}"
    cfg = StudyConfig(
        out_dir=str(out), stage=stage, seed=2026, scenario="default",
        role=role, library=role, design_ids=["I13_B5"], cond_ids=[6],
        units=[1], replicates=[0], workers=1, verbose=False,
    )
    V51Study(cfg).run()
    return out


def test_m5_end_to_end_traceability_and_label_reconstruction(tmp_path):
    out = _run_single(tmp_path, "M5")
    required = [
        "designs.csv", "runs.csv", "runs_reference.csv", "rejections.csv",
        "parts.csv", "assemblies.csv", "sessions.csv", "uncertainty.csv",
        "case_manifest.jsonl", "split.json", "freq_Hz.npy",
        "spectra_nominal_expected_Pa2.npy", "spectra_actual_expected_Pa2.npy",
        "spectra_virtual_expected_Pa2.npy",
        "spectra_virtual_instrument_dB.npy", "spectra_measured_dB.npy",
        "spectra_fidelity_mask.npy", "sources.h5", "operators.h5",
        "geometry.h5", "frozen_reference.json", "prior_registry.json",
        "metadata.json", "run_config.json", "run.log",
    ]
    for name in required:
        assert (out / name).exists(), name
    R = pd.read_csv(out / "runs.csv")
    T = pd.read_csv(out / "runs_reference.csv")
    assert len(R) == 1 and len(T) == 1
    row = R.iloc[0]
    ref = T.iloc[0]
    assert row.data_origin == "physics_hybrid_synthetic"
    assert row.model_version == "5.1-S"
    assert row.fidelity == "L_rom"
    assert row.solver_status == "stochastic_reduced_order_closure"
    assert row.measurement_mode == "virtual_time_series_welch"
    assert row.geometry_policy == "fixed_platform_crossed"
    assert row.qc_flag == "ok_rom_v51"
    assert row.stage == "M5"
    assert row.session_key and row.assembly_id and row.part_instance_ids
    # latent true values and observed inputs separated
    assert float(ref.rpm_true) > 0 and float(row.rpm_meas) > 0
    assert "V_motor_true_V" in T.columns and "V_motor_meas_V" in R.columns
    assert "imbalance_kgm" in T.columns and "b2_actual_mm" in T.columns
    # source/budget fields present
    for k in ("trailing_edge", "leading_edge", "vortex", "core", "motor"):
        assert f"source_{k}_W" in T.columns
        assert float(ref[f"source_{k}_W"]) > 0
    # four layers and mask
    f = np.load(out / "freq_Hz.npy")
    Pn = np.load(out / "spectra_nominal_expected_Pa2.npy")
    Pa = np.load(out / "spectra_actual_expected_Pa2.npy")
    Pv = np.load(out / "spectra_virtual_expected_Pa2.npy")
    Pd = np.load(out / "spectra_virtual_instrument_dB.npy")
    Pm = np.load(out / "spectra_measured_dB.npy")
    M = np.load(out / "spectra_fidelity_mask.npy")
    assert np.array_equal(Pd, Pm)
    for arr in (Pn, Pa, Pv):
        assert arr.shape == (1, len(f))
        assert np.all(np.isfinite(arr)) and np.all(arr >= 0)
    assert Pd.shape == (1, len(f)) and np.all(np.isfinite(Pd))
    assert M.shape == (1, len(f))
    assert set(np.unique(M)).issubset({0, 1})
    assert np.all(M[0, f <= 10000.0] == 1)
    assert np.all(M[0, f > 10000.0] == 0)
    # labels reconstruct from the same observed Welch spectrum
    P_obs = (10.0 ** (Pd[0].astype(float) / 10.0)) * P_REF ** 2
    LZ, LA = oaspl_from_bins(f, P_obs)
    assert abs(LZ - float(row.OASPL_dB)) < 1e-3
    assert abs(LA - float(row.OASPL_dBA)) < 1e-3
    fb = float(row.BPF_Hz_from_rpm)
    bpf = bpf_metrics(f, P_obs, fb)
    assert abs(bpf["BPF_prominence_dB"] - float(row.BPF_prominence_dB)) < 1e-3
    # observed BPF1 SPL label matches spectrum-derived metric
    bpf1 = bpf_metrics(f, P_obs, fb)
    if np.isfinite(bpf1["BPF_tone_SPL_dB"]):
        assert abs(bpf1["BPF_tone_SPL_dB"] - float(row.BPF1_SPL_dB)) < 1e-3
    # parts and sessions
    parts = pd.read_csv(out / "parts.csv")
    asm = pd.read_csv(out / "assemblies.csv")
    ses = pd.read_csv(out / "sessions.csv")
    assert len(parts) == 4 and set(parts.part_type) == {
        "impeller", "volute", "core", "case"}
    assert len(asm) == 1 and len(ses) == 1
    # manifest traceability
    mline = json.loads((out / "case_manifest.jsonl").read_text(
        encoding="utf-8").strip())
    for k in ("input_hash", "geometry_hash", "actual_geometry_hash",
              "prior_registry_version", "frozen_reference_hash",
              "dependency_versions", "measurement_mode", "stage"):
        assert k in mline and mline[k] not in (None, "")
    meta = json.loads((out / "metadata.json").read_text(encoding="utf-8"))
    assert meta["frozen_reference"]["refit_on_this_dataset"] is False
    assert meta["claims"]["measured"] is False
    assert meta["claims"]["cfd"] is False
    assert meta["mask"]["values"]["0"] == "unresolved"
    assert meta["mask"]["values"]["1"] == "closure"
    assert meta["claims"]["unfinished_or_blocked"]


def test_m1_legacy_diagnostic_and_rejection_not_hidden(tmp_path):
    out = _run_single(tmp_path, "M1")
    R = pd.read_csv(out / "runs.csv")
    row = R.iloc[0]
    assert row.measurement_mode == "expected_spectrum_diagnostic"
    assert row.transfer_policy == "legacy_diffuse_1200"
    assert row.geometry_policy == "legacy_v50"
    assert row.source_policy == "reference_scaled_a1"
    assert row.source_policy != "legacy_fixed_fraction"
    assert np.isfinite(float(row.OASPL_dB))
    # a geometry that cannot fit the fixed platform is rejected explicitly
    designs = make_designs()
    d_bad = dict(next(d for d in designs if d["design_id"] == "I13_B5"))
    d_bad["design_id"] = "I13_B5_BAD"
    d_bad["b2_mm"] = 95.0
    cfg = StudyConfig(out_dir=str(tmp_path / "rej"), stage="M5",
                      design_ids=None, cond_ids=[6], units=[1], replicates=[0],
                      workers=1, verbose=False)
    worker_init(_cfg_dict(cfg))
    task = dict(design=d_bad, cond=dict(next(
        c for c in __import__("src.v51.configs.platform", fromlist=["CONDITIONS"]).CONDITIONS
        if c["cond_id"] == 6)), unit_index=1, replicate=0, role="main",
        compute_nominal=False, nominal_idx=-1)
    res = worker_task(task)
    assert res["rejected"] is True
    assert res["rejection"]["reason"].startswith("geometry")
    assert "row" not in res


@pytest.mark.skipif(
    not (os.path.isdir("data/v51/reproduced_v50") and os.path.isdir("data/v50/v50_L_rom")),
    reason="M0 reproduction artifacts not present")
def test_m0_reproduction_matches_frozen_v50():
    a = "data/v51/reproduced_v50"
    b = "data/v50/v50_L_rom"
    # numeric products must be identical; only metadata timestamps/column order may differ
    for name in ("runs.csv", "runs_reference.csv", "spectra_measured_dB.npy",
                 "spectra_physical_Pa2.npy", "spectra_fidelity_mask.npy",
                 "freq_Hz.npy", "sources.h5", "operators.h5"):
        pa, pb = os.path.join(a, name), os.path.join(b, name)
        if name.endswith(".npy"):
            assert np.array_equal(np.load(pa), np.load(pb)), name
        elif name.endswith(".csv"):
            xa, xb = pd.read_csv(pa), pd.read_csv(pb)
            assert xa.equals(xb)
        else:
            import hashlib
            ha = hashlib.sha256(open(pa, "rb").read()).hexdigest()
            hb = hashlib.sha256(open(pb, "rb").read()).hexdigest()
            assert ha == hb, name


@pytest.mark.skipif(
    not (os.path.isdir("data/v51/v51_main") and os.path.isdir("data/v51/v51_unseen_ab")),
    reason="full V5.1-S main/A-B artifacts not present")
def test_ab_frozen_and_not_fitted_on_ab():
    main = "data/v51/v51_main"
    ab = "data/v51/v51_unseen_ab"
    assert os.path.isfile(os.path.join(main, "frozen_reference.json"))
    assert os.path.isfile(os.path.join(ab, "frozen_reference.json"))
    with open(os.path.join(main, "frozen_reference.json"), encoding="utf-8") as fh:
        fr_main = json.load(fh)
    with open(os.path.join(ab, "frozen_reference.json"), encoding="utf-8") as fh:
        fr_ab = json.load(fh)
    assert fr_main == fr_ab
    meta = json.load(open(os.path.join(ab, "metadata.json"), encoding="utf-8"))
    assert meta["frozen_reference"]["refit_on_this_dataset"] is False
    sp = json.load(open(os.path.join(ab, "split.json"), encoding="utf-8"))
    assert sp["a_b_fitted"] is False
    R = pd.read_csv(os.path.join(ab, "runs.csv"))
    assert set(R.design_id) <= {"HVAC-NEW-A", "HVAC-NEW-B"}
    assert len(R) == 60
