"""V7 integration smoke tests: worker output, fallback transparency, study writer."""
from __future__ import annotations

import json
import os

import numpy as np
import pandas as pd
import pytest

from src.v71.configs import F_DETERMINISTIC_MAX_HZ
from src.v71.dataset.study import StudyConfig, V71Study, _build_designs, _cfg_dict
from src.v71.dataset.worker import worker_init, worker_task
from src.v51.configs.platform import CONDITIONS


@pytest.fixture(scope="module")
def smoke_designs():
    cfg = StudyConfig(role="main", seed=2026, verbose=False)
    worker_init(_cfg_dict(cfg))
    designs, _ = _build_designs(cfg)
    return {d["design_id"]: d for d in designs}


def test_study_writer_one_run(tmp_path, smoke_designs):
    cfg = StudyConfig(out_dir=str(tmp_path / "v71_main"), role="main",
                      seed=2026, workers=1, limit=1, verbose=False)
    V71Study(cfg).run()
    out = tmp_path / "v71_main"
    for fn in ["designs.csv", "runs.csv", "runs_reference.csv", "rejects.csv",
               "freq_Hz.npy", "spectra_observed_dB.npy",
               "spectra_control_no_aero_dB.npy", "expected_psd_Pa2_Hz.h5",
               "expected_bin_Pa2.h5", "tone_table.parquet", "source_budget.h5",
               "validity_mask.npy", "diagnostics.parquet", "split.json",
               "case_manifest.jsonl", "metadata.json", "run_config.json",
               "geometry/graph_hashes.csv", "geometry/platform.json"]:
        assert (out / fn).is_file(), fn
    R = pd.read_csv(out / "runs.csv")
    T = pd.read_csv(out / "runs_reference.csv")
    assert len(R) == 1 and len(T) == 1
    assert R.loc[0, "data_origin"] == "physics_hybrid_synthetic"
    assert R.loc[0, "model_version"] == "V7.1"
    assert R.loc[0, "fidelity"] == "L_rom_candidate"
    assert R.loc[0, "external_validation_status"] == "not_externally_validated"
    assert "rpm_meas" in R.columns and "rpm_true" not in R.columns
    assert "rpm_true" in T.columns
    assert R.loc[0, "energy_det_bb_status"] in (
        "PASS_BALANCE_AND_PASSIVE_BOUNDS", "UNKNOWN", "FAIL")
    # T2 nominal command voltage must not contain the hidden per-run jitter
    from src.v51.configs.platform import CONDITIONS
    cond_row = next(c for c in CONDITIONS if int(c["cond_id"]) == int(R.loc[0, "cond_id"]))
    assert abs(float(R.loc[0, "V_supply_command_V"]) - round(float(cond_row["V_set"]), 3)) < 1e-12
    assert "V_supply_jitter_V" in T.columns and "V_supply_actual_V" in T.columns
    assert R.loc[0, "energy_full_status"] == "INCOMPLETE_UNKNOWN_HF_TONE_RADIATION"
    assert T.loc[0, "energy_hf_status"] == "UNKNOWN_HF"
    assert "parent_task_key" in R.columns and "parent_task_key" in T.columns
    assert "wake_deficit_ratio" in R.columns and "wake_momentum_residual_rel" in R.columns
    lv = np.load(out / "spectra_observed_dB.npy")
    f = np.load(out / "freq_Hz.npy")
    assert lv.shape == (1, 4996) and len(f) == 4996
    assert np.all(np.isfinite(lv))
    mask = np.load(out / "validity_mask.npy")
    assert mask.shape == (1, 4996)
    assert (mask[0, f <= F_DETERMINISTIC_MAX_HZ] & 1).all()
    assert (mask[0] & 64).all()
    assert (mask[0] & 128).all()
    assert bool(T.loc[0, "acoustic_energy_ok"])
    tones = pd.read_parquet(out / "tone_table.parquet")
    assert len(tones) > 0 and set(tones.run_id) == {0}
    assert "transfer_path" in tones.columns
    meta = json.load(open(out / "metadata.json", encoding="utf-8"))
    assert meta["claims"]["externally_validated"] is False
    with __import__("h5py").File(out / "source_budget.h5", "r") as h:
        assert h["source_power_by_class_det_W"].shape == (1, 7)
        assert h["source_class_coarse_psd_WperHz"].shape[0] == 1
        assert "energy_ledger_per_hz/bb_power_in_W_per_Hz" in h
        assert "energy_ledger_integrated/bb_power_in_W" in h
        assert h["energy_ledger_statuses/energy_hf_status"][0].decode() == "UNKNOWN_HF"
        assert len(h["tone_power_ledger_json"]) == 1
        assert str(h.attrs["energy_ledger_version"]).startswith("v70-energy")


def test_mean_flow_fallback_is_explicit(smoke_designs):
    d = smoke_designs["I01_B1"]
    cond = next(c for c in CONDITIONS if int(c["cond_id"]) == 2)
    r = worker_task(dict(design=d, cond=dict(cond), unit_index=1, replicate=0,
                         role="main", flags={"save_control_spectrum": False,
                                             "force_meanflow": True}))
    assert not r.get("rejected"), r
    assert "fallback" in str(r["row"]["source_closure_status"])
    assert "fallback" in str(r["ref"]["collector_mode"])
    assert int(r["row"]["validity_flags_global"]) & 32
    assert (r["mask_out"] & 32).any()
    assert r["row"]["energy_status"] in (
        "pass_source_and_cavity_screen_legacy_partial_bit64", "energy_screen_failed_legacy_partial")
