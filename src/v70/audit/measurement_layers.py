"""P2-03 measurement-layer diagnostic: expected vs no-background vs full instrument.

Uses the representative I13_B5/C2 latent realization (seed 2026).  The
no-background copy keeps the instrument incidence/calibration response but sets
the V51 background and self-noise PSDs to zero.  All random substreams share the
same seed/record_key, so differences are measurement layers, not different draws.
"""
from __future__ import annotations

import argparse
import copy
import json
import os
from datetime import datetime, timezone

import numpy as np

from ..configs import CLOSURES, DEFAULT_FLAGS, broadcast_frequency_grid
from ..coupling.solve import simulate_expected_spectrum
from ..measurement.metrics import virtual_measurement, spectral_metrics_fast
from ..kernel import a_weight, level
from ._representative import build_representative_cases
from ...v51.configs.platform import (
    LAB, FS_V51, DURATION_V51_S, F_CALC_MIN, F_CALC_MAX, F_OUT_MIN, F_OUT_MAX, DF_V51,
)
from ...v51.measurement.metrics import VirtualInstrument
from ...v51.stochastic.registry import PriorRegistry


def _metrics(f_out, P_out):
    aw = 10.0 ** (a_weight(f_out) / 10.0)
    det = f_out <= 2500.0 + 1e-9
    return dict(
        OASPL_dB=float(level(float(P_out.sum()))),
        OASPL_dBA=float(level(float((P_out * aw).sum()))),
        OASPL_deterministic_dB=float(level(float(P_out[det].sum()))),
        OASPL_deterministic_dBA=float(level(float((P_out[det] * aw[det]).sum()))),
    )


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join("results", "v70_audit",
                                                 "measurement_layers.json"))
    a = ap.parse_args(argv)
    rep, _ = build_representative_cases(2026)
    case, op, local = rep["case"], rep["op"], rep["local"]
    flags = dict(DEFAULT_FLAGS)
    f_det = broadcast_frequency_grid(F_OUT_MIN, 2500.0)
    f_calc = np.arange(F_CALC_MIN, F_CALC_MAX + 1e-9, DF_V51)
    accents = simulate_expected_spectrum(case, op, local, f_det, f_calc,
                                         CLOSURES, flags)
    out_mask = (f_calc >= F_OUT_MIN - 1e-9) & (f_calc <= F_OUT_MAX + 1e-9)
    f_out = f_calc[out_mask]
    vi_full = VirtualInstrument(f_calc, DF_V51, LAB)
    vi_nobg = copy.deepcopy(vi_full)
    vi_nobg.bg_psd[:] = 0.0
    vi_nobg.self_psd[:] = 0.0
    rpm_sd_frac, rpm_tau = PriorRegistry(scenario="default").rpm_settings()
    key = "main:I13_B5:C2:U01:R0"
    kw = dict(bias_db=0.0, rpm_mean=float(op.N_rpm), seed=2026, record_key=key,
              rpm_sd=float(rpm_sd_frac) * float(op.N_rpm), rpm_tau_s=float(rpm_tau),
              fs=FS_V51, duration_s=DURATION_V51_S, df=DF_V51)
    rec_nobg = virtual_measurement(f_calc, accents["P_calc"], accents["expected_tones"],
                                   vi_nobg, **kw)
    rec_full = virtual_measurement(f_calc, accents["P_calc"], accents["expected_tones"],
                                   vi_full, **kw)
    P_exp = np.asarray(accents["P_calc"], float)[out_mask]
    P_nobg = np.maximum(np.asarray(rec_nobg["P_obs_calc"], float)[out_mask], 0.0)
    P_full = np.maximum(np.asarray(rec_full["P_obs_calc"], float)[out_mask], 0.0)
    # expected deterministic physical PSD vs observed full/no-bg on 20-2500 Hz
    det = f_out <= 2500.0 + 1e-9
    det_shift_nobg_vs_expected = float(level(float(P_nobg[det].sum())) -
                                       level(float(P_exp[det].sum())))
    det_shift_full_vs_nobg = float(level(float(P_full[det].sum())) -
                                   level(float(P_nobg[det].sum())))
    payload = dict(
        generated_utc=datetime.now(timezone.utc).isoformat(),
        case="I13_B5/C2 unit U01 replicate 0 seed 2026",
        layers=dict(
            physical_expected=_metrics(f_out, P_exp),
            virtual_no_background=_metrics(f_out, P_nobg),
            virtual_full_instrument=_metrics(f_out, P_full),
            virtual_full_instrument_no_aero_control=(
                _metrics(f_out, np.maximum(accents["bins_calc"][out_mask], 0.0))
                if "bins_calc" in accents else None),
        ),
        det_band_shifts=dict(
            no_background_minus_expected_dB=det_shift_nobg_vs_expected,
            full_minus_no_background_dB=det_shift_full_vs_nobg),
        notes=[
            "Physical expected is smooth broadband PSD plus analytic tone energy before virtual Welch/background.",
            "No-background virtual record keeps the V51 instrument incidence/calibration response but zeroes background and self-noise PSD.",
            "Full instrument virtual record adds calibrated V51 background/self-noise and uses the same seed/record_key; random substreams are shared.",
            "The measured/observed label means this virtual Welch record, NOT a hardware measurement.",
        ],
    )
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with open(a.out, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, ensure_ascii=False, indent=2, default=str)
    print(json.dumps(payload["layers"], indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
