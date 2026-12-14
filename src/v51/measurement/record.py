"""Virtual time-series record synthesis and Welch label pipeline (M5)."""
from __future__ import annotations

import numpy as np

from ..configs.platform import FS_V51, DURATION_V51_S, DF_V51, N_AVERAGES_V51
from ..stochastic.reference import virtual_record, welch_bins


def instrument_spectrum(vi, P_psd_phys, tones, bias_db: float = 0.0):
    """Expected per-Hz linear PSD at the microphone, background included once."""
    P_mic = vi.expected_psd(P_psd_phys, bias_db=bias_db)
    return P_mic


def synthesize_record(f_calc, P_psd_phys, tones, vi, bias_db: float,
                      rpm_mean: float, seed: int, record_key: str,
                      rpm_sd: float = 0.0, rpm_tau_s: float = 0.3,
                      fs: float = FS_V51, duration_s: float = DURATION_V51_S,
                      df: float = DF_V51):
    """Synthesize one microphone record from the expected physical PSD + tones.

    Returns dict with Welch bins on the requested grid, observed rpm trace mean
    and a small diagnostics block.  Broadband PSD is interpolated linearly in
    power by the reference kernel; tones are synchronous integer orders without
    extra pre-broadening.
    """
    f_calc = np.asarray(f_calc, float)
    P_mic = instrument_spectrum(vi, P_psd_phys, tones, bias_db)
    gain_amp = np.sqrt(vi.gain_at(f_calc, bias_db))
    # coherent sum for duplicate orders (never happens for distinct mechanisms,
    # but the reference kernel expects one complex amplitude per order)
    by_order = {}
    nyq = fs / 2.0
    skipped = []
    for t in tones:
        if t.order_k is None:
            continue
        if t.f_Hz >= nyq * 0.999 or t.order_k <= 0:
            skipped.append(dict(label=t.label, f_Hz=t.f_Hz, reason="above Nyquist"))
            continue
        a = np.sqrt(vi.gain_at(np.array([t.f_Hz]), bias_db)[0]) * t.p_rms
        by_order[int(t.order_k)] = by_order.get(int(t.order_k), 0j) + complex(a)
    sync = sorted(by_order.items(), key=lambda kv: kv[0])
    p, rpm = virtual_record(
        f_calc, P_mic, sync, float(rpm_mean), int(seed), str(record_key),
        fs=fs, duration_s=duration_s, rpm_sd=float(rpm_sd),
        rpm_tau_s=float(rpm_tau_s),
    )
    f_w, P_bins = welch_bins(p, fs=fs, df=df)
    ix = np.rint(f_calc / df).astype(int)
    if np.any(ix < 0) or np.any(ix >= len(f_w)):
        raise ValueError("f_calc outside Welch grid")
    if not np.allclose(f_w[ix], f_calc, atol=1e-9):
        raise ValueError("f_calc not aligned with Welch bins")
    P_obs = P_bins[ix]
    return dict(f_welch=f_w, P_bins_welch=P_bins, P_obs_calc=P_obs,
                rpm_trace_mean=float(np.mean(rpm)), rpm_trace_std=float(np.std(rpm)),
                skipped_tones=skipped, n_samples=len(p))
