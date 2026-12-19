"""Virtual V7 measurement, spectral metrics and local BPF detector helpers."""
from __future__ import annotations

import numpy as np
from scipy.signal import welch

from ...v51.configs.platform import (
    P_REF, LAB, FS_V51, DURATION_V51_S, DF_V51,
)
from ...v51.measurement.metrics import (
    VirtualInstrument, a_weight_db, third_octave_from_bins, oaspl_from_bins,
)
from ...v51.measurement.record import synthesize_record
from ...v51.coupling.sources import Tone
from ..configs import (
    F_DETERMINISTIC_MAX_HZ, F_STATISTICAL_MAX_HZ,
    VALIDITY_DETERMINISTIC, VALIDITY_STATISTICAL, VALIDITY_UNRESOLVED_HF,
    VALIDITY_SEPARATION_FLAG, VALIDITY_INTERP_FLAG, VALIDITY_MODEL_FORM_FLAG,
    VALIDITY_ENERGY_OK, VALIDITY_SECTOR_REGIME_FLAG, MASK_VERSION,
)
from ..kernel import bin_weights, a_weight, level, PREF


def virtual_measurement(f_calc, P_psd_calc, expected_tones, vi: VirtualInstrument,
                        bias_db: float, rpm_mean: float, seed: int,
                        record_key: str, rpm_sd: float = 0.0,
                        rpm_tau_s: float = 0.3, fs: float = FS_V51,
                        duration_s: float = DURATION_V51_S,
                        df: float = DF_V51):
    """Synthesize one V6 observed Welch record from PSD + synchronous tones."""
    f_calc = np.asarray(f_calc, float)
    P_psd_calc = np.asarray(P_psd_calc, float)
    if P_psd_calc.shape != f_calc.shape or np.any(P_psd_calc < 0):
        raise ValueError("invalid physical PSD")
    tones = []
    skipped = []
    for t in expected_tones:
        p = complex(t.get("p_rms", 0.0))
        k = int(t["order_k"])
        f = float(t["f_Hz"])
        if f >= fs / 2.0 * 0.999 or f <= 0:
            skipped.append(dict(order_k=k, f_Hz=f, reason="above Nyquist"))
            continue
        # zero-amplitude rows are harmless; keep only coupled orders
        if abs(p) == 0.0:
            continue
        tones.append(Tone(f_Hz=f, p_rms=p,
                          label="+".join(t.get("labels", [f"ORDER{k}"])),
                          group="v6_expected_tone", order_k=k))
    rec = synthesize_record(
        f_calc, P_psd_calc, tones, vi, bias_db, float(rpm_mean),
        seed, record_key, rpm_sd=float(rpm_sd), rpm_tau_s=float(rpm_tau_s),
        fs=fs, duration_s=duration_s, df=df)
    rec["skipped_tones_extra"] = skipped + list(rec.get("skipped_tones", []))
    return rec


def _third_octave_levels(f, P_bins, df):
    # V51/IEC base-10 nominal centres, 20 Hz..20 kHz nominal labels
    fc, levels, band_power, nominal = third_octave_from_bins(f, P_bins, df)
    out = {}
    for nm, val in zip(nominal, levels):
        out[f"TO_full_{nm}Hz"] = float(val)
    # output grid bands (20-20k output subset)
    return out, nominal


IEC26_LABELS = [
    "25", "31.5", "40", "50", "63", "80", "100", "125", "160", "200",
    "250", "315", "400", "500", "630", "800", "1000", "1250", "1600",
    "2000", "2500", "3150", "4000", "5000", "6300", "8000",
]


def iec26_band_levels(f, P_bins, df: float = 4.0):
    """IEC 61260 base-10 exact third-octave bands for nominal 25..8000 Hz.

    The nominal labels correspond to exact base-10 midband frequencies
    10**(n/10), n=14..39, with exact band edges fc*10**(-/+0.05) and
    per-bin overlap weights w_i = overlap(f_i +/- df/2, [f_lo, f_hi]) / df.
    """
    f = np.asarray(f, float)
    P = np.maximum(np.asarray(P_bins, float), 0.0)
    n = np.arange(14, 40)
    fc = 10.0 ** (n / 10.0)
    lo = fc * 10.0 ** (-0.05)
    hi = fc * 10.0 ** (0.05)
    W = np.clip(np.minimum(f[None, :] + df / 2.0, hi[:, None]) -
                np.maximum(f[None, :] - df / 2.0, lo[:, None]), 0.0, None) / df
    power = W @ P
    levels = 10.0 * np.log10(np.maximum(power / P_REF ** 2, 1e-300))
    return list(zip(IEC26_LABELS, fc, lo, hi, levels, power))


def bpf_local_score(f, P_bins, fb: float, rot_hz: float, df: float = 4.0):
    """Local order-centred excess around BPF (V5.1 candidate detector logic).

    Uses a 5-bin tone window around the nearest bin and local sidebands at
    +/-4..12 bins excluding +/-1X and +/-2X modulation lines.  Returns dict.
    """
    f = np.asarray(f, float)
    P = np.maximum(np.asarray(P_bins, float), 0.0)
    out = dict(local_score_dB=np.nan, local_excess_Pa2=np.nan,
               local_background_Pa2=np.nan, local_bg_level_dB=np.nan,
               W1_dB=np.nan, W1_Pa2=np.nan)
    if not np.isfinite(fb) or fb <= 0:
        return out
    # W1 total energy in BPF +/- 1.5% window (always defined if window in grid)
    lo, hi = 0.985 * fb, 1.015 * fb
    if f[0] - df / 2 <= lo and hi <= f[-1] + df / 2:
        W = bin_weights(f, lo, hi, df)
        w1 = float(W @ P)
        out["W1_Pa2"] = w1
        out["W1_dB"] = float(level(w1))
    else:
        return out
    df_eff = float(f[1] - f[0]) if len(f) > 1 else df
    center = int(np.rint((fb - f[0]) / df_eff))
    if center < 12 or center + 12 >= len(f):
        return out
    ix = np.arange(center - 12, center + 13)
    dist = f[ix] - fb
    away = np.ones(len(ix), bool)
    if rot_hz > 0:
        for k in (-2, -1, 1, 2):
            away &= np.abs(dist - k * rot_hz) > 1.5 * df_eff
    left = ix[(ix <= center - 4) & away]
    right = ix[(ix >= center + 4) & away]
    if min(len(left), len(right)) < 2:
        return out
    win = np.arange(center - 2, center + 3)
    win = win[(win >= 0) & (win < len(f))]
    if len(win) == 0:
        return out
    xp = [float(np.mean(f[left])), float(np.mean(f[right]))]
    yp = [float(np.median(P[left])), float(np.median(P[right]))]
    bg_vec = np.exp(np.interp(f[win], xp, np.log(np.maximum(yp, 1e-30))))
    bg = float(bg_vec.sum())
    tot = float(P[win].sum())
    out["local_score_dB"] = float(10.0 * np.log10(max(tot, 1e-30) / max(bg, 1e-30)))
    out["local_excess_Pa2"] = float(max(tot - bg, 0.0))
    out["local_background_Pa2"] = bg
    out["local_bg_level_dB"] = float(10.0 * np.log10(max(bg / len(win) / P_REF ** 2, 1e-300)))
    return out


def spectral_metrics_fast(f_out, P_obs_out, f_calc=None, P_obs_calc=None,
                          df: float = 4.0, rpm_obs: float = 0.0, Z: int = 38,
                          detection_threshold_dB: float = 3.0102999566) -> dict:
    """Compute all row metrics from one observed spectrum (same source bins)."""
    f_out = np.asarray(f_out, float)
    P_obs_out = np.maximum(np.asarray(P_obs_out, float), 0.0)
    if f_calc is None:
        f_calc, P_obs_calc = f_out, P_obs_out
    else:
        f_calc = np.asarray(f_calc, float)
        P_obs_calc = np.maximum(np.asarray(P_obs_calc, float), 0.0)
    LZ, LA = oaspl_from_bins(f_out, P_obs_out)
    b10 = f_out <= F_STATISTICAL_MAX_HZ + 1e-9
    LZ10, LA10 = oaspl_from_bins(f_out[b10], P_obs_out[b10])
    bdet = f_out <= F_DETERMINISTIC_MAX_HZ + 1e-9
    LZd, LAd = oaspl_from_bins(f_out[bdet], P_obs_out[bdet])
    _, TO_out, _, nominal = third_octave_from_bins(f_out, P_obs_out, df)
    _, TO_full, _, _ = third_octave_from_bins(f_calc, P_obs_calc, df)
    row = dict(
        OASPL_dB=round(float(LZ), 4), OASPL_dBA=round(float(LA), 4),
        OASPL_resolved_band_dB=round(float(LZ10), 4),
        OASPL_resolved_band_dBA=round(float(LA10), 4),
        OASPL_deterministic_dB=round(float(LZd), 4),
        OASPL_deterministic_dBA=round(float(LAd), 4),
        OASPL_full_closure_dB=round(float(LZ), 4),
        OASPL_full_closure_dBA=round(float(LA), 4),
        OASPL_band_limit_Hz=float(F_STATISTICAL_MAX_HZ),
        OASPL_deterministic_limit_Hz=float(F_DETERMINISTIC_MAX_HZ),
        OASPL_full_limit_Hz=20000.0,
    )
    for nm, val in zip(nominal, TO_full):
        row[f"TO_full_{nm}Hz"] = round(float(val), 4)
    for nm, val in zip(nominal, TO_out):
        row[f"TO_{nm}Hz"] = round(float(val), 4)
    # exact IEC base-10 26 complete bands covering nominal 25..8000 Hz
    iec_pow = []
    for nm, fc, lo, hi, lev, pw in iec26_band_levels(f_out, P_obs_out, df):
        row[f"TO_IEC_{nm}Hz"] = round(float(lev), 4)
        iec_pow.append(float(pw))
    row["OASPL_IEC_25_8000_dB"] = round(
        float(10.0 * np.log10(max(sum(iec_pow) / P_REF ** 2, 1e-300))), 4)
    # rotational BPF metrics (robust local score + W1), harmonics 1..6
    if rpm_obs > 0:
        fb = Z * rpm_obs / 60.0
        row["BPF_Hz_from_rpm"] = round(float(fb), 4)
        m1 = bpf_local_score(f_out, P_obs_out, fb, rpm_obs / 60.0, df)
        pk = (f_out >= fb * 0.985) & (f_out <= fb * 1.015)
        row["BPF_prominence_dB"] = round(m1["local_score_dB"], 4) if np.isfinite(m1["local_score_dB"]) else np.nan
        row["BPF_peak_dB"] = round(float(level(np.max(P_obs_out[pk]))), 4) if pk.any() else np.nan
        row["BPF_background_dB"] = round(m1["local_bg_level_dB"], 4) if np.isfinite(m1["local_bg_level_dB"]) else np.nan
        detected = bool(np.isfinite(m1["local_score_dB"]) and
                        m1["local_score_dB"] > detection_threshold_dB and
                        m1["local_excess_Pa2"] > 0)
        row["BPF_tone_detected"] = detected
        row["BPF_tone_SPL_dB"] = (round(float(level(m1["local_excess_Pa2"])), 4)
                                  if (detected and m1["local_excess_Pa2"] > 0) else np.nan)
        row["BPF_W1_dB"] = round(float(m1["W1_dB"]), 4) if np.isfinite(m1["W1_dB"]) else np.nan
        for j in range(1, 7):
            fbj = j * fb
            if fbj <= f_out[-1] + df:
                mj = bpf_local_score(f_out, P_obs_out, fbj, rpm_obs / 60.0, df)
                score = mj["local_score_dB"]
                exc = mj["local_excess_Pa2"]
                det_j = bool(np.isfinite(score) and score > detection_threshold_dB and exc > 0)
                row[f"BPF{j}_prominence_dB"] = round(score, 4) if np.isfinite(score) else np.nan
                row[f"BPF{j}_W1_dB"] = round(float(mj["W1_dB"]), 4) if np.isfinite(mj["W1_dB"]) else np.nan
                row[f"BPF{j}_SPL_dB"] = (round(float(level(exc)), 4)
                                         if det_j and exc > 0 else np.nan)
                row[f"BPF{j}_detected"] = det_j
            else:
                row[f"BPF{j}_prominence_dB"] = np.nan
                row[f"BPF{j}_W1_dB"] = np.nan
                row[f"BPF{j}_SPL_dB"] = np.nan
                row[f"BPF{j}_detected"] = False
    else:
        row["BPF_Hz_from_rpm"] = np.nan
        row["BPF_prominence_dB"] = np.nan
        row["BPF_peak_dB"] = np.nan
        row["BPF_background_dB"] = np.nan
        row["BPF_tone_detected"] = False
        row["BPF_tone_SPL_dB"] = np.nan
        row["BPF_W1_dB"] = np.nan
        for j in range(1, 7):
            row[f"BPF{j}_prominence_dB"] = np.nan
            row[f"BPF{j}_W1_dB"] = np.nan
            row[f"BPF{j}_SPL_dB"] = np.nan
            row[f"BPF{j}_detected"] = False
    return row


def validity_mask_for_run(f_out, separation_unresolved: bool = False,
                          energy_ok: bool = True,
                          interpolated_det: bool = True,
                          model_form_unvalidated: bool = True) -> np.ndarray:
    """Per-bin uint8 validity bit mask.

    Band bits: 1=<=2.5 kHz deterministic modal, 2=2.5-10 kHz statistical
    extension, 4=>10 kHz unresolved.  Global flags: 8=separation/BL outside
    attached ZPG screen (V7: any non-ZPG strip regime), 16=broadband
    interpolated from adaptive grid, 32=absolute source closure unvalidated,
    64=legacy partial source/cavity energy screen ok, 128=V7 sector-resolved
    and regime-routed source assembly active.
    """
    f = np.asarray(f_out, float)
    m = np.zeros(len(f), dtype=np.uint8)
    det = f <= F_DETERMINISTIC_MAX_HZ + 1e-9
    stat = (f > F_DETERMINISTIC_MAX_HZ + 1e-9) & (f <= F_STATISTICAL_MAX_HZ + 1e-9)
    hf = f > F_STATISTICAL_MAX_HZ + 1e-9
    m[det] = VALIDITY_DETERMINISTIC
    m[stat] = VALIDITY_STATISTICAL
    m[hf] = VALIDITY_UNRESOLVED_HF
    g = 0
    if separation_unresolved:
        g |= VALIDITY_SEPARATION_FLAG
    if interpolated_det:
        g |= VALIDITY_INTERP_FLAG
    if model_form_unvalidated:
        g |= VALIDITY_MODEL_FORM_FLAG
    if energy_ok:
        g |= VALIDITY_ENERGY_OK
    m |= np.uint8(g)
    return m


def mask_labels() -> dict:
    return dict(
        deterministic=int(VALIDITY_DETERMINISTIC),
        statistical=int(VALIDITY_STATISTICAL),
        unresolved_hf=int(VALIDITY_UNRESOLVED_HF),
        separation_flag=int(VALIDITY_SEPARATION_FLAG),
        interpolation_flag=int(VALIDITY_INTERP_FLAG),
        model_form_flag=int(VALIDITY_MODEL_FORM_FLAG),
        energy_ok=int(VALIDITY_ENERGY_OK),
        sector_regime_flag=int(VALIDITY_SECTOR_REGIME_FLAG),
        mask_version=MASK_VERSION,
        deterministic_max_hz=float(F_DETERMINISTIC_MAX_HZ),
        statistical_max_hz=float(F_STATISTICAL_MAX_HZ),
    )
