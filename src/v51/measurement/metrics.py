"""Virtual instrument, one-third-octave and BPF metrics.

All labels are derived from one consistent per-bin spectrum.  The virtual
instrument adds a fixed laboratory/microphone response and incoherent
background/self-noise; it is not a recording.
"""
from __future__ import annotations

import numpy as np
from scipy.signal import welch

from ..configs.platform import P_REF, LAB

_GH_X, _GH_W = np.polynomial.hermite_e.hermegauss(11)
_GH_W = _GH_W / _GH_W.sum()


def a_weight_db(f) -> np.ndarray:
    f = np.asarray(f, float)
    if np.any(f <= 0):
        raise ValueError("A-weighting needs positive frequency")
    f2 = f * f
    r = (12194.0 ** 2 * f2 ** 2) / ((f2 + 20.6 ** 2) *
        np.sqrt((f2 + 107.7 ** 2) * (f2 + 737.9 ** 2)) * (f2 + 12194.0 ** 2))
    return 20.0 * np.log10(r) + 2.0


def third_octave_bands():
    n = np.arange(-17, 14)
    fc = 1000.0 * 10 ** (n / 10.0)
    nominal = ["20", "25", "31.5", "40", "50", "63", "80", "100", "125", "160",
               "200", "250", "315", "400", "500", "630", "800", "1000", "1250",
               "1600", "2000", "2500", "3150", "4000", "5000", "6300", "8000",
               "10000", "12500", "16000", "20000"]
    return fc, fc * 10 ** (-1 / 20), fc * 10 ** (1 / 20), nominal


def _hann2(d):
    d = np.asarray(d, float)
    out = np.ones_like(d)
    a = np.abs(d)
    m1 = np.abs(a - 1.0) < 1e-7
    reg = (a > 1e-7) & ~m1
    x = d[reg]
    out[reg] = (np.sin(np.pi * x) / (np.pi * x * (1.0 - x * x))) ** 2
    out[m1] = 0.25
    return out


def add_tone(P: np.ndarray, f_start: float, df: float, f0: float,
             power: float, sigma_hz: float) -> None:
    """Inject one tone's mean-square power with Hann leakage/energy conservation."""
    nb = P.shape[0]
    if not np.isfinite(power) or power <= 0 or not np.isfinite(f0):
        return
    if f0 < f_start - 3 * sigma_hz or f0 > f_start + (nb - 1) * df + 3 * sigma_hz:
        return
    k0 = (f0 - f_start) / df
    sb = max(sigma_hz / df, 0.02)
    half = int(6 + 5 * sb)
    c = int(np.floor(k0))
    lo, hi = max(0, c - half), min(nb, c + half + 2)
    if hi <= lo:
        return
    ks = np.arange(lo, hi)
    if sb < 0.7:
        w = np.zeros(hi - lo)
        for x, wt in zip(_GH_X, _GH_W):
            w += wt * _hann2(ks - (k0 + x * sb))
        w /= 1.5
    else:
        s = np.sqrt(sb ** 2 + 0.5)
        w = np.exp(-0.5 * ((ks - k0) / s) ** 2) / (np.sqrt(2 * np.pi) * s)
    P[lo:hi] += power * w


def welch_metrics(p, fs: float = 51200.0, df: float = 4.0):
    """Actual/virtual time series -> PSD, compatible bins, LZ and LA."""
    p = np.asarray(p, float)
    n = int(round(fs / df))
    if n < 2 or not np.isclose(fs / n, df) or p.ndim != 1 or len(p) < n:
        raise ValueError("record too short or invalid df")
    if not np.isfinite(p).all() or fs / 2.0 < 20000.0:
        raise ValueError("invalid signal or sample rate")
    f, S = welch(p, fs=fs, window="hann", nperseg=n, noverlap=n // 2,
                 detrend="constant", scaling="density", return_onesided=True)
    band = (f >= 20.0) & (f <= 20000.0)
    f = f[band]
    power = S[band] * df
    floor = 1e-300
    level = 10.0 * np.log10(np.maximum(power / P_REF ** 2, floor))
    LZ = 10.0 * np.log10(max(power.sum() / P_REF ** 2, floor))
    LA = 10.0 * np.log10(max(np.sum(power * 10 ** (a_weight_db(f) / 10.0)) / P_REF ** 2, floor))
    return f, power, level, LZ, LA


def oaspl_from_bins(f, P_bins) -> tuple[float, float]:
    f = np.asarray(f, float)
    P = np.maximum(np.asarray(P_bins, float), 0.0)
    band = (f >= 20.0) & (f <= 20000.0)
    p2 = float(np.sum(P[band]))
    p2a = float(np.sum(P[band] * 10 ** (a_weight_db(f[band]) / 10.0)))
    floor = 1e-300
    return (10.0 * np.log10(max(p2 / P_REF ** 2, floor)),
            10.0 * np.log10(max(p2a / P_REF ** 2, floor)))


def third_octave_from_bins(f, P_bins, df: float = 4.0):
    f = np.asarray(f, float)
    P = np.maximum(np.asarray(P_bins, float), 0.0)
    fc, lo, hi, nominal = third_octave_bands()
    W = np.clip(np.minimum(f[None, :] + df / 2.0, hi[:, None]) -
                np.maximum(f[None, :] - df / 2.0, lo[:, None]), 0.0, None) / df
    band_power = W @ P
    levels = 10.0 * np.log10(np.maximum(band_power / P_REF ** 2, 1e-300))
    return fc, levels, band_power, nominal


def bpf_metrics(f, P_bins, fb: float) -> dict:
    f = np.asarray(f, float)
    P = np.maximum(np.asarray(P_bins, float), 0.0)
    s = 10.0 * np.log10(np.maximum(P / P_REF ** 2, 1e-300))
    pk = (f > fb * 0.985) & (f < fb * 1.015)
    left = (f > fb * 0.85) & (f < fb * 0.95)
    right = (f > fb * 1.05) & (f < fb * 1.15)
    prom = float(s[pk].max() - np.median(s[left | right])) if pk.any() and (left.any() or right.any()) else np.nan
    half = max(0.015 * fb, 2.0 * float(f[1] - f[0]) if len(f) > 1 else 1.0)
    band = np.abs(f - fb) <= half
    out = dict(BPF_prominence_dB=prom, BPF_peak_dB=np.nan,
               BPF_background_dB=np.nan, BPF_tone_SPL_dB=np.nan,
               BPF_tone_detected=False)
    if pk.any():
        out["BPF_peak_dB"] = float(s[pk].max())
    if left.sum() >= 3 and right.sum() >= 3 and band.any():
        p = P
        anchors = np.array([np.median(p[left]), np.median(p[right])])
        centers = [np.median(f[left]), np.median(f[right])]
        bg_fit = np.exp(np.interp(f[band], centers, np.log(np.maximum(anchors, 1e-300))))
        pbg = float(bg_fit.sum())
        pt = float(p[band].sum() - pbg)
        out["BPF_background_dB"] = float(10.0 * np.log10(max(pbg / band.sum() / P_REF ** 2, 1e-300)))
        if pt >= pbg and pt > 0:
            out["BPF_tone_SPL_dB"] = float(10.0 * np.log10(pt / P_REF ** 2))
            out["BPF_tone_detected"] = True
    return out


class VirtualInstrument:
    """Fixed LabA response, background and self-noise on a given frequency grid."""

    def __init__(self, f, df: float = 4.0, lab: dict | None = None):
        self.f = np.asarray(f, float)
        self.df = float(df)
        self.lab = dict(LAB if lab is None else lab)
        f = self.f
        # Microphone incidence, windscreen and DAQ anti-alias response.
        th = np.deg2rad(self.lab.get("mic_incidence_deg", 30.0))
        self.mic_gain_db = (
            -0.30 * (f / 20000.0) ** 1.5
            - 2.5 * (1.0 - np.cos(th)) * ((f / 9000.0) ** 2 / (1.0 + (f / 9000.0) ** 2))
            - 10.0 * np.log10(1.0 + (f / 21500.0) ** 24)
        )
        # A fixed, smooth calibration deviation (same for the whole lab).
        u = np.log2(np.maximum(f, 20.0) / 20.0) / np.log2(1000.0)
        self.mic_gain_db += 0.35 * np.sin(2.0 * np.pi * 1.7 * u + 0.4) * np.exp(-f / 8000.0)
        # Incoherent background and self-noise, calibrated in dB(A).
        bg_shape = 25.0 * np.exp(-f / 40.0) + 12.0 * np.exp(-f / 300.0) - 8.0 * np.log10(f / 1000.0)
        self.bg_psd = self._psd_from_dba(bg_shape, self.lab.get("bg_dBA", 13.0))
        sn_shape = -27.0 + 6.0 * np.exp(-f / 200.0) + 3.0 * (f / 20000.0)
        self.self_psd = self._psd_from_dba(sn_shape, 14.5)

    def _psd_from_dba(self, shape_db, target_dba: float) -> np.ndarray:
        f = self.f
        # shape_db is a per-Hz relative level; normalise its A-weighted integral.
        raw = 10.0 ** (shape_db / 10.0) * P_REF ** 2
        active = (f >= 20.0) & (f <= 20000.0)
        total = float(np.sum(raw[active] * self.df * 10.0 ** (a_weight_db(f[active]) / 10.0)))
        if total <= 0:
            return np.zeros_like(f)
        scale = 10.0 ** (target_dba / 10.0) * P_REF ** 2 / total
        return raw * scale

    def gain_db_at(self, f, bias_db: float = 0.0) -> np.ndarray:
        """Instrument amplitude/power gain in dB at arbitrary frequencies."""
        f = np.atleast_1d(np.asarray(f, float))
        if f.ndim == 1 and len(f) == len(self.f) and np.allclose(f, self.f):
            g = self.mic_gain_db
        else:
            g = np.interp(f, self.f, self.mic_gain_db, left=self.mic_gain_db[0],
                          right=self.mic_gain_db[-1])
        return g + float(bias_db)

    def gain_at(self, f, bias_db: float = 0.0) -> np.ndarray:
        """Linear power gain (Pa_out^2 / Pa_in^2) at arbitrary frequencies."""
        return 10.0 ** (self.gain_db_at(f, bias_db) / 10.0)

    def expected_bins(self, P_phys_bins: np.ndarray, bias_db: float = 0.0) -> np.ndarray:
        gain = 10.0 ** ((self.mic_gain_db + float(bias_db)) / 10.0)
        return np.maximum(np.asarray(P_phys_bins, float) * gain +
                          (self.bg_psd + self.self_psd) * self.df, 0.0)

    def expected_psd(self, P_phys_psd: np.ndarray, bias_db: float = 0.0) -> np.ndarray:
        """Per-Hz PSD after instrument gain and incoherent background/self-noise."""
        gain = 10.0 ** ((self.mic_gain_db + float(bias_db)) / 10.0)
        return np.maximum(np.asarray(P_phys_psd, float) * gain +
                          self.bg_psd + self.self_psd, 0.0)

    def apply(self, P_phys_bins: np.ndarray, bias_db: float = 0.0) -> np.ndarray:
        return self.expected_bins(P_phys_bins, bias_db)


def welch_bins(p, fs: float = 51200.0, nperseg: int = 12800, f_out=None):
    """Hann/Welch PSD times df (mean-square power per bin) at compatible bins.

    The segment length/df must match the requested output grid.  Returns
    (f_welch, P_bins) so callers can verify ndarray alignment with f_calc.
    """
    p = np.asarray(p, float)
    if p.ndim != 1 or len(p) < nperseg:
        raise ValueError("record shorter than one Welch segment")
    if not np.isfinite(p).all():
        raise ValueError("nonfinite time series")
    f, S = welch(p, fs=fs, window="hann", nperseg=nperseg,
                 noverlap=nperseg // 2, detrend="constant",
                 scaling="density", return_onesided=True)
    df = fs / nperseg
    if f_out is not None:
        ix = np.rint(np.asarray(f_out, float) / df).astype(int)
        if np.any(ix < 0) or np.any(ix >= len(f)):
            raise ValueError("requested frequencies outside Welch grid")
        if not np.allclose(f[ix], f_out, atol=1e-9):
            raise ValueError("requested f_calc grid is not on Welch bins")
        return f, S * df, ix
    return f, S * df


def levels_from_bins(f, P_bins, df: float = 4.0):
    f = np.asarray(f, float)
    P = np.maximum(np.asarray(P_bins, float), 0.0)
    band = (f >= 20.0) & (f <= 20000.0)
    SPL = 10.0 * np.log10(np.maximum(P / P_REF ** 2, 1e-300))
    oaspl, oaspl_a = oaspl_from_bins(f, P)
    return SPL, oaspl, oaspl_a, band
