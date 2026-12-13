"""Coherent tone clustering and broadband/tone spectrum assembly."""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np

from ..measurement.metrics import add_tone


def tone_rms_pressure(H, s):
    """Coherent RMS pressure for synchronous complex source amplitudes."""
    H, s = np.asarray(H, complex), np.asarray(s, complex)
    if H.ndim != 2 or H.shape != s.shape:
        raise ValueError("shape mismatch")
    return np.einsum("fi,fi->f", H, s)


def broadband_psd(H, S, tol: float = 1e-10):
    """pSD from H (nf,ns) and a Hermitian positive-semidefinite CSD (nf,ns,ns)."""
    H, S = np.asarray(H, complex), np.asarray(S, complex)
    if H.ndim != 2 or S.shape != (H.shape[0], H.shape[1], H.shape[1]):
        raise ValueError("shape mismatch")
    if not np.isfinite(H).all() or not np.isfinite(S).all():
        raise ValueError("nonfinite source or transfer")
    SH = S.swapaxes(-1, -2).conj()
    scale = np.maximum(np.max(np.abs(S), axis=(1, 2)), 1e-300)
    if np.any(np.max(np.abs(S - SH), axis=(1, 2)) > tol * scale):
        raise ValueError("CSD not Hermitian")
    S = (S + SH) / 2.0
    if np.any(np.linalg.eigvalsh(S)[:, 0] < -tol * scale):
        raise ValueError("CSD not positive semidefinite")
    y = np.einsum("fi,fij,fj->f", H, S, H.conj()).real
    pscale = scale * np.sum(np.abs(H), axis=1) ** 2
    if np.any(y < -tol * np.maximum(pscale, 1e-300)):
        raise ValueError("negative acoustic power")
    return np.maximum(y, 0.0)


@dataclass
class Tone:
    f_Hz: float
    p_rms: complex
    label: str
    group: str


def assemble_spectrum(f, P_broadband_bins: np.ndarray, tones: list[Tone],
                      rel_width: float = 0.0015) -> tuple[np.ndarray, list[dict]]:
    f = np.asarray(f, float)
    df = float(f[1] - f[0])
    P = np.array(P_broadband_bins, float, copy=True)
    tones = sorted(tones, key=lambda t: t.f_Hz)
    clusters = []
    for t in tones:
        if not np.isfinite(t.f_Hz) or not np.isfinite(t.p_rms):
            continue
        if clusters and abs(t.f_Hz - clusters[-1][0]) <= max(df, 0.0005 * t.f_Hz):
            f0, p = clusters[-1]
            clusters[-1] = (0.5 * (f0 + t.f_Hz), p + t.p_rms)
        else:
            clusters.append((float(t.f_Hz), complex(t.p_rms)))
    table = []
    for f0, p in clusters:
        power = float(abs(p) ** 2)
        sigma = max(f0 * rel_width, 0.75 * df)
        add_tone(P, float(f[0]), df, f0, power, sigma)
        table.append(dict(f_Hz=f0, p_rms_Pa=float(abs(p)), tone_SPL_dB=float(20.0 * np.log10(max(abs(p), 1e-12) / 2e-5))))
    return P, table
