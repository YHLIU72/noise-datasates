"""Distributed broadband source CSD and coherent common-source propagation.

The trailing-edge wall-pressure block is discretised into a small number of
rectangular patches.  The Corcos kernel is averaged over each patch pair with
Gauss-Legendre quadrature (separable in chord and span), and the resulting CSD
is normalised so that a uniform, in-phase surface pressure field radiates the
specified total source power.  This keeps the band-integrated radiated power
essentially independent of patch count while preserving the coherence-induced
directivity of a finite panel.
"""
from __future__ import annotations

from dataclasses import dataclass, field
import numpy as np


@dataclass
class PatchCSD:
    S_pp: np.ndarray              # Pa^2/Hz at the microphone
    S_W: np.ndarray               # (nf, N) normalised patch diagonal PSD
    n_patches: int
    Uc_ms: float
    ax: float
    az: float
    x_m: np.ndarray
    z_m: np.ndarray
    coherence_ratio: np.ndarray = field(default_factory=lambda: np.array([]))
    patch_weights: np.ndarray = field(default_factory=lambda: np.array([]))


def patch_layout(length_m: float, span_m: float, nx: int = 4, nz: int = 2):
    """Uniformly spaced source patch centres over a chord x span region."""
    if nx < 1 or nz < 1 or length_m <= 0 or span_m <= 0:
        raise ValueError("need positive patch size and at least one patch per direction")
    dx = length_m / nx
    dz = span_m / nz
    xs = (np.arange(nx) + 0.5) * dx
    zs = (np.arange(nz) + 0.5) * dz
    X, Z = np.meshgrid(xs, zs, indexing="ij")
    return X.ravel(), Z.ravel()


def _axis_cell_averaged(f, n_cells: int, length_m: float, alpha: float,
                        phase_k: float, Uc_ms: float, order: int = 3):
    """Cell-pair averaged kernel exp(-k*alpha*|x-x'| - i*k*phase_k*(x-x')).

    Returns array (nf, n_cells, n_cells), complex.
    """
    edges = np.linspace(-0.5 * length_m, 0.5 * length_m, n_cells + 1)
    xi, wi = np.polynomial.legendre.leggauss(order)
    xi = 0.5 * (xi + 1.0)
    wi = 0.5 * wi
    pts = np.array([edges[i] + (edges[i + 1] - edges[i]) * xi
                    for i in range(n_cells)])
    wts = np.array([wi for _ in range(n_cells)])
    k = 2.0 * np.pi * f[:, None, None] / float(Uc_ms)
    out = np.zeros((len(f), n_cells, n_cells), complex)
    for i in range(n_cells):
        for j in range(n_cells):
            dx = pts[i][:, None] - pts[j][None, :]
            w = (wts[i][:, None] * wts[j][None, :])[None, :, :]
            fac = np.exp(-k * alpha * np.abs(dx)[None, :, :] -
                         1j * k * phase_k * dx[None, :, :])
            out[:, i, j] = np.sum(w * fac, axis=(1, 2))
    return out


def distributed_source_psd(f, S_W_total: np.ndarray, H_w_total: np.ndarray,
                           length_m: float, span_m: float, Uc_ms: float,
                           nx: int = 4, nz: int = 2,
                           ax: float = 0.10, az: float = 0.70,
                           c: float = 343.0, theta_deg: float = 30.0,
                           order: int = 3) -> PatchCSD:
    """Radiated PSD from a Corcos-coherent block of surface source patches.

    S_W_total : (nf,) total source sound-power spectral density (W/Hz)
    H_w_total : (nf,) complex microphone pressure per sqrt(W) for one
                coherently radiating unit-power point source (Pa/sqrt(W))

    The Corcos coherence kernel is cell-averaged over patch pairs.  The CSD is
    normalised so that a spatially uniform, in-phase block radiates exactly
    |H_w_total|^2 * S_W_total (energy consistency).  The chordwise phase
    exp(i k x sin(theta)) between patches gives the finite-panel coherence
    directivity; mesh convergence is checked in the test-suite.
    """
    f = np.atleast_1d(np.asarray(f, float))
    S = np.maximum(np.asarray(S_W_total, float), 0.0)
    H = np.asarray(H_w_total, complex)
    if H.shape != f.shape:
        raise ValueError("H_w_total shape mismatch")
    if Uc_ms <= 0 or ax < 0 or az < 0:
        raise ValueError("invalid Corcos parameters")
    x, z = patch_layout(length_m, span_m, nx, nz)
    N = len(x)
    Ax = _axis_cell_averaged(f, nx, length_m, ax, 1.0, Uc_ms, order)
    Az = _axis_cell_averaged(f, nz, span_m, az, 0.0, Uc_ms, order)
    ref_x = np.real(np.sum(Ax, axis=(1, 2)))
    ref_z = np.real(np.sum(Az, axis=(1, 2)))
    k = 2.0 * np.pi * f / float(c)
    xs = (np.arange(nx) + 0.5) * (length_m / nx)
    phase_x = np.exp(1j * k[:, None] * xs[None, :] * np.sin(np.deg2rad(theta_deg)))
    num_x = np.real(np.einsum("fi,fij,fj->f", phase_x, Ax, phase_x.conj()))
    coherence_ratio = np.clip(num_x / np.maximum(ref_x, 1e-300), 0.0, None)
    S_pp = np.maximum(np.abs(H) ** 2 * S * coherence_ratio, 0.0)
    ref = np.maximum(ref_x * ref_z, 1e-300)
    auto = np.repeat((S / (N ** 2 * ref))[:, None], N, axis=1)
    return PatchCSD(S_pp=S_pp, S_W=auto, n_patches=N, Uc_ms=float(Uc_ms),
                    ax=float(ax), az=float(az), x_m=x, z_m=z,
                    coherence_ratio=coherence_ratio,
                    patch_weights=np.full(N, 1.0 / N))


def coherent_path_psd(f, S_W: np.ndarray, H_paths: list[np.ndarray],
                      Z_cav_real: np.ndarray) -> np.ndarray:
    """S_pp = S_W * |sum_k H_k|^2 / Re(Z_cav) for shared-source paths."""
    H = np.zeros_like(np.asarray(H_paths[0], complex))
    for h in H_paths:
        H = H + np.asarray(h, complex)
    return np.maximum(np.asarray(S_W, float), 0.0) * np.abs(H) ** 2 / np.maximum(Z_cav_real, 1e-12)
