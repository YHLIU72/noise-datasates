"""Plane-wave and low-order multimode duct acoustics.

State vector is [p, q] with q the volume velocity (m3/s).  The no-flow transfer
matrix is the standard lossless/low-loss TMM.  A uniform mean flow is included
through the downstream convected wavenumber; this is a low-Mach approximation,
not a full Galbrun/LEE formulation.
"""
from __future__ import annotations

import numpy as np
from scipy.special import j1, struve


def tmm_duct(f, length_m: float, area_m2: float, rho: float = 1.2,
             c: float = 343.0, U: float = 0.0, loss: float = 0.0) -> np.ndarray:
    f = np.atleast_1d(np.asarray(f, float))
    if length_m < 0 or area_m2 <= 0 or rho <= 0 or c <= 0:
        raise ValueError("invalid duct")
    omega = 2.0 * np.pi * f
    c_eff = c + U
    k = omega / c_eff
    if loss > 0:
        k = k * (1.0 - 1j * loss)
    Zc = rho * c / area_m2
    kL = k * length_m
    co, si = np.cos(kL), np.sin(kL)
    T = np.zeros((len(f), 2, 2), complex)
    T[:, 0, 0] = co
    T[:, 1, 1] = co
    T[:, 0, 1] = 1j * Zc * si
    T[:, 1, 0] = 1j * si / Zc
    return T


def tmm_series(*mats: np.ndarray) -> np.ndarray:
    if not mats:
        raise ValueError("no matrices")
    out = mats[0]
    for m in mats[1:]:
        out = out @ m
    return out


def radiation_impedance(f, area_m2: float, rho: float = 1.2,
                        c: float = 343.0) -> np.ndarray:
    """Radiation impedance of a circular piston in an infinite baffle."""
    f = np.atleast_1d(np.asarray(f, float))
    a = np.sqrt(area_m2 / np.pi)
    ka = 2.0 * np.pi * f * a / c
    x = 2.0 * ka
    R = np.ones_like(ka)
    X = np.zeros_like(ka)
    small = ka < 1e-6
    R[small] = 0.5 * ka[small] ** 2
    X[small] = 8.0 * ka[small] / (3.0 * np.pi)
    big = ~small
    if np.any(big):
        R[big] = 1.0 - 2.0 * j1(x[big]) / x[big]
        X[big] = 2.0 * struve(1, x[big]) / x[big]
    return (rho * c / area_m2) * (R + 1j * X)


def piston_directivity(ka: np.ndarray, theta_rad: float) -> np.ndarray:
    ka = np.asarray(ka, float)
    x = ka * np.sin(theta_rad)
    D = np.ones_like(x)
    m = np.abs(x) > 1e-8
    D[m] = 2.0 * j1(x[m]) / x[m]
    return D


def port_input_impedance(f, mats: np.ndarray, Z_load: np.ndarray) -> np.ndarray:
    """Z_in = (A Z_L + B)/(C Z_L + D) for a chain from port to load."""
    A, B = mats[:, 0, 0], mats[:, 0, 1]
    C, D = mats[:, 1, 0], mats[:, 1, 1]
    return (A * Z_load + B) / (C * Z_load + D)


def radiation_pressure_transfer(f, area_m2: float, r_m: float, theta_deg: float,
                                rho: float = 1.2, c: float = 343.0,
                                half_space: bool = True) -> np.ndarray:
    """Complex pressure at the microphone per unit port volume velocity.

    The magnitude is set by the piston radiation resistance so that the
    radiated power is 0.5 |q|^2 Re(Z_rad); the phase includes the propagation
    delay and the piston directivity.
    """
    f = np.atleast_1d(np.asarray(f, float))
    Z = radiation_impedance(f, area_m2, rho, c)
    ReZ = np.maximum(Z.real, 1e-12)
    solid = 2.0 * np.pi if half_space else 4.0 * np.pi
    amp = np.sqrt(0.5 * ReZ * rho * c / (solid * max(r_m, 1e-6) ** 2))
    a = np.sqrt(area_m2 / np.pi)
    ka = 2.0 * np.pi * f * a / c
    D = piston_directivity(ka, np.deg2rad(theta_deg))
    return 1j * amp * D * np.exp(-1j * 2.0 * np.pi * f * r_m / c)


def far_field_pressure_transfer(f, area_m2: float, r_m: float, theta_deg: float,
                                rho: float = 1.2, c: float = 343.0,
                                half_space: bool = True) -> np.ndarray:
    """RMS far-field pressure per unit RMS volume velocity (baffled piston).

    p_rms(r,theta) = i*omega*rho*Q_rms/(2*pi*r) * [2 J1(ka sin theta)/(ka sin theta)] e^{-ikr}
    for a piston radiating into a half-space.  This is consistent with the RMS
    convention used by power_transfer = |H|^2 / Re(Z_cav).
    """
    f = np.atleast_1d(np.asarray(f, float))
    omega = 2.0 * np.pi * np.maximum(f, 1e-6)
    a = np.sqrt(max(area_m2, 1e-12) / np.pi)
    ka = omega * a / c
    D = piston_directivity(ka, np.deg2rad(theta_deg))
    solid = 2.0 * np.pi if half_space else 4.0 * np.pi
    return (1j * omega * rho / (solid * max(r_m, 1e-6))) * D * \
        np.exp(-1j * (omega / c) * r_m)


def multimode_factor(f, width_m: float, height_m: float, length_m: float,
                     r_m: float, theta_deg: float, c: float = 343.0,
                     n_max: int = 3, loss: float = 0.02) -> np.ndarray:
    """Normalized multimode propagation factor for a rectangular duct.

    The plane wave is the reference (factor -> 1 at low frequency).  Higher
    modes are included with their exact cut-off and axial wavenumber; the
    modal sum is damped to keep the 4 Hz grid stable.
    """
    f = np.atleast_1d(np.asarray(f, float))
    omega = 2.0 * np.pi * f
    k = omega / c
    theta = np.deg2rad(theta_deg)
    total = np.ones_like(f, dtype=complex)
    for m in range(0, n_max + 1):
        for n in range(0, n_max + 1):
            if m == 0 and n == 0:
                continue
            kperp2 = (m * np.pi / width_m) ** 2 + (n * np.pi / height_m) ** 2
            kz = np.sqrt(k ** 2 - kperp2 + 0j)
            prop = k ** 2 >= kperp2
            # Evanescent branch: kz = -i|kz| so exp(-i kz L) decays.
            kz = np.where(prop, kz, -1j * np.sqrt(np.maximum(kperp2 - k ** 2, 0.0)))
            if loss > 0:
                kz = kz * (1.0 - 1j * loss)
            # A point source excites all modes; higher modes are progressively
            # less coupled to the port.  The 1/(1+(fc/f)^2) factor is a modal
            # coupling closure.
            fc = c * np.sqrt(kperp2) / (2.0 * np.pi)
            coupling = 1.0 / (1.0 + (fc / np.maximum(f, 1.0)) ** 2)
            phase = np.exp(-1j * kz * length_m) * np.exp(-1j * k * r_m)
            total += coupling * phase
    return total
