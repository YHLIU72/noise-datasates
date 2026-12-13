"""Viscothermal acoustic two-port of a narrow slit / louver-fin core.

The parallel-plate solution (Stinson-type) gives the complex effective density
and bulk modulus.  A real series resistance represents the steady Darcy /
Forchheimer pressure drop and provides the correct acoustic damping.  This is
a representative-element closure, not a full louver-fin scattering matrix.
"""
from __future__ import annotations

import numpy as np

from ..configs.platform import RHO0, C0, MU0, ALPHA_AIR, GAMMA, P0
from ..geometry.core import CoreGeometry, core_pressure_drop
from .duct import tmm_duct, tmm_series


def viscothermal_slit(f, half_gap_m: float, area_m2: float,
                      rho: float = RHO0, c: float = C0, mu: float = MU0,
                      alpha: float = ALPHA_AIR, gamma: float = GAMMA,
                      p0: float = P0) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    f = np.atleast_1d(np.asarray(f, float))
    omega = 2.0 * np.pi * np.maximum(f, 1e-6)
    a = max(half_gap_m, 1e-6)
    delta_v = np.sqrt(2.0 * mu / (rho * omega))
    delta_t = np.sqrt(2.0 * alpha / omega)
    z_v = (1.0 + 1j) * a / delta_v
    z_t = (1.0 + 1j) * a / delta_t
    F_v = np.tanh(z_v) / z_v
    F_t = np.tanh(z_t) / z_t
    rho_eff = rho / (1.0 - F_v)
    K_eff = gamma * p0 / (1.0 + (gamma - 1.0) * F_t)
    k = omega * np.sqrt(rho_eff / K_eff)
    Zc = np.sqrt(rho_eff * K_eff) / max(area_m2, 1e-12)
    return rho_eff, K_eff, k, Zc


def core_tmm(f, core: CoreGeometry, Q_m3s: float, rho: float = RHO0,
             c: float = C0, mu: float = MU0) -> np.ndarray:
    f = np.atleast_1d(np.asarray(f, float))
    half_gap = max(0.5 * (core.fin_pitch_m - core.fin_thk_m), 1e-5)
    A_open = max(core.area_m2 * core.open_area_ratio, 1e-9)
    _, _, k, Zc = viscothermal_slit(f, half_gap, A_open, rho, c, mu)
    L = core.thickness_m
    kL = k * L
    co, si = np.cos(kL), np.sin(kL)
    T = np.zeros((len(f), 2, 2), complex)
    T[:, 0, 0] = co
    T[:, 1, 1] = co
    T[:, 0, 1] = 1j * Zc * si
    T[:, 1, 0] = 1j * si / Zc
    dp = core_pressure_drop(max(Q_m3s, 0.0), core, rho, mu)["dp_Pa"]
    R_flow = dp / max(Q_m3s, 1e-9)
    series = np.zeros_like(T)
    series[:, 0, 0] = 1.0
    series[:, 1, 1] = 1.0
    series[:, 0, 1] = R_flow
    return tmm_series(T, series)
