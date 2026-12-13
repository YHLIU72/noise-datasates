"""Blade-wake transport and unsteady tongue loading.

The wake is generated from the blade boundary-layer momentum thickness and
transported by a convection-diffusion model.  The tongue response uses a
normalized Sears response J0(sigma)-i J1(sigma); the absolute level contains a
single geometry/coherence closure C_tongue calibrated once on the nominal
point.  This is a V5-L mechanism model, not a URANS/CAA result.
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np
from scipy.special import j0, j1

from ..configs.platform import RHO0, NU0
from ..geometry.impeller import BladeGeometry
from ..geometry.volute import VoluteGeometry
from ..aero.meanline import FlowState


@dataclass
class WakeState:
    x_m: float
    U_e: float
    chord_m: float
    Re_c: float
    delta_m: float
    theta_m: float
    w0_m: float
    w_m: float
    du0_ms: float
    du_ms: float
    nu_eff: float
    Uc_ms: float
    pitch_m: float
    Cf: float
    tau_w_Pa: float


def sears_response(sigma: np.ndarray) -> np.ndarray:
    """Normalized Sears-like gust response; 1 at zero reduced frequency."""
    sigma = np.asarray(sigma, float)
    return j0(sigma) - 1j * j1(sigma)


def wake_state(geom: BladeGeometry, aero: FlowState, x_m: float,
               rho: float = RHO0, nu: float = NU0) -> WakeState:
    Ue = max(aero.w2, 1e-6)
    c = max(geom.chord_m, 1e-4)
    Re = max(Ue * c / nu, 1e3)
    delta = 0.37 * c * Re ** -0.2
    theta = 0.036 * c * Re ** -0.2
    Cf = 0.0592 * Re ** -0.2
    tau_w = 0.5 * rho * Ue ** 2 * Cf
    t_ratio = geom.t_max_m / c
    Cd = 0.012 + 0.030 * np.sqrt(max(t_ratio, 0.0))
    sep = 1.0 + 0.5 * max(0.0, aero.w1 / max(aero.w2, 1e-9) - 1.0)
    w0 = 0.5 * delta
    du0 = 0.5 * Cd * c / max(w0, 1e-9) * Ue * sep
    du0 = float(np.clip(du0, 0.05 * Ue, 0.55 * Ue))
    nu_eff = 0.01 * Ue * delta + nu
    Uc = 0.80 * Ue
    x = max(float(x_m), 1e-4)
    w = np.sqrt(w0 ** 2 + 4.0 * nu_eff * x / Uc)
    du = du0 * w0 / w
    pitch = np.pi * geom.D2_m / geom.Z
    return WakeState(
        x_m=x, U_e=float(Ue), chord_m=float(c), Re_c=float(Re),
        delta_m=float(delta), theta_m=float(theta), w0_m=float(w0),
        w_m=float(w), du0_ms=float(du0), du_ms=float(du), nu_eff=float(nu_eff),
        Uc_ms=float(Uc), pitch_m=float(pitch), Cf=float(Cf), tau_w_Pa=float(tau_w),
    )


def wake_harmonics(j, state: WakeState, geom: BladeGeometry,
                   aero: FlowState) -> np.ndarray:
    """Complex RMS wake velocity harmonics at the tongue."""
    j = np.asarray(j, float)
    if np.any(j <= 0):
        raise ValueError("harmonics start at 1")
    pitch = state.pitch_m
    amp_peak = 2.0 * state.du_ms * state.w_m * np.sqrt(np.pi) / pitch * \
        np.exp(-(np.pi * j * state.w_m / pitch) ** 2)
    omega = 2.0 * np.pi * j * geom.Z * aero.N_rpm / 60.0
    phase = -omega * state.x_m / state.Uc_ms
    return (amp_peak / np.sqrt(2.0)) * np.exp(1j * phase)


def tongue_source(geom: BladeGeometry, volute: VoluteGeometry, aero: FlowState,
                  u_j: np.ndarray, f_j: np.ndarray, rho: float = RHO0,
                  C_tongue: float = 1.0) -> dict:
    """Equivalent volume velocity of the tongue dipole."""
    u_j = np.asarray(u_j, complex)
    f_j = np.asarray(f_j, float)
    U_t = max(0.70 * np.hypot(aero.c_m2, aero.ctheta2_ideal), 1e-6)
    c_t = max(2.0 * volute.tongue_radius_m, 1e-4)
    sigma = np.pi * f_j * c_t / U_t
    S = sears_response(sigma)
    p_j = 0.5 * rho * U_t * u_j * S * C_tongue
    l_t = np.pi * volute.tongue_radius_m + 2.0 * volute.gap_m
    A_t = geom.b2_m * l_t
    F_j = p_j * A_t
    omega = 2.0 * np.pi * np.maximum(f_j, 1e-3)
    q_j = F_j / (1j * omega * rho * max(l_t, 1e-6))
    return dict(q_j=q_j, p_j=p_j, F_j=F_j, A_t=A_t, l_t=l_t, U_t=U_t,
                sears_S=S, sigma=sigma)
