"""Broadband source power spectra for the V5-L chain.

Mechanism shapes come from standard wall-pressure / trailing-edge / Strouhal
closures.  The absolute partition uses one acoustic-efficiency closure
eta_bb = W_ac/P_shaft and fixed mechanism fractions.  This is an explicit
semi-empirical closure, not a resolved LES spectrum.
"""
from __future__ import annotations

import numpy as np

from ..configs.platform import RHO0, C0, NU0
from ..geometry.impeller import BladeGeometry
from ..geometry.volute import VoluteGeometry
from ..geometry.assembly import FlowPath
from ..aero.meanline import FlowState
from ..aero.system import OperatingPoint
from .wake import wake_state


def goody_wall_pressure(f, tau_w: float, delta: float, Ue: float) -> np.ndarray:
    f = np.atleast_1d(np.asarray(f, float))
    x = 2.0 * np.pi * np.maximum(f, 1e-6) * delta / max(Ue, 1e-9)
    shape = x ** 2 / (1.0 + x ** 2) ** 2.5
    return 2.0 * tau_w ** 2 * delta / max(Ue, 1e-9) * shape


def _log_normal_psd(f, f_peak: float, width_dec: float) -> np.ndarray:
    f = np.atleast_1d(np.asarray(f, float))
    s = max(width_dec, 1e-3) * np.log(10.0)
    return np.exp(-0.5 * (np.log(np.maximum(f, 1e-9) / max(f_peak, 1e-9)) / s) ** 2) / \
        (np.maximum(f, 1e-9) * np.sqrt(2.0 * np.pi) * s)


def trailing_edge_power(f, geom: BladeGeometry, aero: FlowState,
                        rho: float = RHO0, C_TE: float = 0.05) -> np.ndarray:
    f = np.atleast_1d(np.asarray(f, float))
    Re = max(aero.w2 * geom.chord_m / NU0, 1e3)
    delta = 0.37 * geom.chord_m * Re ** -0.2
    Cf = 0.0592 * Re ** -0.2
    tau_w = 0.5 * rho * aero.w2 ** 2 * Cf
    phi = goody_wall_pressure(f, tau_w, delta, aero.w2)
    k = 2.0 * np.pi * f / C0
    sigma = (k * delta) ** 2 / (1.0 + (k * delta) ** 2)
    return C_TE * geom.b2_m * geom.chord_m * phi * sigma * geom.Z / (1.0 + (f / 14000.0) ** 4)


def leading_edge_power(f, geom: BladeGeometry, aero: FlowState,
                       rho: float = RHO0, Tu: float = 0.02,
                       C_LE: float = 0.02) -> np.ndarray:
    f = np.atleast_1d(np.asarray(f, float))
    kc = 2.0 * np.pi * f * geom.chord_m / max(aero.w1, 1e-6)
    shape = (kc ** 2) / (1.0 + kc ** 2) ** (5.0 / 3.0)
    # The low-frequency cut-off is set by the inlet duct/large-scale
    # turbulence; the shape is normalized to the blade frontal area.
    raw = shape / max(np.sum(shape), 1e-30)
    return C_LE * 0.5 * rho * aero.w1 ** 3 * Tu ** 2 * geom.b2_m * geom.chord_m * geom.Z * raw


def vortex_shedding_power(f, geom: BladeGeometry, volute: VoluteGeometry,
                          aero: FlowState, rho: float = RHO0,
                          St: float = 0.20, C_VS: float = 0.15) -> np.ndarray:
    f = np.atleast_1d(np.asarray(f, float))
    U_gap = max(0.50 * aero.ctheta2_ideal, 1e-6)
    t_tongue = max(2.0 * volute.tongue_radius_m, 1e-4)
    f_peak = St * U_gap / t_tongue
    A_gap = volute.gap_m * geom.b2_m
    W_total = C_VS * 0.5 * rho * U_gap ** 3 * A_gap
    return W_total * _log_normal_psd(f, f_peak, 0.45)


def core_noise_power(f, flow: FlowPath, Q_m3s: float, dp_total_Pa: float,
                     rho: float = RHO0, C_core: float = 2.0e-6) -> np.ndarray:
    f = np.atleast_1d(np.asarray(f, float))
    U = max(Q_m3s / max(flow.evap.area_m2, 1e-9), 1e-6)
    f_peak = 0.20 * U / max(flow.evap.hydraulic_d_m, 1e-4)
    W_total = C_core * max(dp_total_Pa, 0.0) * max(Q_m3s, 0.0)
    return W_total * _log_normal_psd(f, f_peak, 0.50)


def motor_noise_power(f, op: OperatingPoint, commutator_segments: int = 10,
                      C_motor: float = 1.0e-8) -> np.ndarray:
    f = np.atleast_1d(np.asarray(f, float))
    f_comm = max(op.N_rpm / 60.0 * commutator_segments, 200.0)
    W_total = C_motor * max(op.P_elec_W, 0.0)
    return W_total * _log_normal_psd(f, 2.0 * f_comm, 0.60)


def broadband_power_spectra(f, geom: BladeGeometry, volute: VoluteGeometry,
                            flow: FlowPath, aero: FlowState, op: OperatingPoint,
                            eta_bb: float = 3.0e-7) -> dict[str, np.ndarray]:
    """Return source sound-power spectral densities (W/Hz) per mechanism.

    The total broadband acoustic power is eta_bb * P_shaft.  The mechanism
    fractions are fixed, not fitted per design.
    """
    f = np.atleast_1d(np.asarray(f, float))
    raw = {
        "trailing_edge": trailing_edge_power(f, geom, aero),
        "leading_edge": leading_edge_power(f, geom, aero),
        "vortex": vortex_shedding_power(f, geom, volute, aero),
        "core": core_noise_power(f, flow, op.Q_m3s, op.dp_system_Pa),
        "motor": motor_noise_power(f, op),
    }
    fractions = {"trailing_edge": 0.45, "leading_edge": 0.10, "vortex": 0.15,
                 "core": 0.25, "motor": 0.05}
    total_target = max(eta_bb * op.P_shaft_W, 1e-12)
    out = {}
    for key, psd in raw.items():
        integral = float(np.trapezoid(np.maximum(psd, 0.0), f)) if len(f) > 1 else 0.0
        if integral <= 1e-30:
            out[key] = np.zeros_like(f)
        else:
            out[key] = psd * (fractions[key] * total_target) / integral
    return out
