"""V5.1-S broadband raw source shapes and independent energy budgets.

Two layers are kept separate:
  * raw proxy spectra R_i(f; x) used by the A1 fixed-reference scaling
    (source_psd = c_i0 * R_i; c_i0 frozen once at the centre reference);
  * explicit independent budgets W_i(x) for core, vortex shedding and motor
    (M2), with unit-normalised shapes g_i(f) (integral g df = 1).
Trailing-edge and leading-edge keep the A1 reference scaling until a verified
physical amplitude closure or external anchor is available.

`goody_wall_pressure` is intentionally renamed `goody_like_wall_pressure`: it is
a simplified wall-pressure shape, not the exact Goody (2004) formula.
"""
from __future__ import annotations

import numpy as np

from ..configs.platform import RHO0, C0, NU0, MU0
from ..geometry.impeller import BladeGeometry
from ..geometry.volute import VoluteGeometry
from ..geometry.assembly import FlowPath
from ..aero.meanline import FlowState
from ..aero.system import OperatingPoint
from ..stochastic.reference import integral, normalized_shape
from .wake import wake_state


def goody_like_wall_pressure(f, tau_w: float, delta: float, Ue: float) -> np.ndarray:
    """Simplified Omega^2/(1+Omega^2)^2.5 wall-pressure shape (closure)."""
    f = np.atleast_1d(np.asarray(f, float))
    x = 2.0 * np.pi * np.maximum(f, 1e-6) * delta / max(Ue, 1e-9)
    shape = x ** 2 / (1.0 + x ** 2) ** 2.5
    return 2.0 * tau_w ** 2 * delta / max(Ue, 1e-9) * shape


# explicit alias for older exploratory code; flagged as closure, not Goody exact
goody_wall_pressure = goody_like_wall_pressure


def _log_normal_shape(f, f_peak: float, width_dec: float) -> np.ndarray:
    """Unit-integral log-normal density on the supplied frequency grid [1/Hz]."""
    f = np.atleast_1d(np.asarray(f, float))
    s = max(width_dec, 1e-3) * np.log(10.0)
    fp = max(f_peak, 1e-9)
    raw = np.exp(-0.5 * (np.log(np.maximum(f, 1e-9) / fp) / s) ** 2) / \
        (np.maximum(f, 1e-9) * np.sqrt(2.0 * np.pi) * s)
    I = integral(f, raw)
    if not np.isfinite(I) or I <= 0:
        return np.zeros_like(f)
    return raw / I


def trailing_edge_raw(f, geom: BladeGeometry, aero: FlowState,
                      rho: float = RHO0, c: float = C0, mu: float = MU0,
                      C_TE: float = 0.05) -> np.ndarray:
    """TE raw proxy spectrum W/Hz-like; A1 reference scaling is applied later."""
    f = np.atleast_1d(np.asarray(f, float))
    nu = mu / max(rho, 1e-9)
    Re = max(aero.w2 * geom.chord_m / nu, 1e3)
    delta = 0.37 * geom.chord_m * Re ** -0.2
    Cf = 0.0592 * Re ** -0.2
    tau_w = 0.5 * rho * aero.w2 ** 2 * Cf
    phi = goody_like_wall_pressure(f, tau_w, delta, aero.w2)
    k = 2.0 * np.pi * f / c
    sigma = (k * delta) ** 2 / (1.0 + (k * delta) ** 2)
    return C_TE * geom.b2_m * geom.chord_m * phi * sigma * geom.Z / (1.0 + (f / 14000.0) ** 4)


def leading_edge_raw(f, geom: BladeGeometry, aero: FlowState,
                     rho: float = RHO0, Tu: float = 0.02,
                     C_LE: float = 0.02) -> np.ndarray:
    """LE raw proxy spectrum, continuous-frequency normalised (grid independent)."""
    f = np.atleast_1d(np.asarray(f, float))
    a = 2.0 * np.pi * geom.chord_m / max(aero.w1, 1e-6)
    kc = a * f
    shape = (kc ** 2) / (1.0 + kc ** 2) ** (5.0 / 3.0)
    # Continuous-frequency normalisation: int_0^inf kc^2/(1+kc^2)^(5/3) df
    # = (1/a) * 0.5 * B(3/2, 1/6), independent of the caller's frequency grid.
    from scipy.special import beta as _beta
    I_inf = _beta(1.5, 1.0 / 6.0) / (2.0 * a)
    raw = shape / I_inf                   # 1/Hz, continuous integral normalisation
    return C_LE * 0.5 * rho * aero.w1 ** 3 * Tu ** 2 * geom.b2_m * geom.chord_m * geom.Z * raw


def vortex_shedding_raw(f, geom: BladeGeometry, volute: VoluteGeometry,
                        aero: FlowState, rho: float = RHO0,
                        St: float = 0.20, C_VS: float = 0.15) -> np.ndarray:
    f = np.atleast_1d(np.asarray(f, float))
    U_gap = max(0.50 * aero.ctheta2_ideal, 1e-6)
    t_tongue = max(2.0 * volute.tongue_radius_m, 1e-4)
    f_peak = St * U_gap / t_tongue
    A_gap = volute.gap_m * geom.b2_m
    W_total = C_VS * 0.5 * rho * U_gap ** 3 * A_gap
    return W_total * _log_normal_shape(f, f_peak, 0.45)


def vortex_shape(f, geom: BladeGeometry, volute: VoluteGeometry,
                 aero: FlowState, St: float = 0.20, width_dec: float = 0.45) -> np.ndarray:
    U_gap = max(0.50 * aero.ctheta2_ideal, 1e-6)
    t_tongue = max(2.0 * volute.tongue_radius_m, 1e-4)
    f_peak = St * U_gap / t_tongue
    return _log_normal_shape(f, f_peak, width_dec)


def vortex_available_power(geom: BladeGeometry, volute: VoluteGeometry,
                           aero: FlowState, rho: float = RHO0) -> float:
    U_gap = max(0.50 * aero.ctheta2_ideal, 1e-6)
    A_gap = volute.gap_m * geom.b2_m
    return float(0.5 * rho * U_gap ** 3 * A_gap)


def core_shape(f, flow: FlowPath, Q_m3s: float, St: float = 0.20,
               width_dec: float = 0.50) -> np.ndarray:
    f = np.atleast_1d(np.asarray(f, float))
    core = flow.evap
    sigma = max(core.open_area_ratio, 1e-6)
    U_pore = max(Q_m3s / max(core.area_m2 * sigma, 1e-9), 1e-6)
    f_peak = St * U_pore / max(core.hydraulic_d_m, 1e-4)
    return _log_normal_shape(f, f_peak, width_dec)


def core_available_power(Q_m3s: float, dp_core_Pa: float) -> float:
    return float(max(Q_m3s, 0.0) * max(dp_core_Pa, 0.0))


def core_noise_raw(f, flow: FlowPath, Q_m3s: float, dp_evap_Pa: float,
                   St: float = 0.20, width_dec: float = 0.50) -> np.ndarray:
    """A1 raw proxy = local available power * unit shape."""
    return core_available_power(Q_m3s, dp_evap_Pa) * core_shape(f, flow, Q_m3s, St, width_dec)


def motor_shape(f, op: OperatingPoint, commutator_segments: int = 10,
                width_dec: float = 0.60) -> np.ndarray:
    f_peak = max(op.N_rpm / 60.0 * commutator_segments * 2.0, 200.0)
    return _log_normal_shape(f, f_peak, width_dec)


def motor_loss_power(op: OperatingPoint, motor_R_ohm: float,
                     motor_V_brush: float) -> float:
    """Electrical/brush/friction loss upper-bound driver (W)."""
    omega = 2.0 * np.pi * op.N_rpm / 60.0
    copper = op.I_A ** 2 * max(motor_R_ohm, 1e-9)
    brush = op.I_A * max(motor_V_brush, 0.0)
    friction = op.T_fric_Nm * max(omega, 0.0)
    return float(max(copper + brush + friction, 0.0))


def motor_noise_raw(f, op: OperatingPoint, P_loss_W: float,
                    commutator_segments: int = 10) -> np.ndarray:
    return max(P_loss_W, 0.0) * motor_shape(f, op, commutator_segments)


def build_raw_sources(f, geom: BladeGeometry, volute: VoluteGeometry,
                      flow: FlowPath, op: OperatingPoint,
                      closures, rho: float = RHO0, c: float = C0,
                      mu: float = MU0, motor_R_ohm: float | None = None,
                      motor_V_brush: float | None = None) -> dict[str, np.ndarray]:
    """Single entry point for the five raw source spectra (M1 A1 proxies)."""
    aero = op.fan
    R = motor_R_ohm if motor_R_ohm is not None else 0.2094635270259946
    Vb = motor_V_brush if motor_V_brush is not None else 0.998809046280167
    return {
        "trailing_edge": trailing_edge_raw(f, geom, aero, rho=rho, c=c, mu=mu,
                                          C_TE=closures.C_TE),
        "leading_edge": leading_edge_raw(f, geom, aero, rho=rho, C_LE=closures.C_LE),
        "vortex": vortex_shedding_raw(f, geom, volute, aero, rho=rho, C_VS=closures.C_VS),
        # A1 raw proxies keep the legacy amplitude drivers: system total
        # pressure for the core proxy and electrical input power for the motor.
        # M2 replaces these with local available power / loss budgets.
        "core": core_noise_raw(f, flow, op.Q_m3s, op.dp_system_Pa),
        "motor": motor_noise_raw(f, op, op.P_elec_W),
    }
