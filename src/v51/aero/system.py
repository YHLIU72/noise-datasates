"""System resistance, fan-system intersection and motor operating point.

The system pressure is assembled from geometry-based component losses.  A
single ``system_scale`` closure accounts for unmodelled turning, leakage and
door losses; it is calibrated once at the nominal top operating point and held
fixed.  The model never clips the flow to a target value: if no stable
intersection exists the run is rejected and the reason is recorded.
"""
from __future__ import annotations

from dataclasses import dataclass, asdict
import numpy as np
from scipy.optimize import brentq

from ..configs.platform import RHO0, MU0, MOTOR, MotorParams
from ..geometry.assembly import FlowPath
from ..geometry.core import core_pressure_drop
from ..geometry.impeller import BladeGeometry
from ..geometry.volute import VoluteGeometry
from .meanline import AeroClosures, FlowState, fan_state


class NoOperatingPoint(RuntimeError):
    """Raised when the fan and system curves have no stable intersection."""


@dataclass
class SystemState:
    Q_m3s: float
    dp_total_Pa: float
    dp_inlet_Pa: float
    dp_filter_Pa: float
    dp_evap_Pa: float
    dp_heater_branch_Pa: float
    dp_case_Pa: float
    dp_turn_Pa: float
    dp_outlet_Pa: float
    hot_fraction: float
    a_lin: float
    b_quad: float

    def as_dict(self) -> dict:
        return asdict(self)


@dataclass
class OperatingPoint:
    V_set: float
    V_motor: float
    I_A: float
    P_elec_W: float
    P_shaft_W: float
    N_rpm: float
    Q_m3s: float
    dp_fan_static_Pa: float
    dp_fan_total_Pa: float
    dp_system_Pa: float
    T_load_Nm: float
    T_aero_Nm: float
    T_fric_Nm: float
    T_winding_C: float
    eta_fan: float
    eta_motor: float
    current_limited: bool
    power_limited: bool
    fan: FlowState
    system: SystemState
    hot_fraction: float

    def as_dict(self) -> dict:
        d = asdict(self)
        d["fan"] = self.fan.as_dict()
        d["system"] = self.system.as_dict()
        return d


def _heater_branch(Q_m3s: float, flow: FlowPath, rho: float, mu: float,
                   blend: float) -> tuple[float, float]:
    """Pressure-balanced hot/bypass split; returns (Q_hot, dp_branch)."""
    if Q_m3s <= 0:
        return 0.0, 0.0
    if blend <= 0.02:
        return 0.0, 0.0
    if blend >= 0.98:
        d = core_pressure_drop(Q_m3s, flow.heater, rho, mu)
        dp_hot = d["dp_Pa"] + 0.35 * 0.5 * rho * (Q_m3s / max(flow.heater.area_m2, 1e-9)) ** 2
        return Q_m3s, float(dp_hot)

    A_h_door = flow.heater.area_m2 * (0.10 + 0.90 * blend)
    A_b_door = flow.outlet_duct_area_m2 * (0.10 + 0.90 * (1.0 - blend))

    def balance(Qh: float) -> float:
        Qb = Q_m3s - Qh
        dh = core_pressure_drop(Qh, flow.heater, rho, mu)["dp_Pa"]
        dh += 0.5 * rho * (Qh / max(A_h_door, 1e-9)) ** 2
        db = 0.5 * rho * (Qb / max(A_b_door, 1e-9)) ** 2
        return dh - db

    try:
        Qh = brentq(balance, 1e-9, Q_m3s * (1.0 - 1e-9), xtol=1e-12, rtol=1e-10)
    except ValueError:
        Qh = 0.5 * Q_m3s
    dh = core_pressure_drop(Qh, flow.heater, rho, mu)["dp_Pa"]
    dh += 0.5 * rho * (Qh / max(A_h_door, 1e-9)) ** 2
    return float(Qh), float(dh)


def system_pressure(Q_m3s: float, flow: FlowPath, closures: AeroClosures,
                    rho: float = RHO0, mu: float = MU0,
                    blend: float | None = None) -> SystemState:
    if Q_m3s < 0:
        raise ValueError("Q must be non-negative")
    blend = flow.blend if blend is None else float(blend)
    Q = max(float(Q_m3s), 0.0)
    dp_in = (flow.intake_loss + 0.5) * 0.5 * rho * (Q / max(flow.inlet_duct_area_m2, 1e-9)) ** 2
    dp_filter = core_pressure_drop(Q, flow.filter, rho, mu)["dp_Pa"]
    dp_evap = core_pressure_drop(Q, flow.evap, rho, mu)["dp_Pa"]
    Qh, dp_hot = _heater_branch(Q, flow, rho, mu, blend)
    dp_case = (flow.mode_loss - 0.5) * 0.5 * rho * (Q / max(flow.outlet_duct_area_m2, 1e-9)) ** 2
    dp_turn = 0.30 * 0.5 * rho * (Q / max(flow.outlet_duct_area_m2, 1e-9)) ** 2
    dp_out = 1.05 * 0.5 * rho * (Q / max(flow.outlet_mouth_area_m2, 1e-9)) ** 2
    total = (dp_in + dp_filter + dp_evap + dp_hot + dp_case + dp_turn + dp_out) * closures.system_scale
    # Local linear/quadratic fit for export and diagnostics.
    if Q > 1e-9:
        q2 = max(0.5 * Q, 1e-6)
        p2 = system_pressure_raw(q2, flow, closures, rho, mu, blend)
        b = (total / Q - p2 / q2) / max(Q - q2, 1e-12)
        a = total / Q - b * Q
        if b < 0:
            b = 0.0
            a = total / Q
    else:
        a, b = 0.0, 0.0
    return SystemState(
        Q_m3s=Q, dp_total_Pa=float(total), dp_inlet_Pa=float(dp_in),
        dp_filter_Pa=float(dp_filter), dp_evap_Pa=float(dp_evap),
        dp_heater_branch_Pa=float(dp_hot), dp_case_Pa=float(dp_case),
        dp_turn_Pa=float(dp_turn), dp_outlet_Pa=float(dp_out),
        hot_fraction=float(Qh / Q if Q > 1e-12 else 0.0),
        a_lin=float(a), b_quad=float(b),
    )


def system_pressure_raw(Q_m3s: float, flow: FlowPath, closures: AeroClosures,
                        rho: float, mu: float, blend: float) -> float:
    Q = max(float(Q_m3s), 0.0)
    dp_in = (flow.intake_loss + 0.5) * 0.5 * rho * (Q / max(flow.inlet_duct_area_m2, 1e-9)) ** 2
    dp_filter = core_pressure_drop(Q, flow.filter, rho, mu)["dp_Pa"]
    dp_evap = core_pressure_drop(Q, flow.evap, rho, mu)["dp_Pa"]
    _, dp_hot = _heater_branch(Q, flow, rho, mu, blend)
    dp_case = (flow.mode_loss - 0.5) * 0.5 * rho * (Q / max(flow.outlet_duct_area_m2, 1e-9)) ** 2
    dp_turn = 0.30 * 0.5 * rho * (Q / max(flow.outlet_duct_area_m2, 1e-9)) ** 2
    dp_out = 1.05 * 0.5 * rho * (Q / max(flow.outlet_mouth_area_m2, 1e-9)) ** 2
    return float((dp_in + dp_filter + dp_evap + dp_hot + dp_case + dp_turn + dp_out) * closures.system_scale)


def solve_q(N_rpm: float, flow: FlowPath, geom: BladeGeometry, volute: VoluteGeometry,
            closures: AeroClosures, Q_design_m3s: float,
            rho: float = RHO0, mu: float = MU0) -> tuple[float, FlowState, SystemState]:
    if N_rpm <= 0:
        raise NoOperatingPoint("non-positive speed")

    def fun(Q: float) -> float:
        fan = fan_state(Q, N_rpm, geom, volute, closures, Q_design_m3s, rho)
        sys = system_pressure(Q, flow, closures, rho, mu)
        return fan.dp_static_Pa - sys.dp_total_Pa

    q_hi = max(3.0 * Q_design_m3s, 0.45)
    # Expand the upper bracket until the fan curve falls below the system.
    for _ in range(6):
        if fun(q_hi) < 0:
            break
        q_hi *= 1.8
    else:
        raise NoOperatingPoint("fan curve above system over bracket")

    grid = np.geomspace(1e-5, q_hi, 80)
    vals = np.array([fun(q) for q in grid])
    roots = []
    for i in range(len(grid) - 1):
        if vals[i] == 0 or vals[i] * vals[i + 1] < 0:
            try:
                q = brentq(fun, grid[i], grid[i + 1], xtol=1e-10, rtol=1e-12)
                roots.append(q)
            except ValueError:
                pass
    if not roots:
        raise NoOperatingPoint("no sign change in fan-system residual")
    # Prefer the stable root: d(fan-system)/dQ < 0.
    best = None
    for q in roots:
        dq = max(1e-6, 1e-4 * q)
        slope = (fun(q + dq) - fun(q - dq)) / (2 * dq)
        if slope < 0:
            if best is None or q > best[0]:
                best = (q, slope)
    if best is None:
        raise NoOperatingPoint("all intersections are unstable")
    q = best[0]
    fan = fan_state(q, N_rpm, geom, volute, closures, Q_design_m3s, rho)
    sys = system_pressure(q, flow, closures, rho, mu)
    return float(q), fan, sys


def _winding_temperature(Q_m3s: float, I_A: float, motor: MotorParams,
                         T_amb_C: float) -> float:
    T_w = T_amb_C + 25.0
    for _ in range(40):
        R = motor.R_winding(T_w)
        T_new = T_amb_C + motor.thermal_resistance(Q_m3s) * I_A ** 2 * R
        if abs(T_new - T_w) < 1e-8:
            break
        T_w = 0.5 * T_w + 0.5 * T_new
    return float(T_w)


def solve_operating_point(V_set: float, flow: FlowPath, geom: BladeGeometry,
                          volute: VoluteGeometry, closures: AeroClosures,
                          Q_design_m3s: float, motor: MotorParams = MOTOR,
                          T_amb_C: float = 23.0, rho: float = RHO0,
                          mu: float = MU0) -> OperatingPoint:
    def residual(N_rpm: float) -> float:
        omega = 2.0 * np.pi * N_rpm / 60.0
        try:
            Q, fan, _ = solve_q(N_rpm, flow, geom, volute, closures, Q_design_m3s, rho, mu)
        except NoOperatingPoint:
            return -1.0
        T_load = fan.T_aero_Nm + motor.friction_torque(omega)
        I = T_load / motor.Kt
        T_w = _winding_temperature(Q, I, motor, T_amb_C)
        R = motor.R_winding(T_w)
        V_req = motor.Ke * omega + R * I + motor.V_brush
        return float(V_req - V_set)

    N_lo, N_hi = 5.0, motor.rpm_limit
    f_lo, f_hi = residual(N_lo), residual(N_hi)
    if not np.isfinite(f_lo) or not np.isfinite(f_hi):
        raise NoOperatingPoint("non-finite voltage residual")
    if f_hi < 0:
        raise NoOperatingPoint("motor cannot reach the load within speed limit")
    if f_lo > 0:
        raise NoOperatingPoint("supply voltage below brush drop/load at minimum speed")
    N = brentq(residual, N_lo, N_hi, xtol=1e-7, rtol=1e-9)
    Q, fan, sys = solve_q(N, flow, geom, volute, closures, Q_design_m3s, rho, mu)
    omega = 2.0 * np.pi * N / 60.0
    T_fric = motor.friction_torque(omega)
    T_load = fan.T_aero_Nm + T_fric
    I = T_load / motor.Kt
    T_w = _winding_temperature(Q, I, motor, T_amb_C)
    R = motor.R_winding(T_w)
    V_motor = motor.Ke * omega + R * I + motor.V_brush
    P_el = V_motor * I
    P_shaft = T_load * omega
    current_limited = False
    power_limited = False
    if I > motor.I_limit or P_el > motor.P_limit:
        # Controller-limited operating point: hold the electrical limit and
        # find the speed where the load torque balances the available torque.
        I_lim = min(motor.I_limit, motor.P_limit / max(V_set, 1e-9))
        current_limited = I > motor.I_limit
        power_limited = P_el > motor.P_limit

        def res_lim(Nl: float) -> float:
            om = 2.0 * np.pi * Nl / 60.0
            try:
                Ql, fanl, _ = solve_q(Nl, flow, geom, volute, closures, Q_design_m3s, rho, mu)
            except NoOperatingPoint:
                return -1.0
            return fanl.T_aero_Nm + motor.friction_torque(om) - motor.Kt * I_lim

        try:
            N = brentq(res_lim, 5.0, motor.rpm_limit, xtol=1e-7, rtol=1e-9)
        except ValueError as exc:
            raise NoOperatingPoint("no speed satisfies current/power limit") from exc
        Q, fan, sys = solve_q(N, flow, geom, volute, closures, Q_design_m3s, rho, mu)
        omega = 2.0 * np.pi * N / 60.0
        T_fric = motor.friction_torque(omega)
        T_load = fan.T_aero_Nm + T_fric
        I = I_lim
        T_w = _winding_temperature(Q, I, motor, T_amb_C)
        R = motor.R_winding(T_w)
        V_motor = motor.Ke * omega + R * I + motor.V_brush
        if V_motor > V_set + 1e-6:
            raise NoOperatingPoint("limited operating point needs more voltage")
        P_el = V_motor * I
        P_shaft = T_load * omega
    eta_motor = P_shaft / max(P_el, 1e-12)
    return OperatingPoint(
        V_set=float(V_set), V_motor=float(V_motor), I_A=float(I),
        P_elec_W=float(P_el), P_shaft_W=float(P_shaft), N_rpm=float(N),
        Q_m3s=float(Q), dp_fan_static_Pa=float(fan.dp_static_Pa),
        dp_fan_total_Pa=float(fan.dp_total_Pa), dp_system_Pa=float(sys.dp_total_Pa),
        T_load_Nm=float(T_load), T_aero_Nm=float(fan.T_aero_Nm),
        T_fric_Nm=float(T_fric), T_winding_C=float(T_w),
        eta_fan=float(fan.eta_fan), eta_motor=float(eta_motor),
        current_limited=bool(current_limited), power_limited=bool(power_limited),
        fan=fan, system=sys, hot_fraction=float(sys.hot_fraction),
    )
