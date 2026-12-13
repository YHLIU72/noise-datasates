"""Lumped brushed-DC motor helpers.

The coupled operating point is solved in ``aero.system`` because it needs the
fan-system intersection.  This module exposes the reusable electrical/thermal
relations and a small dynamic integrator for diagnostics.
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np
from scipy.integrate import solve_ivp

from ..configs.platform import MotorParams, MOTOR


def winding_temperature(Q_m3s: float, I_A: float, motor: MotorParams = MOTOR,
                        T_amb_C: float = 23.0) -> float:
    T = T_amb_C + 25.0
    for _ in range(50):
        R = motor.R_winding(T)
        T_new = T_amb_C + motor.thermal_resistance(Q_m3s) * I_A ** 2 * R
        if abs(T_new - T) < 1e-9:
            break
        T = 0.5 * T + 0.5 * T_new
    return float(T)


def steady_torque_current(T_load: float, omega: float,
                          motor: MotorParams = MOTOR) -> tuple[float, float]:
    I = (T_load + motor.friction_torque(omega)) / motor.Kt
    return float(I), float(motor.Ke * omega + motor.R_winding(23.0) * I + motor.V_brush)


def dynamic_step(V_func, T_load_func, motor: MotorParams = MOTOR,
                 t_end: float = 1.0, dt: float = 1e-4):
    """Small diagnostic ODE integrator; not used in the dataset by default."""
    def rhs(t, y):
        omega, I = y
        V = float(V_func(t))
        T = float(T_load_func(omega))
        dI = (V - motor.R_winding(23.0) * I - motor.Ke * omega - motor.V_brush) / motor.L_a
        domega = (motor.Kt * I - T - motor.friction_torque(omega)) / motor.J
        return [domega, dI]
    t = np.arange(0.0, t_end + dt, dt)
    sol = solve_ivp(rhs, (0.0, t_end), [0.0, 0.0], t_eval=t, max_step=dt)
    return sol.t, sol.y[0], sol.y[1]
