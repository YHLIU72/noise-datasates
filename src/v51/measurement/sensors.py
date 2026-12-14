"""Sensor observation model separating true, commanded and observed inputs."""
from __future__ import annotations

import numpy as np

from ..stochastic.registry import key_rng


def _q(x: float, step: float) -> float:
    return float(np.round(x / step) * step)


def observe_run_inputs(seed: int, run_key: str, op, cond: dict, session_params: dict,
                       registry, rpm_trace_mean: float | None = None,
                       rpm_motor_actual: float | None = None) -> tuple[dict, dict]:
    """Return (observed, truth) dictionaries for one virtual run.

    Observed fields are what a test cell datalogger would report (quantised,
    with session-constant bias and per-run repeatability noise).  Truth fields
    hold the unperturbed internal model values for audit only.
    """
    r = key_rng(seed, "sensor", run_key)
    rpm_true = float(op.N_rpm if rpm_motor_actual is None else rpm_motor_actual)
    rpm_base = float(rpm_trace_mean if rpm_trace_mean is not None else rpm_true)
    rpm_err = registry.draw_normal(r, "sensor.rpm_rel_sigma")
    rpm_obs = _q(max(rpm_base * (1.0 + rpm_err), 1.0), 1.0)

    Q_true = float(op.Q_m3s * 3600.0)
    Q_err = registry.draw_normal(r, "sensor.Q_rel_sigma")
    Q_obs = _q(max(Q_true * (1.0 + float(session_params.get("flow_bias_rel", 0.0)) + Q_err), 0.0), 0.1)

    dP_true = float(op.dp_fan_static_Pa)
    dP_err = registry.draw_normal(r, "sensor.dP_rel_sigma")
    dP_obs = _q(max(dP_true * (1.0 + float(session_params.get("dp_bias_rel", 0.0)) + dP_err)
                    + float(r.normal(0.0, 1.0)), 0.0), 0.1)
    dPt_true = float(op.dp_fan_total_Pa)
    dPt_obs = _q(max(dPt_true * (1.0 + float(session_params.get("dp_bias_rel", 0.0)) + dP_err)
                     + float(r.normal(0.0, 1.0)), 0.0), 0.1)

    I_true = float(op.I_A)
    I_err = registry.draw_normal(r, "sensor.I_rel_sigma")
    I_sigma = float(np.hypot(I_true * abs(I_err), 0.05))
    I_obs = _q(max(I_true + float(r.normal(0.0, I_sigma)), 0.0), 0.001)

    V_true = float(op.V_motor)
    V_obs = _q(max(V_true + registry.draw_normal(r, "sensor.V_sigma_V"), 0.0), 0.001)

    P_true = float(op.P_elec_W)
    P_err = registry.draw_normal(r, "sensor.P_rel_sigma")
    P_obs = _q(max(P_true * (1.0 + P_err), 0.0), 0.01)

    obs = dict(
        V_supply_command_V=round(float(cond["V_set"]), 3),
        V_motor_meas_V=V_obs,
        rpm_meas=rpm_obs,
        Q_meas_m3h=Q_obs,
        dP_fan_total_meas_Pa=dPt_obs,
        dP_fan_static_meas_Pa=dP_obs,
        I_meas_A=I_obs,
        P_elec_W=P_obs,
    )
    truth = dict(
        rpm_true=rpm_true, rpm_trace_mean=rpm_base,
        Q_true_m3h=Q_true, dP_fan_static_true_Pa=dP_true,
        dP_fan_total_true_Pa=dPt_true, I_true_A=I_true,
        V_motor_true_V=V_true, P_elec_true_W=P_true,
    )
    return obs, truth


def observation_differences(obs: dict, truth: dict) -> dict:
    out = {}
    pairs = [
        ("rpm", "rpm_meas", "rpm_true"),
        ("Q_m3h", "Q_meas_m3h", "Q_true_m3h"),
        ("dP_static_Pa", "dP_fan_static_meas_Pa", "dP_fan_static_true_Pa"),
        ("dP_total_Pa", "dP_fan_total_meas_Pa", "dP_fan_total_true_Pa"),
        ("I_A", "I_meas_A", "I_true_A"),
        ("V_motor_V", "V_motor_meas_V", "V_motor_true_V"),
        ("P_elec_W", "P_elec_W", "P_elec_true_W"),
    ]
    for tag, ko, kt in pairs:
        out[f"obs_minus_true_{tag}"] = float(obs[ko]) - float(truth[kt])
    return out
