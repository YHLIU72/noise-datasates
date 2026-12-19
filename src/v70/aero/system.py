"""Closed-loop V6 fan / collector / system / brushed-DC motor operating point.

The direct nonlinear solve simultaneously enforces:
  * N sector collector momentum/compatibility equations (forward q_j > 0),
  * total flow continuity Q = sum_j q_j,
  * composite fan static head H = system pressure(Q) (no double-counted volute loss),
  * brushed-DC voltage balance (or current limit when saturated),
with winding temperature converged inside each evaluation and stability checked
after solution.  No per-gear RPM target is prescribed.
"""
from __future__ import annotations

from dataclasses import dataclass
from types import SimpleNamespace
import numpy as np
from scipy.optimize import least_squares

from ...v51.aero.meanline import AeroClosures, fan_state
from ...v51.aero.system import (NoOperatingPoint, OperatingPoint, SystemState,
                                system_pressure, solve_operating_point)
from ...v51.configs.platform import MOTOR, MotorParams
from ..configs import CLOSURES
from .collector import (
    make_collector_geometry, blade_state_vec, collector_pressure,
    solve_collector, solve_collector_coupled,
)


def _winding_temperature(Q_m3s: float, I_A: float, motor: MotorParams,
                         T_amb_C: float):
    T = T_amb_C + 25.0
    converged = False
    err = np.inf
    for _ in range(80):
        R = motor.R_winding(T)
        T_new = T_amb_C + motor.thermal_resistance(Q_m3s) * I_A ** 2 * R
        err = abs(T_new - T)
        if err < 1e-9:
            T = T_new
            converged = True
            break
        T = 0.5 * T + 0.5 * T_new
    R = motor.R_winding(T)
    return float(T), float(R), bool(converged or err < 1e-6), float(err)


def _package_operating_point(V_set, V_motor, I_A, P_elec_W, N_rpm, Q_m3s,
                             H_total_Pa, H_static_Pa, T_flux_Nm, T_disk_Nm,
                             T_fric_Nm, Tw, R, motor, geom, flow, closures,
                             sys_state, collector_info, radial_info,
                             residual_info, stability_info, limited,
                             motor_params, env):
    omega = 2.0 * np.pi * N_rpm / 60.0
    T_aero = T_flux_Nm + T_disk_Nm
    T_load = T_aero + T_fric_Nm
    P_shaft = T_load * omega
    st_mean = collector_info.get("mean_blade_state")
    if st_mean is None:
        st_mean = collector_info["blade_state_mean"]

    def _sc(v):
        return float(np.asarray(v).reshape(-1)[0]) if np.ndim(v) > 0 else float(v)

    fan_ns = SimpleNamespace(
        Q_m3s=float(Q_m3s), N_rpm=float(N_rpm), omega=float(omega),
        U1=_sc(st_mean["U1"]), U2=_sc(st_mean["U2"]),
        c_m1=_sc(st_mean["c_m1"]), c_m2=_sc(st_mean["c_m2"]),
        w1=_sc(st_mean["w1"]), w2=_sc(st_mean["w2"]),
        wtheta2=_sc(st_mean["wtheta2"]),
        ctheta2_ideal=_sc(st_mean["ctheta2_ideal"]),
        ctheta2_eff=_sc(st_mean["ctheta2_eff"]),
        beta1_flow_deg=_sc(st_mean["beta1_flow_deg"]),
        incidence_deg=_sc(st_mean["incidence_deg"]),
        eta_w=_sc(st_mean["eta_w"]),
        dp_total_Pa=float(H_total_Pa), dp_static_Pa=float(H_static_Pa),
        dp_volute_Pa=_sc(st_mean["dp_volute_Pa"]),
        dp_exit_Pa=_sc(st_mean["dp_exit_Pa"]),
        D2_m=float(geom.D2_m), b2_m=float(geom.b2_m), rho=0.0,
    )
    return SimpleNamespace(
        V_set=float(V_set), V_motor=float(V_motor), I_A=float(I_A),
        P_elec_W=float(P_elec_W), P_shaft_W=float(P_shaft),
        N_rpm=float(N_rpm), Q_m3s=float(Q_m3s),
        dp_fan_static_Pa=float(H_static_Pa), dp_fan_total_Pa=float(H_total_Pa),
        dp_system_Pa=float(sys_state.dp_total_Pa),
        T_load_Nm=float(T_load), T_aero_Nm=float(T_aero),
        T_fric_Nm=float(T_fric_Nm), T_winding_C=float(Tw),
        eta_fan=float(Q_m3s * H_total_Pa / max(P_shaft, 1e-12)),
        eta_motor=float(P_shaft / max(P_elec_W, 1e-12)),
        current_limited=bool(limited == "current"),
        power_limited=bool(limited == "power"),
        fan=fan_ns, system=sys_state, hot_fraction=float(sys_state.hot_fraction),
        collector=collector_info, radial=radial_info,
        residual_info=residual_info, stability=stability_info,
        motor_R_ohm=float(R), T_amb_C=float(env.get("T_amb_C", 23.0)),
        model_version="V7.0",
        head_reference="total_to_total_no_volute_impeller_vs_collector_static_redistribution",
    )


def _solve_operating_point_sector_v6(V_set: float, flow, geom, volute,
                             closures: AeroClosures = AeroClosures(),
                             Q_design_m3s: float = 0.1528,
                             motor: MotorParams = MOTOR,
                             T_amb_C: float = 23.0, rho: float = 1.2,
                             mu: float = 1.81e-5, n_sector: int = 12,
                             f_D: float | None = None,
                             env: dict | None = None,
                             use_collector_feedback: bool = True,
                             check_stability: bool = True,
                             max_nfev: int = 160,
                             return_starts_used: bool = False):
    """Solve the coupled closed-loop V6 operating point.

    The composite impeller head is the local total-to-total pressure rise with
    the legacy lumped volute loss removed.  The circumferential collector
    momentum/friction equation supplies the local static pressure
    redistribution and therefore replaces dp_volute (no double counting).  The
    common head is matched to the system total-pressure-loss curve; reported
    fan static pressure subtracts the outlet-mouth dynamic pressure.
    """
    env = dict(env or {}, T_amb_C=T_amb_C, rho=rho, mu=mu)
    if not use_collector_feedback:
        op = solve_operating_point(V_set, flow, geom, volute, closures,
                                   Q_design_m3s, motor, T_amb_C=T_amb_C,
                                   rho=rho, mu=mu)
        cg = make_collector_geometry(volute, n_sector)
        fd = float(CLOSURES.collector_f_D if f_D is None else f_D)
        try:
            col = solve_collector(op.Q_m3s, op.N_rpm, geom, volute, closures,
                                  Q_design_m3s, rho, n_sector, fd, cg)
        except Exception:
            col = None
        op.collector = col
        op.radial = None
        op.residual_info = dict(
            max_residual=float(abs(op.dp_fan_static_Pa - op.dp_system_Pa)),
            collector_residual=(col["residual"] if col else None),
            mass_residual=0.0, thermal_residual=0.0, voltage_residual=0.0,
            power_balance_rel=0.0, thermal_converged=True,
            mode="v51_meanline_baseline")
        op.stability = dict(fan_system_slope_Pa_per_m3s=None,
                            fan_system_slope_ok=True,
                            motor_slope_dT_domega_Nm_s=None,
                            motor_slope_margin_Nm_s=None,
                            motor_slope_ok=True, thermal_converged=True,
                            checked=False)
        op.motor_R_ohm = float(motor.R_winding(op.T_winding_C))
        op.model_version = "V7.0-collector-baseline"
        op.head_reference = "v51_meanline_static_with_volute_loss"
        return op

    cg = make_collector_geometry(volute, n_sector)
    fd = float(CLOSURES.collector_f_D if f_D is None else f_D)
    N = int(n_sector)
    q_scale = Q_design_m3s / N
    N_scale = 1000.0
    H_scale = 100.0
    r2 = 0.5 * geom.D2_m
    lb = np.r_[np.full(N, -12.0), 0.05, -20.0]
    ub = np.r_[np.full(N, 3.0), motor.rpm_limit / N_scale, 400.0]

    def evaluate(x, limit_mode=None, I_limit=None):
        q = q_scale * np.exp(np.clip(x[:N], -16.0, 5.0))
        N_rpm = float(np.clip(x[N] * N_scale, 1.0, motor.rpm_limit * 1.2))
        H = float(x[N + 1] * H_scale)
        st = blade_state_vec(q * N, N_rpm, geom, volute, closures,
                             Q_design_m3s, rho)
        p_face, U, p_node = collector_pressure(
            q, cg.A, cg.ds, cg.Dh, st["ctheta2_eff"], rho, fd)
        head = st["dp_total_no_volute_Pa"]
        Qtot = float(np.sum(q))
        sys = system_pressure(Qtot, flow, closures, rho, mu)
        omega = 2.0 * np.pi * N_rpm / 60.0
        T_flux = rho * r2 * float(np.sum(q * st["ctheta2_eff"]))
        T_disk = float(st["T_disk_Nm"][0])
        T_fric = float(motor.friction_torque(omega))
        T_load = T_flux + T_disk + T_fric
        I = T_load / motor.Kt
        Tw, R, conv, Tw_err = _winding_temperature(Qtot, I, motor, T_amb_C)
        V_req = motor.Ke * omega + R * I + motor.V_brush
        P_el = V_req * I
        compat = (head - p_face - H) / H_scale
        sysbal = (H - sys.dp_total_Pa) / H_scale
        if limit_mode is None:
            motor_res = (V_req - V_set) / max(V_set, 1.0)
        elif limit_mode == "current":
            motor_res = (I - I_limit) / max(I_limit, 1e-9)
        else:
            raise ValueError(limit_mode)
        res = np.r_[compat, sysbal, motor_res]
        return dict(q=q, st=st, p_face=p_face, U=U, p_node=p_node, head=head,
                    Qtot=Qtot, sys=sys, N_rpm=N_rpm, omega=omega, H=H,
                    T_flux=T_flux, T_disk=T_disk, T_fric=T_fric, T_load=T_load,
                    I=I, Tw=Tw, R=R, conv=conv, Tw_err=Tw_err, V_req=V_req,
                    P_el=P_el, res=res)

    def fun(x, limit_mode=None, I_limit=None):
        return evaluate(x, limit_mode, I_limit)["res"]

    vv = max(float(V_set) - motor.V_brush, 0.5)
    N0_rpm = float(np.clip(vv / max(motor.Ke, 1e-6) * 0.72 * 60.0 / (2.0 * np.pi),
                           250.0, 0.95 * motor.rpm_limit))
    Q0 = Q_design_m3s * float(np.clip((V_set / 13.5) ** 1.35, 0.15, 1.15))
    H0 = system_pressure(Q0, flow, closures, rho, mu).dp_total_Pa

    def make_starts():
        starts = []
        u0 = float(np.log(max(Q0, 1e-8) / max(Q_design_m3s, 1e-9)))

        def add(xq, nfac=1.0, hfac=1.0):
            xq = np.asarray(xq, float)
            xq = xq - xq.mean() + u0
            xn = np.clip(N0_rpm * nfac / N_scale, lb[N] + 1e-4, ub[N] - 1e-4)
            xh = np.clip(max(H0 * hfac, 10.0) / H_scale,
                         lb[N + 1] + 1e-4, ub[N + 1] - 1e-4)
            starts.append(np.clip(np.r_[xq, xn, xh], lb + 1e-6, ub - 1e-6))

        add(np.zeros(N))
        # deterministic stall-cell seeds (near-tongue sector first)
        positions = []
        for k in (0, N // 4, N // 2, (3 * N) // 4, N - 1):
            if k not in positions:
                positions.append(k)
        for amp in (1.2, 2.0, 2.6):
            for k in positions:
                x = np.zeros(N)
                x[k] = amp
                add(x)
        for k in (0, N // 3, (2 * N) // 3):
            x = np.zeros(N)
            x[k] += 1.3
            x[(k + 2) % N] += 0.8
            add(x)
        add(np.linspace(-0.9, 0.9, N))
        return starts

    starts = make_starts()

    def run_starts(xseeds, limit_mode=None, I_limit=None, max_starts=None):
        best = (1e9, None)
        for xi in xseeds[:max_starts]:
            try:
                fit = least_squares(
                    fun, xi, bounds=(lb, ub), args=(limit_mode, I_limit),
                    method="trf", xtol=1e-10, ftol=1e-10, gtol=1e-10,
                    max_nfev=max_nfev)
                rmax = float(np.max(np.abs(fun(fit.x, limit_mode, I_limit))))
            except Exception:
                continue
            if rmax < best[0]:
                best = (rmax, fit.x.copy())
            if rmax < 1e-7:
                break
        return best

    try:
        rmax, xopt = run_starts(starts)
    except Exception as exc:
        raise NoOperatingPoint(f"v6 closed-loop solve failed: {exc}") from exc
    if xopt is None or rmax > 2e-5:
        raise NoOperatingPoint(f"no V6 forward-flow equilibrium (res={rmax:.2e})")

    state = evaluate(xopt)
    limited_mode = None
    I_limit = None
    if state["I"] > motor.I_limit + 1e-7 or state["P_el"] > motor.P_limit + 1e-7:
        i_lim = min(motor.I_limit, motor.P_limit / max(float(V_set), 1e-9))
        limited_mode = "current" if state["I"] > motor.I_limit else "power"
        I_limit = i_lim
        lim_seeds = [xopt]
        for xi in make_starts():
            lim_seeds.append(xi)
        lim_seeds = lim_seeds[:min(len(lim_seeds), 12)]
        rmaxl, xoptl = run_starts(lim_seeds, "current", i_lim)
        if xoptl is None or rmaxl > 2e-5:
            raise NoOperatingPoint(f"limited equilibrium failed (res={rmaxl:.2e})")
        stl = evaluate(xoptl, "current", i_lim)
        if stl["V_req"] > V_set + 1e-3:
            raise NoOperatingPoint("limited operating point requires more than supply voltage")
        xopt, state, rmax = xoptl, stl, rmaxl

    q = state["q"]
    Qtot = state["Qtot"]
    N_rpm = state["N_rpm"]
    H_total = state["H"]
    sys_state = state["sys"]
    mass_res = float(abs(Qtot - sys_state.Q_m3s) / max(Qtot, 1e-12))
    st_mean = blade_state_vec(np.array([Qtot]), N_rpm, geom, volute, closures,
                              Q_design_m3s, rho)

    # Fixed-Q collector consistency / fan-system slope stability.
    slope = None
    slope_ok = True
    collector_fixed_checked = False
    if check_stability:
        try:
            Qlo, Qhi = 0.995 * Qtot, 1.005 * Qtot
            p0 = float(np.asarray(st_mean["dp_total_no_volute_Pa"]).reshape(-1)[0])
            p_scale = max(abs(p0), 10.0)
            x0_lo = np.r_[np.log(q * N / Qlo), H_total / p_scale]
            x0_hi = np.r_[np.log(q * N / Qhi), H_total / p_scale]
            c_lo = solve_collector(Qlo, N_rpm, geom, volute, closures,
                                   Q_design_m3s, rho, N, fd, cg, x0=x0_lo)
            c_hi = solve_collector(Qhi, N_rpm, geom, volute, closures,
                                   Q_design_m3s, rho, N, fd, cg, x0=x0_hi)
            s_lo = system_pressure(Qlo, flow, closures, rho, mu).dp_total_Pa
            s_hi = system_pressure(Qhi, flow, closures, rho, mu).dp_total_Pa
            slope = float(((c_hi["head_out_Pa"] - s_hi) -
                           (c_lo["head_out_Pa"] - s_lo)) / (Qhi - Qlo))
            slope_ok = bool(slope < 0.0)
            collector_fixed_checked = True
        except Exception:
            slope_ok = False

    qmean = float(np.mean(q))
    nonuniform_cv = float(np.std(q) / max(qmean, 1e-12))
    q_ratio = float(np.max(q) / max(np.min(q), 1e-12))
    col_info = dict(
        q=q, p_rel_Pa=state["p_face"], scroll_U=state["U"],
        scroll_p_Pa=state["p_node"], face_sections_Pa=cg.A,
        head_total_out_Pa=H_total,
        mean_head_total_Pa=float(np.sum(q * state["head"]) / Qtot),
        torque_flux_Nm=float(state["T_flux"]),
        torque_Nm=float(state["T_flux"] + state["T_disk"]),
        residual=float(np.max(np.abs(state["res"][:N]))),
        n_sector=N, nonuniformity_cv=nonuniform_cv,
        q_max_over_min=q_ratio,
        stall_cell_flag=bool(nonuniform_cv > 0.45),
        fixed_Q_check_used=collector_fixed_checked,
        mean_blade_state=st_mean,
    )

    eps = 1e-4
    N_hi, N_lo = N_rpm * (1 + eps), N_rpm * (1 - eps)
    st_hi = blade_state_vec(q * N, N_hi, geom, volute, closures, Q_design_m3s, rho)
    st_lo = blade_state_vec(q * N, N_lo, geom, volute, closures, Q_design_m3s, rho)
    T_hi = rho * r2 * float(np.sum(q * st_hi["ctheta2_eff"])) +         float(st_hi["T_disk_Nm"][0]) + float(motor.friction_torque(2 * np.pi * N_hi / 60))
    T_lo = rho * r2 * float(np.sum(q * st_lo["ctheta2_eff"])) +         float(st_lo["T_disk_Nm"][0]) + float(motor.friction_torque(2 * np.pi * N_lo / 60))
    dT_domega = (T_hi - T_lo) / (2 * np.pi * (N_hi - N_lo) / 60)
    voltage_margin = float(motor.Kt * motor.Ke / max(state["R"], 1e-9) + dT_domega)
    if limited_mode is None:
        motor_slope_margin = voltage_margin
        motor_slope_ok = bool(voltage_margin > 0.0)
    else:
        motor_slope_margin = float(dT_domega)
        motor_slope_ok = bool(dT_domega > 0.0)
    if check_stability and (not slope_ok or not motor_slope_ok or not state["conv"]):
        raise NoOperatingPoint(
            f"unstable V6 operating point (fan_slope_ok={slope_ok}, "
            f"motor_slope_ok={motor_slope_ok}, margin={motor_slope_margin:.3g}, "
            f"thermal_conv={state['conv']})")

    P_loss_expected = state["I"] ** 2 * state["R"] + state["I"] * motor.V_brush
    P_loss_actual = state["V_req"] * state["I"] - state["T_load"] * state["omega"]
    power_balance_rel = float(abs(P_loss_actual - P_loss_expected) /
                              max(abs(state["P_el"]), 1e-12))
    V_motor = state["V_req"]
    P_el = V_motor * state["I"]
    H_static = float(H_total - 0.5 * rho * (Qtot / max(flow.outlet_mouth_area_m2, 1e-12)) ** 2)
    residual_info = dict(
        max_residual=rmax, collector_residual=col_info["residual"],
        system_balance_residual=float(abs((H_total - sys_state.dp_total_Pa) / H_scale)),
        mass_residual=mass_res, thermal_residual=float(state["Tw_err"]),
        thermal_converged=bool(state["conv"]),
        voltage_residual=float(abs(V_motor - V_set) / max(V_set, 1.0))
        if limited_mode is None else float(abs(state["I"] - I_limit) / max(I_limit, 1e-9)),
        power_balance_rel=power_balance_rel,
        mode=("unlimited" if limited_mode is None else limited_mode + "_limit"),
    )
    stability_info = dict(
        fan_system_slope_Pa_per_m3s=slope, fan_system_slope_ok=bool(slope_ok),
        fixed_q_branch_verified=collector_fixed_checked,
        motor_slope_dT_domega_Nm_s=float(dT_domega),
        motor_slope_voltage_margin_Nm_s=voltage_margin,
        motor_slope_margin_Nm_s=float(motor_slope_margin),
        motor_slope_ok=bool(motor_slope_ok),
        thermal_converged=bool(state["conv"]),
        checked=bool(check_stability),
    )
    op = _package_operating_point(
        V_set, V_motor, state["I"], P_el, N_rpm, Qtot, H_total, H_static,
        state["T_flux"], state["T_disk"], state["T_fric"], state["Tw"],
        state["R"], motor, geom, flow, closures, sys_state, col_info, None,
        residual_info, stability_info, limited_mode, motor, env)
    if return_starts_used:
        op.starts_used = 1
    return op


def _solve_meanflow_v6(V_set: float, flow, geom, volute, closures: AeroClosures,
                       Q_design_m3s: float, motor: MotorParams, T_amb_C: float,
                       rho: float, mu: float, n_sector: int, f_D: float,
                       env: dict, check_stability: bool):
    """Uniform mean-flow composite fallback when sector equilibrium is at a fold.

    Uses the same total-to-total impeller head and circumferentially averaged
    collector static pressure shift, but does not resolve sector redistribution.
    Caller must mark the record as mean_flow_fallback / nonuniformity_unresolved.
    """
    cg = make_collector_geometry(volute, n_sector)
    N = int(n_sector)
    r2 = 0.5 * geom.D2_m

    def eval_x(x, limit_mode=None, I_limit=None):
        Q = float(np.exp(np.clip(x[0], -12.0, 1.0)))
        N_rpm = float(np.clip(x[1] * 1000.0, 10.0, motor.rpm_limit * 1.2))
        q = np.full(N, Q / N)
        st = blade_state_vec(np.array([Q]), N_rpm, geom, volute, closures,
                             Q_design_m3s, rho)
        ct = float(np.asarray(st["ctheta2_eff"]).reshape(-1)[0])
        p_face, U, p_node = collector_pressure(q, cg.A, cg.ds, cg.Dh,
                                               np.full(N, ct), rho, f_D)
        head_single = float(np.asarray(st["dp_total_no_volute_Pa"]).reshape(-1)[0])
        H = float(head_single - float(np.mean(p_face)))
        sys = system_pressure(Q, flow, closures, rho, mu)
        omega = 2.0 * np.pi * N_rpm / 60.0
        T_fric = float(motor.friction_torque(omega))
        T_flux = rho * r2 * Q * ct
        T_disk = float(np.asarray(st["T_disk_Nm"]).reshape(-1)[0])
        T_load = T_flux + T_disk + T_fric
        I = T_load / motor.Kt
        Tw, R, conv, Tw_err = _winding_temperature(Q, I, motor, T_amb_C)
        V_req = motor.Ke * omega + R * I + motor.V_brush
        P_el = V_req * I
        sys_res = (H - sys.dp_total_Pa) / 100.0
        if limit_mode is None:
            motor_res = (V_req - V_set) / max(V_set, 1.0)
        else:
            motor_res = (I - I_limit) / max(I_limit, 1e-9)
        res = np.r_[sys_res, motor_res]
        return dict(Q=Q, q=q, st=st, ct=ct, p_face=p_face, U=U, p_node=p_node,
                    H=H, head_single=head_single, sys=sys, N_rpm=N_rpm,
                    omega=omega, T_flux=T_flux, T_disk=T_disk, T_fric=T_fric,
                    T_load=T_load, I=I, Tw=Tw, R=R, conv=conv, Tw_err=Tw_err,
                    V_req=V_req, P_el=P_el, res=res)

    vv = max(float(V_set) - motor.V_brush, 0.5)
    N0_rpm = float(np.clip(vv / max(motor.Ke, 1e-6) * 0.72 * 60.0 / (2.0 * np.pi),
                           250.0, 0.95 * motor.rpm_limit))
    Q0 = Q_design_m3s * float(np.clip((V_set / 13.5) ** 1.35, 0.15, 1.15))
    lb = np.array([np.log(1e-5), 0.05])
    ub = np.array([np.log(2.0), motor.rpm_limit / 1000.0])

    def fit(lim=None, Ilim=None, xinit=None):
        x0 = np.array([np.log(max(Q0, 1e-5)), np.clip(N0_rpm / 1000.0, 0.051, motor.rpm_limit / 1000.0 - 1e-4)])             if xinit is None else np.clip(xinit, lb + 1e-6, ub - 1e-6)
        f = least_squares(lambda x: eval_x(x, lim, Ilim)["res"], x0,
                          bounds=(lb, ub), max_nfev=200, xtol=1e-11,
                          ftol=1e-11, gtol=1e-11)
        r = float(np.max(np.abs(eval_x(f.x, lim, Ilim)["res"])))
        return r, f.x.copy()

    rmax, xopt = fit()
    if rmax > 2e-5:
        rmax, xopt = fit(xinit=np.array([np.log(max(Q0 * 0.7, 1e-5)), N0_rpm / 1000.0]))
    if rmax > 2e-5:
        raise NoOperatingPoint(f"mean-flow fallback failed (res={rmax:.2e})")
    st = eval_x(xopt)
    limited_mode = None
    I_limit = None
    if st["I"] > motor.I_limit + 1e-7 or st["P_el"] > motor.P_limit + 1e-7:
        i_lim = min(motor.I_limit, motor.P_limit / max(float(V_set), 1e-9))
        limited_mode = "current" if st["I"] > motor.I_limit else "power"
        I_limit = i_lim
        rmaxl, xoptl = fit("current", i_lim, xopt)
        if rmaxl > 2e-5:
            raise NoOperatingPoint(f"mean-flow limited fallback failed (res={rmaxl:.2e})")
        stl = eval_x(xoptl, "current", i_lim)
        if stl["V_req"] > V_set + 1e-3:
            raise NoOperatingPoint("mean-flow limited fallback needs more voltage")
        xopt, st, rmax = xoptl, stl, rmaxl

    Q = st["Q"]; N_rpm = st["N_rpm"]; H_total = st["H"]
    sys_state = st["sys"]

    def Hsys_at(Qx, Nx):
        st0 = blade_state_vec(np.array([Qx]), Nx, geom, volute, closures,
                              Q_design_m3s, rho)
        ct0 = float(np.asarray(st0["ctheta2_eff"]).reshape(-1)[0])
        pf, _, _ = collector_pressure(np.full(N, Qx / N), cg.A, cg.ds, cg.Dh,
                                      np.full(N, ct0), rho, f_D)
        return float(np.asarray(st0["dp_total_no_volute_Pa"]).reshape(-1)[0] - np.mean(pf))

    slope = None; slope_ok = True
    if check_stability:
        dx = 1e-3
        slope = float(((Hsys_at(Q * (1 + dx), N_rpm) -
                        system_pressure(Q * (1 + dx), flow, closures, rho, mu).dp_total_Pa) -
                       (Hsys_at(Q * (1 - dx), N_rpm) -
                        system_pressure(Q * (1 - dx), flow, closures, rho, mu).dp_total_Pa)) /
                      (2.0 * Q * dx))
        slope_ok = bool(slope < 0.0)

    # motor slope with mean flow held fixed
    eps = 1e-4
    N_hi, N_lo = N_rpm * (1 + eps), N_rpm * (1 - eps)
    sth = blade_state_vec(np.array([Q]), N_hi, geom, volute, closures, Q_design_m3s, rho)
    stl2 = blade_state_vec(np.array([Q]), N_lo, geom, volute, closures, Q_design_m3s, rho)
    def T_load_at(stx, nval):
        return (rho * r2 * Q * float(np.asarray(stx["ctheta2_eff"]).reshape(-1)[0]) +
                float(np.asarray(stx["T_disk_Nm"]).reshape(-1)[0]) +
                float(motor.friction_torque(2 * np.pi * nval / 60)))
    dT_domega = (T_load_at(sth, N_hi) - T_load_at(stl2, N_lo)) /         (2 * np.pi * (N_hi - N_lo) / 60)
    voltage_margin = float(motor.Kt * motor.Ke / max(st["R"], 1e-9) + dT_domega)
    if limited_mode is None:
        motor_margin = voltage_margin; motor_ok = bool(voltage_margin > 0.0)
    else:
        motor_margin = float(dT_domega); motor_ok = bool(dT_domega > 0.0)
    if check_stability and (not slope_ok or not motor_ok or not st["conv"]):
        raise NoOperatingPoint("mean-flow fallback unstable")

    st_mean = blade_state_vec(np.array([Q]), N_rpm, geom, volute, closures,
                              Q_design_m3s, rho)
    col_info = dict(
        q=st["q"], p_rel_Pa=st["p_face"], scroll_U=st["U"],
        scroll_p_Pa=st["p_node"], face_sections_Pa=cg.A,
        head_total_out_Pa=H_total,
        mean_head_total_Pa=float(st["head_single"]),
        torque_flux_Nm=float(st["T_flux"]),
        torque_Nm=float(st["T_flux"] + st["T_disk"]),
        residual=float(abs(st["res"][0])), n_sector=N,
        nonuniformity_cv=0.0, q_max_over_min=1.0, stall_cell_flag=False,
        fixed_Q_check_used=False, mean_blade_state=st_mean,
        collector_status="mean_flow_fallback_nonuniformity_unresolved",
        fallback_reason="sector equilibrium/stability not available at this point")
    H_static = float(H_total - 0.5 * rho * (Q / max(flow.outlet_mouth_area_m2, 1e-12)) ** 2)
    P_loss_expected = st["I"] ** 2 * st["R"] + st["I"] * motor.V_brush
    P_loss_actual = st["V_req"] * st["I"] - st["T_load"] * st["omega"]
    residual_info = dict(
        max_residual=rmax, collector_residual=float(abs(st["res"][0])),
        system_balance_residual=float(abs((H_total - sys_state.dp_total_Pa) / 100.0)),
        mass_residual=0.0, thermal_residual=float(st["Tw_err"]),
        thermal_converged=bool(st["conv"]),
        voltage_residual=float(abs(st["V_req"] - V_set) / max(V_set, 1.0))
        if limited_mode is None else float(abs(st["I"] - I_limit) / max(I_limit, 1e-9)),
        power_balance_rel=float(abs(P_loss_actual - P_loss_expected) / max(abs(st["P_el"]), 1e-12)),
        mode=("unlimited" if limited_mode is None else limited_mode + "_limit")
        + "_mean_flow_fallback")
    stability_info = dict(
        fan_system_slope_Pa_per_m3s=slope, fan_system_slope_ok=bool(slope_ok),
        fixed_q_branch_verified=False,
        motor_slope_dT_domega_Nm_s=float(dT_domega),
        motor_slope_voltage_margin_Nm_s=voltage_margin,
        motor_slope_margin_Nm_s=float(motor_margin), motor_slope_ok=bool(motor_ok),
        thermal_converged=bool(st["conv"]), checked=bool(check_stability))
    return _package_operating_point(
        V_set, st["V_req"], st["I"], st["V_req"] * st["I"], N_rpm, Q,
        H_total, H_static, st["T_flux"], st["T_disk"], st["T_fric"], st["Tw"],
        st["R"], motor, geom, flow, closures, sys_state, col_info, None,
        residual_info, stability_info, limited_mode, motor, env)


def solve_operating_point_v6(V_set: float, flow, geom, volute,
                             closures: AeroClosures = AeroClosures(),
                             Q_design_m3s: float = 0.1528,
                             motor: MotorParams = MOTOR,
                             T_amb_C: float = 23.0, rho: float = 1.2,
                             mu: float = 1.81e-5, n_sector: int = 12,
                             f_D: float | None = None,
                             env: dict | None = None,
                             use_collector_feedback: bool = True,
                             check_stability: bool = True,
                             max_nfev: int = 160,
                             allow_meanflow_fallback: bool = True,
                             force_meanflow: bool = False):
    """Solve V6 operating point with explicit mean-flow fallback when needed."""
    env2 = dict(env or {}, T_amb_C=T_amb_C, rho=rho, mu=mu)
    if not use_collector_feedback:
        return _solve_operating_point_sector_v6(
            V_set, flow, geom, volute, closures, Q_design_m3s, motor,
            T_amb_C, rho, mu, n_sector, f_D, env2, use_collector_feedback=False,
            check_stability=check_stability, max_nfev=max_nfev)
    fd = float(CLOSURES.collector_f_D if f_D is None else f_D)
    if force_meanflow:
        op = _solve_meanflow_v6(V_set, flow, geom, volute, closures,
                                Q_design_m3s, motor, T_amb_C, rho, mu,
                                n_sector, fd, env2, check_stability)
        op.collector_mode_overall = "mean_flow_fallback"
        op.fallback_reason = "forced_mean_flow_mode"
        return op
    try:
        op = _solve_operating_point_sector_v6(
            V_set, flow, geom, volute, closures, Q_design_m3s, motor,
            T_amb_C, rho, mu, n_sector, f_D, env2,
            use_collector_feedback=True, check_stability=check_stability,
            max_nfev=max_nfev)
        op.collector_mode_overall = "sector_equilibrium"
        op.fallback_reason = None
        return op
    except NoOperatingPoint as exc:
        if not allow_meanflow_fallback:
            raise
        op = _solve_meanflow_v6(V_set, flow, geom, volute, closures,
                                Q_design_m3s, motor, T_amb_C, rho, mu,
                                n_sector, fd, env2, check_stability)
        op.collector_mode_overall = "mean_flow_fallback"
        op.fallback_reason = str(exc)[:240]
        return op
