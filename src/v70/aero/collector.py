"""Conservative circumferential collector momentum model (V6 candidate).

Uses the actual V5.1 volute area law and parameterized blade geometry.  No CFD
or CAD is assumed.  Local blade head excludes the legacy lumped volute loss so
that the circumferential momentum/friction balance is not double-counted.
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np
from scipy.optimize import least_squares

from ..configs import CLOSURES


@dataclass
class CollectorGeometry:
    n_sector: int
    theta: np.ndarray       # N+1 faces
    A: np.ndarray           # N+1 face areas
    ds: np.ndarray          # N sector lengths
    Dh: np.ndarray          # N hydraulic diameters
    r_mid: np.ndarray       # N+1 radii
    width: np.ndarray       # N+1 widths


def make_collector_geometry(volute, n_sector: int = 12) -> CollectorGeometry:
    n = int(n_sector)
    if n < 4:
        raise ValueError("n_sector must be >= 4")
    th = np.linspace(0.0, 2.0 * np.pi, n + 1)
    A = np.interp(th, volute.theta_rad, volute.area_m2)
    width = A / volute.b_v_m
    r = volute.r_inner_m + width / 2.0
    ds = np.hypot(np.diff(r), 0.5 * (r[:-1] + r[1:]) * np.diff(th))
    ww = (width[:-1] + width[1:]) / 2.0
    Dh = 2.0 * ww * volute.b_v_m / (ww + volute.b_v_m)
    return CollectorGeometry(n, th, A, ds, Dh, r, width)


def blade_state_vec(Q, N_rpm: float, geom, volute, closures, Q_design: float,
                    rho: float = 1.2) -> dict:
    """Vectorised V5.1 meanline relations, with legacy volute loss separated.

    Returns arrays for every Q.  ``dp_static_no_volute_Pa`` is the local blade
    head used by the collector compatibility equations; the collector supplies
    circumferential momentum and friction losses instead of V5.1 dp_volute.
    """
    Q = np.asarray(Q, dtype=float)
    scalar = Q.ndim == 0
    Q = np.atleast_1d(Q)
    if np.any(Q < 0) or N_rpm < 0:
        raise ValueError("Q and N must be non-negative")
    omega = 2.0 * np.pi * float(N_rpm) / 60.0
    r1 = 0.5 * geom.D1_m
    r2 = 0.5 * geom.D2_m
    U1 = omega * r1
    U2 = omega * r2
    c_m1 = Q / max(geom.A1_m2, 1e-12)
    c_m2 = Q / max(geom.A2_m2, 1e-12)
    tan_b2 = np.tan(np.deg2rad(geom.beta2_deg))
    if abs(tan_b2) < 1e-4:
        tan_b2 = -1e-4
    wtheta2 = -c_m2 / tan_b2
    ctheta2_ideal = U2 + wtheta2
    ctheta1 = 0.0
    beta1_flow = np.arctan2(c_m1, max(U1, 1e-9))
    beta1_metal = np.deg2rad(geom.beta1_deg)
    incidence = beta1_flow - beta1_metal
    w1 = np.hypot(c_m1, U1)
    w2 = np.hypot(c_m2, wtheta2)

    f_inc = np.clip(1.0 - closures.k_inc * (np.abs(incidence) / max(beta1_metal, 1e-3)) ** 1.5,
                    0.20, 1.0)
    diff_ratio = np.minimum(w1 / np.maximum(w2, 1e-9), 2.0)
    f_diff = np.clip(1.0 - closures.k_diff * np.maximum(0.0, diff_ratio - 1.15) ** 1.2,
                     0.50, 1.0)
    f_block = float(np.clip(1.0 - closures.k_block * max(0.0, geom.outlet_blockage - 0.18),
                            0.35, 1.0))
    f_flow = np.clip(1.0 - closures.k_flow * (Q / max(Q_design, 1e-9) - 1.0) ** 2,
                     0.35, 1.0)
    eta_w = np.maximum(closures.eta_w0 * f_inc * f_diff * f_block * f_flow, 1e-4)
    ctheta2_eff = eta_w * ctheta2_ideal

    dp_inc = 0.5 * rho * w1 ** 2 * 0.60 * incidence ** 2
    Dh_blade = 2.0 * max(geom.passage_min_m, 1e-5) * geom.b2_m / \
        max(geom.passage_min_m + geom.b2_m, 1e-9)
    w_avg = 0.5 * (w1 + w2)
    dp_fric = 4.0 * closures.f_blade * (geom.camber_length_m / max(Dh_blade, 1e-9)) * \
        0.5 * rho * w_avg ** 2
    dp_diff = 0.5 * rho * np.maximum(w1 - w2, 0.0) ** 2 * 0.45
    C_v = Q / max(volute.A_out_m2, 1e-9)
    dp_volute = closures.zeta_volute * 0.5 * rho * C_v ** 2
    dp_misc = closures.zeta_misc * 0.5 * rho * np.maximum(U2, ctheta2_ideal) ** 2
    q_out = 0.5 * rho * (c_m2 ** 2 + ctheta2_ideal ** 2)
    dp_exit = (1.0 - closures.eta_diffuser) * q_out

    dp_total = rho * eta_w * (U2 * ctheta2_ideal - U1 * ctheta1) - (
        dp_inc + dp_fric + dp_diff + dp_volute + dp_misc)
    dp_static = dp_total - dp_exit
    dp_static_no_volute = dp_static + dp_volute
    dp_total_no_volute = dp_total + dp_volute
    T_flux = rho * Q * r2 * ctheta2_eff
    T_disk = np.full_like(Q, 0.5 * rho * omega ** 2 * r2 ** 5 * closures.disk_coeff)
    T_aero = T_flux + T_disk
    out = dict(
        Q_m3s=Q, N_rpm=float(N_rpm), omega=float(omega), U1=float(U1), U2=float(U2),
        c_m1=c_m1, c_m2=c_m2, w1=w1, w2=w2, wtheta2=wtheta2,
        ctheta2_ideal=ctheta2_ideal, ctheta2_eff=ctheta2_eff,
        beta1_flow_deg=np.rad2deg(beta1_flow), incidence_deg=np.rad2deg(incidence),
        eta_w=eta_w, dp_total_Pa=dp_total, dp_static_Pa=dp_static,
        dp_volute_Pa=dp_volute, dp_exit_Pa=dp_exit,
        dp_static_no_volute_Pa=dp_static_no_volute,
        dp_total_no_volute_Pa=dp_total_no_volute,
        T_flux_Nm=T_flux, T_disk_Nm=T_disk, T_aero_Nm=T_aero,
        eta_fan=Q * dp_static_no_volute / np.maximum((T_flux + T_disk) * omega, 1e-12),
    )
    if scalar:
        out = {k: (v[0] if isinstance(v, np.ndarray) and v.shape == (1,) else v)
               for k, v in out.items()}
    return out


def collector_pressure(q, A, ds, Dh, ctheta, rho: float, f_D: float):
    q = np.asarray(q, float)
    A = np.asarray(A, float)
    ds = np.asarray(ds, float)
    Dh = np.asarray(Dh, float)
    if np.any(q <= 0) or len(A) != len(q) + 1 or np.any(A <= 0) or np.any(Dh <= 0):
        raise ValueError("collector geometry/forward flow")
    Q = np.r_[0.0, np.cumsum(q)]
    U = Q / A
    Amid = 0.5 * (A[:-1] + A[1:])
    Umid = 0.5 * (U[:-1] + U[1:])
    dp = rho * (q * np.asarray(ctheta, float) - np.diff(Q * U)) / Amid - \
        f_D * ds / Dh * rho * Umid ** 2 / 2.0
    p = np.r_[0.0, np.cumsum(dp)]
    p -= p[-1]
    return 0.5 * (p[:-1] + p[1:]), U, p


def _solve_collector_core(Q: float, rpm: float, geom, volute, closures,
                          Q_design: float, rho: float, cg: CollectorGeometry,
                          f_D: float, n_sector: int, x0=None, max_nfev: int = 80):
    N = cg.n_sector
    base = blade_state_vec(np.array([Q]), rpm, geom, volute, closures, Q_design, rho)
    p0 = float(base["dp_total_no_volute_Pa"][0])
    scale = max(abs(p0), 10.0)

    def state(x):
        q = Q / N * np.exp(np.clip(x[:N], -12.0, 6.0))
        st = blade_state_vec(q * N, rpm, geom, volute, closures, Q_design, rho)
        p_face, U, p_node = collector_pressure(
            q, cg.A, cg.ds, cg.Dh, st["ctheta2_eff"], rho, f_D)
        return q, st, p_face, U, p_node, st["dp_total_no_volute_Pa"]

    def fun(x):
        q, st, p_face, U, p_node, head = state(x)
        return np.r_[(head - p_face - x[-1] * scale) / scale, (q.sum() / Q - 1.0)]

    if x0 is None:
        x0 = np.r_[np.zeros(N), p0 / scale]
    lb = np.r_[np.full(N, -8.0), -200.0]
    ub = np.r_[np.full(N, 4.0), 200.0]
    fit = least_squares(fun, x0, bounds=(lb, ub), xtol=1e-10, ftol=1e-10,
                        gtol=1e-10, max_nfev=max_nfev)
    res = fun(fit.x)
    if not fit.success or np.max(np.abs(res)) > 2e-5:
        raise ValueError(f"no forward-sector equilibrium (res={np.max(np.abs(res)):.2e})")
    q, st, p_face, U, p_node, head = state(fit.x)
    torque_flux = rho * 0.5 * geom.D2_m * float(np.sum(q * st["ctheta2_eff"]))
    return dict(
        q=q, states=st, p_rel_Pa=p_face, scroll_U=U, scroll_p_Pa=p_node,
        face_sections_Pa=np.asarray(cg.A), head_out_Pa=float(fit.x[-1] * scale),
        mean_head_Pa=float(q @ head / Q), torque_flux_Nm=torque_flux,
        torque_Nm=torque_flux + float(st["T_disk_Nm"][0]),
        residual=float(np.max(np.abs(res))), n_sector=N,
        x_opt=fit.x.copy(),
    )


def solve_collector(Q: float, rpm: float, geom, volute, closures, Q_design: float,
                    rho: float = 1.2, n_sector: int = 12, f_D: float | None = None,
                    cg: CollectorGeometry | None = None, x0=None):
    """Fixed-Q sector equilibrium with forward flow enforced by construction."""
    if Q <= 0 or rpm <= 0 or n_sector < 4:
        raise ValueError("operating point")
    cg = make_collector_geometry(volute, n_sector) if cg is None else cg
    fd = float(CLOSURES.collector_f_D if f_D is None else f_D)
    return _solve_collector_core(Q, rpm, geom, volute, closures, Q_design, rho,
                                 cg, fd, n_sector, x0=x0)


def solve_collector_coupled(q: np.ndarray, rpm: float, geom, volute, closures,
                            Q_design: float, rho: float, cg: CollectorGeometry,
                            f_D: float) -> dict:
    """Collector pressure state for arbitrary positive sector flows q."""
    st = blade_state_vec(q * cg.n_sector, rpm, geom, volute, closures, Q_design, rho)
    p_face, U, p_node = collector_pressure(
        q, cg.A, cg.ds, cg.Dh, st["ctheta2_eff"], rho, f_D)
    head = st["dp_static_no_volute_Pa"]
    torque_flux = rho * 0.5 * geom.D2_m * float(np.sum(q * st["ctheta2_eff"]))
    return dict(states=st, p_rel_Pa=p_face, scroll_U=U, scroll_p_Pa=p_node,
                head_Pa=head, torque_flux_Nm=torque_flux)
