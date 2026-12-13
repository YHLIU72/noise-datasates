"""One-dimensional meanline fan model and blade-passing work transfer.

The model uses the actual parametric blade geometry and velocity triangles.
A single work-transfer closure eta_w represents the combined effect of slip,
separation and internal losses that reduce the angular-momentum flux relative
to the ideal Euler value.  It is calibrated once on the centre design at the
nominal top operating point and then held fixed for every design and
condition.  Losses are computed from geometry-based correlations and are not
allowed to double count the work-transfer factor.
"""
from __future__ import annotations

from dataclasses import dataclass, asdict
import numpy as np

from ..configs.platform import RHO0
from ..geometry.impeller import BladeGeometry
from ..geometry.volute import VoluteGeometry


@dataclass(frozen=True)
class AeroClosures:
    eta_w0: float = 0.59          # work-transfer closure, calibrated once
    k_inc: float = 0.10
    k_diff: float = 0.20
    k_block: float = 0.60
    k_flow: float = 0.10
    f_blade: float = 0.008
    zeta_volute: float = 0.45
    eta_diffuser: float = 0.90
    zeta_misc: float = 0.030
    disk_coeff: float = 0.050
    system_scale: float = 1.76


@dataclass
class FlowState:
    Q_m3s: float
    N_rpm: float
    omega: float
    U1: float
    U2: float
    c_m1: float
    c_m2: float
    w1: float
    w2: float
    wtheta2: float
    ctheta2_ideal: float
    ctheta2_eff: float
    beta1_flow_deg: float
    incidence_deg: float
    eta_w: float
    dp_total_Pa: float
    dp_static_Pa: float
    dp_inc_Pa: float
    dp_fric_Pa: float
    dp_diff_Pa: float
    dp_volute_Pa: float
    dp_misc_Pa: float
    dp_exit_Pa: float
    q_out_Pa: float
    T_aero_Nm: float
    T_disk_Nm: float
    eta_fan: float
    Q_design_m3s: float

    def as_dict(self) -> dict:
        return asdict(self)


def velocity_state(Q_m3s: float, N_rpm: float, geom: BladeGeometry,
                   volute: VoluteGeometry, closures: AeroClosures,
                   Q_design_m3s: float, rho: float = RHO0) -> FlowState:
    if Q_m3s < 0 or N_rpm < 0:
        raise ValueError("Q and N must be non-negative")
    omega = 2.0 * np.pi * N_rpm / 60.0
    U1 = omega * geom.D1_m / 2.0
    U2 = omega * geom.D2_m / 2.0
    c_m1 = Q_m3s / max(geom.A1_m2, 1e-9)
    c_m2 = Q_m3s / max(geom.A2_m2, 1e-9)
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

    f_inc = 1.0 - closures.k_inc * (abs(incidence) / max(beta1_metal, 1e-3)) ** 1.5
    f_inc = float(np.clip(f_inc, 0.20, 1.0))
    # At shut-off the ideal relative outlet velocity tends to zero; the raw
    # ratio would penalise the work factor without bound.  Clamp the diffusion
    # ratio to a finite recirculation limit (a documented closure).
    diff_ratio = min(w1 / max(w2, 1e-9), 2.0)
    f_diff = 1.0 - closures.k_diff * max(0.0, diff_ratio - 1.15) ** 1.2
    f_diff = float(np.clip(f_diff, 0.50, 1.0))
    f_block = 1.0 - closures.k_block * max(0.0, geom.outlet_blockage - 0.18)
    f_block = float(np.clip(f_block, 0.35, 1.0))
    f_flow = 1.0 - closures.k_flow * (Q_m3s / max(Q_design_m3s, 1e-9) - 1.0) ** 2
    f_flow = float(np.clip(f_flow, 0.35, 1.0))
    eta_w = max(closures.eta_w0 * f_inc * f_diff * f_block * f_flow, 1e-4)
    ctheta2_eff = eta_w * ctheta2_ideal

    # Losses, evaluated from local geometry/velocity.
    dp_inc = 0.5 * rho * w1 ** 2 * 0.60 * float(incidence ** 2)
    Dh_blade = 2.0 * max(geom.passage_min_m, 1e-5) * geom.b2_m / max(geom.passage_min_m + geom.b2_m, 1e-9)
    w_avg = 0.5 * (w1 + w2)
    dp_fric = 4.0 * closures.f_blade * (geom.camber_length_m / max(Dh_blade, 1e-9)) * 0.5 * rho * w_avg ** 2
    dp_diff = 0.5 * rho * max(w1 - w2, 0.0) ** 2 * 0.45
    C_v = Q_m3s / max(volute.A_out_m2, 1e-9)
    dp_volute = closures.zeta_volute * 0.5 * rho * C_v ** 2
    dp_misc = closures.zeta_misc * 0.5 * rho * max(U2, ctheta2_ideal) ** 2
    q_out = 0.5 * rho * (c_m2 ** 2 + ctheta2_ideal ** 2)
    dp_exit = (1.0 - closures.eta_diffuser) * q_out

    dp_total = rho * eta_w * (U2 * ctheta2_ideal - U1 * ctheta1) - (
        dp_inc + dp_fric + dp_diff + dp_volute + dp_misc
    )
    dp_static = dp_total - dp_exit
    T_aero = rho * Q_m3s * (0.5 * geom.D2_m * ctheta2_eff - 0.5 * geom.D1_m * ctheta1)
    T_disk = 0.5 * rho * omega ** 2 * (0.5 * geom.D2_m) ** 5 * closures.disk_coeff
    T_aero += T_disk
    eta_fan = float(Q_m3s * dp_static / max(T_aero * omega, 1e-9))

    return FlowState(
        Q_m3s=float(Q_m3s), N_rpm=float(N_rpm), omega=float(omega),
        U1=float(U1), U2=float(U2), c_m1=float(c_m1), c_m2=float(c_m2),
        w1=float(w1), w2=float(w2), wtheta2=float(wtheta2),
        ctheta2_ideal=float(ctheta2_ideal), ctheta2_eff=float(ctheta2_eff),
        beta1_flow_deg=float(np.rad2deg(beta1_flow)),
        incidence_deg=float(np.rad2deg(incidence)),
        eta_w=float(eta_w),
        dp_total_Pa=float(dp_total), dp_static_Pa=float(dp_static),
        dp_inc_Pa=float(dp_inc), dp_fric_Pa=float(dp_fric),
        dp_diff_Pa=float(dp_diff), dp_volute_Pa=float(dp_volute),
        dp_misc_Pa=float(dp_misc), dp_exit_Pa=float(dp_exit),
        q_out_Pa=float(q_out),
        T_aero_Nm=float(T_aero), T_disk_Nm=float(T_disk),
        eta_fan=float(eta_fan), Q_design_m3s=float(Q_design_m3s),
    )


def fan_state(Q_m3s: float, N_rpm: float, geom: BladeGeometry,
              volute: VoluteGeometry, closures: AeroClosures,
              Q_design_m3s: float, rho: float = RHO0) -> FlowState:
    """Alias used by the system solver; kept explicit for readability."""
    return velocity_state(Q_m3s, N_rpm, geom, volute, closures, Q_design_m3s, rho)
