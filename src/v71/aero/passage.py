"""Radial strip passage model and integral attached boundary layer."""
from __future__ import annotations

import numpy as np

from ..kernel import parallel_strips, attached_boundary_layer


def strip_loss_from_endwalls(b: float, delta_endwall: float, n: int = 6,
                             Cwall: float = 1.0) -> np.ndarray:
    if b <= 0 or delta_endwall <= 0 or Cwall < 0:
        raise ValueError("endwall closure")
    z = (np.arange(n) + 0.5) * b / n
    return 1.0 + Cwall * (np.exp(-z / delta_endwall) + np.exp(-(b - z) / delta_endwall))


REGIME_CODES = {
    "turbulent_zpg": 0,
    "turbulent_apg_attached": 1,
    "transitional": 2,
    "laminar_attached": 3,
    "separated_unresolved": 4,
}
REGIME_NAMES = {v: k for k, v in REGIME_CODES.items()}


def classify_bl_regime(Re_x, Re_theta, beta_end, closures) -> np.ndarray:
    """Explicit boundary-layer regime routing for V7 source applicability.

    Scenario thresholds (declared, not calibrated):
      * beta_end >= bl_regime_beta_separation  -> separated_unresolved
      * Re_theta >= Re_theta_transition and |beta| < beta_apg_min -> turbulent_zpg
      * Re_theta >= Re_theta_transition and beta >= beta_apg_min -> turbulent_apg_attached
      * Re_theta < 200 and beta < beta_apg_min -> laminar_attached
      * otherwise -> transitional
    Arrays broadcast.  Returns an integer code array using REGIME_CODES.
    Goody's zero-pressure-gradient turbulent calibration is only routed for
    turbulent_zpg; all other states are explicitly flagged and use scenario
    proxies or are unresolved.
    """
    Rex, Reth, beta = np.broadcast_arrays(
        np.asarray(Re_x, float), np.asarray(Re_theta, float),
        np.asarray(beta_end, float))
    out = np.full(Rex.shape, REGIME_CODES["transitional"], dtype=np.int8)
    re_thr = float(getattr(closures, "bl_regime_Re_theta_transition", 500.0))
    b_apg = float(getattr(closures, "bl_regime_beta_apg_min", 0.5))
    b_sep = float(getattr(closures, "bl_regime_beta_separation", 3.0))
    out[(Reth < re_thr)] = REGIME_CODES["transitional"]
    out[(Reth < re_thr) & (Reth < 200.0) & (beta < b_apg)] = REGIME_CODES["laminar_attached"]
    out[(Reth >= re_thr) & (np.abs(beta) < b_apg)] = REGIME_CODES["turbulent_zpg"]
    out[(Reth >= re_thr) & (beta >= b_apg) & (beta < b_sep)] = REGIME_CODES["turbulent_apg_attached"]
    out[(beta >= b_sep)] = REGIME_CODES["separated_unresolved"]
    return out


def radial_profiles(geom, rpm: float, Q_equivalent: float, rho: float, mu: float,
                    n_strip: int = 6, delta_endwall: float | None = None,
                    Cwall: float = 1.0) -> dict:
    """Radial/axial strips from the actual parametric blade geometry.

    Returns local area, velocities, end-wall loss factors and attached-BL
    candidates.  Strips are parallel and satisfy sum_j Q_j = Q.  Boundary-layer
    flags are screening indicators, not a separated-flow solver.
    """
    if Q_equivalent <= 0 or rpm <= 0 or n_strip < 2:
        raise ValueError("passage operating point")
    r = np.asarray(geom.camber_r, float)
    th = np.asarray(geom.camber_theta, float)
    x = np.asarray(geom.camber_x, float)
    y = np.asarray(geom.camber_y, float)
    thickness = np.asarray(geom.thickness_m, float)
    if not (len(r) == len(th) == len(x) == len(y) == len(thickness)):
        raise ValueError("camber/thickness dimensions")
    ds_xy = np.hypot(np.diff(x), np.diff(y))
    s = np.r_[0.0, np.cumsum(ds_xy)]
    if np.any(np.diff(s) <= 0):
        raise ValueError("non-monotone blade arc")
    drds = np.gradient(r, s)
    dtds = np.gradient(th, s)
    cosb = -r * dtds
    b_angle = np.arctan2(drds, cosb)
    sinb = np.sin(b_angle)
    if np.any(sinb <= 1e-5):
        raise ValueError("blade angle outside passage closure")
    pitch = 2.0 * np.pi * r / int(geom.Z)
    blockage = thickness / (pitch * np.abs(sinb))
    if np.any(blockage >= 1.0):
        raise ValueError("local throat blocked")
    area = 2.0 * np.pi * r * float(geom.b2_m) * (1.0 - blockage)
    if np.any(area <= 0):
        raise ValueError("nonpositive radial flow area")
    nu = mu / rho
    if delta_endwall is None:
        omega = 2.0 * np.pi * rpm / 60.0
        Utip = omega * 0.5 * float(geom.D2_m)
        Re_chord = max(Utip * float(geom.chord_m) / nu, 1e3)
        delta_endwall = 0.37 * float(geom.chord_m) * Re_chord ** (-0.2)
    K = strip_loss_from_endwalls(float(geom.b2_m), float(delta_endwall),
                                 n_strip, Cwall)
    u_strip, dp_strip = parallel_strips(
        Q_equivalent, np.full(n_strip, area[-1] / n_strip), K, rho)
    frac = 1.0 / np.sqrt(K)
    frac /= frac.sum()
    # area[r] is total annulus open area; each strip occupies 1/n_strip.
    q_strip = Q_equivalent * frac
    cm = q_strip[None, :] / (area[:, None] / n_strip)
    wtheta = -cm / np.tan(b_angle)[:, None]
    Urel = np.hypot(cm, wtheta)
    omega = 2.0 * np.pi * rpm / 60.0
    ctheta_abs = omega * r[:, None] + wtheta
    bl = []
    bl_ok = []
    xj = s[1:]
    for j in range(n_strip):
        Uj = Urel[1:, j]
        Re0 = max(Uj[0] * xj[0] / nu, 1.0)
        theta0 = 0.036 * xj[0] * Re0 ** (-0.2)
        try:
            res = attached_boundary_layer(Uj, xj, nu, rho, theta0)
            bl.append(res)
            bl_ok.append(bool(np.all(np.isfinite(res["delta"])) and res["zpg_candidate"][-1]))
        except ValueError as exc:
            bl.append(dict(error=str(exc), zpg_candidate=np.zeros(len(xj), bool)))
            bl_ok.append(False)
    return dict(
        s=s, r=r, theta=th, area=area, blockage=blockage,
        strip_Q_m3s=q_strip, strip_K=K, strip_dp_Pa=float(dp_strip),
        cm=cm, wtheta=wtheta, relative_U=Urel, ctheta_abs=ctheta_abs,
        delta_endwall_m=float(delta_endwall),
        BL=bl, BL_ok=np.asarray(bl_ok, bool),
        BL_valid_fraction=float(np.mean(bl_ok)) if len(bl_ok) else 0.0,
    )
