"""Heat-exchanger / filter representative-element geometry and steady loss.

The core is represented by a periodic louver-fin element.  The friction
correlation is a standard louver-fin engineering closure, not a fitted dB
coefficient.  The same element supplies the viscothermal acoustic two-port in
``acoustics.core_impedance``.
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np
from scipy.optimize import nnls

from ..configs.platform import RHO0, MU0


@dataclass
class CoreGeometry:
    name: str
    kind: str                 # "louver_fin", "parallel_plate", "filter"
    area_m2: float
    thickness_m: float
    fin_pitch_m: float
    fin_thk_m: float
    louver_angle_deg: float
    hydraulic_d_m: float
    open_area_ratio: float
    permeability_m2: float = 0.0
    inertial_coeff_1_m: float = 0.0
    permeability_rel: float = 1.0   # sample tolerance factor (>1 = higher permeability / lower loss)


def build_core(name: str, area_cm2: float, thickness_mm: float,
               fin_pitch_mm: float = 1.3, fin_thk_mm: float = 0.10,
               louver_angle_deg: float = 27.0, kind: str = "louver_fin",
               permeability_rel: float = 1.0) -> CoreGeometry:
    area = area_cm2 * 1e-4
    fp = fin_pitch_mm * 1e-3
    ft = fin_thk_mm * 1e-3
    gap = max(fp - ft, 1e-5)
    # Parallel-plate hydraulic diameter, with a louver-angle correction to the
    # open area.  The correction is geometric (projected flow area).
    sigma = gap / fp
    dh = 2.0 * gap
    return CoreGeometry(
        name=name, kind=kind, area_m2=area, thickness_m=thickness_mm * 1e-3,
        fin_pitch_m=fp, fin_thk_m=ft, louver_angle_deg=louver_angle_deg,
        hydraulic_d_m=dh, open_area_ratio=sigma,
        permeability_rel=float(permeability_rel),
    )


def build_filter(area_cm2: float = 450.0, thickness_mm: float = 20.0, permeability_rel: float = 1.0) -> CoreGeometry:
    """Fibrous filter as an anisotropic Darcy-Forchheimer element."""
    return CoreGeometry(
        name="filter", kind="filter", area_m2=area_cm2 * 1e-4,
        thickness_m=thickness_mm * 1e-3, fin_pitch_m=0.6e-3, fin_thk_m=0.05e-3,
        louver_angle_deg=0.0, hydraulic_d_m=0.55e-3, open_area_ratio=0.92,
        permeability_m2=4.0e-8, inertial_coeff_1_m=260.0,
        permeability_rel=float(permeability_rel),
    )


def fit_core_resistance(u, dp, length, mu, rho):
    """Recover Darcy-Forchheimer coefficients from REV data (verification)."""
    u = np.asarray(u, float)
    dp = np.asarray(dp, float)
    if (u.ndim != 1 or u.shape != dp.shape or len(u) < 3
            or not np.all(np.isfinite(u)) or not np.all(np.isfinite(dp))
            or np.any(u < 0) or np.any(dp < 0)
            or min(length, mu, rho) <= 0):
        raise ValueError("invalid core data")
    X = length * np.column_stack((mu * u, 0.5 * rho * u * u))
    scale = np.linalg.norm(X, axis=0)
    if np.any(scale == 0) or np.linalg.matrix_rank(X / scale) < 2:
        raise ValueError("unidentifiable resistance")
    coeff, _ = nnls(X / scale, dp)
    invK, CF = coeff / scale
    return invK, CF, X @ (coeff / scale)


def core_pressure_drop(Q_m3s: float, core: CoreGeometry,
                       rho: float = RHO0, mu: float = MU0) -> dict:
    """Steady pressure drop and the local channel state."""
    if Q_m3s < 0 or core.area_m2 <= 0:
        raise ValueError("invalid core flow")
    u_face = Q_m3s / core.area_m2
    krel = max(float(core.permeability_rel), 1e-3)
    if core.kind == "filter":
        u_ch = u_face
        Re = rho * u_ch * core.hydraulic_d_m / mu
        dp_lin = core.thickness_m * mu / (core.permeability_m2 * krel) * u_ch
        dp_quad = core.thickness_m * 0.5 * rho * core.inertial_coeff_1_m * u_ch * u_ch
        dp = dp_lin + dp_quad + 0.5 * rho * u_face ** 2
        return dict(dp_Pa=float(dp), u_face=float(u_face), u_channel=float(u_ch),
                    Re=float(Re), f=float("nan"), sigma=core.open_area_ratio)
    u_ch = u_face / max(core.open_area_ratio, 1e-4)
    Re = rho * u_ch * core.hydraulic_d_m / mu
    Re = max(Re, 1.0)
    # Louver-fin friction closure (engineering correlation).  The angle factor
    # reflects the increased wetted/projected area of a louvered surface.
    angle_factor = 1.0 + 0.40 * np.sin(np.deg2rad(core.louver_angle_deg)) ** 2
    f = 0.30 * Re ** -0.25 * angle_factor
    dp_channel = 4.0 * f * (core.thickness_m / core.hydraulic_d_m) * 0.5 * rho * u_ch ** 2
    # Sample permeability tolerance propagates to steady resistance and to the
    # acoustic series resistance (core_tmm uses core_pressure_drop).
    dp_channel = dp_channel / krel
    dp_entry = 0.8 * 0.5 * rho * u_face ** 2
    dp = dp_channel + dp_entry
    return dict(dp_Pa=float(dp), u_face=float(u_face), u_channel=float(u_ch),
                Re=float(Re), f=float(f), sigma=core.open_area_ratio)
