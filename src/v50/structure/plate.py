"""Modal radiation of an equivalent casing panel.

A simply supported rectangular panel is used as a reduced-order model of the
casing.  The internal cavity pressure is the common excitation; the panel
response and radiation are therefore coherent with the internal acoustic path.
The panel dimensions and rib factor are geometry-derived; the modal damping
and radiation-efficiency coefficient are explicitly labelled closures.
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np

from ..configs.platform import MATERIALS, RHO0, C0


@dataclass
class PlateModel:
    a_m: float
    b_m: float
    h_m: float
    E_Pa: float
    rho_kgm3: float
    nu: float
    zeta: float
    rib_factor: float
    area_m2: float
    mass_kg: float
    D_bending: float
    modes: list  # (m, n, f_Hz, modal_mass)


def build_plate(a_m: float = 0.30, b_m: float = 0.22, h_mm: float = 2.4,
                rib_factor: float = 2.0, material: str = "case_PP_T20",
                zeta: float = 0.03) -> PlateModel:
    mat = MATERIALS[material]
    h = h_mm * 1e-3
    D = mat["E"] * h ** 3 / (12.0 * (1.0 - mat["nu"] ** 2)) * rib_factor
    rho_h = mat["rho"] * h
    modes = []
    for m in range(1, 5):
        for n in range(1, 5):
            f = 0.5 * np.pi * np.sqrt(D / rho_h) * ((m / a_m) ** 2 + (n / b_m) ** 2)
            modal_mass = mat["rho"] * h * a_m * b_m / 4.0
            modes.append((m, n, float(f), float(modal_mass)))
    return PlateModel(
        a_m=a_m, b_m=b_m, h_m=h, E_Pa=mat["E"], rho_kgm3=mat["rho"],
        nu=mat["nu"], zeta=zeta, rib_factor=rib_factor,
        area_m2=a_m * b_m, mass_kg=mat["rho"] * h * a_m * b_m,
        D_bending=float(D), modes=modes,
    )


def radiation_efficiency(f, a_m: float, b_m: float, c: float = C0,
                         cap: float = 0.5) -> np.ndarray:
    f = np.atleast_1d(np.asarray(f, float))
    ka = 2.0 * np.pi * f * np.sqrt(a_m * b_m) / c
    return cap * ka ** 2 / (1.0 + ka ** 2)


def plate_transfer(f, plate: PlateModel, r_m: float = 0.5,
                   theta_deg: float = 30.0, rho: float = RHO0,
                   c: float = C0) -> np.ndarray:
    """Complex microphone pressure per unit uniform internal cavity pressure."""
    f = np.atleast_1d(np.asarray(f, float))
    omega = 2.0 * np.pi * f
    sigma = radiation_efficiency(f, plate.a_m, plate.b_m, c)
    p_total = np.zeros_like(f, dtype=complex)
    for m, n, fn, modal_mass in plate.modes:
        if m % 2 == 0 or n % 2 == 0:
            continue  # uniform pressure couples only to odd-odd modes
        area_integral = (2.0 * plate.a_m / (m * np.pi)) * (2.0 * plate.b_m / (n * np.pi))
        modal_force = area_integral  # per unit pressure
        wn = 2.0 * np.pi * fn
        D = modal_mass * (wn ** 2 - omega ** 2 + 2j * plate.zeta * wn * omega)
        q = modal_force / D
        v2 = 0.5 * np.abs(omega * q) ** 2  # <sin^2> = 0.5 in each direction
        W = 0.5 * rho * c * sigma * plate.area_m2 * v2
        p_amp = np.sqrt(np.maximum(W * rho * c / (4.0 * np.pi * r_m ** 2), 0.0))
        phase = np.exp(1j * np.angle(q))
        p_total += p_amp * phase
    # The panel is one of several radiating surfaces; this factor is a
    # geometry/assembly closure, not an extra arbitrary per-design gain.
    return 1.5 * p_total * np.exp(-1j * 2.0 * np.pi * f * r_m / c)
