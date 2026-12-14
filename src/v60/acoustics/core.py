"""Core acoustic closures: differential resistance and viscothermal slit.

Scheme A (production default): ideal-medium gross-face inertance/compliance
plus the full incremental resistance d(dp)/dQ at the actual branch flow.
Scheme B (validation/ablation): frequency-dependent Stinson slit effective
fluid plus only independently identified turning/entry resistance, never a
second full dp/dQ resistance.
"""
from __future__ import annotations

import numpy as np

from ..kernel import duct_Y, differential_R, slit_effective, passive


def core_differential_state(core, Q: float, rho: float, mu: float) -> dict:
    """Compute steady and incremental core resistance from V5.1 core drop."""
    from ...v51.geometry.core import core_pressure_drop

    def dp(q):
        return float(core_pressure_drop(float(max(q, 0.0)), core, rho, mu)["dp_Pa"])

    R_ac = differential_R(dp, float(Q))
    R_steady = dp(Q) / Q if Q > 1e-12 else np.nan
    return dict(R_ac_Pa_s_m3=R_ac, R_steady_Pa_s_m3=float(R_steady),
                dp_Pa=dp(Q), Q_m3s=float(Q),
                area_m2=float(core.area_m2), thickness_m=float(core.thickness_m),
                gap_m=float(max(core.fin_pitch_m - core.fin_thk_m, 1e-6)),
                porosity=float(core.open_area_ratio))


def core_slit_impedance_2port(f, wh, length: float, gap: float,
                              porosity: float, rho: float = 1.2,
                              c: float = 343.0, mu: float = 1.81e-5,
                              loss: float = 1e-4, rho_extra=None,
                              K_extra=None) -> np.ndarray:
    """Uniform duct two-port using viscothermal slit effective medium.

    Returns Y (nf,2m,2m) for the specified mode list?  Here ``wh`` is the
    gross rectangular face and only the plane mode is returned (a 2x2 block
    per frequency) so it can be embedded via section projection by callers.
    """
    farr = np.atleast_1d(np.asarray(f, float))
    if farr.ndim != 1:
        raise ValueError("f must be 1D")
    rv, kk = slit_effective(farr, gap, porosity, rho, mu)
    # K_extra/rho_extra are optional additional independent medium losses;
    # Scheme B must not pass the full steady differential resistance here.
    if rho_extra is not None:
        rv = rv + rho_extra
    if K_extra is not None:
        kk = kk + K_extra
    mn = np.array([[0, 0]])
    # duct_Y accepts scalar effective properties only; evaluate per frequency.
    out = np.empty((len(farr), 2, 2), complex)
    for i in range(len(farr)):
        out[i] = duct_Y(float(farr[i]), wh, mn, length, rho, c, loss=loss,
                        rho_eff=rv[i], K_eff=kk[i])
    passive(out, "core slit impedance", batched=True)
    return out


def validate_core_schemes(core, Q: float, f, rho: float = 1.2, c: float = 343.0,
                          mu: float = 1.81e-5) -> dict:
    """Compare Scheme A and B low-frequency limits / passivity for audit."""
    from ...v60.configs import LAYOUT
    st = core_differential_state(core, Q, rho, mu)
    wh = (np.sqrt(LAYOUT.duct_aspect_ratio * core.area_m2),
          np.sqrt(core.area_m2 / LAYOUT.duct_aspect_ratio))
    farr = np.atleast_1d(np.asarray(f, float))
    Yb = core_slit_impedance_2port(farr, wh, core.thickness_m,
                                   st["gap_m"], st["porosity"], rho, c, mu)
    return dict(Rac=st["R_ac_Pa_s_m3"], Rsteady=st["R_steady_Pa_s_m3"],
                passive_min_eig_B=float(np.min([passive(y, "B") for y in Yb])),
                note=("Scheme A uses full dP/dQ with ideal medium; Scheme B uses "
                      "viscothermal slit without full dP/dQ. Do not add both "
                      "full losses in one model."))


def differential_resistance(dp_fn, Q: float) -> float:
    return differential_R(dp_fn, Q)
