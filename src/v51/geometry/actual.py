"""Actual impeller geometry and per-blade arrays from realized part state."""
from __future__ import annotations

import numpy as np

from .impeller import BladeGeometry, build_blade_geometry


def build_actual_blade_geometry(design: dict, blade_state: dict | None = None) -> BladeGeometry:
    """Build geometry with explicit Z and actual t_max; optional local checks.

    If per-blade deviations are supplied (dict with beta_deg, pos_deg, thk_mm)
    a conservative manufacturability check is applied on top of the nominal
    (mean) geometry check; the DOE factors are never silently changed.
    """
    geom = build_blade_geometry(
        float(design["D2_mm"]), float(design["D1_D2"]), float(design["b2_mm"]),
        float(design["beta2_deg"]), Z=int(design["blade_count"]),
        t_max_mm=float(design["blade_thk_mm"]),
    )
    if blade_state is not None:
        db = float(np.max(np.abs(blade_state.get("beta_deg", np.zeros(1)))))
        dt = float(np.max(np.abs(blade_state.get("thk_mm", np.zeros(1)))))
        margin = geom.passage_min_m - (dt * 1e-3 + 0.5 * geom.chord_m * np.tan(np.deg2rad(db)))
        if margin <= 0 and geom.geometry_ok:
            geom.geometry_ok = False
            geom.geometry_note = ((geom.geometry_note + "; ") if geom.geometry_note else "") + \
                "local blade tolerance violates minimum passage"
        geom.local_margin_m = float(margin)
    return geom


def blade_array(design: dict, geom: BladeGeometry, blade_state: dict | None) -> dict:
    """Per-blade angular positions and relative load weights.

    theta_j = 2*pi*j/Z + dtheta_j (actual circumferential position).
    Relative load weights depend on local outlet angle and thickness deviations
    through a small sensitivity closure.  Mean load weight is normalised to 1.
    """
    Z = int(geom.Z)
    theta0 = 2.0 * np.pi * np.arange(Z) / Z
    if blade_state is None:
        dpos = np.zeros(Z)
        dbeta = np.zeros(Z)
        dthk = np.zeros(Z)
    else:
        dpos = np.deg2rad(np.asarray(blade_state["pos_deg"], float))
        dbeta = np.deg2rad(np.asarray(blade_state["beta_deg"], float))
        dthk = np.asarray(blade_state["thk_mm"], float)
    theta = theta0 + dpos
    # Relative loading closure: + outlet-angle deviation increases turning/work;
    # thickness deviation changes blockage.  Coefficients are weak sensitivities,
    # not calibrated values (labelled closure in manifests).
    rel = 1.0 + 0.35 * np.tan(dbeta) * 4.0 - 0.15 * (dthk / max(geom.t_max_m * 1e3, 1e-6))
    rel = np.clip(rel, 0.5, 2.0)
    rel = rel / np.mean(rel)
    return dict(theta_rad=theta, theta0_rad=theta0, relative_load=rel,
                beta_deg=np.rad2deg(np.deg2rad(float(design["beta2_deg"])) + dbeta),
                pos_deg=np.rad2deg(dpos), thk_mm=dthk)
