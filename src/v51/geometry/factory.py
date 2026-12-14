"""Geometry/flow/plate construction under the two geometry policies."""
from __future__ import annotations

from dataclasses import replace
import numpy as np

from ..configs.platform import FIXED, LAB, F_CALC_MIN, F_CALC_MAX, DF_V51
from ..aero.system import solve_operating_point, NoOperatingPoint
from ..structure.plate import build_plate
from ..structure.rayleigh import build_panel_basis, modal_properties
from .actual import build_actual_blade_geometry, blade_array
from .assembly import build_flow_path
from .platform_ref import build_platform_reference, check_impeller_fit
from .volute import build_volute_geometry

PLATFORM = build_platform_reference()


def build_geometry(design: dict, policy: str, blade_state: dict | None = None):
    """Return (geom, volute, fit_ok, fit_note) for nominal or actual design."""
    geom = build_actual_blade_geometry(design, blade_state=blade_state)
    if policy == "fixed_platform_crossed":
        if not geom.geometry_ok:
            return geom, None, False, geom.geometry_note
        b2_mm = float(design["b2_mm"])
        fit_ok, clearance, note = check_impeller_fit(b2_mm, PLATFORM)
        if not fit_ok:
            geom.geometry_ok = False
            geom.geometry_note = ((geom.geometry_note + "; ") if geom.geometry_note else "") + note
            return geom, None, False, note
        volute = build_volute_geometry(
            geom.D2_m, geom.b2_m, float(design["tongue_gap_ratio_actual"])
            if "tongue_gap_ratio_actual" in design else float(design["tongue_gap_ratio"]),
            float(design["Q_target_max_m3h"]) / 3600.0,
            np.pi * geom.D2_m * float(design["rpm_top"]) / 60.0,
            float(design["tongue_radius_ratio"]),
            b_v_m=PLATFORM.b_v_m,
        )
    elif policy == "legacy_v50":
        volute = build_volute_geometry(
            geom.D2_m, geom.b2_m, float(design["tongue_gap_ratio"]),
            float(design["Q_target_max_m3h"]) / 3600.0,
            np.pi * geom.D2_m * float(design["rpm_top"]) / 60.0,
            float(design["tongue_radius_ratio"]),
            b_v_m=None,
        )
        fit_ok = bool(geom.geometry_ok)
        clearance = 0.0
        note = geom.geometry_note
    else:
        raise ValueError(f"unknown geometry policy {policy}")
    return geom, volute, fit_ok, note


def build_flow(design: dict, condition: dict, geom, volute, policy: str):
    return build_flow_path(condition, geom, volute, design,
                           platform=PLATFORM if policy == "fixed_platform_crossed" else None)


def build_plate_args(design: dict, volute, policy: str) -> dict:
    if policy == "fixed_platform_crossed":
        return dict(a_m=PLATFORM.plate_a_m, b_m=PLATFORM.plate_b_m,
                    h_mm=float(design["case_wall_mm"]),
                    rib_factor=float(design["case_rib_factor"]))
    return dict(
        a_m=float(np.clip(1.6 * volute.r_outer_max_m, 0.24, 0.36)),
        b_m=float(np.clip(1.2 * volute.r_outer_max_m, 0.18, 0.28)),
        h_mm=float(design["case_wall_mm"]),
        rib_factor=float(design["case_rib_factor"]),
    )


def build_plate_legacy(design: dict, volute, policy: str):
    a = build_plate_args(design, volute, policy)
    return build_plate(a_m=a["a_m"], b_m=a["b_m"], h_mm=a["h_mm"],
                       rib_factor=a["rib_factor"])
