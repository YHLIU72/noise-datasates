"""Fixed platform reference geometry under the fixed-platform-crossed policy.

The platform (volute width, case cavity envelope, outlet/inlet ports) is built
once from the centre impeller (I13: D2=160 mm, b2=65 mm) and frozen for every
crossed combination.  Changing an impeller's axial height changes the axial
clearance/effective flow area, not the case width.
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np

from ..configs.platform import (
    FIXED, PLATFORM_BV_OVER_B2, PLATFORM_MIN_AXIAL_CLEARANCE_MM,
    PLATFORM_REF_B2_MM,
)
from .volute import build_volute_geometry


@dataclass(frozen=True)
class PlatformGeometry:
    b_v_m: float
    cavity_dims_m: tuple
    case_volume_m3: float
    plate_a_m: float
    plate_b_m: float
    reference_volute_r_outer_max_m: float
    reference_volute_volume_m3: float
    b2_max_allowed_mm: float
    min_axial_clearance_mm: float
    hash: str
    note: str


def build_platform_reference() -> PlatformGeometry:
    D2 = FIXED["D2_mm"] * 1e-3
    b2_ref = PLATFORM_REF_B2_MM * 1e-3
    b_v = PLATFORM_BV_OVER_B2 * b2_ref
    Q_ref = FIXED["Q_target_max_m3h"] / 3600.0
    U2_ref = np.pi * D2 * 3658.0 / 60.0
    v = build_volute_geometry(D2, b2_ref, 0.06, Q_ref, U2_ref,
                              FIXED["tongue_radius_ratio"], b_v_m=b_v)
    Lx = float(np.clip(2.4 * v.r_outer_max_m, 0.24, 0.40))
    Ly = float(np.clip(1.8 * v.r_outer_max_m, 0.20, 0.32))
    Lz = float(np.clip(1.6 * v.r_outer_max_m, 0.16, 0.26))
    case_volume = max(v.volume_m3 + 0.35 * Lx * Ly * Lz, 0.004)
    b2_max = b_v * 1e3 - PLATFORM_MIN_AXIAL_CLEARANCE_MM
    plate_a = float(np.clip(1.6 * v.r_outer_max_m, 0.24, 0.36))
    plate_b = float(np.clip(1.2 * v.r_outer_max_m, 0.18, 0.28))
    return PlatformGeometry(
        b_v_m=float(b_v), cavity_dims_m=(Lx, Ly, Lz),
        case_volume_m3=float(case_volume),
        plate_a_m=plate_a, plate_b_m=plate_b,
        reference_volute_r_outer_max_m=float(v.r_outer_max_m),
        reference_volute_volume_m3=float(v.volume_m3),
        b2_max_allowed_mm=float(b2_max),
        min_axial_clearance_mm=float(PLATFORM_MIN_AXIAL_CLEARANCE_MM),
        hash=f"PLAT-V51-BV{b_v*1e3:.1f}-L{Lx:.3f}x{Ly:.3f}x{Lz:.3f}",
        note=("volute width and case cavity frozen from the centre impeller; "
              "impeller b2 variation changes axial clearance and effective area"),
    )


def check_impeller_fit(b2_mm: float, platform: PlatformGeometry) -> tuple[bool, float, str]:
    b_v_mm = platform.b_v_m * 1e3
    clearance = b_v_mm - b2_mm
    ok = clearance >= platform.min_axial_clearance_mm
    note = "" if ok else (f"axial clearance {clearance:.2f} mm below "
                          f"{platform.min_axial_clearance_mm:.2f} mm platform requirement")
    return bool(ok), float(clearance), note
