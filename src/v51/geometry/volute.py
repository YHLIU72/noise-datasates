"""Volute / scroll initial geometry from the area law.

The volute is a rectangular-section scroll whose area grows linearly with the
collected circumferential flow, A(theta) = A_min + (A_out - A_min) theta/(2 pi).
This is an initial geometry for the reduced-order loss and acoustic cavity
models; it is not a CFD-optimised scroll.
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np


@dataclass
class VoluteGeometry:
    D2_m: float
    b_v_m: float
    gap_m: float
    tongue_radius_m: float
    A_min_m2: float
    A_out_m2: float
    C_v_design_ms: float
    theta_rad: np.ndarray
    area_m2: np.ndarray
    width_m: np.ndarray
    r_inner_m: float
    r_outer_m: np.ndarray
    volume_m3: float
    length_m: float
    hydraulic_d_m: float
    r_outer_max_m: float


def build_volute_geometry(D2_m: float, b2_m: float, tongue_gap_ratio: float,
                          Q_design_m3s: float, U2_design_ms: float,
                          tongue_radius_ratio: float = 0.05,
                          b_v_m: float | None = None) -> VoluteGeometry:
    gap = tongue_gap_ratio * D2_m
    r_tongue = tongue_radius_ratio * D2_m
    # legacy_v50: b_v scales with the impeller height; fixed_platform_crossed:
    # the caller supplies the frozen platform width b_v_m.
    b_v = (1.30 * b2_m) if b_v_m is None else float(b_v_m)
    C_v = 0.70 * U2_design_ms
    A_out = max(Q_design_m3s / max(C_v, 1e-6), 1e-4)
    A_min = max(gap * b_v, 0.12 * A_out)
    A_min = min(A_min, 0.60 * A_out)
    theta = np.linspace(0.0, 2.0 * np.pi, 145)
    area = A_min + (A_out - A_min) * theta / (2.0 * np.pi)
    width = area / b_v
    r_inner = 0.5 * D2_m + gap
    r_outer = r_inner + width
    r_mid = r_inner + 0.5 * width
    ds = np.hypot(np.diff(r_mid), r_mid[:-1] * np.diff(theta))
    length = float(np.sum(ds))
    volume = float(np.sum(b_v * width[:-1] * 0.5 * (r_mid[:-1] + r_mid[1:]) * np.diff(theta)))
    w_mean = float(np.mean(width))
    D_h = 2.0 * b_v * w_mean / max(b_v + w_mean, 1e-9)
    return VoluteGeometry(
        D2_m=D2_m, b_v_m=b_v, gap_m=gap, tongue_radius_m=r_tongue,
        A_min_m2=float(A_min), A_out_m2=float(A_out), C_v_design_ms=C_v,
        theta_rad=theta, area_m2=area, width_m=width,
        r_inner_m=float(r_inner), r_outer_m=r_outer,
        volume_m3=volume, length_m=length, hydraulic_d_m=D_h,
        r_outer_max_m=float(np.max(r_outer)),
    )
