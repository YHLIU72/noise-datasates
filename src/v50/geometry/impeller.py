"""Parametric forward-curved impeller geometry.

The camber line is a cubic Hermite curve in polar coordinates r(xi), theta(xi).
r is linear in xi (monotonic radius); theta is a cubic satisfying the inlet and
outlet blade angles.  The blade angle beta is measured from the backward
tangential direction, so beta > 90 deg is forward-curved, consistent with the
V4.1 convention.  The normal thickness distribution is elliptical with a
finite trailing-edge thickness.

The geometry is a *manufacturable virtual reference platform*, not a scan of a
specific production impeller.  All defaults are exposed in the dataclass and in
the dataset metadata.
"""
from __future__ import annotations

from dataclasses import dataclass, field
import numpy as np
from scipy.spatial import cKDTree

from ..configs.platform import FIXED


@dataclass
class BladeGeometry:
    D2_m: float
    D1_m: float
    b2_m: float
    beta1_deg: float
    beta2_deg: float
    Z: int
    t_max_m: float
    wrap_deg: float
    camber_x: np.ndarray = field(repr=False)
    camber_y: np.ndarray = field(repr=False)
    camber_r: np.ndarray = field(repr=False)
    camber_theta: np.ndarray = field(repr=False)
    thickness_m: np.ndarray = field(repr=False)
    upper_x: np.ndarray = field(repr=False)
    upper_y: np.ndarray = field(repr=False)
    lower_x: np.ndarray = field(repr=False)
    lower_y: np.ndarray = field(repr=False)
    chord_m: float
    camber_length_m: float
    radial_span_m: float
    solidity: float
    inlet_blockage: float
    outlet_blockage: float
    A1_m2: float
    A2_m2: float
    passage_min_m: float
    passage_min_ratio: float
    min_curvature_radius_m: float
    geometry_ok: bool
    geometry_note: str

    @property
    def D1_D2(self) -> float:
        return self.D1_m / self.D2_m


def _hermite(xi: np.ndarray, p0: float, p1: float, m0: float, m1: float) -> np.ndarray:
    h00 = 2 * xi ** 3 - 3 * xi ** 2 + 1
    h10 = xi ** 3 - 2 * xi ** 2 + xi
    h01 = -2 * xi ** 3 + 3 * xi ** 2
    h11 = xi ** 3 - xi ** 2
    return h00 * p0 + h10 * m0 + h01 * p1 + h11 * m1


def _build_once(D2_m: float, D1_D2: float, b2_m: float, beta2_deg: float,
                Z: int, t_max_m: float, wrap_deg: float) -> BladeGeometry:
    r1 = 0.5 * D2_m * D1_D2
    r2 = 0.5 * D2_m
    span = r2 - r1
    beta2 = np.deg2rad(beta2_deg)
    # Inlet metal angle of the forward-curved family: near the design inlet
    # flow angle (~30-36 deg from the backward tangent), mildly increasing with
    # outlet angle.  This is a geometry-family rule, not a DOE factor.
    beta1_deg = float(np.clip(32.5 + 0.5 * (beta2_deg - 157.0), 28.0, 37.0))
    beta1 = np.deg2rad(beta1_deg)
    wrap = np.deg2rad(wrap_deg)

    xi = np.linspace(0.0, 1.0, 257)
    r = r1 + span * xi
    # dtheta/dxi from the velocity-triangle convention: dr/dxi = span * sin(beta)
    # and r dtheta/dxi = -span * cos(beta).
    dtheta0 = -span / (r1 * np.tan(beta1))
    dtheta1 = -span / (r2 * np.tan(beta2))
    theta = _hermite(xi, 0.0, wrap, dtheta0, dtheta1)
    x = r * np.cos(theta)
    y = r * np.sin(theta)

    dx = np.gradient(x, xi)
    dy = np.gradient(y, xi)
    ds = np.hypot(dx, dy)
    camber_len = float(np.sum(0.5 * (ds[1:] + ds[:-1]) * np.diff(xi)))
    chord = float(np.hypot(x[-1] - x[0], y[-1] - y[0]))

    # Elliptical normal thickness with a finite trailing edge.
    frac = 0.15 + 0.85 * np.sqrt(np.clip(1.0 - (2.0 * xi - 1.0) ** 2, 0.0, 1.0))
    t = t_max_m * frac
    nx, ny = -dy / np.maximum(ds, 1e-15), dx / np.maximum(ds, 1e-15)
    upper_x, upper_y = x + 0.5 * t * nx, y + 0.5 * t * ny
    lower_x, lower_y = x - 0.5 * t * nx, y - 0.5 * t * ny

    # Curvature radius of the camber line.
    ddx = np.gradient(dx, xi)
    ddy = np.gradient(dy, xi)
    num = np.abs(dx * ddy - dy * ddx)
    den = np.maximum(np.hypot(dx, dy) ** 3, 1e-30)
    curvature = num / den
    min_R = float(1.0 / max(np.max(curvature), 1e-12)) if np.max(curvature) > 0 else 1e3

    # Passage clearance to the adjacent blade (rotated by 2*pi/Z).
    ang = 2.0 * np.pi / Z
    rot = np.array([[np.cos(ang), -np.sin(ang)], [np.sin(ang), np.cos(ang)]])
    adj = np.column_stack((x, y)) @ rot.T
    tree = cKDTree(adj)
    dist, _ = tree.query(np.column_stack((x, y)), k=1)
    passage = float(np.min(dist) - t_max_m)

    B1 = Z * t_max_m / (np.pi * r1 * 2.0 * np.sin(beta1))
    B2 = Z * t_max_m / (np.pi * D2_m * np.sin(beta2))
    A1 = np.pi * (2.0 * r1) * b2_m * (1.0 - B1)
    A2 = np.pi * D2_m * b2_m * (1.0 - B2)
    solidity = Z * chord / (np.pi * (r1 + r2))

    ok = True
    notes = []
    if passage <= 0:
        ok = False
        notes.append("negative passage clearance")
    if B2 >= 0.40:
        ok = False
        notes.append("outlet blockage >= 0.40")
    if min_R < 0.5 * t_max_m:
        ok = False
        notes.append("offset surfaces self-intersect")
    if not (0.9 <= solidity <= 3.0):
        notes.append("solidity outside 0.9-3.0")
    if chord < span:
        notes.append("chord < radial span")

    return BladeGeometry(
        D2_m=D2_m, D1_m=2 * r1, b2_m=b2_m,
        beta1_deg=beta1_deg, beta2_deg=beta2_deg, Z=Z,
        t_max_m=t_max_m, wrap_deg=wrap_deg,
        camber_x=x, camber_y=y, camber_r=r, camber_theta=theta,
        thickness_m=t, upper_x=upper_x, upper_y=upper_y,
        lower_x=lower_x, lower_y=lower_y,
        chord_m=chord, camber_length_m=camber_len, radial_span_m=span,
        solidity=solidity, inlet_blockage=B1, outlet_blockage=B2,
        A1_m2=A1, A2_m2=A2,
        passage_min_m=passage, passage_min_ratio=passage / max(span, 1e-9),
        min_curvature_radius_m=min_R,
        geometry_ok=ok, geometry_note="; ".join(notes),
    )


def build_blade_geometry(D2_mm: float, D1_D2: float, b2_mm: float,
                         beta2_deg: float, Z: int | None = None,
                         t_max_mm: float | None = None) -> BladeGeometry:
    """Build a valid blade geometry, choosing a wrap angle when necessary.

    The nominal wrap is 110 deg.  If the passage is too tight or the offset
    surfaces self-intersect, the wrap is reduced in small steps.  The chosen
    wrap is recorded; it is a geometry-family parameter, not a DOE factor.
    """
    Z = int(FIXED["blade_count"] if Z is None else Z)
    t_max_mm = float(FIXED["blade_thk_mm"] if t_max_mm is None else t_max_mm)
    D2 = D2_mm * 1e-3
    b2 = b2_mm * 1e-3
    t = t_max_mm * 1e-3
    candidates = [15.0, 14.0, 16.0, 13.0, 17.0, 18.0, 20.0]
    best = None
    for wrap in candidates:
        g = _build_once(D2, D1_D2, b2, beta2_deg, Z, t, wrap)
        if best is None:
            best = g
        if g.geometry_ok:
            return g
        # Prefer a geometry with a positive passage even if another warning
        # remains; do not silently change the DOE factors.
        if best.passage_min_m < g.passage_min_m:
            best = g
    return best
