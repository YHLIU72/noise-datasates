"""Static/Ewald singularity subtraction for the rigid-box cavity Green function.

The V7.0 cavity Green function used a truncated Neumann-box modal sum.  Its
high-mode tail decays only as 1/k_m^2 and the projected diagonal self-blocks
(port-port and panel-panel) carried the 1/r self-singularity of the modal
Green function, so increasing the modal cutoff changed self-reactance by an
O(1/K) amount.  This module builds the exact static Neumann-box Green matrix

    S_bc = (1/V) sum_{m != 0} B_m C_m / k_m^2

for the port/panel/source distributions by an Ewald split:

    S_bc = S_reciprocal (box modes, Gaussian screened)
         + S_real (periodic image sum of erfc(alpha r)/(4 pi r))
         + S_constant (-1/(4 alpha^2 V) * B_0 C_0).

``Room.green(..., static_matrix=S)`` then replaces the truncated static tail
by ``i w rho * S``, removing the singularity from the modal sum.  For the
regular real-space remainder the diagonal singularity of the same-rectangle
kernel is integrated with the exact singular-subtraction identity

    int_R int_R f(x) g(y) K(x-y) dx dy
      = int_R f(x) g(x) V_K(x) dx
        + int_R int_R f(x) [g(y)-g(x)] K(x-y) dx dy,

with V_K(x) the single-layer potential of the rectangle evaluated by polar
quadrature.  The reciprocal term is computed from the analytic modal
projections, so Gauss-quadrature aliasing of high room modes does not enter.

Only the blocks that enter the source->field transfer (Gpp, Gps) are
corrected.  Gss enters the energy ledger only through its Hermitian part and
the subtracted static term is anti-Hermitian (i*w*rho*S with real symmetric
S), so it cancels identically in all power/dissipation quantities.
"""
from __future__ import annotations

import math
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import erfc

from .. import configs as C
from ..kernel import panel_modes, quad_rect, rect_modes, plate_mode_shapes

__all__ = ["CavityStaticEwald", "box_real_kernel", "VK_rect",
           "self_K_integral"]


def _source_columns(room, case, nsrc: int):
    """Quadrature of each finite-area dipole patch as two shifted faces."""
    centers = np.vstack([np.asarray(case.tongue_centers, float),
                         np.asarray(case.te_centers, float),
                         np.asarray(case.le_centers, float)])
    sides = np.vstack([np.asarray(case.tongue_sides, float),
                       np.asarray(case.te_sides, float),
                       np.asarray(case.le_sides, float)])
    normals = np.vstack([np.asarray(case.tongue_normals, float),
                         np.asarray(case.te_normals, float),
                         np.asarray(case.le_normals, float)])
    ds = np.r_[np.full(len(case.tongue_centers), case.d_tongue),
               np.full(len(case.te_centers), case.d_te),
               np.full(len(case.le_centers), case.d_le)]
    cols = []
    for i in range(len(centers)):
        n = normals[i] / np.linalg.norm(normals[i])
        ax = int(np.argmax(np.abs(n)))
        tang = (1, 2) if ax == 0 else ((0, 2) if ax == 1 else (0, 1))
        e1 = np.zeros(3)
        e1[tang[0]] = 1.0
        e2 = np.zeros(3)
        e2[tang[1]] = 1.0
        xy, wt = quad_rect(float(sides[i, 0]), float(sides[i, 1]), int(nsrc))
        wn = wt / wt.sum()
        base = (centers[i] + e1 * (xy[:, 0] - sides[i, 0] / 2.0)[:, None] +
                e2 * (xy[:, 1] - sides[i, 1] / 2.0)[:, None])
        cols.append((base + n * ds[i] / 2.0, base - n * ds[i] / 2.0, wn))
    return cols


def _face_quad(room, axis: int, positive: bool, wh, mn, nq: int):
    L = np.asarray(room.dims, float)
    axis = int(axis)
    other = [i for i in range(3) if i != axis]
    xy, wt = quad_rect(float(wh[0]), float(wh[1]), int(nq))
    xyz = np.zeros((len(xy), 3))
    xyz[:, axis] = L[axis] if positive else 0.0
    xyz[:, other[0]] = xy[:, 0] + (L[other[0]] - wh[0]) / 2.0
    xyz[:, other[1]] = xy[:, 1] + (L[other[1]] - wh[1]) / 2.0
    H = rect_modes(xy, wh, mn)
    return xyz, wt / wt.sum(), H


def _panel_quad(room, case, nq: int):
    L = np.asarray(room.dims, float)
    a, b = map(float, case.panel_wh)
    x0 = (L[0] - a) / 2.0
    y0 = (L[1] - b) / 2.0
    xy, wt = quad_rect(a, b, int(nq))
    xyz = np.column_stack([xy[:, 0] + x0, xy[:, 1] + y0,
                           np.full(len(xy), L[2])])
    mnp, _, _, _ = panel_modes((a, b), case.panel_t, case.panel_E,
                               case.panel_rhos, case.panel_nu,
                               case.panel_n_modes_per_axis)
    H = plate_mode_shapes((a, b), mnp, xy)
    return xyz, wt / wt.sum(), H


def box_real_kernel(X, Y, dims, alpha: float, exclude=(), nmax: int = 2,
                    rfac: float = 7.0):
    """Real-space Ewald sum over box images y_img = sigma*y + 2*n*L.

    Returns sum erfc(alpha*r)/(4*pi*r) for r < rfac/alpha.  ``exclude`` is a
    set of (sx, sy, sz, nx, ny, nz) image tuples to omit (the explicitly
    subtracted singular images of same-face self blocks).
    """
    L = np.asarray(dims, float)
    rcut = float(rfac) / float(alpha)
    X = np.asarray(X, float)
    Y = np.asarray(Y, float)
    K = np.zeros((len(X), len(Y)), float)
    ex = set(tuple(e) for e in exclude)
    xlo = X.min(axis=0)
    xhi = X.max(axis=0)
    for sx in (-1, 1):
        for sy in (-1, 1):
            for sz in (-1, 1):
                yimg = np.column_stack([sx * Y[:, 0], sy * Y[:, 1],
                                        sz * Y[:, 2]])
                for nx in range(-int(nmax), int(nmax) + 1):
                    for ny in range(-int(nmax), int(nmax) + 1):
                        for nz in range(-int(nmax), int(nmax) + 1):
                            if (sx, sy, sz, nx, ny, nz) in ex:
                                continue
                            shift = np.array([2.0 * nx * L[0],
                                              2.0 * ny * L[1],
                                              2.0 * nz * L[2]])
                            ylo = yimg.min(axis=0) + shift
                            yhi = yimg.max(axis=0) + shift
                            dmin = np.linalg.norm(np.maximum(
                                np.maximum(xlo - yhi, ylo - xhi), 0.0))
                            if dmin >= rcut:
                                continue
                            d = X[:, None, :] - (yimg + shift)[None, :, :]
                            r = np.linalg.norm(d, axis=2)
                            mask = (r < rcut) & (r > 0)
                            K += np.where(
                                mask, erfc(alpha * r) /
                                (4.0 * np.pi * np.where(mask, r, 1.0)), 0.0)
    return K


def _corner_angles(x: float, y: float, a: float, b: float) -> np.ndarray:
    corners = np.array([[0.0, 0.0], [a, 0.0], [a, b], [0.0, b]])
    return np.sort(np.mod(np.arctan2(corners[:, 1] - y,
                                     corners[:, 0] - x), 2.0 * np.pi))


def VK_rect(x: float, y: float, a: float, b: float, alpha: float) -> float:
    """Single-layer potential int_R erfc(alpha*r)/(4*pi*r) dA' at (x,y)."""
    ang = _corner_angles(float(x), float(y), float(a), float(b))
    edges = np.r_[ang, ang[0] + 2.0 * np.pi]
    xi, wi = leggauss(12)
    total = 0.0
    for lo, hi in zip(edges[:-1], edges[1:]):
        if hi - lo < 1e-14:
            continue
        th = 0.5 * (hi - lo) * xi + 0.5 * (hi + lo)
        wt = 0.5 * (hi - lo) * wi
        c = np.cos(th)
        s = np.sin(th)
        with np.errstate(divide="ignore", invalid="ignore"):
            tx = np.where(c > 1e-15, (a - x) / c,
                          np.where(c < -1e-15, (0.0 - x) / c, np.inf))
            ty = np.where(s > 1e-15, (b - y) / s,
                          np.where(s < -1e-15, (0.0 - y) / s, np.inf))
        rho = np.minimum(tx, ty)
        F = (rho * erfc(alpha * rho) +
             (1.0 / (alpha * math.sqrt(math.pi))) *
             (1.0 - np.exp(-(alpha * rho) ** 2)))
        total += float(np.sum(wt * F))
    return total / (4.0 * np.pi)


def self_K_integral(xy2, wnorm, H, a: float, b: float, alpha: float):
    """Double integral over one rectangle of f_p(x) g_q(y) K0(x-y).

    K0(r) = erfc(alpha*r)/(4*pi*r), and wnorm/H follow the area-average
    projection convention (sum(wnorm)=1, sum(wnorm*H)=modal projection).
    """
    n, ncol = H.shape
    V = np.array([VK_rect(float(xy2[i, 0]), float(xy2[i, 1]), a, b, alpha)
                  for i in range(n)])
    # diagonal subtraction term: (1/A) int f_p g_q V_K dx, A = a*b
    term1 = ((H * (wnorm * V)[:, None]).T @ H) / (a * b)
    dx = xy2[:, 0][:, None] - xy2[:, 0][None, :]
    dy = xy2[:, 1][:, None] - xy2[:, 1][None, :]
    r = np.hypot(dx, dy)
    K0 = np.zeros_like(r)
    mask = r > 0
    K0[mask] = erfc(alpha * r[mask]) / (4.0 * np.pi * r[mask])
    M = (wnorm[:, None] * K0) * wnorm[None, :]
    term2 = np.zeros((ncol, ncol), float)
    for p in range(ncol):
        fp = H[:, p]
        term2[p, :] = fp @ (M @ H) - (fp * M.sum(axis=1)) @ H
    return term1 + term2


def _singular_images(axis: int, positive: bool):
    """Two periodic images whose source plane coincides with the boundary."""
    sig_plus = [1, 1, 1]
    n_plus = [0, 0, 0]
    sig_minus = [1, 1, 1]
    n_minus = [0, 0, 0]
    sig_minus[axis] = -1
    if positive:
        # -L + 2L = +L: the reflected boundary image needs n=1
        n_minus[axis] = 1
    return [(sig_plus[0], sig_plus[1], sig_plus[2],
             n_plus[0], n_plus[1], n_plus[2]),
            (sig_minus[0], sig_minus[1], sig_minus[2],
             n_minus[0], n_minus[1], n_minus[2])]


class CavityStaticEwald:
    """Projected static Neumann-box Green matrices for V7.1 cavity blocks."""

    def __init__(self, room, case, mn_in, mn_out, Bp, Bs,
                 alpha: float | None = None,
                 nq_face: int | None = None,
                 nq_panel: int | None = None,
                 nsrc: int | None = None,
                 image_nmax: int | None = None,
                 cutoff_factor: float | None = None):
        self.room = room
        self.case = case
        self.alpha = float(C.CAVITY_STATIC_EWALD_ALPHA if alpha is None
                           else alpha)
        nq_face = int(C.CAVITY_STATIC_QUAD_FACE if nq_face is None
                      else nq_face)
        nq_panel = int(C.CAVITY_STATIC_QUAD_PANEL if nq_panel is None
                       else nq_panel)
        nsrc = int(C.CAVITY_STATIC_QUAD_SOURCE if nsrc is None else nsrc)
        image_nmax = int(C.CAVITY_STATIC_IMAGE_NMAX if image_nmax is None
                         else image_nmax)
        cutoff_factor = float(C.CAVITY_STATIC_CUTOFF_FACTOR
                              if cutoff_factor is None else cutoff_factor)
        self.nq_face, self.nq_panel, self.nsrc = nq_face, nq_panel, nsrc
        self.image_nmax, self.cutoff_factor = image_nmax, cutoff_factor
        ni = len(mn_in)
        no = len(mn_out)
        nports = int(np.asarray(Bp).shape[1])
        npanel = nports - ni - no
        if npanel <= 0 or np.asarray(Bs).shape[1] != (len(case.tongue_centers) +
                                                      len(case.te_centers) +
                                                      len(case.le_centers)):
            raise ValueError("cavity static: projection shape mismatch")
        self.ni, self.no, self.npanel = ni, no, npanel
        self._alpha = self.alpha
        self._image_kw = dict(nmax=image_nmax, rfac=cutoff_factor)
        self._compute(Bp, Bs, mn_in, mn_out)

    def _compute(self, Bp, Bs, mn_in, mn_out):
        room = self.room
        case = self.case
        alpha = self.alpha
        L = np.asarray(room.dims, float)
        qi_x, qi_w, qi_H = _face_quad(room, 0, False, case.inlet_wh,
                                      mn_in, self.nq_face)
        qo_x, qo_w, qo_H = _face_quad(room, 0, True, case.outlet_wh,
                                      mn_out, self.nq_face)
        pn_x, pn_w, pn_H = _panel_quad(room, case, self.nq_panel)
        src_cols = _source_columns(room, case, self.nsrc)
        lq = quad_rect(float(case.inlet_wh[0]), float(case.inlet_wh[1]),
                       self.nq_face)[0]
        lqo = quad_rect(float(case.outlet_wh[0]), float(case.outlet_wh[1]),
                        self.nq_face)[0]
        a, b = map(float, case.panel_wh)
        lqp = quad_rect(a, b, self.nq_panel)[0]

        def self_real(x, w, H, local_xy, a_, b_, axis, positive):
            ex = _singular_images(axis, positive)
            K = box_real_kernel(x, x, room.dims, alpha, exclude=ex,
                                **self._image_kw)
            S_other = H.T @ (w[:, None] * K * w[None, :]) @ H
            S_sing = 2.0 * self_K_integral(local_xy, w, H, a_, b_, alpha)
            return S_other + S_sing

        def cross_pp(x, w, H, y, wy, Hy):
            K = box_real_kernel(x, y, room.dims, alpha, **self._image_kw)
            return H.T @ (w[:, None] * K * wy[None, :]) @ Hy

        def cross_ps(x, w, H, cols):
            S = np.zeros((H.shape[1], len(cols)), float)
            for j, (xp, xm, wn) in enumerate(cols):
                Kp = box_real_kernel(x, xp, room.dims, alpha,
                                     **self._image_kw)
                Km = box_real_kernel(x, xm, room.dims, alpha,
                                     **self._image_kw)
                S[:, j] = H.T @ (w * ((Kp @ wn) - (Km @ wn)))
            return S

        S_qq = self_real(qi_x, qi_w, qi_H, lq, float(case.inlet_wh[0]),
                         float(case.inlet_wh[1]), 0, False)
        S_oo = self_real(qo_x, qo_w, qo_H, lqo, float(case.outlet_wh[0]),
                         float(case.outlet_wh[1]), 0, True)
        S_ppp = self_real(pn_x, pn_w, pn_H, lqp, a, b, 2, True)
        S_qi_qo = cross_pp(qi_x, qi_w, qi_H, qo_x, qo_w, qo_H)
        S_qi_pn = cross_pp(qi_x, qi_w, qi_H, pn_x, pn_w, pn_H)
        S_qo_pn = cross_pp(qo_x, qo_w, qo_H, pn_x, pn_w, pn_H)
        ni, no, npn = self.ni, self.no, self.npanel
        S_real_pp = np.zeros((ni + no + npn, ni + no + npn), float)
        S_real_pp[:ni, :ni] = S_qq
        S_real_pp[ni:ni + no, ni:ni + no] = S_oo
        S_real_pp[ni + no:, ni + no:] = S_ppp
        S_real_pp[:ni, ni:ni + no] = S_qi_qo
        S_real_pp[ni:ni + no, :ni] = S_qi_qo.T
        S_real_pp[:ni, ni + no:] = S_qi_pn
        S_real_pp[ni + no:, :ni] = S_qi_pn.T
        S_real_pp[ni:ni + no, ni + no:] = S_qo_pn
        S_real_pp[ni + no:, ni:ni + no] = S_qo_pn.T
        S_real_pp = 0.5 * (S_real_pp + S_real_pp.T)

        S_real_ps = np.zeros((ni + no + npn, len(src_cols)), float)
        S_real_ps[:ni] = cross_ps(qi_x, qi_w, qi_H, src_cols)
        S_real_ps[ni:ni + no] = cross_ps(qo_x, qo_w, qo_H, src_cols)
        S_real_ps[ni + no:] = cross_ps(pn_x, pn_w, pn_H, src_cols)

        self._Bp, self._Bs = Bp, Bs
        self.S_pp = self._total(Bp, Bp, S_real_pp)
        self.S_ps = self._total(Bp, Bs, S_real_ps)

    def _total(self, B, C, S_real):
        m, fn = self.room._basis_cached()
        k2 = (2.0 * np.pi * fn / self.room.c) ** 2
        V = float(np.prod(self.room.dims))
        sel = fn > 0
        q = np.exp(-k2[sel] / (4.0 * self.alpha * self.alpha)) / (V * k2[sel])
        S_recip = (B[sel].T * q[None, :]) @ C[sel]
        S_const = (-1.0 / (4.0 * self.alpha * self.alpha * V)) * np.outer(
            B[0], C[0])
        return np.real(S_recip + S_const) + np.asarray(S_real, float)
