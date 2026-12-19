"""V6 numerical kernel: SI units, exp(+i*omega*t), complex RMS phasors.

Adapted and extended from the V7.0 reference kernel.  It provides passivity
utilities, finite-area rectangular projections, modal cavity Green functions,
modal duct/network primitives, differential core resistance, baffled Rayleigh
radiation, finite-patch Corcos CSD, Goody wall pressure and spectral helpers.
No hardware calibration is implied.
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np
from scipy.special import j0, j1
from scipy.special import beta as beta_fn
from numpy.polynomial.legendre import leggauss

PREF = 20e-6


def herm(A) -> np.ndarray:
    A = np.asarray(A)
    return (A + np.swapaxes(A.conj(), -1, -2)) / 2.0


def passive(A, name: str = "matrix", tol: float = 1e-9,
            batched: bool = False) -> float:
    """Verify Hermitian part is PSD within relative tolerance; never clip."""
    A = np.asarray(A)
    if batched or A.ndim == 3:
        H = herm(A)
        ev = np.linalg.eigvalsh(H)
        # For nearly reactive matrices Re(Y) can vanish to round-off; compare
        # numerical negative eigenvalues against the magnitude of the full
        # matrix, not only the (possibly zero) Hermitian part.
        normH = np.max(np.abs(H), axis=(1, 2))
        normA = np.max(np.abs(A), axis=(1, 2))
        scale = np.maximum(np.maximum(normH, normA), 1e-300)
        mins = ev[:, 0]
        bad = mins < -tol * scale
        if np.any(bad):
            i = int(np.argmax(np.maximum(0.0, -mins / scale)))
            raise ValueError(f"nonpassive {name} at batch {i}: {mins[i]:.3e}")
        return float(np.min(mins))
    H = herm(A)
    ev = np.linalg.eigvalsh(H)
    scale = max(float(np.max(np.abs(A))), float(np.max(np.abs(H))), 1e-300)
    if ev[0] < -tol * scale:
        raise ValueError(f"nonpassive {name}: {ev[0]:.3e}")
    return float(ev[0])


def passive_min_eig(A, batched: bool = False):
    if batched or np.asarray(A).ndim == 3:
        return np.linalg.eigvalsh(herm(A))[:, 0]
    return float(np.linalg.eigvalsh(herm(A))[0])


def quad_rect(w: float, h: float, n: int = 8):
    x, a = leggauss(n)
    u, v = np.meshgrid((x + 1) * w / 2.0, (x + 1) * h / 2.0, indexing="ij")
    return np.column_stack([u.ravel(), v.ravel()]), (np.outer(a, a) * w * h / 4.0).ravel()


def rect_modes(xy, wh, mn) -> np.ndarray:
    w, h = wh
    mn = np.asarray(mn, int)
    scale = np.sqrt((1 + (mn[:, 0] > 0)) * (1 + (mn[:, 1] > 0)))
    xy = np.atleast_2d(xy)
    return (np.cos(np.pi * xy[:, 0, None] * mn[:, 0] / w) *
            np.cos(np.pi * xy[:, 1, None] * mn[:, 1] / h) * scale)


def mode_list(wh, fmax: float, c: float, margin: float = 1.0) -> list[tuple[int, int]]:
    w, h = wh
    lim = margin * fmax
    mmax = int(np.floor(2.0 * w * lim / c + 1e-12)) + 1
    nmax = int(np.floor(2.0 * h * lim / c + 1e-12)) + 1
    out = []
    for m in range(mmax + 1):
        for n in range(nmax + 1):
            if c / 2.0 * np.hypot(m / w, n / h) <= lim + 1e-9:
                out.append((m, n))
    if (0, 0) not in out:
        out.insert(0, (0, 0))
    return out


def centered_overlap(big, mb, small, ms, n: int = 16) -> np.ndarray:
    big = np.asarray(big, float)
    small = np.asarray(small, float)
    if np.any(small > big + 1e-12):
        raise ValueError("section does not fit node")
    xy, wt = quad_rect(*small, n)
    a = rect_modes(xy, small, ms)
    b = rect_modes(xy + (big - small) / 2.0, big, mb)
    return (a.T * wt) @ b / np.prod(small)


def duct_Y(f, wh, mn, L: float, rho: float, c: float, loss: float = 0.02,
           rho_eff=None, K_eff=None):
    """Uniform-section modal two-port admittance (stationary medium)."""
    if min(L, rho, c, loss) <= 0:
        raise ValueError("nonpositive duct input")
    farr = np.asarray(f, float)
    scalar = farr.ndim == 0
    fvec = np.atleast_1d(farr)
    if np.any(fvec <= 0):
        raise ValueError("frequency must be positive")
    w = 2.0 * np.pi * fvec
    mn = np.asarray(mn, float)
    if mn.ndim == 1:
        mn = mn[None, :]
    A = float(np.prod(wh))
    rr = complex(rho if rho_eff is None else rho_eff)
    KK = complex(rho * c * c / (1.0 - 1j * loss) ** 2 if K_eff is None else K_eff)
    if rr.real <= 0 or KK.real <= 0 or not np.isfinite(rr.real) or not np.isfinite(KK.real):
        raise ValueError("invalid effective fluid")
    kt2 = np.sum((np.pi * mn / np.asarray(wh, float)) ** 2, axis=1)
    kz = np.sqrt((w[:, None] ** 2) * rr / KK - kt2[None, :] + 0j)
    kz = np.where(kz.imag > 0, -kz, kz)
    gamma = 1j * kz
    yc = A * kz / (rr * w[:, None])
    z = np.exp(-gamma * L)
    den = -np.expm1(-2.0 * gamma * L)
    if np.any(np.abs(den) < 1e-300):
        raise ValueError("singular lossless duct segment; supply loss")
    a = yc * (1.0 + z * z) / den
    b = -2.0 * yc * z / den
    m = len(mn)
    Y = np.zeros((len(fvec), 2 * m, 2 * m), complex)
    idx = np.arange(m)
    Y[:, idx, idx] = a
    Y[:, idx, idx + m] = b
    Y[:, idx + m, idx] = b
    Y[:, idx + m, idx + m] = a
    passive(Y, "duct", batched=True)
    return Y[0] if scalar else Y


def resistance_Y(R: float, nmodes: int) -> np.ndarray:
    if R <= 0:
        raise ValueError("R must be positive")
    I = np.eye(nmodes) / R
    return np.block([[I, -I], [-I, I]])


def differential_R(dp_fn, Q: float, rel: float = 1e-4) -> float:
    """Incremental acoustic resistance d(dp)/dQ at mean flow Q [Pa s/m^3]."""
    if not np.isfinite(Q) or Q < 0:
        raise ValueError("Q must be nonnegative")
    if Q == 0.0:
        h = max(rel, 1e-7)
        R = (dp_fn(h) - dp_fn(0.0)) / h
    else:
        h = max(rel * Q, 1e-8)
        lo = max(0.0, Q - h)
        hi = Q + h
        R = (dp_fn(hi) - dp_fn(lo)) / (hi - lo)
    if not np.isfinite(R) or R < 0:
        raise ValueError("negative differential resistance")
    return float(R)


def slit_effective(f, gap: float, porosity: float, rho: float = 1.2,
                   mu: float = 1.81e-5, alpha: float = 2.2e-5,
                   p0: float = 101325.0, gamma: float = 1.4):
    if gap <= 0 or not (0.0 < porosity <= 1.0):
        raise ValueError("bad core geometry")
    farr = np.atleast_1d(np.asarray(f, float))
    if np.any(farr <= 0):
        raise ValueError("frequency must be positive")
    w = 2.0 * np.pi * farr
    zv = (1.0 + 1j) * gap / 2.0 / np.sqrt(2.0 * mu / (rho * w))
    zt = (1.0 + 1j) * gap / 2.0 / np.sqrt(2.0 * alpha / w)
    rv = rho / (1.0 - np.tanh(zv) / zv) / porosity
    kk = gamma * p0 / (1.0 + (gamma - 1.0) * np.tanh(zt) / zt) / porosity
    return rv, kk


def surface_radiation(f, points, weights, shape, mic, rho: float, c: float):
    """Baffled Rayleigh radiation in a half-space (scalar/array frequency)."""
    points = np.asarray(points, float)
    weights = np.asarray(weights, float)
    shape = np.asarray(shape, float)
    mic = np.asarray(mic, float)
    farr = np.asarray(f, float)
    scalar = farr.ndim == 0
    fvec = np.atleast_1d(farr)
    if np.any(fvec <= 0) or np.any(weights <= 0):
        raise ValueError("frequency/weights must be positive")
    if shape.ndim == 1:
        shape = shape[:, None]
    A = float(weights.sum())
    k = 2.0 * np.pi * fvec / c
    w = 2.0 * np.pi * fvec
    rr = np.linalg.norm(points[:, None, :] - points[None, :, :], axis=2)
    re = k[:, None, None] * np.sinc(k[:, None, None] * rr[None, :, :] / np.pi)
    im = np.zeros((len(fvec), len(points), len(points)))
    non = rr > 0
    cosr = np.cos(k[:, None, None] * rr[None, :, :]) / np.where(non, rr, 1.0)[None, :, :]
    im[:, non] = cosr[:, non]
    diag_self = 2.0 / np.sqrt(weights / np.pi)
    idx = np.arange(len(points))
    im[:, idx, idx] = diag_self[None, :]
    M = (weights[:, None] * shape) / A
    Z = (rho * w[:, None, None] / (2.0 * np.pi)) * np.einsum(
        "ip,fij,jq->fpq", M, re + 1j * im, M, optimize=True)
    passive(Z, "radiation", batched=True)
    r = np.linalg.norm(points - mic[None, :], axis=1)
    if np.min(r) < 1e-5:
        raise ValueError("microphone too close to radiating surface")
    kernel = np.exp(-1j * k[:, None] * r[None, :]) / r[None, :]
    h = (1j * rho * w[:, None] / (2.0 * np.pi)) * np.einsum(
        "fi,iq->fq", kernel, M, optimize=True)
    if scalar:
        return Z[0], h[0]
    return Z, h


@dataclass(frozen=True)
class Room:
    """Rigid-wall rectangular analytic cavity with zero-order compliance."""
    dims: tuple
    f_modes: float
    c: float = 343.0
    rho: float = 1.2
    zeta: float = 0.06
    zeta0: float = 0.12

    def basis(self):
        L = np.asarray(self.dims, float)
        nmax = np.floor(2.0 * L * self.f_modes / self.c).astype(int)
        m = np.indices(tuple(nmax + 1)).reshape(3, -1).T
        f = self.c / 2.0 * np.linalg.norm(m / L, axis=1)
        sel = f <= self.f_modes + 1e-9
        modes = m[sel]
        fn = f[sel]
        order = np.lexsort((modes[:, 2], modes[:, 1], modes[:, 0], fn))
        return modes[order], fn[order]

    def _basis_cached(self):
        cache = getattr(self, "_cache", None)
        if cache is None:
            m, fn = self.basis()
            cache = (m, fn)
            object.__setattr__(self, "_cache", cache)
        return cache

    def phi(self, xyz) -> np.ndarray:
        m, _ = self._basis_cached()
        L = np.asarray(self.dims, float)
        xyz = np.atleast_2d(np.asarray(xyz, float))
        if np.any(xyz < -1e-10) or np.any(xyz > L + 1e-10):
            raise ValueError("source or port outside room")
        scale = np.prod(np.sqrt(1.0 + (m > 0)), axis=1)
        raw = np.prod(np.cos(np.pi * xyz[:, None, :] * m[None, :, :] / L),
                      axis=2)
        return raw * scale[None, :]

    def weights(self, f) -> np.ndarray:
        m, fn = self._basis_cached()
        farr = np.atleast_1d(np.asarray(f, float))
        if np.any(farr <= 0):
            raise ValueError("frequency must be positive")
        w = 2.0 * np.pi * farr
        wn = 2.0 * np.pi * fn
        d = wn[None, :] ** 2 - w[:, None] ** 2 + \
            2j * self.zeta * wn[None, :] * w[:, None]
        z = fn == 0
        if np.any(z):
            d[:, z] = -w[:, None] ** 2 + 1j * self.zeta0 * w[:, None] ** 2
        return (1j * w[:, None] * self.rho * self.c ** 2 /
                (np.prod(self.dims) * d))

    def green(self, f, B, C=None, static_matrix=None) -> np.ndarray:
        """Modal cavity Green matrix, optionally with static/Ewald subtraction.

        ``static_matrix`` is the projected static Neumann-box Green matrix S
        (real, shape ncol_B x ncol_C).  The truncated modal series contains the
        slowly converging high-mode tail ``i*w*rho * sum_{m!=0} B_m C_m /
        (V*k_m^2)``; adding ``i*w*rho*(S - tail_truncated)`` replaces the
        truncated tail by the exact Ewald static value and removes the 1/r
        self-singularity of the modal sum.  With ``static_matrix=None`` the raw
        truncated modal sum is returned (used for legacy/diagnostic calls).
        """
        C = B if C is None else C
        B = np.asarray(B)
        C = np.asarray(C)
        if B.ndim == 1:
            B = B[:, None]
        if C.ndim == 1:
            C = C[:, None]
        farr = np.asarray(f, float)
        scalar = farr.ndim == 0
        fvec = np.atleast_1d(farr)
        g = self.weights(fvec)
        G = np.einsum("fm,mp,mq->fpq", g, B, C, optimize=True)
        if static_matrix is not None:
            m, fn = self._basis_cached()
            k2 = (2.0 * np.pi * fn / self.c) ** 2
            sel = fn > 0
            V = float(np.prod(self.dims))
            tail = np.einsum("mp,mq,m->pq", B[sel], C[sel],
                             1.0 / (V * k2[sel]), optimize=True)
            w = 2.0 * np.pi * fvec
            corr = (1j * w * self.rho)[:, None, None] * (
                np.asarray(static_matrix, float)[None, :, :] - tail[None, :, :])
            G = G + corr
        if scalar:
            return G[0]
        return G


def projection(room: Room, xyz, wt, shape) -> np.ndarray:
    return room.phi(xyz).T @ (wt[:, None] * shape) / wt.sum()


def _avg_exp(kappa, phase, lo, hi):
    """Average of exp(i*(kappa*x + phase)) over x in [lo, hi] (stable)."""
    mid = 0.5 * (lo + hi)
    length = hi - lo
    return np.exp(1j * (kappa * mid + phase)) * np.sinc(
        np.asarray(kappa) * length / (2.0 * np.pi))


def face_projection(room: Room, axis: int, positive: bool, wh, mn) -> np.ndarray:
    """Exact area-averaged modal projection of a rectangular duct face.

    The Gauss quadrature nodes of ``face`` alias high room modes when a face
    is only a fraction of the box cross-section; the product of cosines is
    integrated analytically instead (same convention as ``projection`` but
    without quadrature alias).
    """
    axis = int(axis)
    other = [i for i in range(3) if i != axis]
    L = np.asarray(room.dims, float)
    w0, w1 = map(float, wh)
    if w0 > L[other[0]] + 1e-12 or w1 > L[other[1]] + 1e-12:
        raise ValueError("face too large")
    m, _ = room._basis_cached()
    mn = np.asarray(mn, int)
    kshape0 = np.pi * mn[:, 0] / w0
    kshape1 = np.pi * mn[:, 1] / w1
    sc = np.sqrt((1 + (mn[:, 0] > 0)) * (1 + (mn[:, 1] > 0)))
    k0 = np.pi * m[:, other[0]] / L[other[0]]
    k1 = np.pi * m[:, other[1]] / L[other[1]]
    off0 = (L[other[0]] - w0) / 2.0
    off1 = (L[other[1]] - w1) / 2.0
    I0 = 0.5 * np.real(
        _avg_exp(k0[:, None] + kshape0[None, :], k0[:, None] * off0, 0.0, w0) +
        _avg_exp(k0[:, None] - kshape0[None, :], k0[:, None] * off0, 0.0, w0))
    I1 = 0.5 * np.real(
        _avg_exp(k1[:, None] + kshape1[None, :], k1[:, None] * off1, 0.0, w1) +
        _avg_exp(k1[:, None] - kshape1[None, :], k1[:, None] * off1, 0.0, w1))
    scale = np.prod(np.sqrt(1.0 + (m > 0)), axis=1)
    normal_cos = np.cos(np.pi * m[:, axis] * (1.0 if positive else 0.0))
    return (scale * normal_cos)[:, None] * I0 * I1 * sc[None, :]


def panel_projection(room: Room, panel_wh, mode_mn) -> np.ndarray:
    """Exact modal projection of simply-supported panel modes on z=Lz."""
    L = np.asarray(room.dims, float)
    a, b = map(float, panel_wh)
    if a > L[0] + 1e-12 or b > L[1] + 1e-12:
        raise ValueError("panel exceeds cavity face")
    m, _ = room._basis_cached()
    mn = np.asarray(mode_mn, float)
    x0 = (L[0] - a) / 2.0
    y0 = (L[1] - b) / 2.0
    kx = np.pi * m[:, 0] / L[0]
    ky = np.pi * m[:, 1] / L[1]
    kz = np.pi * m[:, 2] / L[2]
    scale = np.prod(np.sqrt(1.0 + (m > 0)), axis=1)
    out = np.zeros((len(m), len(mn)), float)
    for col, (p, q) in enumerate(mn):
        ksx = np.pi * p / a
        ksy = np.pi * q / b
        Ix = 0.5 * np.imag(
            _avg_exp(ksx + kx, -ksx * x0, x0, x0 + a) +
            _avg_exp(ksx - kx, -ksx * x0, x0, x0 + a))
        Iy = 0.5 * np.imag(
            _avg_exp(ksy + ky, -ksy * y0, y0, y0 + b) +
            _avg_exp(ksy - ky, -ksy * y0, y0, y0 + b))
        out[:, col] = 2.0 * scale * np.cos(kz * L[2]) * Ix * Iy
    return out


def face(room: Room, axis: int, positive: bool, wh, mn, n: int = 8):
    axis = int(axis)
    other = [i for i in range(3) if i != axis]
    L = np.asarray(room.dims, float)
    if np.any(np.asarray(wh) > L[other] + 1e-12):
        raise ValueError("face too large")
    xy, wt = quad_rect(*wh, n)
    xyz = np.zeros((len(xy), 3))
    xyz[:, axis] = L[axis] if positive else 0.0
    xyz[:, other] = xy + (L[other] - wh) / 2.0
    shape = rect_modes(xy, wh, mn)
    return xyz, wt, shape, face_projection(room, axis, positive, wh, mn)


def dipole_projection(room: Room, centers, normals, separation) -> np.ndarray:
    x = np.asarray(centers, float)
    n = np.asarray(normals, float)
    d = np.asarray(separation, float)
    if x.ndim != 2 or n.shape != x.shape or d.shape != (len(x),):
        raise ValueError("dipole arrays")
    if np.any(d <= 0) or not np.allclose(np.linalg.norm(n, axis=1), 1.0):
        raise ValueError("dipoles")
    return (room.phi(x + n * d[:, None] / 2.0) -
            room.phi(x - n * d[:, None] / 2.0)).T


def finite_area_dipole_projection(room: Room, centers, sides, normals,
                                  separation, nq: int = 2) -> np.ndarray:
    """Area-averaged finite-patch dipole projection.

    For axis-aligned patch normals (the model layout) the two in-plane cosine
    integrals are evaluated analytically; a high-order Gauss quadrature
    fallback is kept for general oblique normals.  Averaging the two-point
    dipole projection over the physical patch gives the compact-dipole limit
    and decays high-mode coupling through finite-area sinc factors.
    """
    x = np.asarray(centers, float)
    n = np.asarray(normals, float)
    s = np.asarray(sides, float)
    d = np.asarray(separation, float)
    if x.ndim != 2 or n.shape != x.shape or s.shape != (len(x), 2):
        raise ValueError("finite patch dipole arrays")
    if d.shape == ():
        d = np.full(len(x), float(d))
    if d.shape != (len(x),) or np.any(d <= 0) or np.any(s <= 0):
        raise ValueError("finite patch dipole geometry")
    if not np.allclose(np.linalg.norm(n, axis=1), 1.0):
        raise ValueError("dipoles")
    m, _ = room._basis_cached()
    out = np.zeros((len(m), len(x)), float)
    axis_aligned = np.max(np.abs(n), axis=1) > 0.999999
    if np.all(axis_aligned):
        L = np.asarray(room.dims, float)
        scale = np.prod(np.sqrt(1.0 + (m > 0)), axis=1)
        for i in range(len(x)):
            ax = int(np.argmax(np.abs(n[i])))
            tang = (1, 2) if ax == 0 else ((0, 2) if ax == 1 else (0, 1))
            fac = np.ones(len(m), float)
            for t, si in zip(tang, (0, 1)):
                kt = np.pi * m[:, t] / L[t]
                fac *= np.cos(kt * x[i, t]) * np.sinc(
                    kt * s[i, si] / (2.0 * np.pi))
            ka = np.pi * m[:, ax] / L[ax]
            delta = n[i, ax] * d[i] / 2.0
            diff = -2.0 * np.sin(ka * x[i, ax]) * np.sin(ka * delta)
            out[:, i] = scale * fac * diff
        return out
    # general oblique normals: Gauss-Legendre area quadrature
    xi, wi = leggauss(max(int(nq), 8))
    xi = xi / 2.0
    wi = wi / 2.0
    for i in range(len(x)):
        if abs(n[i, 1]) > 0.5:
            e1 = np.array([1.0, 0.0, 0.0])
            e2 = np.array([0.0, 0.0, 1.0])
        elif abs(n[i, 0]) > 0.5:
            e1 = np.array([0.0, 1.0, 0.0])
            e2 = np.array([0.0, 0.0, 1.0])
        else:
            e1 = np.array([1.0, 0.0, 0.0])
            e2 = np.array([0.0, 1.0, 0.0])
        e1 = e1 - n[i] * np.dot(e1, n[i])
        e2 = e2 - n[i] * np.dot(e2, n[i])
        e1 /= np.linalg.norm(e1)
        e2 /= np.linalg.norm(e2)
        acc = np.zeros(len(m), float)
        for a, wa in zip(xi, wi):
            for b, wb in zip(xi, wi):
                p = x[i] + e1 * (a * s[i, 0]) + e2 * (b * s[i, 1])
                acc += wa * wb * (
                    room.phi(p + n[i] * d[i] / 2.0)[0] -
                    room.phi(p - n[i] * d[i] / 2.0)[0])
        out[:, i] = acc
    return out


def plate_mode_shapes(panel_wh, mode_mn, xyz_xy):
    a, b = panel_wh
    mn = np.asarray(mode_mn, float)
    xy = np.atleast_2d(xyz_xy)
    return 2.0 * np.sin(np.pi * xy[:, 0, None] * mn[:, 0] / a) * \
        np.sin(np.pi * xy[:, 1, None] * mn[:, 1] / b)


def panel_modes(panel_wh, thickness: float, E: float, rhos: float, nu: float,
                n_mode: int = 3, rib_factor: float = 1.0,
                mount_stiffness_rel: float = 1.0):
    a, b = panel_wh
    A = a * b
    mn = np.array([(m, n) for m in range(1, n_mode + 1)
                   for n in range(1, n_mode + 1)], float)
    D = E * thickness ** 3 / (12.0 * (1.0 - nu ** 2)) * rib_factor
    mass = rhos * thickness * A
    wn = np.sqrt(D / (rhos * thickness)) * np.sum(
        (np.pi * mn / np.asarray(panel_wh)) ** 2, axis=1)
    wn = wn * np.sqrt(max(mount_stiffness_rel, 1e-12))
    return mn, wn, mass, D


def panel_surface(f, room: Room, panel_wh, thickness: float, E: float,
                  rhos: float, nu: float, zeta: float, mic, n_mode: int = 3,
                  nq: int = 10, rib_factor: float = 1.0,
                  mount_stiffness_rel: float = 1.0, z_offset: float | None = None):
    """Equivalent simply-supported panel on top cavity wall z=Lz.

    Returns (Bpnl, Y(f), h(f), area, wn, metadata).  Z = Zmech + Zrad, so the
    panel is a real two-way acoustic port (Ypanel -> 0 degenerates to rigid).
    """
    farr = np.atleast_1d(np.asarray(f, float))
    a, b = map(float, panel_wh)
    L = np.asarray(room.dims, float)
    if a > L[0] + 1e-12 or b > L[1] + 1e-12:
        raise ValueError("panel exceeds cavity face")
    xy, wt = quad_rect(a, b, nq)
    x0, y0 = (L[0] - a) / 2.0, (L[1] - b) / 2.0
    z0 = L[2] if z_offset is None else float(z_offset)
    xyz = np.column_stack([xy[:, 0] + x0, xy[:, 1] + y0, np.full(len(xy), z0)])
    mn, wn, mass, D = panel_modes((a, b), thickness, E, rhos, nu, n_mode,
                                  rib_factor, mount_stiffness_rel)
    shp = plate_mode_shapes((a, b), mn, xy)
    w = 2.0 * np.pi * farr
    Zm = (2.0 * zeta * mass * wn[None, :] +
          1j * mass * (w[:, None] - wn[None, :] ** 2 / w[:, None])) / (a * b) ** 2
    Zrad, h = surface_radiation(farr, xyz, wt, shp, mic, room.rho, room.c)
    Z = np.zeros((len(farr), len(wn), len(wn)), complex)
    idx = np.arange(len(wn))
    Z[:, idx, idx] = Zm
    Z += Zrad
    passive(Z, "panel impedance", batched=True)
    Y = np.linalg.solve(Z, np.broadcast_to(np.eye(len(wn)),
                                           (len(farr), len(wn), len(wn))))
    Bp = panel_projection(room, (a, b), mn)
    return Bp, Y, h, a * b, wn, dict(xyz=xyz, weights=wt, shape=shp,
                                      modal_mass=mass, D=D, z_plane=z0)


def corcos_force_csd(f, xyz, areas, wall_psd, Uc: float,
                     ax: float = 0.10, az: float = 0.70) -> np.ndarray:
    """Centroid point-patch Corcos CSD comparator (caller supplies one f)."""
    x = np.asarray(xyz, float)
    a = np.asarray(areas, float)
    s = np.asarray(wall_psd, float)
    if Uc <= 0 or np.any(s < 0) or np.any(a <= 0):
        raise ValueError("CSD input")
    dx = x[:, None, 0] - x[None, :, 0]
    dz = x[:, None, 2] - x[None, :, 2]
    k = 2.0 * np.pi * f / Uc
    K = np.exp(-k * (ax * abs(dx) + az * abs(dz)) - 1j * k * dx)
    v = a * np.sqrt(s)
    C = v[:, None] * K * v[None, :]
    passive(C, "force CSD")
    return C


def corcos_line_integral(centers, lengths, k: float, alpha: float,
                         convecting: bool, nq: int = 6) -> np.ndarray:
    """Exact finite-patch double line integral of the Corcos kernel.

    Implements ∫_{I_i}∫_{I_j} exp(-p|x-x'|) * exp(-i k_c (x-x')) dx dx'
    for convecting directions (signed convective phase, p=k*alpha>0) or the
    non-convecting (real, symmetric) limit.  The pair integral is evaluated
    analytically with only decaying exponentials, so it is exact for all
    k*L and Hermitian to machine precision.  ``nq`` is retained for API
    compatibility and is unused.
    """
    c = np.asarray(centers, float)
    L = np.asarray(lengths, float)
    if c.ndim != 1 or L.shape != c.shape or np.any(L <= 0):
        raise ValueError("corcos_line_integral intervals")
    if k < 0 or alpha <= 0:
        raise ValueError("corcos_line_integral requires k>=0 and alpha>0")
    a = c - L / 2.0
    b = c + L / 2.0
    if k == 0.0:
        return np.outer(L, L).astype(complex)
    g = complex(k * alpha, k if convecting else 0.0)
    Q = _line_pair_integral(a, b, g)
    if convecting:
        return Q + Q.conj().T
    return Q + Q.T


def corcos_force_csd_integral(f, patch_centers, patch_sides, wall_psd, Uc: float,
                              ax: float = 0.10, az: float = 0.70,
                              nq: int = 6) -> np.ndarray:
    """Finite-patch area double-integrated Corcos force CSD [N^2/Hz].

    Patches lie in a plane parallel to x-z.  The separable Corcos kernel makes
    the 4D area integral the exact product of 1D double integrals.
    """
    centers = np.asarray(patch_centers, float)
    sides = np.asarray(patch_sides, float)
    s = np.asarray(wall_psd, float)
    if centers.ndim != 2 or centers.shape[1] != 3 or sides.shape != (len(centers), 2):
        raise ValueError("patch arrays")
    if Uc <= 0 or ax < 0 or az < 0 or np.any(s < 0) or np.any(sides <= 0):
        raise ValueError("CSD input")
    k = 2.0 * np.pi * f / Uc
    gx = corcos_line_integral(centers[:, 0], sides[:, 0], k, ax, True, nq)
    gz = corcos_line_integral(centers[:, 2], sides[:, 1], k, az, False, nq)
    v = np.sqrt(s)
    C = gx * gz * v[:, None] * v[None, :]
    C = (C + C.conj().T) / 2.0
    passive(C, "integrated Corcos CSD", tol=1e-8)
    return C


def force_to_q(f, force, rho: float, d):
    return np.asarray(force, complex) / (1j * 2.0 * np.pi * f * rho * np.asarray(d, float))


def force_csd_to_q(f, C, rho: float, d):
    C = np.asarray(C, complex)
    d_arr = np.asarray(d, float)
    if d_arr.ndim == 0:
        d_arr = np.full(C.shape[0], float(d_arr))
    v = 1.0 / (1j * 2.0 * np.pi * f * rho * d_arr)
    S = v[:, None] * C * v.conj()[None, :]
    S = (S + S.conj().T) / 2.0
    passive(S, "q CSD", tol=1e-8)
    return S


def source_power(Z, S) -> float:
    Z = np.asarray(Z, complex)
    S = np.asarray(S, complex)
    val = float(np.trace(herm(Z) @ S).real)
    if val < -1e-10 * max(np.linalg.norm(herm(Z), 2) * np.linalg.norm(S, 2), 1e-300):
        raise ValueError("negative complex source power")
    return max(val, 0.0)


def microphone_psd(H, S) -> float:
    H = np.asarray(H, complex)
    S = np.asarray(S, complex)
    y = float((H @ S @ H.conj()).real)
    scale = max(np.linalg.norm(H) ** 2 * np.linalg.norm(S), 1e-300)
    if y < -1e-10 * scale:
        raise ValueError("negative microphone PSD")
    return max(y, 0.0)


def goody(f, U, delta, tau, nu: float, rho: float) -> np.ndarray:
    """Goody (2004) ZPG smooth attached TBL wall-pressure PSD [Pa^2/Hz]."""
    U = np.asarray(U, float)
    delta = np.asarray(delta, float)
    tau = np.asarray(tau, float)
    if np.any(U <= 0) or np.any(delta <= 0) or np.any(tau <= 0):
        raise ValueError("boundary layer")
    farr = np.asarray(f, float)
    RT = delta * tau / (rho * nu * U)
    x = np.maximum(2.0 * np.pi * farr * delta / U, 1e-300)
    return 2.0 * np.pi * tau * tau * delta / U * 3.0 * x * x / (
        (x ** 0.75 + 0.5) ** 3.7 + (1.1 * RT ** (-0.57) * x) ** 7)


def pressure_shape(f, U: float, ell: float, Cp: float, rho: float) -> np.ndarray:
    if U <= 0 or ell <= 0 or Cp < 0:
        raise ValueError("pressure shape")
    tau = ell / U
    farr = np.atleast_1d(np.asarray(f, float))
    norm = 2.0 * np.pi * tau / (0.5 * beta_fn(0.5, 1.0 / 3.0))
    return (Cp * 0.5 * rho * U * U) ** 2 * norm / \
        (1.0 + (2.0 * np.pi * farr * tau) ** 2) ** (5.0 / 6.0)


def parallel_strips(Q, A, K, rho: float):
    A = np.asarray(A, float)
    K = np.asarray(K, float)
    if Q <= 0 or np.any(A <= 0) or np.any(K <= 0):
        raise ValueError("strip flow")
    dp = rho / 2.0 * (Q / np.sum(A / np.sqrt(K))) ** 2
    u = np.sqrt(2.0 * dp / (rho * K))
    if not np.isclose(A @ u, Q, rtol=1e-10, atol=1e-14):
        raise AssertionError("strip mass conservation")
    return u, dp


def attached_boundary_layer(U, x, nu: float, rho: float, theta0: float):
    U = np.asarray(U, float)
    x = np.asarray(x, float)
    if len(U) != len(x) or np.any(U <= 0) or np.any(np.diff(x) <= 0) or x[0] <= 0:
        raise ValueError("BL domain")
    grad = np.gradient(U, x)
    H = 1.4
    Re = U * x / nu
    Cf = 0.0592 * np.maximum(Re, 1e-12) ** (-0.2)
    theta = np.empty(len(x))
    theta[0] = theta0
    for j in range(len(x) - 1):
        rhs = Cf[j] / 2.0 - (H + 2.0) * theta[j] * grad[j] / U[j]
        theta[j + 1] = theta[j] + rhs * (x[j + 1] - x[j])
        if theta[j + 1] <= 0:
            raise ValueError("BL integration requires refinement")
    tau = 0.5 * rho * U ** 2 * Cf
    beta = -rho * U * grad * H * theta / tau
    return dict(theta=theta, delta=theta * 8.0, tau=tau, beta=beta,
                Cf=Cf, Re=Re, zpg_candidate=(np.abs(beta) < 0.5) & (Re > 1e5))


def attached_wake_amplitude(Ue, width, drag_per_span, rho):
    """Momentum-conserving low-deficit branch of an isolated Gaussian wake.

    The Gaussian wake u(y)=Ue[1-a*exp(-y^2/w^2)] has momentum deficit
    D' = rho*Ue^2*w*sqrt(pi)*(a - a^2/sqrt(2)).  Solving on the branch
    continuously connected to a=0 (a <= 1/sqrt(2)) gives
    a = 2m/(1+sqrt(1-2*sqrt(2)*m)), m = D'/(rho*Ue^2*w*sqrt(pi)).
    width and drag_per_span MUST come from an independently valid closure;
    no clipping/widening is applied.  m > 1/(2*sqrt(2)) raises ValueError
    (the attached branch is infeasible; a separated-flow closure is needed).
    """
    U, w, D = np.broadcast_arrays(
        np.asarray(Ue, float), np.asarray(width, float),
        np.asarray(drag_per_span, float))
    if (not np.isfinite(rho) or rho <= 0 or
            not np.all(np.isfinite([U, w, D])) or
            np.any(U <= 0) or np.any(w <= 0) or np.any(D < 0)):
        raise ValueError("wake input domain")
    m = D / (rho * U ** 2 * w * np.sqrt(np.pi))
    disc = 1.0 - 2.0 * np.sqrt(2.0) * m
    if np.any(disc < -1e-12):
        raise ValueError(
            "attached Gaussian branch infeasible; separated-flow closure required")
    return 2.0 * m / (1.0 + np.sqrt(np.maximum(disc, 0.0)))


def wake_drag(U, w, a, rho):
    """Spanwise momentum deficit [N/m] of the Gaussian wake profile."""
    return rho * np.asarray(U) ** 2 * np.asarray(w) * np.sqrt(np.pi) * (
        np.asarray(a) - np.asarray(a) ** 2 / np.sqrt(2.0))


def wake_tone(f, order: int, Z: int, Ue, Ut, chord, delta, gap, pitch, areas,
              rho: float, nu: float, theta_blade=None, loads=None,
              Cload: float = 1.0, Cp_potential: float = 0.0,
              response_length=None, wake_model: str = "momentum_gaussian_v2",
              theta_w=None, wake_width_m=None, width_theta_factor: float = 4.0,
              two_sided_theta_factor: float = 2.0,
              eddy_nu_factor: float = 0.01):
    """Distributed wake/tongue force phasors per patch [N RMS].

    wake_model="legacy_cd" reproduces the frozen V6 fixed-Cd guard for
    ablation/impact assessment.  wake_model="momentum_gaussian_v2" derives
    the wake amplitude a(x) from the momentum deficit D'=rho*Ue^2*theta_w
    (theta_w is the TOTAL two-sided wake momentum thickness) and the diffusing
    width w(x); the harmonic content follows the projection-consistent
    Fourier form sqrt(2*pi)*Ue*a(x)*(w(x)/s)*exp(-(pi*k*w/(Z*s))^2).
    """
    Ue, Ut, delta, gap, areas = np.broadcast_arrays(
        np.asarray(Ue, float), np.asarray(Ut, float), np.asarray(delta, float),
        np.asarray(gap, float), np.asarray(areas, float))
    if np.any(Ue <= 0) or np.any(Ut <= 0) or np.any(gap <= 0):
        raise ValueError("wake")
    Uc = 0.8 * Ue
    if wake_model == "legacy_cd":
        w0 = delta / 2.0
        nue = nu + 0.01 * Ue * delta
        Cd = 0.025
        du0 = 0.5 * Cd * chord * Ue / w0
        if np.any(du0 > Ue):
            raise ValueError("wake deficit outside model range")
        width = np.sqrt(w0 * w0 + 4.0 * nue * gap / Uc)
        du = du0 * w0 / width
    elif wake_model in ("momentum_gaussian_v2", "momentum"):
        theta_te = delta / 8.0  # attached_boundary_layer: delta = 8*theta
        th_w = (two_sided_theta_factor * theta_te if theta_w is None
                else np.asarray(theta_w, float))
        th_w, _ = np.broadcast_arrays(th_w, Ue)
        if wake_width_m is None:
            w0 = width_theta_factor * theta_te
        else:
            w0, _ = np.broadcast_arrays(np.asarray(wake_width_m, float), Ue)
        if np.any(th_w < 0) or np.any(w0 <= 0):
            raise ValueError("wake input domain")
        nue = nu + eddy_nu_factor * Ue * delta
        width = np.sqrt(w0 * w0 + 4.0 * nue * gap / Uc)
        drag = rho * Ue ** 2 * th_w
        a = attached_wake_amplitude(Ue, width, drag, rho)
        du = Ue * a
    else:
        raise ValueError(f"unknown wake_model {wake_model!r}")
    j = order / Z
    omega = 2.0 * np.pi * f
    u = np.sqrt(2.0 * np.pi) * du * width / pitch * \
        np.exp(-(np.pi * j * width / pitch) ** 2 - 1j * omega * gap / Uc)
    fac = 1.0 if order % Z == 0 else 0.0
    if theta_blade is not None:
        th = np.asarray(theta_blade, float)
        L = np.asarray(loads, float)
        if th.shape != L.shape or len(th) == 0:
            raise ValueError("blade array mismatch")
        fac = np.sum(L * np.exp(-1j * order * th)) / np.sum(L)
    sigma = np.pi * f * (chord if response_length is None else response_length) / Ut
    p = 0.5 * rho * Ut * u * (j0(sigma) - 1j * j1(sigma)) * Cload
    R = pitch * Z / (2.0 * np.pi)
    p = p + 0.5 * rho * Ut ** 2 * Cp_potential * (R / (R + gap)) ** abs(order) / np.sqrt(2.0)
    return fac * p * areas


def wake_state(Ue, delta, gap, rho, nu: float = 1.5e-5, theta_w=None,
               wake_width_m=None, width_theta_factor: float = 4.0,
               two_sided_theta_factor: float = 2.0,
               eddy_nu_factor: float = 0.01) -> dict:
    """Diagnostic wake state (width, amplitude, momentum residual) [no tones]."""
    Ue, delta, gap = np.broadcast_arrays(
        np.asarray(Ue, float), np.asarray(delta, float), np.asarray(gap, float))
    theta_te = delta / 8.0
    th_w = (two_sided_theta_factor * theta_te if theta_w is None
            else np.asarray(theta_w, float))
    w0 = (width_theta_factor * theta_te if wake_width_m is None
          else np.asarray(wake_width_m, float))
    Uc = 0.8 * Ue
    nue = nu + eddy_nu_factor * Ue * delta
    width = np.sqrt(w0 * w0 + 4.0 * nue * gap / Uc)
    drag = rho * Ue ** 2 * th_w
    m = drag / (rho * Ue ** 2 * width * np.sqrt(np.pi))
    disc = 1.0 - 2.0 * np.sqrt(2.0) * m
    feasible = bool(np.all(disc >= -1e-12))
    if not feasible:
        return dict(feasible=False, width_m=width, deficit_ratio=np.nan,
                    momentum_residual_rel=np.nan, drag_per_span_N_m=drag,
                    theta_w_m=th_w, w0_m=w0, m=float(np.max(m)))
    a = 2.0 * m / (1.0 + np.sqrt(np.maximum(disc, 0.0)))
    drag_back = wake_drag(Ue, width, a, rho)
    resid = float(np.max(np.abs(drag_back - drag) /
                         np.maximum(np.abs(drag), 1e-300)))
    return dict(feasible=True, width_m=width, deficit_ratio=a,
                momentum_residual_rel=resid, drag_per_span_N_m=drag,
                theta_w_m=th_w, w0_m=w0, m=float(np.max(m)),
                width_to_pitch=width)


def rotor_mount_response(f, M, K, C, B, F, T):
    w = 2.0 * np.pi * f
    M = np.asarray(M, float)
    K = np.asarray(K, float)
    C = np.asarray(C, float)
    for A, name in ((M, "M"), (K, "K"), (C, "C")):
        if not np.allclose(A, A.T) or np.linalg.eigvalsh(A).min() < -1e-12:
            raise ValueError(name)
    drive = np.asarray(B) @ np.asarray(F)
    x = np.linalg.solve(K - w * w * M + 1j * w * C, drive)
    power = float(np.vdot(1j * w * x, drive).real)
    return np.asarray(T) @ x, power


def line_bins(f, psd, tones, df: float = 4.0) -> np.ndarray:
    f = np.asarray(f, float)
    psd = np.asarray(psd, float)
    if len(f) < 2 or not np.allclose(np.diff(f), df) or np.any(psd < 0):
        raise ValueError("grid/PSD")
    power = psd * df
    for t in tones:
        if isinstance(t, dict):
            ft, p = float(t["f_Hz"]), complex(t["p_rms"])
        else:
            ft, p = float(t[0]), complex(t[1])
        z = (f - ft) / df
        W = 0.5 * np.sinc(z) + 0.25 * (np.sinc(z - 1.0) + np.sinc(z + 1.0))
        power = power + abs(p) ** 2 * W ** 2 / (3.0 / 8.0)
    return power


def a_weight(f) -> np.ndarray:
    f = np.asarray(f, float)
    if np.any(f <= 0):
        raise ValueError("A-weighting requires positive frequency")
    x = f * f
    return 20.0 * np.log10(12194.0 ** 2 * x * x /
                           ((x + 20.6 ** 2) *
                            np.sqrt((x + 107.7 ** 2) * (x + 737.9 ** 2)) *
                            (x + 12194.0 ** 2))) + 2.0


def bin_weights(f, lo: float, hi: float, df: float = 4.0) -> np.ndarray:
    f = np.asarray(f, float)
    return np.maximum(0.0, np.minimum(f + df / 2.0, hi) -
                      np.maximum(f - df / 2.0, lo)) / df


def level(power) -> np.ndarray:
    p = np.asarray(power, float)
    if np.any(p < 0):
        raise ValueError("negative energy")
    return 10.0 * np.log10(np.maximum(p / PREF ** 2, 1e-300))

# ---------------------------------------------------------------------------
# V7 review-fix numerical kernels (P0-01, P0-04, P1-03, P1-04)
# ---------------------------------------------------------------------------
def pressure_psd(H, S):
    """Microphone pressure PSD [Pa^2/Hz] with the corrected V7 convention.

    H[..., j] is the coefficient in p = sum_j H_j q_j (RMS phasors, so
    p = H^T q) and S = E[q q^H] is the Hermitian source CSD [units/Hz].
    Therefore S_pp = H^T S H^* (NOT H^H S H).  The legacy wrong contraction
    is intentionally NOT provided here; callers compare it explicitly.
    """
    H = np.asarray(H, complex)
    S = np.asarray(S, complex)
    if H.ndim < 1 or S.shape != H.shape + (H.shape[-1],):
        raise ValueError("H/S shape mismatch")
    if not np.all(np.isfinite(H)) or not np.all(np.isfinite(S)):
        raise ValueError("nonfinite H/S")
    norm = np.maximum(np.max(np.abs(S), axis=(-2, -1)), 1e-300)
    if np.any(np.max(np.abs(S - S.swapaxes(-1, -2).conj()),
                     axis=(-2, -1)) > 1e-9 * norm):
        raise ValueError("non-Hermitian CSD")
    ev = np.linalg.eigvalsh(S)
    if np.any(ev[..., 0] < -1e-8 * norm):
        raise ValueError("non-PSD CSD")
    p = np.einsum("...i,...ij,...j->...", H, S, H.conj()).real
    scale = np.maximum(np.sum(np.abs(H) ** 2, axis=-1) * norm * H.shape[-1], 1e-300)
    if np.any(p < -1e-9 * scale):
        raise ValueError("negative pressure PSD")
    return np.maximum(p, 0.0)


def power_audit(source_W, radiation_W, loss_W, available_W,
                rtol: float = 1e-4, atol: float = 1e-12) -> dict:
    """One closed energy boundary; None/NaN is UNKNOWN, never zero or PASS.

    Inputs must already be disjoint, coherently combined and in W.  This
    mirrors the independent-review reference kernel.
    """
    if any(x is None for x in (source_W, radiation_W, loss_W, available_W)):
        return {"status": "UNKNOWN", "reason": "missing power component"}
    v = np.asarray([source_W, radiation_W, loss_W, available_W], float)
    if not np.all(np.isfinite(v)):
        return {"status": "UNKNOWN", "reason": "nonfinite power component"}
    s, r, l, a = v
    tol = atol + rtol * max(abs(s), abs(r) + abs(l))
    ok = (min(v) >= -atol and abs(s - r - l) <= tol and
          s <= a + atol + rtol * max(a, 0.0))
    return {"status": "PASS" if ok else "FAIL",
            "residual_W": float(s - r - l),
            "available_margin_W": float(a - s)}


def sea_band_energy(f, P, eta, eta_ij, modal_density=None, rtol: float = 1e-9):
    """Solve a passive SEA band energy balance [J] for one band centre f [Hz].

    P is the integrated band input power [W]; eta is the internal loss factor
    per subsystem; eta_ij[i, j] is the coupling loss factor from i to j and
    diag(eta_ij) must be zero.  When modal_density [modes/Hz] is supplied the
    reciprocity check n_i*eta_ij = n_j*eta_ji is enforced.  This is a generic
    kernel: no HVAC loss-factor calibration is implied.
    """
    P = np.asarray(P, float)
    eta = np.asarray(eta, float)
    C = np.asarray(eta_ij, float)
    n = len(P)
    if (P.shape != (n,) or eta.shape != (n,) or C.shape != (n, n) or
            not np.isfinite(f) or f <= 0 or
            not all(np.all(np.isfinite(v)) for v in (P, eta, C)) or
            np.any(P < 0) or np.any(eta <= 0) or np.any(C < 0) or
            np.any(np.diag(C) != 0)):
        raise ValueError("SEA input domain")
    if modal_density is not None:
        md = np.asarray(modal_density, float)
        if (md.shape != (n,) or np.any(md <= 0) or not np.all(np.isfinite(md)) or
                not np.allclose(md[:, None] * C, (md[:, None] * C).T,
                                rtol=1e-6, atol=1e-14)):
            raise ValueError("SEA reciprocity inconsistent")
    w = 2.0 * np.pi * f
    L = np.diag(eta + C.sum(axis=1)) - C.T
    E = np.linalg.solve(w * L, P)
    if np.any(E < 0) or not np.isclose(w * (eta @ E), P.sum(),
                                       rtol=rtol, atol=1e-12):
        raise ValueError("SEA energy balance failed")
    return E


def modal_overlap_screen(f, mode_freqs, zeta, min_modes: float = 5.0,
                         min_overlap: float = 1.0) -> dict:
    """Band-level modal overlap screening (Le Bot/Cotoni-type applicability).

    Counts modes at or below f, estimates the band modal density over the
    preceding third octave, and M = n(f)*zeta*f.  Returns status
    'sea_candidate' only when count >= min_modes and M >= min_overlap, else
    'deterministic_or_hybrid_not_sea'.  This is a screening indicator, not a
    calibrated SEA validity proof.
    """
    f = float(f)
    if f <= 0 or zeta <= 0:
        raise ValueError("modal_overlap_screen input")
    fn = np.sort(np.asarray(mode_freqs, float))
    n_below = int(np.sum(fn <= f))
    f_lo = f / 2.0 ** (1.0 / 6.0)
    f_hi = f * 2.0 ** (1.0 / 6.0)
    n_band = int(np.sum((fn >= f_lo) & (fn <= f_hi)))
    density = n_band / max(f_hi - f_lo, 1e-12)
    M = density * zeta * f
    return dict(f_Hz=f, n_modes_below=n_below, modal_density_modes_per_Hz=density,
                modal_overlap=M, zeta=float(zeta),
                sea_candidate=bool(n_below >= min_modes and M >= min_overlap))


def _line_pair_integral(a, b, g):
    """Stable lower-triangle pair integral Q_ij = int_{I_i} int_{I_j, y<=x} exp(-g(x-y)) dy dx.

    All exponent arguments are non-negative distances, so no exponentially
    growing terms are ever evaluated; ``expm1`` avoids cancellation at small
    |g|*L.  ``g`` must have Re(g) >= 0 (it is either real 1/L or 1/L + i k).
    """
    g = complex(g)
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    A = a[:, None]
    B = b[:, None]
    C = a[None, :]
    D = b[None, :]
    Q = np.zeros((len(a), len(a)), complex)
    if abs(g) < 1e-14:
        return np.outer(b - a, b - a).astype(complex) / 2.0
    # Region 1: x in [max(a,c), min(b,d)], y in [c, x]
    x1 = np.maximum(A, C)
    x2 = np.minimum(B, D)
    m = x2 > x1
    if np.any(m):
        x1m = x1[m]
        x2m = x2[m]
        Cm = np.broadcast_to(C, Q.shape)[m]
        d = x2m - x1m
        E = np.exp(-g * (x1m - Cm))
        Q[m] = (d + E * np.expm1(-g * d) / g) / g
    # Region 2: x in [max(a,d), b], y in [c, d] (all x >= d >= y)
    x3 = np.maximum(A, D)
    m2 = B > x3
    if np.any(m2):
        x3m = x3[m2]
        Bm = np.broadcast_to(B, Q.shape)[m2]
        Cm = np.broadcast_to(C, Q.shape)[m2]
        Dm = np.broadcast_to(D, Q.shape)[m2]
        E1 = np.exp(-g * (x3m - Dm))
        Q[m2] = E1 * np.expm1(-g * (Dm - Cm)) * np.expm1(-g * (Bm - x3m)) / (g * g)
    return Q


def _interval_line_integral(c_i, l_i, gamma):
    """Exact double line integral of exp(-gamma*|x-x'|) over intervals.

    Vectorised over patch pairs: c_i, l_i shape (n,), gamma complex scalar.
    Returns (n, n).  For gamma purely real this is symmetric; for a complex
    convective gamma = p + i*k it returns the Hermitian integral (see
    corcos_line_integral for the sign convention).  Uses only decaying
    exponentials so high k*gap or tiny flow speed cannot overflow.
    """
    c = np.asarray(c_i, float)
    L = np.asarray(l_i, float)
    if c.ndim != 1 or L.shape != c.shape or np.any(L <= 0):
        raise ValueError("interval arrays")
    if abs(gamma) < 1e-14:
        return np.outer(L, L).astype(complex)
    g = complex(gamma)
    conv = abs(g.imag) > 0
    a = c - L / 2.0
    b = c + L / 2.0
    Q = _line_pair_integral(a, b, g)
    if conv:
        return Q + Q.conj().T
    return (Q + Q.T).real.astype(complex)


def coherent_patch_force_csd(f, centers, sides, psd, Lx, Lz,
                             convective: bool = False, Uc=None,
                             alpha_x: float = 0.0, alpha_z: float = 0.0):
    """Finite-area coherent force CSD [N^2/Hz] for rectangular wall patches.

    Separable exponential coherence Gamma = exp(-(|dx|/Lx+|dz|/Lz))
    * exp(-i*k*dx) (when convective=True, k=2*pi*f/Uc).  The double area
    integral over every patch pair is evaluated analytically in the
    streamwise (x) and axial (z) directions, so refining a fixed total source
    area into more patches leaves the total integrated force power unchanged
    (continuous-field consistency; P1-03).  psd[i] is the local wall pressure
    PSD [Pa^2/Hz] at patch i; sides[i]=(streamwise length, spanwise length).
    """
    centers = np.asarray(centers, float)
    sides = np.asarray(sides, float)
    s = np.asarray(psd, float)
    if (centers.ndim != 2 or centers.shape[1] != 3 or
            sides.shape != (len(centers), 2) or s.shape != (len(centers),) or
            np.any(s < 0) or np.any(sides <= 0) or
            not (Lx > 0 and Lz > 0)):
        raise ValueError("coherent patch input")
    f = float(f)
    if convective:
        if Uc is None or Uc <= 0:
            raise ValueError("convective coherence requires Uc>0")
        k = 2.0 * np.pi * f / Uc
        # alpha_x is the spatial decay parameter (1/Lx = k*alpha_x) only if
        # explicitly supplied; otherwise use the provided correlation length.
        gx = (k * alpha_x + 1j * k) if alpha_x > 0 else (1.0 / Lx + 1j * k)
        gz = (k * alpha_z) if alpha_z > 0 else (1.0 / Lz)
    else:
        gx = 1.0 / Lx
        gz = 1.0 / Lz
    Ix = _interval_line_integral(centers[:, 0], sides[:, 0], gx)
    Iz = _interval_line_integral(centers[:, 2], sides[:, 1], gz)
    K = Ix * Iz
    v = np.sqrt(s)
    C = K * v[:, None] * v[None, :]
    C = (C + C.conj().T) / 2.0
    passive(C, "coherent patch force CSD", tol=1e-8)
    return C
