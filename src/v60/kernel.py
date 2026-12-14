"""V6 numerical kernel: SI units, exp(+i*omega*t), complex RMS phasors.

Adapted and extended from the V6.0 reference kernel.  It provides passivity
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
        return np.prod(np.cos(np.pi * xyz[:, None, :] * m[None, :, :] / L) *
                       scale[None, :, None], axis=2)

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

    def green(self, f, B, C=None) -> np.ndarray:
        C = B if C is None else C
        B = np.asarray(B)
        C = np.asarray(C)
        if B.ndim == 1:
            B = B[:, None]
        if C.ndim == 1:
            C = C[:, None]
        g = self.weights(f)
        G = np.einsum("fm,mp,mq->fpq", g, B, C, optimize=True)
        if np.asarray(f).ndim == 0:
            return G[0]
        return G


def projection(room: Room, xyz, wt, shape) -> np.ndarray:
    return room.phi(xyz).T @ (wt[:, None] * shape) / wt.sum()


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
    return xyz, wt, shape, projection(room, xyz, wt, shape)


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
    Bp = projection(room, xyz, wt, shp)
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
    A = a[:, None]
    B = b[:, None]
    C = a[None, :]
    D = b[None, :]
    Q = np.zeros((len(c), len(c)), complex)

    # x in [max(a,c), min(b,d)] with y in [c, x]
    x1 = np.maximum(A, C)
    x2 = np.minimum(B, D)
    m = x2 > x1
    if np.any(m):
        x1b = np.broadcast_to(x1, Q.shape)
        x2b = np.broadcast_to(x2, Q.shape)
        Cb = np.broadcast_to(C, Q.shape)
        val = ((x2b - x1b) -
               (np.exp(-g * (x1b - Cb)) - np.exp(-g * (x2b - Cb))) / g) / g
        Q = np.where(m, val, Q)

    # x in [max(a,d), b] with y in [c, d]
    x3 = np.maximum(A, D)
    m = B > x3
    if np.any(m):
        x3b = np.broadcast_to(x3, Q.shape)
        Bb = np.broadcast_to(B, Q.shape)
        Cb = np.broadcast_to(C, Q.shape)
        Db = np.broadcast_to(D, Q.shape)
        val = (np.exp(-g * (x3b - Db)) - np.exp(-g * (Bb - Db)) -
               np.exp(-g * (x3b - Cb)) + np.exp(-g * (Bb - Cb))) / (g * g)
        Q = np.where(m, val, Q)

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


def wake_tone(f, order: int, Z: int, Ue, Ut, chord, delta, gap, pitch, areas,
              rho: float, nu: float, theta_blade=None, loads=None,
              Cload: float = 1.0, Cp_potential: float = 0.0,
              response_length=None):
    """Distributed wake/tongue force phasors per patch [N RMS]."""
    Ue, Ut, delta, gap, areas = np.broadcast_arrays(
        np.asarray(Ue, float), np.asarray(Ut, float), np.asarray(delta, float),
        np.asarray(gap, float), np.asarray(areas, float))
    if np.any(Ue <= 0) or np.any(Ut <= 0) or np.any(gap <= 0):
        raise ValueError("wake")
    w0 = delta / 2.0
    Uc = 0.8 * Ue
    nue = nu + 0.01 * Ue * delta
    Cd = 0.025
    du0 = 0.5 * Cd * chord * Ue / w0
    if np.any(du0 > Ue):
        raise ValueError("wake deficit outside model range")
    width = np.sqrt(w0 * w0 + 4.0 * nue * gap / Uc)
    du = du0 * w0 / width
    j = order / Z
    omega = 2.0 * np.pi * f
    u = 2.0 * np.sqrt(np.pi) * du * width / pitch / np.sqrt(2.0) * \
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
