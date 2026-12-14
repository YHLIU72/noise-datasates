"""Modal plate with non-uniform acoustic loading and Rayleigh radiation.

Implements the V5.1-S structural path:
  * actual plate modes (M, N) with geometry/tolerance-dependent frequencies,
    modal mass and damping;
  * generalized modal force from the *non-uniform* cavity pressure field
    projected analytically onto the structural modes;
  * complex far-field Rayleigh integral of the surface normal velocity (no
    per-mode incoherent power sum);
  * point-force transfer for rotor imbalance 1X/2X.
All quantities use RMS complex amplitudes and e^{i omega t} time convention.
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np

from ..configs.platform import MATERIALS, RHO0, C0, LAB


@dataclass
class PanelBasis:
    a_m: float
    b_m: float
    n_modes: int
    a: int
    b: int
    mode_m: np.ndarray
    mode_n: np.ndarray
    xg: np.ndarray
    yg: np.ndarray
    dS: float
    psi_grid: np.ndarray        # (n_grid, n_modes)
    psi_mount: np.ndarray       # (n_modes,)
    mount_pos: tuple            # (x_m, y_m) relative to panel centre


@dataclass
class ModalProperties:
    fn_hz: np.ndarray
    modal_mass: np.ndarray
    zeta: float
    D_bending: float
    h_m: float
    area_m2: float


def build_panel_basis(a_m: float, b_m: float, n_max: int = 8,
                      n_grid: int = 12) -> PanelBasis:
    modes = [(m, n) for m in range(1, n_max + 1) for n in range(1, n_max + 1)]
    mode_m = np.array([m for m, _ in modes], float)
    mode_n = np.array([n for _, n in modes], float)
    # midpoint quadrature on the panel, centred at the origin
    dx, dy = a_m / n_grid, b_m / n_grid
    xg = -0.5 * a_m + (np.arange(n_grid) + 0.5) * dx
    yg = -0.5 * b_m + (np.arange(n_grid) + 0.5) * dy
    X, Y = np.meshgrid(xg, yg, indexing="ij")
    xg_f = X.ravel()
    yg_f = Y.ravel()
    # mode shapes are defined on [0,a]x[0,b]; shift grid to [0,a]x[0,b]
    xu = xg_f + 0.5 * a_m
    yu = yg_f + 0.5 * b_m
    psi = np.sin(np.outer(xu, mode_m) * np.pi / a_m) * \
        np.sin(np.outer(yu, mode_n) * np.pi / b_m)   # (n_grid_pts, n_modes)
    # mount point at (0.4a, 0.5b) in panel coordinates
    xm, ym = 0.40 * a_m, 0.50 * b_m
    psi_mount = np.sin(mode_m * np.pi * xm / a_m) * np.sin(mode_n * np.pi * ym / b_m)
    return PanelBasis(
        a_m=a_m, b_m=b_m, n_modes=len(modes), a=n_max, b=n_max,
        mode_m=mode_m, mode_n=mode_n, xg=xg_f, yg=yg_f, dS=dx * dy,
        psi_grid=psi, psi_mount=psi_mount, mount_pos=(xm, ym),
    )


def modal_properties(basis: PanelBasis, h_mm: float, material: str = "case_PP_T20",
                     rib_factor: float = 2.0, zeta0: float = 0.03,
                     E_rel: float = 1.0, damping_rel: float = 1.0,
                     mount_stiffness_rel: float = 1.0) -> ModalProperties:
    mat = MATERIALS[material]
    h = float(h_mm) * 1e-3
    E = mat["E"] * float(E_rel)
    D = E * h ** 3 / (12.0 * (1.0 - mat["nu"] ** 2)) * rib_factor
    rho_h = mat["rho"] * h
    fn = 0.5 * np.pi * np.sqrt(D / max(rho_h, 1e-12)) * (
        (basis.mode_m / basis.a_m) ** 2 + (basis.mode_n / basis.b_m) ** 2)
    # Equivalent boundary/mount stiffness scaling (documented closure).
    fn = fn * np.sqrt(max(mount_stiffness_rel, 1e-6))
    modal_mass = mat["rho"] * h * basis.a_m * basis.b_m / 4.0
    return ModalProperties(
        fn_hz=fn, modal_mass=np.full(basis.n_modes, modal_mass),
        zeta=zeta0 * float(damping_rel), D_bending=float(D), h_m=h,
        area_m2=basis.a_m * basis.b_m,
    )


def radiation_vector(f, basis: PanelBasis, r_mic: float = 0.5,
                     theta_deg: float = 30.0, rho: float = RHO0,
                     c: float = C0) -> np.ndarray:
    """Complex p_mic per unit normal surface velocity at each grid point.

    Returns array (nf, n_grid) using the Rayleigh integral for a baffled panel
    in z=0 radiating to z>0; microphone is at spherical (r, theta, phi=0).
    """
    f = np.atleast_1d(np.asarray(f, float))
    omega = 2.0 * np.pi * np.maximum(f, 1e-6)
    k = omega / c
    th = np.deg2rad(theta_deg)
    xm, ym, zm = r_mic * np.sin(th), 0.0, r_mic * np.cos(th)
    R = np.sqrt((basis.xg - xm) ** 2 + (basis.yg - ym) ** 2 + zm ** 2)
    R = np.maximum(R, 1e-4)
    # (nf, n_grid)
    kernel = (1j * omega[:, None] * rho / (2.0 * np.pi)) * \
        np.exp(-1j * k[:, None] * R[None, :]) / R[None, :] * basis.dS
    return kernel


def radiation_mode_matrix(rad_vec: np.ndarray, basis: PanelBasis) -> np.ndarray:
    """p_mic per unit modal velocity contribution. Returns (nf, n_modes)."""
    return rad_vec @ basis.psi_grid


def modal_denominator(f, modal: ModalProperties) -> np.ndarray:
    omega = 2.0 * np.pi * np.atleast_1d(np.asarray(f, float))
    wn = 2.0 * np.pi * modal.fn_hz
    return modal.modal_mass[None, :] * (
        wn[None, :] ** 2 - omega[:, None] ** 2 +
        2j * modal.zeta * wn[None, :] * omega[:, None])


def force_transfer(f, rad_mode: np.ndarray, modal: ModalProperties,
                   basis: PanelBasis) -> np.ndarray:
    """Complex p_mic per unit normal point force at the motor mount (Pa/N)."""
    omega = 2.0 * np.pi * np.atleast_1d(np.asarray(f, float))
    D = modal_denominator(f, modal)
    # q_r = psi_mount * F / D ; v_n -> i omega q_r psi -> p = sum R_mode * i omega q_r
    return np.sum(rad_mode * (1j * omega[:, None]) * basis.psi_mount[None, :] / D, axis=1)


def uniform_pressure_transfer(f, rad_mode: np.ndarray, modal: ModalProperties,
                              basis: PanelBasis) -> np.ndarray:
    """Complex p_mic per unit uniform cavity pressure (Pa/Pa)."""
    omega = 2.0 * np.pi * np.atleast_1d(np.asarray(f, float))
    D = modal_denominator(f, modal)
    zero_proj = np.array([
        (basis.a_m / (m * np.pi)) * (1.0 - (-1.0) ** int(m)) *
        (basis.b_m / (n * np.pi)) * (1.0 - (-1.0) ** int(n))
        for m, n in zip(basis.mode_m, basis.mode_n)
    ], float)
    return np.sum(rad_mode * (1j * omega[:, None]) * zero_proj[None, :] / D, axis=1)


def case_transfer_from_projection(f, rad_mode: np.ndarray, modal: ModalProperties,
                                  PG: np.ndarray, den: np.ndarray) -> np.ndarray:
    """p_mic per unit cavity volume velocity q_s.

    PG[r, f] is the generalized modal force per unit q_s before the cavity
    loading denominator (1 + Y_cav G_ss).  Returns complex (nf,).
    """
    omega = 2.0 * np.pi * np.atleast_1d(np.asarray(f, float))
    D = modal_denominator(f, modal)
    # PG shape (nf, n_modes) preferred; transpose if needed
    if PG.shape == (rad_mode.shape[1], len(f)):
        PG = PG.T
    h_num = np.sum(rad_mode * (1j * omega[:, None]) * PG / D, axis=1)
    return h_num / den
