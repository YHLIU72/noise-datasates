"""V5.1-S modal cavity / multi-port / parallel-branch acoustic network.

Upgrades over the V5.0-L network:
  * analytic rigid-wall cavity modal sum up to F_MODAL_MAX (5 kHz) with
    non-uniform pressure projection onto the structural panel modes;
  * diffuse-field closure only above the modal crossover (5 kHz), not 1.2 kHz;
  * outlet network with a parallel heater/bypass branch (admittance addition)
    instead of treating the hot-flow fraction as heater thickness;
  * core TMM uses its actual face area (area discontinuity handled by TMM);
  * far-field RMS piston transfer and H_mouth from the true mouth volume
    velocity (not the cavity-side port flow);
  * unified RMS power transfer: P_psd = S_W * |H|^2 / Re(Z_cav).
Still a reduced-order closure (`L_rom`), not an acoustic FEM/BEM result.
"""
from __future__ import annotations

from dataclasses import dataclass, replace
import numpy as np

from ..configs.platform import (
    RHO0, C0, MU0, LAB, F_MODAL_MAX_HZ, F_CALC_MAX,
)
from ..geometry.assembly import FlowPath
from ..geometry.core import CoreGeometry
from ..structure.plate import PlateModel
from ..structure.rayleigh import (
    PanelBasis, ModalProperties, radiation_vector, radiation_mode_matrix,
    case_transfer_from_projection, uniform_pressure_transfer,
)
from .core_impedance import core_tmm
from .duct import (
    tmm_duct, tmm_series, radiation_impedance, port_input_impedance,
    far_field_pressure_transfer, multimode_factor,
)


@dataclass
class AcousticTransferV51:
    f_Hz: np.ndarray
    H_out: np.ndarray
    H_in: np.ndarray
    H_case: np.ndarray
    H_core: np.ndarray
    Z_cav: np.ndarray
    G_ss: np.ndarray
    q_out_ratio: np.ndarray
    q_in_ratio: np.ndarray
    q_mouth_ratio: np.ndarray
    policy: str = "modal_hybrid_v51"
    power_convention: str = "rms_v51"

    def power_transfer_out(self) -> np.ndarray:
        return np.abs(self.H_out) ** 2 / np.maximum(self.Z_cav.real, 1e-12)

    def power_transfer_in(self) -> np.ndarray:
        return np.abs(self.H_in) ** 2 / np.maximum(self.Z_cav.real, 1e-12)

    def power_transfer_case(self) -> np.ndarray:
        return np.abs(self.H_case) ** 2 / np.maximum(self.Z_cav.real, 1e-12)

    def power_transfer_core(self) -> np.ndarray:
        return np.abs(self.H_core) ** 2 / np.maximum(self.Z_cav.real, 1e-12)


# ---------------------------------------------------------------------------
# TMM <-> admittance and parallel branches
# ---------------------------------------------------------------------------
def tmm_to_admittance(T: np.ndarray) -> np.ndarray:
    """Convert 2-port T ([p1;q1]=T[p2;q2]) to port admittance Y (I=-? )."""
    A, B = T[:, 0, 0], T[:, 0, 1]
    C, D = T[:, 1, 0], T[:, 1, 1]
    out = np.zeros_like(T)
    out[:, 0, 0] = D / B
    out[:, 0, 1] = -1.0 / B
    out[:, 1, 0] = -1.0 / B
    out[:, 1, 1] = A / B
    return out


def admittance_to_tmm(Y: np.ndarray) -> np.ndarray:
    """Inverse of tmm_to_admittance for reciprocal 2-ports."""
    Y11, Y12 = Y[:, 0, 0], Y[:, 0, 1]
    Y21, Y22 = Y[:, 1, 0], Y[:, 1, 1]
    T = np.zeros_like(Y)
    T[:, 0, 0] = -Y22 / Y21
    T[:, 0, 1] = -1.0 / Y21
    T[:, 1, 0] = Y11 * (-Y22 / Y21) + Y12
    T[:, 1, 1] = -Y11 / Y21
    return T


def series_resistance(f, R):
    T = np.zeros((len(f), 2, 2), complex)
    T[:, 0, 0] = 1.0
    T[:, 1, 1] = 1.0
    T[:, 0, 1] = R
    return T


def _rect_dims_from_area(area_m2: float, aspect: float = 1.5) -> tuple[float, float]:
    width = np.sqrt(max(aspect * area_m2, 1e-9))
    height = max(area_m2 / width, 1e-6)
    return float(width), float(height)


# ---------------------------------------------------------------------------
# Modal cavity with panel projection
# ---------------------------------------------------------------------------
def _gauss_legendre(n: int):
    x, w = np.polynomial.legendre.leggauss(n)
    return x, w


def _panel_projection_matrix(cavity_dims, panel_basis: PanelBasis,
                             n_quad: int = 48) -> np.ndarray:
    """Return P (n_panel_modes, n_quad_x*n_quad_y?) no: returns separable factors.

    We compute two matrices:
      Ix: (n_panel_a, m_cav_max+1)  integral over x of sin(kp pi u/a)*cos(m pi x/Lx)
      Iy: (n_panel_b, n_cav_max+1)
    Panel is centred on the z=0 wall of the cavity.
    """
    Lx, Ly, Lz = cavity_dims
    a, b = panel_basis.a_m, panel_basis.b_m
    x0, y0 = 0.5 * (Lx - a), 0.5 * (Ly - b)
    xg, wg = _gauss_legendre(n_quad)
    # map [-1,1] to [0,a] and [0,b]
    xloc = 0.5 * (xg + 1.0) * a
    yloc = 0.5 * (xg + 1.0) * b
    wloc_x = 0.5 * wg * a
    wloc_y = 0.5 * wg * b
    m_max = panel_basis.a
    n_max = panel_basis.b
    # panel mode indices in basis: mode_m[i], mode_n[i]
    mp = panel_basis.mode_m
    npn = panel_basis.mode_n
    # sin basis values on local quadrature points: (n_quad, n_modes)
    Sx = np.sin(np.outer(xloc, mp) * np.pi / a)
    Sy = np.sin(np.outer(yloc, npn) * np.pi / b)
    # cosine cavity basis on global points: need up to m,n counts in cavity; pass max
    return dict(xloc=xloc, yloc=yloc, wloc_x=wloc_x, wloc_y=wloc_y,
                Sx=Sx, Sy=Sy, x0=x0, y0=y0, Lx=Lx, Ly=Ly, Lz=Lz)


class ModalCavity:
    """Cached analytic rigid-wall cavity modes and panel projection."""

    def __init__(self, dims_m, source_m, ports_m, panel_basis: PanelBasis,
                 mode_c_max_hz: float = 6000.0, f_modal_max: float = F_MODAL_MAX_HZ,
                 zeta: float = 0.08, zeta0: float = 0.20, c_ref: float = C0):
        self.dims = tuple(float(v) for v in dims_m)
        self.source = tuple(float(v) for v in source_m)
        self.ports = [tuple(float(v) for v in p) for p in ports_m]
        self.panel = panel_basis
        self.zeta = float(zeta)
        self.zeta0 = float(zeta0)
        self.f_modal_max = float(f_modal_max)
        self.c_ref = float(c_ref)
        self.V = float(np.prod(self.dims))
        Lx, Ly, Lz = self.dims
        mmax = int(np.ceil(2.0 * Lx * mode_c_max_hz / c_ref)) + 1
        nmax = int(np.ceil(2.0 * Ly * mode_c_max_hz / c_ref)) + 1
        pmax = int(np.ceil(2.0 * Lz * mode_c_max_hz / c_ref)) + 1
        modes = []
        for m in range(mmax + 1):
            for n in range(nmax + 1):
                for p in range(pmax + 1):
                    if m == 0 and n == 0 and p == 0:
                        continue
                    fn = 0.5 * c_ref * np.sqrt(
                        (m / Lx) ** 2 + (n / Ly) ** 2 + (p / Lz) ** 2)
                    if fn > mode_c_max_hz:
                        continue
                    modes.append((m, n, p, fn))
        self.modes = modes
        M = len(modes)
        self.fn0 = np.array([md[3] for md in modes], float)
        lam = np.ones(M)
        ps = np.ones(M)
        pp = np.ones((M, len(self.ports)))
        for i, (m, n, p, fn) in enumerate(modes):
            lam[i] = (0.5 if m > 0 else 1.0) * (0.5 if n > 0 else 1.0) * (0.5 if p > 0 else 1.0)
            xs, ys, zs = self.source
            ps[i] = (np.cos(m * np.pi * xs / Lx) * np.cos(n * np.pi * ys / Ly) *
                     np.cos(p * np.pi * zs / Lz))
            for j, (xp, yp, zp) in enumerate(self.ports):
                pp[i, j] = (np.cos(m * np.pi * xp / Lx) *
                            np.cos(n * np.pi * yp / Ly) *
                            np.cos(p * np.pi * zp / Lz))
        # panel projection (panel on z=0 wall, centred in x,y)
        q = _panel_projection_matrix(self.dims, panel_basis, n_quad=48)
        xloc, yloc = q["xloc"], q["yloc"]
        wloc_x, wloc_y = q["wloc_x"], q["wloc_y"]
        x0, y0 = q["x0"], q["y0"]
        Sx, Sy = q["Sx"], q["Sy"]
        xg = x0 + xloc
        yg = y0 + yloc
        # For each unique x-mode m and y-mode n, integrate against panel modes
        mx_unique = sorted({md[0] for md in modes})
        nx_unique = sorted({md[1] for md in modes})
        Ix = {}
        Iy = {}
        for m in mx_unique:
            Cx = np.cos(m * np.pi * xg / Lx) * wloc_x
            Ix[m] = Sx.T @ Cx        # (n_panel_modes,)
        for n in nx_unique:
            Cy = np.cos(n * np.pi * yg / Ly) * wloc_y
            Iy[n] = Sy.T @ Cy
        proj = np.zeros((M, panel_basis.n_modes), float)
        for i, (m, n, p, fn) in enumerate(modes):
            zfac = np.cos(p * np.pi * 0.0 / Lz)   # panel at z=0 wall
            proj[i] = Ix[m] * Iy[n] * zfac
        # Smooth high-order modal window tied to the modal/diffuse crossover
        # frequency (not to the arbitrary mode-list truncation).  This keeps
        # the band-limited response insensitive to adding modes above the
        # window while preserving the low/mid-frequency modal structure.
        f_window = float(f_modal_max)
        win = np.exp(-(self.fn0 / max(f_window, 1.0)) ** 8)
        self.coef_ss = (ps * ps) / (self.V * lam) * win
        self.coef_sp = (ps[:, None] * pp) / (self.V * lam)[:, None] * win[:, None]
        self.coef_pg = (ps[:, None] * proj) / (self.V * lam)[:, None] * win[:, None]
        # zero-order compliance mode
        self.zero_proj = np.array([
            (panel_basis.a_m / (md * np.pi)) * (1.0 - (-1.0) ** int(md)) *
            (panel_basis.b_m / (nd * np.pi)) * (1.0 - (-1.0) ** int(nd))
            for md, nd in zip(panel_basis.mode_m, panel_basis.mode_n)
        ], float)
        self._cache = {}

    def green(self, c: float, rho: float, f, cache: bool = False):
        """Return (G_ss, G_sp, PG) at sound speed c for frequency grid f.

        The cavity modal frequencies scale linearly with c; prefactor and
        zero-mode compliance are linear in rho.  For the fixed broadband grid
        the result is cached per 0.5 m/s c-bin at rho_ref=1.2; arbitrary tone
        grids are evaluated without caching.
        """
        f = np.atleast_1d(np.asarray(f, float))
        rho_ref = 1.2
        key = None
        if cache:
            key = (int(round(c * 2.0)), len(f), float(f[0]), float(f[-1]))
            if key in self._cache:
                G_ss, G_sp, PG = self._cache[key]
                scale = rho / rho_ref
                return G_ss * scale, G_sp * scale, PG * scale
        c_key = int(round(c * 2.0)) / 2.0 if cache else float(c)
        omega = 2.0 * np.pi * np.maximum(f, 1e-6)
        nf = len(f)
        fn = self.fn0 * (c_key / self.c_ref)
        wn = 2.0 * np.pi * fn
        M = len(fn)
        G_ss = np.zeros(nf, complex)
        G_sp = np.zeros((nf, len(self.ports)), complex)
        PG = np.zeros((nf, self.panel.n_modes), complex)
        pref = 1j * omega * rho_ref * c_key ** 2
        chunk = 4096
        for s in range(0, M, chunk):
            e = min(M, s + chunk)
            w = wn[s:e, None]
            den = w ** 2 - omega[None, :] ** 2 + 2j * self.zeta * w * omega[None, :]
            K = 1.0 / den
            G_ss += pref * (self.coef_ss[s:e] @ K)
            G_sp += pref[:, None] * (self.coef_sp[s:e].T @ K).T
            PG += pref[:, None] * (K.T @ self.coef_pg[s:e])
        G0 = -1j * rho_ref * c_key ** 2 / (self.V * omega * (1.0 - 1j * self.zeta0))
        G_ss += G0
        for j in range(len(self.ports)):
            G_sp[:, j] += G0
        PG += G0[:, None] * self.zero_proj[None, :]
        if cache:
            self._cache[key] = (G_ss, G_sp, PG)
            scale = rho / rho_ref
            return G_ss * scale, G_sp * scale, PG * scale
        # uncached tone grid: scale linearly by rho / rho_ref
        scale = rho / rho_ref
        return G_ss * scale, G_sp * scale, PG * scale


# ---------------------------------------------------------------------------
# Port network builders
# ---------------------------------------------------------------------------
def _outlet_network(f, flow: FlowPath, Q: float, rho: float, c: float, mu: float,
                    U_out: float):
    """Return T_out (cavity port -> mouth, before radiation load) and meta."""
    # common path: duct -> evaporator (actual area) -> duct
    L1 = max(0.35 * flow.outlet_duct_length_m, 0.01)
    L2 = max(0.15 * flow.outlet_duct_length_m, 0.005)
    T_common = tmm_duct(f, L1, flow.outlet_duct_area_m2, rho, c, U_out, loss=0.02)
    T_common = T_common @ core_tmm(f, flow.evap, Q, rho, c, mu)
    T_common = T_common @ tmm_duct(f, L2, flow.outlet_duct_area_m2, rho, c, U_out, loss=0.02)
    # parallel branches between split node and mouth-recombine node
    Lb = max(0.45 * flow.outlet_duct_length_m, 0.01)
    U_bypass = U_out * max(1.0 - flow.hot_fraction, 0.0)
    U_hot = U_out * max(flow.hot_fraction, 0.0)
    R_bypass = flow.mode_loss * 0.5 * rho * (abs(U_bypass) + 0.2 * U_out) / max(flow.outlet_duct_area_m2, 1e-9)
    T_bypass = tmm_duct(f, Lb, flow.outlet_duct_area_m2, rho, c, U_bypass, loss=0.03)
    T_bypass = T_bypass @ series_resistance(f, R_bypass)
    if flow.hot_fraction > 0.01:
        T_hot = tmm_duct(f, Lb, flow.outlet_duct_area_m2, rho, c, U_hot, loss=0.03)
        # actual heater core face area and full thickness (not hot_fraction*thickness)
        heater_eff: CoreGeometry = replace(flow.heater, area_m2=max(flow.heater.area_m2, 1e-4))
        T_hot = T_hot @ core_tmm(f, heater_eff, max(Q * flow.hot_fraction, 1e-9), rho, c, mu)
        R_hot = flow.mode_loss * 0.5 * rho * (abs(U_hot) + 0.2 * U_out) / max(flow.outlet_duct_area_m2, 1e-9)
        T_hot = T_hot @ series_resistance(f, R_hot)
    else:
        # closed hot branch: dead-end duct with high series resistance
        T_hot = tmm_duct(f, Lb, flow.outlet_duct_area_m2, rho, c, 0.0, loss=0.05)
        T_hot = T_hot @ series_resistance(f, 1e7)
    Y_branch = tmm_to_admittance(T_bypass) + tmm_to_admittance(T_hot)
    T_parallel = admittance_to_tmm(Y_branch)
    # mouth duct
    T_mouth = tmm_duct(f, flow.outlet_mouth_length_m, flow.outlet_mouth_area_m2,
                       rho, c, U_out * flow.outlet_duct_area_m2 / max(flow.outlet_mouth_area_m2, 1e-9),
                       loss=0.03)
    T_total = T_common @ T_parallel @ T_mouth
    return T_total


def _inlet_network(f, flow: FlowPath, Q: float, rho: float, c: float, mu: float,
                   U_in: float):
    T_in = tmm_duct(f, flow.inlet_duct_length_m, flow.inlet_duct_area_m2, rho, c, U_in, loss=0.02)
    filt_eff = replace(flow.filter, area_m2=max(flow.filter.area_m2, flow.inlet_duct_area_m2))
    T_in = T_in @ core_tmm(f, filt_eff, Q, rho, c, mu)
    T_in = T_in @ tmm_duct(f, flow.inlet_mouth_length_m, flow.inlet_mouth_area_m2,
                           rho, c, U_in * flow.inlet_duct_area_m2 / max(flow.inlet_mouth_area_m2, 1e-9),
                           loss=0.03)
    return T_in


def build_v51_transfer(cavity: ModalCavity, f, flow: FlowPath, plate_modal: ModalProperties,
                       rad_mode: np.ndarray, Q_m3s: float, r_mic: float = 0.50,
                       theta_deg: float = 30.0, rho: float = RHO0, c: float = C0,
                       mu: float = MU0, f_diff: float = F_MODAL_MAX_HZ,
                       core_coupling_closure: float = 0.8,
                       cache_cavity: bool = False) -> AcousticTransferV51:
    f = np.atleast_1d(np.asarray(f, float))
    if rad_mode.shape[0] != len(f):
        raise ValueError("rad_mode / frequency grid mismatch")
    Q = max(float(Q_m3s), 1e-6)
    U_out = Q / max(flow.outlet_duct_area_m2, 1e-9)
    U_in = Q / max(flow.inlet_area_m2, 1e-9)
    # --- outlet
    T_out = _outlet_network(f, flow, Q, rho, c, mu, U_out)
    Z_rad_out = radiation_impedance(f, flow.outlet_mouth_area_m2, rho, c)
    A_o, B_o = T_out[:, 0, 0], T_out[:, 0, 1]
    C_o, D_o = T_out[:, 1, 0], T_out[:, 1, 1]
    Z_in_out = (A_o * Z_rad_out + B_o) / (C_o * Z_rad_out + D_o)
    Y_out = 1.0 / Z_in_out
    q_mouth_over_p_port = 1.0 / (A_o * Z_rad_out + B_o)
    # --- inlet
    T_in = _inlet_network(f, flow, Q, rho, c, mu, U_in)
    Z_rad_in = radiation_impedance(f, flow.inlet_mouth_area_m2, rho, c)
    A_i, B_i = T_in[:, 0, 0], T_in[:, 0, 1]
    C_i, D_i = T_in[:, 1, 0], T_in[:, 1, 1]
    Z_in_in = (A_i * Z_rad_in + B_i) / (C_i * Z_rad_in + D_i)
    Y_in = 1.0 / Z_in_in
    q_in_over_p_port = 1.0 / (A_i * Z_rad_in + B_i)
    # --- cavity
    G_ss, G_sp, PG = cavity.green(c, rho, f, cache=cache_cavity)
    den = 1.0 + (Y_out + Y_in) * G_ss
    Z_cav = G_ss / den
    p_port_out = G_sp[:, 0] / den
    p_port_in = G_sp[:, 1] / den
    # --- far field mouth pressure transfers
    Zp_out = far_field_pressure_transfer(f, flow.outlet_mouth_area_m2, r_mic, theta_deg, rho, c)
    r_in = float(LAB.get("inlet_probe_r", 0.65))
    th_in = float(LAB.get("inlet_probe_theta_deg", 140.0))
    Zp_in = far_field_pressure_transfer(f, flow.inlet_mouth_area_m2, r_in, th_in, rho, c)
    w_out, h_out = _rect_dims_from_area(flow.outlet_mouth_area_m2)
    w_in, h_in = _rect_dims_from_area(flow.inlet_mouth_area_m2)
    M_out = multimode_factor(f, w_out, h_out, max(flow.outlet_duct_length_m, 0.05),
                             r_mic, theta_deg, c)
    M_in = multimode_factor(f, w_in, h_in, max(flow.inlet_duct_length_m, 0.05),
                            r_in, th_in, c)
    H_out = (q_mouth_over_p_port * p_port_out) * Zp_out * M_out
    H_in = (q_in_over_p_port * p_port_in) * Zp_in * M_in
    # --- structural path via non-uniform pressure projection
    H_case = case_transfer_from_projection(f, rad_mode, plate_modal, PG, den)
    H_core = core_coupling_closure * H_out
    # --- diffuse-field tail above the modal crossover
    Lx, Ly, Lz = cavity.dims
    S_cav = 2.0 * (Lx * Ly + Lx * Lz + Ly * Lz)
    A_abs = 0.08 * S_cav + 0.5 * (flow.outlet_mouth_area_m2 + flow.inlet_mouth_area_m2)
    omega = 2.0 * np.pi * np.maximum(f, 1e-6)
    # Diffuse-field effective resistance from the smooth compliance loss
    # (avoids the high-frequency residual of the truncated modal sum).
    ReZ_diff = (cavity.zeta0 / (1.0 + cavity.zeta0 ** 2)) * rho * c ** 2 / (cavity.V * omega)
    ReZ = np.maximum(ReZ_diff, 1e-12)
    w_low = 1.0 / (1.0 + (f / max(f_diff, 1.0)) ** 4)
    Hd_out = np.sqrt(flow.outlet_mouth_area_m2 * rho * c /
                     (2.0 * np.pi * r_mic ** 2 * A_abs) * ReZ) * np.exp(1j * np.angle(H_out))
    Hd_in = np.sqrt(flow.inlet_mouth_area_m2 * rho * c /
                    (2.0 * np.pi * r_in ** 2 * A_abs) * ReZ) * np.exp(1j * np.angle(H_in))
    p_cav_diff = np.sqrt(4.0 * rho * c * ReZ / A_abs)
    H_case_p = uniform_pressure_transfer(f, rad_mode, plate_modal, cavity.panel)
    Hd_case = H_case_p * p_cav_diff
    Hd_core = core_coupling_closure * Hd_out
    H_out = w_low * H_out + (1.0 - w_low) * Hd_out
    H_in = w_low * H_in + (1.0 - w_low) * Hd_in
    H_case = w_low * H_case + (1.0 - w_low) * Hd_case
    H_core = w_low * H_core + (1.0 - w_low) * Hd_core
    Z_cav_eff = w_low * Z_cav + (1.0 - w_low) * ReZ_diff
    return AcousticTransferV51(
        f_Hz=f, H_out=H_out, H_in=H_in, H_case=H_case, H_core=H_core,
        Z_cav=Z_cav_eff, G_ss=G_ss,
        q_out_ratio=q_mouth_over_p_port * p_port_out,
        q_in_ratio=q_in_over_p_port * p_port_in,
        q_mouth_ratio=q_mouth_over_p_port * p_port_out,
    )
