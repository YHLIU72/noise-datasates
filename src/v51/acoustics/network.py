"""Coupled cavity / port / structure acoustic transfer.

The volute and case are represented by an equivalent rectangular cavity.  A
modal Green's function gives the cavity pressure from a volume-velocity source;
the inlet and outlet ports are one-dimensional viscothermal/TMM chains ending
in piston radiation impedances.  The casing panel is excited by the same
cavity pressure.  This preserves the common-source phase between the internal
acoustic paths and the structure-borne path, which is the key V5 requirement.
"""
from __future__ import annotations

from dataclasses import dataclass, replace
import numpy as np

from ..configs.platform import RHO0, C0, MU0
from ..geometry.assembly import FlowPath
from ..geometry.core import CoreGeometry
from ..structure.plate import PlateModel, plate_transfer
from .core_impedance import core_tmm
from .duct import (
    tmm_duct, tmm_series, radiation_impedance, radiation_pressure_transfer,
    port_input_impedance, multimode_factor,
)


@dataclass
class AcousticTransfer:
    f_Hz: np.ndarray
    H_out: np.ndarray          # p_mic per unit cavity volume velocity q_s
    H_in: np.ndarray
    H_case: np.ndarray         # p_mic per unit q_s through the casing
    H_core: np.ndarray         # p_mic per unit q_s at the outlet path
    Z_cav: np.ndarray          # p_cavity per unit q_s
    G_ss: np.ndarray
    q_out_ratio: np.ndarray
    q_in_ratio: np.ndarray

    def power_transfer_out(self) -> np.ndarray:
        return 2.0 * np.abs(self.H_out) ** 2 / np.maximum(self.Z_cav.real, 1e-12)

    def power_transfer_in(self) -> np.ndarray:
        return 2.0 * np.abs(self.H_in) ** 2 / np.maximum(self.Z_cav.real, 1e-12)

    def power_transfer_case(self) -> np.ndarray:
        return 2.0 * np.abs(self.H_case) ** 2 / np.maximum(self.Z_cav.real, 1e-12)

    def power_transfer_core(self) -> np.ndarray:
        return 2.0 * np.abs(self.H_core) ** 2 / np.maximum(self.Z_cav.real, 1e-12)


def cavity_green(f, dims_m: tuple, source_m: tuple, ports_m: list[tuple],
                 rho: float = RHO0, c: float = C0, zeta: float = 0.08,
                 fmax: float | None = None, n_max: int = 3):
    """Modal Green's function p/q for a rectangular cavity.

    Returns (G_source_source, G_source_port[nf, n_ports]).
    """
    f = np.atleast_1d(np.asarray(f, float))
    omega = 2.0 * np.pi * np.maximum(f, 1e-6)
    Lx, Ly, Lz = dims_m
    V = Lx * Ly * Lz
    xs = np.asarray(source_m, float)
    ports = [np.asarray(p, float) for p in ports_m]
    if fmax is None:
        fmax = float(np.max(f)) * 1.1
    G_ss = np.zeros_like(f, dtype=complex)
    G_sp = np.zeros((len(f), len(ports)), dtype=complex)
    for m in range(n_max + 1):
        for n in range(n_max + 1):
            for p in range(n_max + 1):
                if m == 0 and n == 0 and p == 0:
                    continue
                fn = 0.5 * c * np.sqrt((m / Lx) ** 2 + (n / Ly) ** 2 + (p / Lz) ** 2)
                if fn > fmax:
                    continue
                lam = (0.5 if m > 0 else 1.0) * (0.5 if n > 0 else 1.0) * (0.5 if p > 0 else 1.0)
                ps = (np.cos(m * np.pi * xs[0] / Lx) *
                      np.cos(n * np.pi * xs[1] / Ly) *
                      np.cos(p * np.pi * xs[2] / Lz))
                wn = 2.0 * np.pi * fn
                den = wn ** 2 - omega ** 2 + 2j * zeta * wn * omega
                fac = 1j * omega * rho * c ** 2 * ps / (V * lam * den)
                G_ss += fac * ps
                for j, xp in enumerate(ports):
                    pp = (np.cos(m * np.pi * xp[0] / Lx) *
                          np.cos(n * np.pi * xp[1] / Ly) *
                          np.cos(p * np.pi * xp[2] / Lz))
                    G_sp[:, j] += fac * pp
    # Zero-order compliance mode, with a small real loss.
    G0 = -1j * rho * c ** 2 / (V * omega * (1.0 - 1j * zeta))
    G_ss += G0
    for j in range(len(ports)):
        G_sp[:, j] += G0
    # Above the modal crossover, blend to a smooth diffuse/compliance model.
    if fmax < float(np.max(f)):
        w = 1.0 / (1.0 + (f / fmax) ** 4)
        G_smooth = -1j * rho * c ** 2 / (V * omega * (1.0 - 1j * 0.20))
        G_ss = w * G_ss + (1.0 - w) * G_smooth
        for j in range(len(ports)):
            G_sp[:, j] = w * G_sp[:, j] + (1.0 - w) * G_smooth
    return G_ss, G_sp


def _rect_dims_from_area(area_m2: float, aspect: float = 1.5) -> tuple[float, float]:
    width = np.sqrt(max(aspect * area_m2, 1e-9))
    height = max(area_m2 / width, 1e-6)
    return float(width), float(height)


def _series_resistance(f, R):
    T = np.zeros((len(f), 2, 2), complex)
    T[:, 0, 0] = 1.0
    T[:, 1, 1] = 1.0
    T[:, 0, 1] = R
    return T


def build_acoustic_transfer(f, flow: FlowPath, plate: PlateModel, Q_m3s: float,
                            r_mic: float = 0.50, theta_deg: float = 30.0,
                            rho: float = RHO0, c: float = C0,
                            mu: float = MU0, fmax: float | None = 1500.0,
                            n_modes: int = 3) -> AcousticTransfer:
    f = np.atleast_1d(np.asarray(f, float))
    Q = max(float(Q_m3s), 1e-6)
    U_out = Q / max(flow.outlet_duct_area_m2, 1e-9)
    U_in = Q / max(flow.inlet_area_m2, 1e-9)

    # --- outlet path: cavity -> duct -> evaporator -> heater/bypass -> door -> mouth
    T_out = tmm_duct(f, flow.outlet_duct_length_m, flow.outlet_duct_area_m2, rho, c, U_out, loss=0.02)
    # Use the duct area as the representative-element area to avoid treating
    # the core as an abrupt expansion chamber; the core's viscothermal
    # properties and steady resistance are retained.
    evap_eff: CoreGeometry = replace(flow.evap, area_m2=flow.outlet_duct_area_m2)
    T_out = T_out @ core_tmm(f, evap_eff, Q, rho, c, mu)
    heater_eff: CoreGeometry = replace(flow.heater, area_m2=flow.outlet_duct_area_m2,
                                      thickness_m=max(flow.hot_fraction * flow.heater.thickness_m, 0.002))
    if flow.hot_fraction > 0.02:
        T_out = T_out @ core_tmm(f, heater_eff, Q, rho, c, mu)
    T_out = T_out @ tmm_duct(f, flow.outlet_mouth_length_m, flow.outlet_mouth_area_m2,
                             rho, c, U_out * flow.outlet_duct_area_m2 / max(flow.outlet_mouth_area_m2, 1e-9),
                             loss=0.03)
    R_door = flow.mode_loss * 0.5 * rho * (Q / max(flow.outlet_mouth_area_m2, 1e-9)) / max(flow.outlet_mouth_area_m2, 1e-9)
    T_out = T_out @ _series_resistance(f, R_door)
    Z_rad_out = radiation_impedance(f, flow.outlet_mouth_area_m2, rho, c)
    Z_out = port_input_impedance(f, T_out, Z_rad_out)
    Y_out = 1.0 / Z_out

    # --- inlet path: cavity -> duct -> filter -> mouth
    T_in = tmm_duct(f, flow.inlet_duct_length_m, flow.inlet_duct_area_m2, rho, c, U_in, loss=0.02)
    filt_eff: CoreGeometry = replace(flow.filter, area_m2=flow.inlet_duct_area_m2)
    T_in = T_in @ core_tmm(f, filt_eff, Q, rho, c, mu)
    T_in = T_in @ tmm_duct(f, flow.inlet_mouth_length_m, flow.inlet_mouth_area_m2,
                           rho, c, U_in * flow.inlet_duct_area_m2 / max(flow.inlet_mouth_area_m2, 1e-9),
                           loss=0.03)
    Z_rad_in = radiation_impedance(f, flow.inlet_mouth_area_m2, rho, c)
    Z_in = port_input_impedance(f, T_in, Z_rad_in)
    Y_in = 1.0 / Z_in

    # --- cavity coupling
    G_ss, G_sp = cavity_green(
        f, flow.cavity_dims_m, flow.source_pos_m,
        [flow.outlet_port_pos_m, flow.inlet_port_pos_m],
        rho=rho, c=c, fmax=fmax, n_max=n_modes,
    )
    den = 1.0 + (Y_out + Y_in) * G_ss
    p_c_ratio = G_ss / den
    p_out_ratio = G_sp[:, 0] / den
    p_in_ratio = G_sp[:, 1] / den
    q_out_ratio = Y_out * p_out_ratio
    q_in_ratio = Y_in * p_in_ratio

    w_out, h_out = _rect_dims_from_area(flow.outlet_mouth_area_m2)
    w_in, h_in = _rect_dims_from_area(flow.inlet_mouth_area_m2)
    Zp_out = radiation_pressure_transfer(f, flow.outlet_mouth_area_m2, r_mic, theta_deg, rho, c)
    Zp_in = radiation_pressure_transfer(f, flow.inlet_mouth_area_m2, 0.65, 140.0, rho, c)
    M_out = multimode_factor(f, w_out, h_out, max(flow.outlet_duct_length_m, 0.05), r_mic, theta_deg, c)
    M_in = multimode_factor(f, w_in, h_in, max(flow.inlet_duct_length_m, 0.05), 0.65, 140.0, c)
    H_out = q_out_ratio * Zp_out * M_out
    H_in = q_in_ratio * Zp_in * M_in
    H_case_p = plate_transfer(f, plate, r_mic, theta_deg, rho, c)
    H_case = H_case_p * p_c_ratio
    # Core noise is generated downstream of the cavity; use the outlet path
    # with a 0.8 coupling factor as a reduced-order approximation.
    H_core = 0.8 * H_out

    # Above the modal crossover the cavity field is treated statistically
    # (diffuse-field / SEA closure).  This avoids an unphysical 1/omega
    # roll-off and an arbitrary single-mode boost at the BPF.
    Lx, Ly, Lz = flow.cavity_dims_m
    S_cav = 2.0 * (Lx * Ly + Lx * Lz + Ly * Lz)
    A_abs = 0.08 * S_cav + 0.5 * (flow.outlet_mouth_area_m2 + flow.inlet_mouth_area_m2)
    Wq = 0.5 * np.maximum(p_c_ratio.real, 1e-12)
    f_diff = 1200.0
    w_low = 1.0 / (1.0 + (f / f_diff) ** 4)
    Hd_out = np.sqrt(flow.outlet_mouth_area_m2 * rho * c /
                     (2.0 * np.pi * r_mic ** 2 * A_abs) * Wq) * np.exp(1j * np.angle(H_out))
    Hd_in = np.sqrt(flow.inlet_mouth_area_m2 * rho * c /
                    (2.0 * np.pi * 0.65 ** 2 * A_abs) * Wq) * np.exp(1j * np.angle(H_in))
    p_cav_diff2 = 4.0 * rho * c * Wq / A_abs
    Hd_case = H_case_p * np.sqrt(np.maximum(p_cav_diff2, 0.0)) * np.exp(1j * np.angle(H_case))
    Hd_core = 0.8 * Hd_out
    H_out = w_low * H_out + (1.0 - w_low) * Hd_out
    H_in = w_low * H_in + (1.0 - w_low) * Hd_in
    H_case = w_low * H_case + (1.0 - w_low) * Hd_case
    H_core = w_low * H_core + (1.0 - w_low) * Hd_core
    return AcousticTransfer(
        f_Hz=f, H_out=H_out, H_in=H_in, H_case=H_case, H_core=H_core,
        Z_cav=p_c_ratio, G_ss=G_ss, q_out_ratio=q_out_ratio, q_in_ratio=q_in_ratio,
    )
