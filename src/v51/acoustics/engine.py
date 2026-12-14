"""Transfer-engine adapters for V5.1-S spectral and tonal transfer."""
from __future__ import annotations

import numpy as np

from ..configs.platform import RHO0, C0, MU0, LAB
from ..geometry.factory import PLATFORM
from ..structure.rayleigh import (
    build_panel_basis, modal_properties, radiation_vector, radiation_mode_matrix,
)
from . import network as legacy_network
from .network_v51 import ModalCavity, build_v51_transfer


class TransferEngine:
    """Holds the fixed-platform modal cavity/panel basis and transfer helpers."""

    def __init__(self, f_calc, n_panel_modes: int = 8, n_grid: int = 12,
                 mode_c_max_hz: float = 6000.0):
        self.f_calc = np.asarray(f_calc, float)
        self.platform = PLATFORM
        Lx, Ly, Lz = PLATFORM.cavity_dims_m
        source = (0.18 * Lx, 0.50 * Ly, 0.50 * Lz)
        outlet = (0.92 * Lx, 0.50 * Ly, 0.50 * Lz)
        inlet = (0.06 * Lx, 0.50 * Ly, 0.50 * Lz)
        self.basis = build_panel_basis(PLATFORM.plate_a_m, PLATFORM.plate_b_m,
                                       n_max=n_panel_modes, n_grid=n_grid)
        self.cavity = ModalCavity(PLATFORM.cavity_dims_m, source, [outlet, inlet],
                                  self.basis, mode_c_max_hz=mode_c_max_hz)
        self._rad_cache = {}

    def rad_mode(self, f, r_mic: float, theta_deg: float, rho: float, c: float):
        f = np.atleast_1d(np.asarray(f, float))
        is_broadband = (len(f) == len(self.f_calc)
                        and np.allclose(f, self.f_calc))
        if is_broadband:
            key = (int(round(r_mic * 2000)), int(round(theta_deg * 10)),
                   int(round(c * 2)), int(round(rho * 100)))
            if key not in self._rad_cache:
                if len(self._rad_cache) >= 12:
                    self._rad_cache.clear()
                rv = radiation_vector(f, self.basis, r_mic, theta_deg, rho, c)
                self._rad_cache[key] = radiation_mode_matrix(rv, self.basis)
            return self._rad_cache[key]
        rv = radiation_vector(f, self.basis, r_mic, theta_deg, rho, c)
        return radiation_mode_matrix(rv, self.basis)

    def modal_properties(self, design: dict):
        damping_rel = float(design.get("case_damping_rel", 1.0))
        mount_rel = float(design.get("mount_stiffness_rel", 1.0))
        E_rel = float(design.get("platform_E_rel", 1.0))
        return modal_properties(
            self.basis, float(design["case_wall_mm"]),
            rib_factor=float(design["case_rib_factor"]),
            zeta0=0.03, E_rel=E_rel, damping_rel=damping_rel,
            mount_stiffness_rel=mount_rel,
        )

    def transfer_v51(self, f, flow, modal_props, rad_mode, op, r_mic: float,
                     theta_deg: float, env: dict, cache_cavity: bool = False):
        return build_v51_transfer(
            self.cavity, f, flow, modal_props, rad_mode, op.Q_m3s,
            r_mic=r_mic, theta_deg=theta_deg, rho=env["rho"], c=env["c"],
            mu=env["mu"], f_diff=5000.0, core_coupling_closure=0.8,
            cache_cavity=cache_cavity,
        )

    @staticmethod
    def transfer_legacy(f, flow, plate_legacy, op, r_mic: float, theta_deg: float,
                        env: dict):
        return legacy_network.build_acoustic_transfer(
            f, flow, plate_legacy, op.Q_m3s, r_mic=r_mic, theta_deg=theta_deg,
            rho=env["rho"], c=env["c"], mu=env["mu"], fmax=1200.0,
        )
