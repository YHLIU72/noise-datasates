"""Explicit rotor-mount force mapping and simply-supported panel helpers.

Acoustic two-way coupling and baffled Rayleigh radiation are implemented in
``v60.kernel.panel_surface``; this module supplies the mechanical excitation
mapping that feeds the same panel port.
"""
from __future__ import annotations

import numpy as np

from ..kernel import panel_modes, plate_mode_shapes, rotor_mount_response


def panel_geometry(case):
    a, b = map(float, case.panel_wh)
    mn, wn, mass, D = panel_modes(
        (a, b), case.panel_t, case.panel_E, case.panel_rhos, case.panel_nu,
        n_mode=int(case.panel_n_modes_per_axis),
        rib_factor=case.panel_rib_factor,
        mount_stiffness_rel=case.panel_mount_rel)
    xy_mount = np.array([[0.40 * a, 0.50 * b]])
    psi_mount = plate_mode_shapes((a, b), mn, xy_mount)[0]
    return dict(area=a * b, modes=mn, wn_hz=wn / (2.0 * np.pi),
                modal_mass=mass, D=D, psi_mount=psi_mount)


def rotor_force_to_panel_pressure(f: float, case, F_N: complex, closures=None):
    """Map an RMS rotor lateral force phasor [N] to panel generalized pressures.

    Uses one explicit SDOF rotor-mount model from V60Closures.  Returns
    (ext_Pa (n_panel_modes,), mechanical_drive_power_W).
    """
    if closures is None:
        from ..configs import CLOSURES as closures
    w = 2.0 * np.pi * f
    M = np.array([[float(closures.motor_mount_M_kg)]])
    C = np.array([[float(closures.motor_mount_C_Ns_m)]])
    K = np.array([[float(closures.motor_mount_K_N_m)]])
    B = np.array([[1.0]])
    # T maps mount displacement to transmitted force; static transmissibility
    # equals motor_mount_panel_modal_gain (explicit closure).
    T = np.array([[float(closures.motor_mount_panel_modal_gain) * float(closures.motor_mount_K_N_m)]])
    F = np.array([[complex(F_N)]])
    F_panel, power = rotor_mount_response(f, M, K, C, B, F, T)
    F_trans = complex(np.asarray(F_panel).reshape(-1)[0])
    pg = panel_geometry(case)
    F_modes = pg["psi_mount"] * F_trans
    ext = F_modes / pg["area"]
    return ext, float(power)


def commutation_force_phasor(case, motor, R_winding_ohm: float,
                             f_Hz: float, closures=None) -> complex:
    """RMS commutator-order lateral force from a declared brush-voltage ripple.

    Minimal RL electromechanical harmonic scenario (no BLDC/PWM orders are
    introduced).  The result is a scenario amplitude, not a calibrated motor.
    """
    if closures is None:
        from ..configs import CLOSURES as closures
    w = 2.0 * np.pi * f_Hz
    V_harm = float(closures.motor_commutation_ripple_frac) * float(motor.V_brush) / np.sqrt(2.0)
    Z = complex(R_winding_ohm) + 1j * w * float(motor.L_a)
    I_harm = V_harm / Z
    T_harm = float(motor.Kt) * I_harm
    r2 = 0.5 * float(case.D2)
    return complex(T_harm / max(r2, 1e-3))


def imbalance_force_phasor(case, imbalance: dict | None, order: int,
                           omega: float) -> complex:
    """Rotating imbalance force RMS phasor at 1X/2X from kg*m and phase."""
    if not imbalance:
        return 0j
    me = float(imbalance.get("imbalance_kgm", 0.0))
    if me <= 0:
        return 0j
    ph = float(imbalance.get("imbalance_phase_rad", 0.0))
    F1_peak = me * omega ** 2
    F1_rms = F1_peak / np.sqrt(2.0)
    if order == 1:
        return complex(F1_rms * np.exp(1j * ph))
    if order == 2:
        ass = case.assembly or {}
        if ass.get("has_2x", False):
            ratio = float(ass.get("f2x_ratio", 0.0))
            ph2 = float(ass.get("phase_2x_rad", 0.0)) + ph
            return complex(F1_rms * ratio * np.exp(1j * ph2))
    return 0j
