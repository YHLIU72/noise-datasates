"""Frozen V6.0 candidate configuration and explicit model-form hypotheses.

Numbers here are declared platform/closure assumptions, not calibrated
parameters.  The frozen V5.1 DOE, 30 conditions, motor and stochastic prior
registry are reused without modification so that paired comparisons remain
valid.
"""
from __future__ import annotations

from dataclasses import dataclass, asdict
import hashlib
import json
import numpy as np

from ..v51.configs.platform import (  # noqa: F401 (re-exported frozen constants)
    BASE_CONFIGS, CONDITIONS, FIXED, IMP, LAB, MOTOR, P0, P_REF, RHO0, C0,
    MU0, GAMMA, ALPHA_AIR, FS_V51, DF_V51, DURATION_V51_S, NSEG_V51,
    N_AVERAGES_V51, F_OUT_MIN, F_OUT_MAX, F_CALC_MIN, F_CALC_MAX,
)

# ---------------------------------------------------------------------------
# Frequency / solver policy
# ---------------------------------------------------------------------------
# Deterministic modal prediction band.  Above this band a diffuse/statistical
# extension is reported in the 20-20 kHz schema but is not claimed as a
# converged deterministic solution.  >10 kHz remains unresolved as in V5.1.
F_DETERMINISTIC_MAX_HZ = 2500.0
F_STATISTICAL_MAX_HZ = 10000.0
F_OUTPUT_MAX_HZ = 20000.0
CAVITY_MODE_MARGIN = 3.00
DUCT_MODE_MARGIN = 1.20
BROADBAND_FREQ_DESIGN = "adaptive_1_72_octave_plus_4Hz_low"
BROADBAND_INTERP_METHOD = "loglog_power_interp"
BROADBAND_LOW_MAX_HZ = 400.0
BROADBAND_OCTAVE_DIVISIONS = 72


def broadcast_frequency_grid(f_min: float = 20.0,
                             f_max: float = F_DETERMINISTIC_MAX_HZ) -> np.ndarray:
    """Adaptive grid: 4 Hz spacing in the low band, 1/72-octave above it."""
    f_low = np.arange(f_min, min(BROADBAND_LOW_MAX_HZ, f_max) + 1e-9, DF_V51)
    if f_max <= BROADBAND_LOW_MAX_HZ:
        return f_low
    n = int(np.ceil(BROADBAND_OCTAVE_DIVISIONS *
                    np.log2(f_max / max(f_low[-1], f_min))))
    f_hi = f_low[-1] * 2.0 ** (np.arange(1, n + 1) / BROADBAND_OCTAVE_DIVISIONS)
    f_hi = f_hi[f_hi <= f_max + 1e-9]
    if len(f_hi) == 0 or f_hi[-1] < f_max - 1e-6:
        f_hi = np.r_[f_hi, f_max]
    return np.unique(np.r_[f_low, f_hi])


# ---------------------------------------------------------------------------
# Explicit layout hypothesis (not measured production geometry)
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class LayoutHypothesis:
    name: str = "V60-LAYOUT-H1-baffled-single-mic"
    duct_aspect_ratio: float = 1.50
    panel_n_modes_per_axis: int = 3
    panel_quad_order: int = 10
    mouth_quad_base: int = 8
    tongue_patch_count: int = 6
    te_patch_count: int = 6
    le_patch_count: int = 4
    tongue_patch_x_frac: float = 0.22
    tongue_patch_y_frac: float = 0.50
    te_patch_x_frac: float = 0.14
    te_patch_y_frac: float = 0.43
    le_patch_x_frac: float = 0.11
    le_patch_y_frac: float = 0.34
    dipole_separation_m: float = 0.001
    mic_range_m: float = 0.50
    mic_polar_deg: float = 30.0
    cavity_damping_zeta: float = 0.06
    cavity_zero_zeta: float = 0.12
    panel_loss_factor: float = 0.03
    rotor_mount_z_frac: float = 0.37
    note: str = (
        "Rectangular equivalent cavity (V5.1 fixed platform), rectangular "
        "1.5:1 ducts, tongue/TE/LE source supports inside the fluid domain, "
        "simply supported PP top panel radiating into z>Lz, outlet mouth "
        "radiating into x>xmouth, one common microphone 0.5 m / 30 deg from "
        "outlet centre. All are layout hypotheses, not vehicle hardware."
    )


LAYOUT = LayoutHypothesis()


@dataclass(frozen=True)
class V60Closures:
    """Uncalibrated source/transfer closure constants (explicit scenarios)."""
    C_te_force: float = 0.10
    C_le_gust: float = 0.18
    C_tongue_sep: float = 0.025
    C_evap: float = 0.020
    C_heater: float = 0.020
    C_damper: float = 0.020
    C_filter: float = 0.012
    C_load_tongue: float = 1.0
    C_potential: float = 0.0
    le_turbulence_intensity: float = 0.05
    le_integral_scale_chord_ratio: float = 0.08
    corcos_alpha_x: float = 0.10
    corcos_alpha_z: float = 0.70
    collector_f_D: float = 0.030
    endwall_C: float = 1.0
    endwall_n_strips: int = 6
    motor_commutation_ripple_frac: float = 0.02
    motor_mount_M_kg: float = 0.12
    motor_mount_C_Ns_m: float = 0.08
    motor_mount_K_N_m: float = 1.2e5
    motor_mount_effective_mass_kg: float = 0.035
    motor_mount_lever_m: float = 0.06
    motor_mount_panel_modal_gain: float = 0.45
    # Work-transfer closure retained unchanged from V5.1 for paired comparison.
    eta_w0: float = 0.59

    def to_dict(self) -> dict:
        return asdict(self)

    def hash(self) -> str:
        payload = json.dumps(self.to_dict(), sort_keys=True).encode()
        return hashlib.sha256(payload).hexdigest()[:16]


CLOSURES = V60Closures()

# Validity mask vocabulary (uint8 bits)
VALIDITY_DETERMINISTIC = 1
VALIDITY_STATISTICAL = 2
VALIDITY_UNRESOLVED_HF = 4
VALIDITY_SEPARATION_FLAG = 8
VALIDITY_INTERP_FLAG = 16
VALIDITY_MODEL_FORM_FLAG = 32
VALIDITY_ENERGY_OK = 64

MODULE_STATUS = dict(
    geometry="parametric_geometry_graph_hypothesis",
    aero="collector_radial_motor_coupled_closure",
    tone="distributed_wake_finite_dipole_closure",
    broadband="goody_corcos_integral_plus_explicit_local_proxies",
    cavity="analytic_modal_multiport_green",
    duct="modal_nodes_section_projection",
    core="differential_resistance_scheme_A",
    structure="two_way_panel_plus_explicit_rotor_mount",
    measurement="virtual_time_series_welch",
    stochastic="v51_hierarchical_prior_registry_reused",
)

# Feature switches used by paired ablations. Main candidate uses all mechanisms.
DEFAULT_FLAGS = dict(
    collector_feedback=True,
    distributed_collector=True,
    radial_strip_endwalls=True,
    distributed_dipoles=True,
    multiport_cavity=True,
    modal_duct_network=True,
    differential_core=True,
    split_core_impedance=False,
    panel_feedback=True,
    local_sources=True,
    corcos_area_integral=True,
    highfreq_statistical_extension=True,
    time_series_welch=True,
    priors=True,
)
