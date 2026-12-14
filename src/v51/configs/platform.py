"""Platform constants, frozen DOE, conditions, motor and laboratory settings.

All quantities are SI unless a name explicitly ends in ``_mm``, ``_cm2``,
``_m3h``, ``_deg``, ``_kPa`` or ``_Hz``.  The frozen DOE and the 30
conditions are intentionally identical to V4.1 so that V5.0 is a like-for-like
replacement and the existing train/validation/test split can be reused.
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np

# ---------------------------------------------------------------------------
# Physical constants and reference values
# ---------------------------------------------------------------------------
P_REF = 20e-6          # Pa
W_REF = 1e-12          # W
RHO0 = 1.2             # kg/m3, nominal dry air
MU0 = 1.81e-5          # Pa s
NU0 = MU0 / RHO0       # m2/s
C0 = 343.0             # m/s
GAMMA = 1.4
P0 = 101325.0          # Pa
T0 = 293.15            # K
CP_AIR = 1005.0        # J/(kg K)
K_AIR = 0.026          # W/(m K)
ALPHA_AIR = 2.2e-5     # m2/s, thermal diffusivity

# ---------------------------------------------------------------------------
# Frozen impeller Box-Behnken design (13 points)
# ---------------------------------------------------------------------------
IMP_LEVELS = {
    "b2_mm": (60.0, 65.0, 70.0),
    "D1_D2": (0.76, 0.79, 0.82),
    "beta2_deg": (150.0, 157.0, 164.0),
}
IMP_FACTORS = ["b2_mm", "D1_D2", "beta2_deg"]
BB_CODED = [(-1, -1, 0), (-1, 1, 0), (1, -1, 0), (1, 1, 0),
            (-1, 0, -1), (-1, 0, 1), (1, 0, -1), (1, 0, 1),
            (0, -1, -1), (0, -1, 1), (0, 1, -1), (0, 1, 1), (0, 0, 0)]


def build_impellers() -> list[dict]:
    imp = []
    for k, coded in enumerate(BB_CODED):
        row = {"impeller_id": f"I{k + 1:02d}"}
        for nm, c in zip(IMP_FACTORS, coded):
            lo, mid, hi = IMP_LEVELS[nm]
            row[nm] = round(mid + c * (hi - mid), 3)
        imp.append(row)
    return imp


IMP = build_impellers()

# ---------------------------------------------------------------------------
# Frozen 9 base configurations (3 tongue gaps x 3 evaporator thicknesses)
# ---------------------------------------------------------------------------
BASE_CONFIGS = {
    "B1": dict(tongue_gap_ratio=0.04, evap_thk_mm=35.0, split="train"),
    "B2": dict(tongue_gap_ratio=0.06, evap_thk_mm=35.0, split="train"),
    "B3": dict(tongue_gap_ratio=0.08, evap_thk_mm=35.0, split="test"),
    "B4": dict(tongue_gap_ratio=0.04, evap_thk_mm=47.5, split="val"),
    "B5": dict(tongue_gap_ratio=0.06, evap_thk_mm=47.5, split="train"),
    "B6": dict(tongue_gap_ratio=0.08, evap_thk_mm=47.5, split="train"),
    "B7": dict(tongue_gap_ratio=0.04, evap_thk_mm=60.0, split="train"),
    "B8": dict(tongue_gap_ratio=0.06, evap_thk_mm=60.0, split="test"),
    "B9": dict(tongue_gap_ratio=0.08, evap_thk_mm=60.0, split="train"),
}

# Fixed bare-assembly hardware.  These values are platform definitions, not
# fitted coefficients.  ``blade_chord_ratio`` is kept only for interface
# compatibility; V5 computes the actual chord from the camber line.
FIXED = dict(
    D2_mm=160.0,
    tongue_radius_ratio=0.05,
    volute_exp_deg=6.0,
    bellmouth_ratio=0.12,
    Q_target_max_m3h=550.0,
    evap_area_cm2=500.0,
    evap_fin_pitch_mm=1.3,
    evap_fin_thk_mm=0.10,
    heater_thk_mm=32.0,
    heater_area_cm2=280.0,
    filter_area_cm2=450.0,
    case_wall_mm=2.4,
    case_rib_factor=2.0,
    duct_len_m=0.28,
    vent_area_cm2=170.0,
    foot_area_cm2=150.0,
    def_area_cm2=120.0,
    outlet_edge_mm=1.6,
    door_blockage=0.10,
    blade_thk_mm=1.2,
    blade_chord_ratio=1.15,
    motor_mount_fn_Hz=50.0,
    blade_count=38,
    motor_type="BRUSHED_DC",
    commutator_segments=10,
    bldc_slots=0,
    bldc_poles=0,
    pwm_freq_Hz=0,
    filter_type="particle",
    case_density=1150.0,
    motor_cover=1,
)

# ---------------------------------------------------------------------------
# 30 conditions: 5 groups x 6 blower levels
# ---------------------------------------------------------------------------
LEVEL_VOLTS = np.linspace(4.0, 13.5, 8)
GEARS = [1, 2, 4, 5, 7, 8]
COND_GROUPS = [
    ("C1_VENT_REC_COLD", "VENT", "REC", 0.0),
    ("C2_VENT_FRE_COLD", "VENT", "FRE", 0.0),
    ("C3_FOOT_REC_COLD", "FOOT", "REC", 0.0),
    ("C4_DEF_FRE_HOT", "DEF", "FRE", 1.0),
    ("C5_VENT_REC_HOT", "VENT", "REC", 1.0),
]
REF_GROUP = "C1_VENT_REC_COLD"


def build_conditions() -> list[dict]:
    conds, cid = [], 0
    for grp, mode, intake, blend in COND_GROUPS:
        for lv in GEARS:
            cid += 1
            conds.append(dict(
                mode=mode, intake=intake, blend=float(blend),
                blower_level=int(lv), V_set=float(LEVEL_VOLTS[lv - 1]),
                cond_id=cid, cond_group=grp,
            ))
    return conds


CONDITIONS = build_conditions()
assert len(CONDITIONS) == 30

# ---------------------------------------------------------------------------
# Unseen A/B structures (same nominal motor, same V5-L model)
# ---------------------------------------------------------------------------
UNSEEN = {
    "HVAC-NEW-A": dict(impeller_id="I-NEW-A", base_id="B-NEW-A", split="unseen",
                       b2_mm=63.0, D1_D2=0.78, beta2_deg=155.0,
                       tongue_gap_ratio=0.05, evap_thk_mm=42.0),
    "HVAC-NEW-B": dict(impeller_id="I-NEW-B", base_id="B-NEW-B", split="unseen",
                       b2_mm=67.0, D1_D2=0.81, beta2_deg=160.0,
                       tongue_gap_ratio=0.07, evap_thk_mm=55.0),
}

# ---------------------------------------------------------------------------
# Nominal brushed-DC motor (one motor file shared by all designs and A/B)
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class MotorParams:
    Ke: float = 0.023014977587909977       # V/(rad/s)
    Kt: float = 0.023014977587909977       # N m/A (SI ideal brushed DC)
    R20: float = 0.2094635270259946        # ohm at 20 C
    alpha_cu: float = 3.93e-3              # 1/K
    I_limit: float = 17.808660748943275    # A
    P_limit: float = 231.51258973626258    # W electrical
    V_brush: float = 0.998809046280167     # V
    J: float = 2.0e-3                      # kg m2 rotor + impeller
    L_a: float = 1.1e-3                    # H
    R_th0: float = 0.90                    # K/W at nominal flow
    C_th: float = 120.0                    # J/K
    T_fric0: float = 0.006                 # N m
    k_fric: float = 1.0e-5                 # N m s
    rpm_limit: float = 5500.0

    def R_winding(self, T_w_C: float) -> float:
        return self.R20 * (1.0 + self.alpha_cu * (T_w_C - 20.0))

    def friction_torque(self, omega: float) -> float:
        return self.T_fric0 + self.k_fric * abs(omega)

    def thermal_resistance(self, Q_m3s: float, Q_nom_m3s: float = 0.158) -> float:
        # Forced convection improves with flow; the exponent is a standard
        # turbulent duct correlation, not a per-design fit.
        q = max(Q_m3s, 1.0e-4)
        return self.R_th0 / (1.0 + 1.5 * (q / Q_nom_m3s) ** 0.8)


MOTOR = MotorParams()


@dataclass(frozen=True)
class SourceClosures:
    """Single calibrated source/partition closures for the V5-L chain."""
    C_tongue: float = 2.0
    eta_bb: float = 5.0e-7
    tone_rel_width: float = 0.0015
    C_TE: float = 0.05
    C_LE: float = 0.02
    C_VS: float = 0.15
    C_core: float = 2.0e-6
    C_motor: float = 1.0e-8
    eta_motor_tone: float = 2.0e-9


SOURCES = SourceClosures()

# ---------------------------------------------------------------------------
# Laboratory / virtual instrument (fixed LabA policy)
# ---------------------------------------------------------------------------
LAB = dict(
    name="LabA",
    desc="OEM semi-anechoic room, 63 Hz cut-off, ~13 dB(A) background, 0.5 m / 30 deg",
    r=0.50,
    theta_deg=30.0,
    h_src=0.90,
    h_mic=1.10,
    f_cut=63.0,
    bg_dBA=13.0,
    T_rec_s=(10.0, 30.0),
    mic_incidence_deg=30.0,
    windscreen=False,
    # Inlet-side probe direction: a documented reduced-order closure, not a
    # measured second microphone position.  (V5.0 hard-coded 0.65 m / 140 deg.)
    inlet_probe_r=0.65,
    inlet_probe_theta_deg=140.0,
)

# ---------------------------------------------------------------------------
# V5.1-S virtual measurement and frequency grid
# ---------------------------------------------------------------------------
FS_V51 = 51200.0
DF_V51 = 4.0
DURATION_V51_S = 20.0
NSEG_V51 = int(round(FS_V51 / DF_V51))              # 12800
N_AVERAGES_V51 = int(1 + (int(FS_V51 * DURATION_V51_S) - NSEG_V51) // (NSEG_V51 // 2))  # 159
F_OUT_MIN = 20.0
F_OUT_MAX = 20000.0
F_CALC_MIN = 16.0
F_CALC_MAX = 22500.0
F_UNRESOLVED_ABOVE = 10000.0
F_MODAL_MAX_HZ = 5000.0     # analytic cavity modal sum limit; above: diffuse closure
F_DIRECT_SOLVER_MAX_HZ = None  # no direct solver evidence in this release

# Geometry policy labels
GEOMETRY_POLICIES = ("legacy_v50", "fixed_platform_crossed")
# Platform reference b2 for the fixed-platform volute width (centre impeller)
PLATFORM_REF_B2_MM = 65.0
PLATFORM_BV_OVER_B2 = 1.30
PLATFORM_MIN_AXIAL_CLEARANCE_MM = 4.0   # two-sided total, documented assumption


# ---------------------------------------------------------------------------
# Materials (nominal handbook values; tolerances are modelling assumptions)
# ---------------------------------------------------------------------------
MATERIALS = {
    "case_PP_T20": dict(E=2.5e9, rho=1150.0, nu=0.35, loss_factor=0.03),
    "blade_PP": dict(E=2.2e9, rho=1050.0, nu=0.35, loss_factor=0.02),
    "copper": dict(alpha=3.93e-3, rho_20=1.72e-8),
    "air": dict(rho=RHO0, mu=MU0, c=C0, gamma=GAMMA, p0=P0, T0=T0),
}

# ---------------------------------------------------------------------------
# Fidelity vocabulary (stored in every record)
# ---------------------------------------------------------------------------
FIDELITY = dict(
    overall="L_rom",
    aero="1D_meanline_closure",
    tone="wake_transport_sears_closure",
    broadband="semiempirical_power_closure",
    transfer="tmm_multimode_rom",
    structure="modal_plate_rom",
    motor="lumped_dynamic_thermal_rom",
    measurement="virtual_instrument",
    data_origin="physics_hybrid_synthetic",
    solver_status="reduced_order_closure",
)

# Mode-dependent outlet geometry.  BILEVEL / FOOT_DEF are kept for interface
# compatibility although the frozen 30-condition set uses only VENT/FOOT/DEF.
MODE_OUTLET_AREA = {
    "VENT": FIXED["vent_area_cm2"] * 1e-4,
    "FOOT": FIXED["foot_area_cm2"] * 1e-4,
    "DEF": FIXED["def_area_cm2"] * 1e-4,
    "BILEVEL": 0.5 * (FIXED["vent_area_cm2"] + FIXED["foot_area_cm2"]) * 1e-4,
    "FOOT_DEF": 0.5 * (FIXED["foot_area_cm2"] + FIXED["def_area_cm2"]) * 1e-4,
}
MODE_LOSS = {"VENT": 1.45, "FOOT": 1.85, "DEF": 2.15, "BILEVEL": 1.65, "FOOT_DEF": 1.95}
MODE_PATH_LEN = {"VENT": 0.20, "FOOT": 0.27, "DEF": 0.24, "BILEVEL": 0.23, "FOOT_DEF": 0.25}
