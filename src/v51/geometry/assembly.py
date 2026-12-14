"""Flow-path and acoustic-cavity layout for the bare HVAC assembly.

The layout uses the mode-door outlet area, the intake path and the core
thickness from the frozen DOE.  It is a reduced-order geometry: one inlet port,
one outlet port and an equivalent cavity.  The cavity dimensions are derived
from the volute envelope so that the acoustic modal density changes with the
design, as it would physically.
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np

from ..configs.platform import MODE_OUTLET_AREA, MODE_LOSS, MODE_PATH_LEN, FIXED
from .core import CoreGeometry, build_core, build_filter
from .impeller import BladeGeometry
from .volute import VoluteGeometry


@dataclass
class FlowPath:
    condition: dict
    mode: str
    intake: str
    blend: float
    outlet_area_m2: float
    outlet_length_m: float
    outlet_mouth_area_m2: float
    outlet_mouth_length_m: float
    outlet_duct_area_m2: float
    outlet_duct_length_m: float
    inlet_area_m2: float
    inlet_length_m: float
    inlet_mouth_area_m2: float
    inlet_mouth_length_m: float
    inlet_duct_area_m2: float
    inlet_duct_length_m: float
    case_volume_m3: float
    cavity_dims_m: tuple
    source_pos_m: tuple
    outlet_port_pos_m: tuple
    inlet_port_pos_m: tuple
    evap: CoreGeometry
    heater: CoreGeometry
    filter: CoreGeometry
    mode_loss: float
    intake_loss: float
    hot_fraction: float


def build_flow_path(condition: dict, blade: BladeGeometry,
                    volute: VoluteGeometry, design: dict,
                    platform=None) -> FlowPath:
    mode = str(condition["mode"])
    intake = str(condition["intake"])
    blend = float(condition.get("blend", 0.0))
    mouth_area = MODE_OUTLET_AREA.get(mode, MODE_OUTLET_AREA["VENT"])
    outlet_duct_area = max(1.20 * mouth_area, 0.020)
    outlet_length = float(design["duct_len_m"]) * (0.85 + 0.25 * MODE_PATH_LEN.get(mode, 0.22) / 0.22)
    mouth_length = 0.04 + 0.01 * (1.0 - mouth_area / MODE_OUTLET_AREA["VENT"])
    if intake == "REC":
        inlet_area = 0.020
        inlet_length = 0.15
        intake_loss = 0.35
    else:
        inlet_area = 0.018
        inlet_length = 0.24
        intake_loss = 0.65
    inlet_mouth_area = 1.15 * inlet_area
    inlet_mouth_length = 0.03
    evap = build_core("evaporator", float(design["evap_area_cm2"]),
                      float(design["evap_thk_mm"]),
                      float(design["evap_fin_pitch_mm"]),
                      float(design["evap_fin_thk_mm"]),
                      louver_angle_deg=27.0,
                      permeability_rel=float(design.get("core_permeability_rel", 1.0)))
    heater = build_core("heater", float(design["heater_area_cm2"]),
                        float(design["heater_thk_mm"]),
                        fin_pitch_mm=1.6, fin_thk_mm=0.10,
                        louver_angle_deg=0.0, kind="parallel_plate")
    filt = build_filter(float(design["filter_area_cm2"]), 20.0)
    if platform is not None:
        # fixed-platform-crossed: cavity envelope frozen from the centre
        # impeller reference platform (does not follow each impeller b2).
        Lx, Ly, Lz = platform.cavity_dims_m
        case_volume = platform.case_volume_m3
    else:
        # legacy_v50: cavity envelope derived from each design's volute.
        Lx = float(np.clip(2.4 * volute.r_outer_max_m, 0.24, 0.40))
        Ly = float(np.clip(1.8 * volute.r_outer_max_m, 0.20, 0.32))
        Lz = float(np.clip(1.6 * volute.r_outer_max_m, 0.16, 0.26))
        case_volume = max(volute.volume_m3 + 0.35 * Lx * Ly * Lz, 0.004)
    source = (0.18 * Lx, 0.50 * Ly, 0.50 * Lz)
    outlet_port = (0.92 * Lx, 0.50 * Ly, 0.50 * Lz)
    inlet_port = (0.06 * Lx, 0.50 * Ly, 0.50 * Lz)
    # Placeholder only; the solved pressure-balanced split overwrites this in
    # the dataset driver before the acoustic transfer is built.
    hot_fraction = 0.0
    return FlowPath(
        condition=dict(condition), mode=mode, intake=intake, blend=blend,
        outlet_area_m2=mouth_area, outlet_length_m=outlet_length,
        outlet_mouth_area_m2=mouth_area, outlet_mouth_length_m=mouth_length,
        outlet_duct_area_m2=outlet_duct_area, outlet_duct_length_m=outlet_length,
        inlet_area_m2=inlet_area, inlet_length_m=inlet_length,
        inlet_mouth_area_m2=inlet_mouth_area, inlet_mouth_length_m=inlet_mouth_length,
        inlet_duct_area_m2=inlet_area, inlet_duct_length_m=inlet_length,
        case_volume_m3=case_volume,
        cavity_dims_m=(Lx, Ly, Lz),
        source_pos_m=source, outlet_port_pos_m=outlet_port, inlet_port_pos_m=inlet_port,
        evap=evap, heater=heater, filter=filt,
        mode_loss=float(MODE_LOSS.get(mode, 1.5)),
        intake_loss=float(intake_loss),
        hot_fraction=float(hot_fraction),
    )
