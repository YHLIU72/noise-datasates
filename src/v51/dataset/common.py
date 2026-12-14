"""Shared utilities, design factory and metadata helpers for V5.1-S datasets."""
from __future__ import annotations

import hashlib
import json
import os
import platform as _platform
import subprocess

import numpy as np
import pandas as pd

try:
    import h5py
except Exception:
    h5py = None

from ..configs.platform import (
    BASE_CONFIGS, FIXED, IMP, MOTOR, LAB, P0, RHO0, C0, MU0,
)

CONDITION_VERSION = "COND-V41-30"
PARAMETER_SOURCE_VERSION = "V51-PARAM-1.0"
FIDELITY_MASK_VERSION = "V51-MASK-1.0"


def _canon(obj) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), default=str)


def _sha(obj) -> str:
    return hashlib.sha256(_canon(obj).encode("utf-8")).hexdigest()


def _file_sha(path: str | None) -> str | None:
    if not path or not os.path.isfile(path):
        return None
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _git_commit() -> str | None:
    try:
        return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=os.getcwd(),
                                       stderr=subprocess.DEVNULL, text=True).strip()
    except Exception:
        return None


def _versions() -> dict:
    import scipy
    out = dict(python=_platform.python_version(), numpy=np.__version__,
               scipy=scipy.__version__, pandas=pd.__version__,
               h5py=(h5py.__version__ if h5py else None))
    try:
        import sklearn
        out["sklearn"] = sklearn.__version__
    except Exception:
        out["sklearn"] = None
    return out


def _scalar_dict(d: dict) -> dict:
    out = {}
    for k, v in d.items():
        if isinstance(v, (np.floating, np.integer)):
            out[k] = v.item()
        elif isinstance(v, (float, int, str, bool)) or v is None:
            out[k] = v
        elif isinstance(v, np.ndarray) and v.ndim == 0:
            out[k] = v.item()
    return out


def _nominal_env() -> dict:
    return dict(T_amb_C=23.0, T_K=296.15, rho=float(RHO0), c=float(C0),
                mu=float(MU0), p_atm=float(P0), RH=45.0)


def make_designs(design_specs: list[dict] | None = None) -> list[dict]:
    designs = []
    if design_specs is None:
        design_specs = []
        for base_id, cfg in BASE_CONFIGS.items():
            for imp in IMP:
                design_specs.append(dict(
                    design_id=f"{imp['impeller_id']}_{base_id}",
                    impeller_id=imp["impeller_id"], base_id=base_id,
                    split=cfg["split"], b2_mm=imp["b2_mm"], D1_D2=imp["D1_D2"],
                    beta2_deg=imp["beta2_deg"],
                    tongue_gap_ratio=cfg["tongue_gap_ratio"],
                    evap_thk_mm=cfg["evap_thk_mm"],
                ))
    for spec in design_specs:
        d = dict(FIXED)
        d.update(spec)
        d["blade_spacing_irreg"] = 0.0
        d["lining_coverage"] = 0.0
        d["rpm_top"] = 3658.0
        d["motor_Ke_nom"] = MOTOR.Ke
        d["motor_R20_nom"] = MOTOR.R20
        d["motor_I_limit_A"] = MOTOR.I_limit
        d["motor_P_limit_W"] = MOTOR.P_limit
        d["motor_Vloss_V"] = MOTOR.V_brush
        d["motor_id"] = "M-V5-NOM-001"
        d["material_version"] = "MAT-V5-001"
        d["cond_version"] = CONDITION_VERSION
        designs.append(d)
    return designs


def _geom_inputs(d: dict) -> dict:
    keys = ("D2_mm", "D1_D2", "b2_mm", "beta2_deg", "blade_count", "blade_thk_mm",
            "tongue_gap_ratio", "evap_thk_mm", "evap_area_cm2", "evap_fin_pitch_mm",
            "evap_fin_thk_mm", "heater_thk_mm", "heater_area_cm2", "filter_area_cm2",
            "case_wall_mm", "case_rib_factor", "duct_len_m", "vent_area_cm2",
            "foot_area_cm2", "def_area_cm2", "outlet_edge_mm", "door_blockage")
    return {k: d.get(k) for k in keys}


def _attach_nominal_geometry(d: dict, geom, volute, flow_ref, plate_modal, platform) -> None:
    cad = _sha(_geom_inputs(d))[:16]
    d.update(dict(
        blade_chord_mm=geom.chord_m * 1e3,
        blade_chord_ratio=geom.chord_m / max(geom.radial_span_m, 1e-9),
        blade_solidity=geom.solidity,
        blade_beta1_deg=geom.beta1_deg,
        blade_wrap_deg=geom.wrap_deg,
        blade_thickness_mm=geom.t_max_m * 1e3,
        passage_min_mm=geom.passage_min_m * 1e3,
        inlet_blockage=geom.inlet_blockage,
        outlet_blockage=geom.outlet_blockage,
        A1_m2=geom.A1_m2,
        A2_m2=geom.A2_m2,
        geometry_ok=bool(geom.geometry_ok),
        geometry_note=geom.geometry_note,
        volute_A_out_m2=volute.A_out_m2,
        volute_r_outer_max_m=volute.r_outer_max_m,
        volute_volume_m3=volute.volume_m3,
        volute_length_m=volute.length_m,
        volute_b_v_m=volute.b_v_m,
        case_volume_m3=flow_ref.case_volume_m3,
        case_cavity_Lx_m=flow_ref.cavity_dims_m[0],
        case_cavity_Ly_m=flow_ref.cavity_dims_m[1],
        case_cavity_Lz_m=flow_ref.cavity_dims_m[2],
        plate_f11_Hz=float(plate_modal.fn_hz[0]),
        platform_hash=platform.hash,
        platform_b_v_m=platform.b_v_m,
        platform_plate_a_m=platform.plate_a_m,
        platform_plate_b_m=platform.plate_b_m,
        platform_clearance_mm=float(platform.b_v_m * 1e3 - d["b2_mm"]),
        cad_hash=cad,
        geometry_hash=cad,
        impeller_part_design_id=f"IMPD-{d['impeller_id']}-{cad[:6]}",
        volute_part_design_id=f"VOL-G{float(d['tongue_gap_ratio']) * 100:.0f}",
        core_part_design_id=f"CORE-{float(d['evap_thk_mm']):.1f}".replace(".", "p"),
        case_part_design_id="CASE-PLAT-V51",
    ))


def _reject(design_id, cond_id, unit_index, replicate, stage, reason):
    return dict(design_id=design_id, cond_id=int(cond_id), unit_index=int(unit_index),
                replicate=int(replicate), stage=stage, reason=reason)


class Reject(Exception):
    pass
