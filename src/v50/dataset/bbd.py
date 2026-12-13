#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""V5.0-L BBD dataset driver: 13 impellers x 9 bases x 30 conditions.

The driver writes the V4.1-compatible tables plus the V5 provenance files:
fidelity masks, source/operator archives, case manifests and an uncertainty
table.  It never claims measured or CFD/FEA data.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass, asdict
import hashlib
import json
import os
import time
from datetime import datetime, timezone

import numpy as np
import pandas as pd

try:
    import h5py
except Exception as exc:  # pragma: no cover
    h5py = None
    _H5_ERR = exc

from .. import __version__
from ..aero.meanline import AeroClosures
from ..aero.system import NoOperatingPoint, solve_operating_point
from ..acoustics.network import build_acoustic_transfer
from ..configs.platform import (
    BASE_CONFIGS, CONDITIONS, FIDELITY, FIXED, IMP, IMP_FACTORS, LAB, MOTOR,
    P_REF, SOURCES, MotorParams,
)
from ..coupling.response import build_tones_and_broadband
from ..coupling.sources import assemble_spectrum
from ..geometry.assembly import build_flow_path
from ..geometry.impeller import build_blade_geometry
from ..geometry.volute import build_volute_geometry
from ..measurement.metrics import (
    VirtualInstrument, bpf_metrics, oaspl_from_bins, third_octave_bands,
    third_octave_from_bins,
)
from ..structure.plate import build_plate

FIDELITY_MASK_CLOSURE = 1
FIDELITY_MASK_UNRESOLVED = 0


@dataclass
class GenConfig:
    out_dir: str = os.path.join("data", "v50", "v50_L_rom")
    seed: int = 2026
    df: float = 4.0
    f_min: float = 20.0
    f_max: float = 20000.0
    f_calc_min: float = 16.0
    f_calc_max: float = 22500.0
    limit: int | None = None
    n_designs: int = 117
    f_unresolved_above: float = 10000.0
    save_clean: bool = True
    role: str = "main"


def _canon(obj) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), default=str)


def _sha(obj) -> str:
    return hashlib.sha256(_canon(obj).encode("utf-8")).hexdigest()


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
        d["cond_version"] = "COND-V41-30"
        designs.append(d)
    return designs


def _attach_geometry(design: dict, geom, volute, flow_ref, plate) -> None:
    design.update(dict(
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
        case_volume_m3=flow_ref.case_volume_m3,
        case_cavity_Lx_m=flow_ref.cavity_dims_m[0],
        case_cavity_Ly_m=flow_ref.cavity_dims_m[1],
        case_cavity_Lz_m=flow_ref.cavity_dims_m[2],
        plate_f11_Hz=plate.modes[0][2],
    ))
    geom_inputs = {k: design[k] for k in (
        "D2_mm", "D1_D2", "b2_mm", "beta2_deg", "blade_count", "blade_thk_mm",
        "tongue_gap_ratio", "evap_thk_mm", "evap_area_cm2", "evap_fin_pitch_mm",
        "evap_fin_thk_mm", "heater_thk_mm", "heater_area_cm2", "filter_area_cm2",
        "case_wall_mm", "case_rib_factor", "duct_len_m", "vent_area_cm2",
        "foot_area_cm2", "def_area_cm2", "outlet_edge_mm", "door_blockage",
    )}
    design["cad_hash"] = _sha(geom_inputs)[:16]
    design["geometry_hash"] = design["cad_hash"]
    design["impeller_part_id"] = f"IMP-{design['impeller_id']}-{design['cad_hash'][:6]}"
    design["volute_part_id"] = f"VOL-{design['base_id']}-{design['cad_hash'][6:12]}"
    design["core_stack_part_id"] = (f"CORE-{design['evap_thk_mm']:.1f}-"
                                    f"{design['evap_area_cm2']:.0f}-"
                                    f"{design['heater_thk_mm']:.1f}")
    design["case_part_id"] = (f"CASE-{design['case_wall_mm']:.1f}-"
                              f"{design['case_rib_factor']:.1f}")


class V50Study:
    def __init__(self, cfg: GenConfig, design_specs: list[dict] | None = None):
        self.cfg = cfg
        self.design_specs = design_specs
        self.closures = AeroClosures()
        self.sources = SOURCES
        self.motor = MOTOR
        self.rng = np.random.default_rng(cfg.seed)
        self.designs = None
        self.geoms = {}
        self.volutes = {}
        self.flows_ref = {}
        self.plates = {}
        self.f_calc = np.arange(cfg.f_calc_min, cfg.f_calc_max + 1e-9, cfg.df)
        self.f_out = np.arange(cfg.f_min, cfg.f_max + 1e-9, cfg.df)
        self.out_mask = (self.f_calc >= cfg.f_min - 1e-9) & (self.f_calc <= cfg.f_max + 1e-9)
        if not np.allclose(self.f_out, self.f_calc[self.out_mask]):
            raise ValueError("frequency axis alignment failed")
        self.vi = VirtualInstrument(self.f_calc, cfg.df, LAB)

    def build(self):
        designs = make_designs(self.design_specs)
        self.geoms, self.volutes, self.flows_ref, self.plates = {}, {}, {}, {}
        for d in designs:
            geom = build_blade_geometry(d["D2_mm"], d["D1_D2"], d["b2_mm"], d["beta2_deg"])
            volute = build_volute_geometry(
                geom.D2_m, geom.b2_m, d["tongue_gap_ratio"],
                d["Q_target_max_m3h"] / 3600.0,
                np.pi * geom.D2_m * d["rpm_top"] / 60.0,
                d["tongue_radius_ratio"],
            )
            cond_ref = next(c for c in CONDITIONS if c["cond_group"] == "C1_VENT_REC_COLD"
                            and c["blower_level"] == 8)
            flow_ref = build_flow_path(cond_ref, geom, volute, d)
            plate = build_plate(
                a_m=float(np.clip(1.6 * volute.r_outer_max_m, 0.24, 0.36)),
                b_m=float(np.clip(1.2 * volute.r_outer_max_m, 0.18, 0.28)),
                h_mm=float(d["case_wall_mm"]),
                rib_factor=float(d["case_rib_factor"]),
            )
            _attach_geometry(d, geom, volute, flow_ref, plate)
            self.geoms[d["design_id"]] = geom
            self.volutes[d["design_id"]] = volute
            self.flows_ref[d["design_id"]] = flow_ref
            self.plates[d["design_id"]] = plate
        self.designs = designs
        return designs

    def generate(self, verbose: bool = True):
        if self.designs is None:
            self.build()
        cfg = self.cfg
        os.makedirs(cfg.out_dir, exist_ok=True)
        rows, refs, spec_meas, spec_phys, masks, manifests = [], [], [], [], [], []
        src_psd_coarse, op_data, plate_data = [], [], []
        source_names = ["trailing_edge", "leading_edge", "vortex", "core", "motor"]
        f_coarse = np.geomspace(64.0, 20000.0, 256)
        op_idx = np.linspace(0, len(self.f_calc) - 1, 512).astype(int)
        rejections = []
        run_id = 0
        t0 = time.time()
        limit = cfg.limit
        total_conditions = len(CONDITIONS)
        for di, d in enumerate(self.designs):
            geom = self.geoms[d["design_id"]]
            volute = self.volutes[d["design_id"]]
            plate = self.plates[d["design_id"]]
            Qd = d["Q_target_max_m3h"] / 3600.0
            if not geom.geometry_ok:
                rejections.append(dict(design_id=d["design_id"], cond_id=-1,
                                       reason=f"geometry:{geom.geometry_note}"))
                continue
            for c in CONDITIONS:
                if limit is not None and run_id >= limit:
                    break
                flow = build_flow_path(c, geom, volute, d)
                try:
                    op = solve_operating_point(
                        c["V_set"], flow, geom, volute, self.closures, Qd,
                        self.motor, T_amb_C=23.0,
                    )
                except NoOperatingPoint as exc:
                    rejections.append(dict(design_id=d["design_id"],
                                           cond_id=c["cond_id"], reason=f"aero:{exc}"))
                    continue
                try:
                    # Use the pressure-balanced hot-path fraction from the
                    # solved operating point in the acoustic heater element.
                    flow.hot_fraction = float(op.hot_fraction)
                    f_bpf = np.arange(1, 7) * geom.Z * op.N_rpm / 60.0
                    f_comm = op.N_rpm / 60.0 * 10.0
                    f_tone = np.r_[f_bpf, f_comm]
                    trb = build_acoustic_transfer(
                        self.f_calc, flow, plate, op.Q_m3s, r_mic=LAB["r"],
                        theta_deg=LAB["theta_deg"], fmax=1200.0,
                    )
                    trt = build_acoustic_transfer(
                        f_tone, flow, plate, op.Q_m3s, r_mic=LAB["r"],
                        theta_deg=LAB["theta_deg"], fmax=1200.0,
                    )
                    P_psd, tones, diag = build_tones_and_broadband(
                        self.f_calc, f_tone, geom, volute, flow, op, trb, trt,
                        self.motor, self.sources,
                    )
                    P_bins, tone_table = assemble_spectrum(
                        self.f_calc, P_psd * cfg.df, tones,
                        self.sources.tone_rel_width,
                    )
                    P_obs = self.vi.apply(P_bins)
                except Exception as exc:  # keep the generator robust; record the reason
                    rejections.append(dict(design_id=d["design_id"],
                                           cond_id=c["cond_id"],
                                           reason=f"acoustic:{type(exc).__name__}:{str(exc)[:80]}"))
                    continue

                P_phys_out = P_bins[self.out_mask].astype(np.float32)
                P_obs_out = P_obs[self.out_mask].astype(np.float32)
                LZ, LA = oaspl_from_bins(self.f_out, P_obs_out)
                fc, TO_full, band_power_full, nominal = third_octave_from_bins(
                    self.f_calc, P_obs, cfg.df)
                _, TO_out, _, _ = third_octave_from_bins(self.f_out, P_obs_out, cfg.df)
                fb = op.N_rpm * geom.Z / 60.0
                bpf = bpf_metrics(self.f_out, P_obs_out, fb)

                row = dict(
                    run_id=run_id, design_id=d["design_id"],
                    impeller_id=d["impeller_id"], base_id=d["base_id"],
                    split=d["split"], cond_id=c["cond_id"], cond_group=c["cond_group"],
                    unit_id=f"{d['design_id']}_U1", session_id=run_id + 1, lab="LabA",
                    replicate=0, mode=c["mode"], intake=c["intake"],
                    blend_door=c["blend"], blower_level=c["blower_level"],
                    motor_type=d["motor_type"], V_supply_V=round(c["V_set"], 3),
                    V_motor_meas_V=round(op.V_motor, 4), rpm_set=np.nan,
                    I_meas_A=round(op.I_A, 4), P_elec_W=round(op.P_elec_W, 4),
                    rpm_meas=round(op.N_rpm, 2), Q_meas_m3h=round(op.Q_m3s * 3600.0, 4),
                    dP_fan_total_meas_Pa=round(op.dp_fan_total_Pa, 4),
                    dP_fan_static_Pa=round(op.dp_fan_static_Pa, 4),
                    BPF_Hz_from_rpm=round(fb, 4),
                    U2_tip_ms=round(np.pi * geom.D2_m * op.N_rpm / 60.0, 4),
                    V_face_evap_ms=round(op.Q_m3s / flow.evap.area_m2, 5),
                    V_outlet_main_ms=round(op.Q_m3s / flow.outlet_mouth_area_m2, 5),
                    T_amb_C=23.0, RH_pct=45.0, p_atm_kPa=101.3,
                    mic_r_m=LAB["r"], mic_theta_deg=LAB["theta_deg"],
                    record_time_s=20.0, n_averages=159,
                    OASPL_dB=round(float(LZ), 4), OASPL_dBA=round(float(LA), 4),
                    qc_flag="ok_rom", hot_flow_fraction=round(op.hot_fraction, 5),
                    dP_inlet_est_Pa=round(op.system.dp_inlet_Pa, 4),
                    dP_filter_est_Pa=round(op.system.dp_filter_Pa, 4),
                    dP_evap_est_Pa=round(op.system.dp_evap_Pa, 4),
                    dP_heater_blend_est_Pa=round(op.system.dp_heater_branch_Pa, 4),
                    dP_case_est_Pa=round(op.system.dp_case_Pa, 4),
                    dP_outlet_est_Pa=round(op.system.dp_outlet_Pa, 4),
                    dP_system_est_Pa=round(op.system.dp_total_Pa, 4),
                    data_origin=FIDELITY["data_origin"],
                    fidelity=FIDELITY["overall"],
                    solver_status=FIDELITY["solver_status"],
                    uncertainty_id="U-V5L-001",
                    aero_fidelity=FIDELITY["aero"],
                    tone_fidelity=FIDELITY["tone"],
                    broadband_fidelity=FIDELITY["broadband"],
                    transfer_fidelity=FIDELITY["transfer"],
                    structure_fidelity=FIDELITY["structure"],
                    motor_fidelity=FIDELITY["motor"],
                    measurement_fidelity=FIDELITY["measurement"],
                    geometry_hash=d["geometry_hash"],
                    motor_id=d["motor_id"],
                    cond_version=d["cond_version"],
                )
                for nm, val in zip(nominal, TO_full):
                    row[f"TO_full_{nm}Hz"] = round(float(val), 4)
                for nm, val in zip(nominal, TO_out):
                    row[f"TO_{nm}Hz"] = round(float(val), 4)
                row.update({k: (round(float(v), 5) if np.isfinite(v) else np.nan)
                            for k, v in bpf.items()})

                tone_lookup = {t["f_Hz"]: t for t in tone_table}
                tone_spl = {}
                for i, fj in enumerate(f_bpf):
                    key = min(tone_lookup, key=lambda x: abs(x - fj)) if tone_lookup else None
                    if key is not None and abs(key - fj) < 0.01 * max(fj, 1.0):
                        tone_spl[f"BPF{i + 1}_SPL_dB"] = tone_lookup[key]["tone_SPL_dB"]
                    else:
                        tone_spl[f"BPF{i + 1}_SPL_dB"] = np.nan
                W_bb = float(sum(diag["source_power_bb"].values()))
                W_tone = 0.0
                for i, q in enumerate(diag["tone_source_q"].values()):
                    if 20.0 <= f_bpf[i] <= 20000.0:
                        W_tone += 0.5 * abs(q) ** 2 * max(trt.Z_cav[i].real, 0.0)
                W_src = W_bb + W_tone
                ref = dict(
                    run_id=run_id, design_id=d["design_id"], cond_id=c["cond_id"],
                    true_mode=c["mode"], true_intake=c["intake"],
                    Q_true_m3h=op.Q_m3s * 3600.0, dP_true_Pa=op.dp_fan_static_Pa,
                    dP_fan_total_true_Pa=op.dp_fan_total_Pa, rpm_true=op.N_rpm,
                    phi=op.Q_m3s / max(op.fan.U2 * np.pi * geom.D2_m * geom.b2_m, 1e-12),
                    psi=2.0 * op.dp_fan_static_Pa / max(1.2 * op.fan.U2 ** 2, 1e-12),
                    eta_fan=op.eta_fan, torque_Nm=op.T_load_Nm, P_shaft_W=op.P_shaft_W,
                    P_el_true_W=op.P_elec_W, I_true_A=op.I_A,
                    V_terminal_true_V=op.V_motor, eta_motor=op.eta_motor,
                    T_winding_C=op.T_winding_C, hot_fraction=op.hot_fraction,
                    current_limited=op.current_limited, power_limited=op.power_limited,
                    dp_inlet_true_Pa=op.system.dp_inlet_Pa,
                    dp_filter_true_Pa=op.system.dp_filter_Pa,
                    dp_evap_true_Pa=op.system.dp_evap_Pa,
                    dp_heater_true_Pa=op.system.dp_heater_branch_Pa,
                    dp_case_true_Pa=op.system.dp_case_Pa,
                    dp_turn_true_Pa=op.system.dp_turn_Pa,
                    dp_outlet_true_Pa=op.system.dp_outlet_Pa,
                    W_source_screen_W=W_src,
                    W_source_over_shaft=W_src / max(op.P_shaft_W, 1e-12),
                    wake_du_ms=diag["wake"]["du_ms"], wake_w_m=diag["wake"]["w_m"],
                    wake_delta_m=diag["wake"]["delta_m"],
                    wake_pitch_m=diag["wake"]["pitch_m"],
                    tone_BPF1_q=diag["tone_source_q"].get("BPF1", 0.0),
                    fidelity=FIDELITY["overall"], solver_status=FIDELITY["solver_status"],
                    **tone_spl,
                    **{f"source_{k}_W": v for k, v in diag["source_power_bb"].items()},
                    OASPL_clean_dB=float(LZ), OASPL_clean_dBA=float(LA),
                )
                rows.append(row)
                refs.append(ref)
                src_psd_coarse.append(np.stack([
                    np.interp(f_coarse, self.f_calc, diag["source_psd_bb"][k], left=0.0, right=0.0)
                    for k in source_names
                ]).astype(np.float32))
                op_data.append(dict(
                    H_out=trb.H_out[op_idx].astype(np.complex64),
                    H_in=trb.H_in[op_idx].astype(np.complex64),
                    H_case=trb.H_case[op_idx].astype(np.complex64),
                    H_core=trb.H_core[op_idx].astype(np.complex64),
                    Z_cav=trb.Z_cav[op_idx].astype(np.complex64),
                ))
                plate_data.append(dict(
                    freqs=np.array([m[2] for m in plate.modes], np.float32),
                    modes=np.array([[m[0], m[1]] for m in plate.modes], np.int16),
                ))
                spec_meas.append(10.0 * np.log10(np.maximum(P_obs_out / P_REF ** 2, 1e-300)).astype(np.float32))
                spec_phys.append(P_phys_out)
                mask = np.where(self.f_out <= cfg.f_unresolved_above,
                                FIDELITY_MASK_CLOSURE, FIDELITY_MASK_UNRESOLVED).astype(np.uint8)
                masks.append(mask)
                manifests.append(dict(
                    run_id=run_id, design_id=d["design_id"], cond_id=c["cond_id"],
                    geometry_hash=d["geometry_hash"],
                    input_hash=_sha({**{k: d[k] for k in (
                        "D2_mm", "D1_D2", "b2_mm", "beta2_deg", "blade_count",
                        "blade_thk_mm", "tongue_gap_ratio", "evap_thk_mm",
                        "evap_area_cm2", "evap_fin_pitch_mm", "evap_fin_thk_mm",
                        "heater_thk_mm", "heater_area_cm2", "filter_area_cm2",
                        "case_wall_mm", "case_rib_factor", "duct_len_m",
                        "vent_area_cm2", "foot_area_cm2", "def_area_cm2",
                        "outlet_edge_mm", "door_blockage")},
                        "condition": c, "motor": MOTOR.__dict__,
                        "closures": self.closures.__dict__,
                        "sources": self.sources.__dict__}),
                    solver_version=__version__, fidelity=FIDELITY["overall"],
                    solver_status=FIDELITY["solver_status"],
                    modules=dict(aero=FIDELITY["aero"], tone=FIDELITY["tone"],
                                 broadband=FIDELITY["broadband"],
                                 transfer=FIDELITY["transfer"],
                                 structure=FIDELITY["structure"],
                                 motor=FIDELITY["motor"],
                                 measurement=FIDELITY["measurement"]),
                    f_max_resolved_Hz=cfg.f_unresolved_above,
                    status="accepted", validation="unit_verification_pending",
                ))
                run_id += 1
            if verbose and (di + 1) % max(1, len(self.designs) // 12) == 0:
                print(f"  designs {di + 1}/{len(self.designs)}, runs={run_id}, "
                      f"{time.time() - t0:.1f}s", flush=True)
            if limit is not None and run_id >= limit:
                break
        self._save(rows, refs, spec_meas, spec_phys, masks, manifests, rejections,
                   src_psd_coarse, op_data, plate_data, f_coarse)
        if verbose:
            print(f"done: {len(rows)} runs -> {cfg.out_dir} ({time.time() - t0:.1f}s)")
        return rows, refs

    def _save(self, rows, refs, spec_meas, spec_phys, masks, manifests, rejections,
              src_psd_coarse=None, op_data=None, plate_data=None, f_coarse=None):
        cfg = self.cfg
        out = cfg.out_dir
        os.makedirs(out, exist_ok=True)
        if not rows:
            pd.DataFrame(rejections, columns=["design_id", "cond_id", "reason"]).to_csv(
                os.path.join(out, "rejections.csv"), index=False)
            raise RuntimeError("No accepted runs; inspect rejections.csv")
        D = pd.DataFrame([_scalar_dict(d) for d in self.designs])
        id_cols = [c for c in ("design_id", "impeller_id", "base_id", "split") if c in D.columns]
        D = D[id_cols + [c for c in D.columns if c not in id_cols]]
        accepted_ids = sorted({r["design_id"] for r in rows})
        D = D[D.design_id.isin(accepted_ids)].reset_index(drop=True)
        R = pd.DataFrame(rows)
        T = pd.DataFrame(refs)
        D.to_csv(os.path.join(out, "designs.csv"), index=False)
        R.to_csv(os.path.join(out, "runs.csv"), index=False)
        T.to_csv(os.path.join(out, "runs_reference.csv"), index=False)
        pd.DataFrame(rejections, columns=["design_id", "cond_id", "reason"]).to_csv(
            os.path.join(out, "rejections.csv"), index=False)
        np.save(os.path.join(out, "freq_Hz.npy"), self.f_out.astype(np.float32))
        S = np.stack(spec_meas).astype(np.float32)
        np.save(os.path.join(out, "spectra_measured_dB.npy"), S)
        np.save(os.path.join(out, "spectra_virtual_instrument_dB.npy"), S)
        np.save(os.path.join(out, "spectra_physical_Pa2.npy"), np.stack(spec_phys).astype(np.float32))
        np.save(os.path.join(out, "spectra_fidelity_mask.npy"), np.stack(masks))
        with open(os.path.join(out, "case_manifest.jsonl"), "w", encoding="utf-8") as fh:
            for m in manifests:
                fh.write(json.dumps(m, ensure_ascii=False, default=str) + "\n")
        # splits
        if len(D):
            sp = {k: D.loc[D.split == k, "design_id"].tolist() for k in ("train", "val", "test")}
            sp_runs = {k: R.loc[R.split == k, "run_id"].tolist() for k in ("train", "val", "test")}
            imp_folds = []
            for imp_id in sorted(D.impeller_id.unique()):
                test = D.loc[D.impeller_id == imp_id, "design_id"].tolist()
                imp_folds.append(dict(held_out=imp_id, test=test,
                                      train=[x for x in D.design_id if x not in test]))
            cond_folds = []
            for held in sorted(R.cond_group.unique()):
                test = R.loc[R.cond_group == held, "run_id"].tolist()
                cond_folds.append(dict(held_out=held, test=test,
                                       train=[x for x in R.run_id if x not in test]))
            joint = []
            for imp_id in ["I01", "I07", "I13"]:
                for base_id in ["B3", "B5", "B8"]:
                    test = D.loc[(D.impeller_id == imp_id) & (D.base_id == base_id), "design_id"].tolist()
                    if test:
                        joint.append(dict(held_out=f"{imp_id}_{base_id}", test=test,
                                          train=[x for x in D.design_id if x not in test]))
            split = dict(
                designs=sp, run_ids=sp_runs, leave_impeller_out=imp_folds,
                leave_condition_group_out=cond_folds, joint_leave_group=joint,
                anchor_ids=[], fidelity=FIDELITY["overall"],
                note="all V5-L rows share the same reduced-order closure; no direct-solve anchor was used",
            )
            split["designs"]["unseen"] = D.loc[D.split == "unseen", "design_id"].tolist()
            split["run_ids"]["unseen"] = R.loc[R.split == "unseen", "run_id"].tolist()
            with open(os.path.join(out, "split.json"), "w", encoding="utf-8") as fh:
                json.dump(split, fh, ensure_ascii=False, indent=2)
        # design summary
        ref_group = "C1_VENT_REC_COLD"
        main = R[R.cond_group == ref_group]
        if len(main):
            agg = main.pivot_table(index="design_id", columns="blower_level",
                                   values=["OASPL_dB", "OASPL_dBA", "BPF_prominence_dB",
                                           "rpm_meas", "Q_meas_m3h", "P_elec_W"])
            agg.columns = [f"{a}_P{b:02d}" for a, b in agg.columns]
            base_cols = [c for c in ["design_id", "impeller_id", "base_id", "split",
                                     "b2_mm", "D1_D2", "beta2_deg", "tongue_gap_ratio",
                                     "evap_thk_mm", "blade_chord_mm", "blade_solidity",
                                     "outlet_blockage", "passage_min_mm"] if c in D.columns]
            summ = D[base_cols].merge(agg.reset_index(), on="design_id", how="left")
            summ.to_csv(os.path.join(out, "design_summary.csv"), index=False)
        # HDF5 archives
        self._save_hdf5(out, R, manifests, src_psd_coarse, op_data, plate_data, f_coarse)
        # uncertainty table
        unc = pd.DataFrame([
            dict(uncertainty_id="U-V5L-001", module="aero", quantity="Q/dp operating point",
                 standard_uncertainty="10% (model form)", basis="1D meanline closure; no CFD anchor"),
            dict(uncertainty_id="U-V5L-001", module="tone", quantity="BPF/harmonic level",
                 standard_uncertainty="6 dB", basis="wake/Sears closure; no URANS anchor"),
            dict(uncertainty_id="U-V5L-001", module="broadband", quantity="1/3-octave level",
                 standard_uncertainty="8 dB", basis="semi-empirical power partition; no LES anchor"),
            dict(uncertainty_id="U-V5L-001", module="transfer", quantity="path transfer",
                 standard_uncertainty="5 dB", basis="TMM/multimode ROM; no acoustic FEM anchor"),
            dict(uncertainty_id="U-V5L-001", module="structure", quantity="casing radiation",
                 standard_uncertainty="6 dB", basis="equivalent panel modal ROM; no modal test"),
            dict(uncertainty_id="U-V5L-001", module="motor", quantity="speed/current",
                 standard_uncertainty="5%", basis="lumped DC/thermal ROM; no motor map"),
            dict(uncertainty_id="U-V5L-001", module="measurement", quantity="reported SPL",
                 standard_uncertainty="1.5 dB", basis="virtual instrument; not a real calibration"),
            dict(uncertainty_id="U-V5L-001", module="geometry", quantity="blade/volute dimensions",
                 standard_uncertainty="0.1 mm", basis="virtual reference CAD; tolerances are assumptions"),
        ])
        unc.to_csv(os.path.join(out, "uncertainty.csv"), index=False)
        # metadata
        meta = dict(
            data_origin=FIDELITY["data_origin"], model_version=__version__,
            role=cfg.role,
            fidelity=FIDELITY["overall"], solver_status=FIDELITY["solver_status"],
            generated_utc=datetime.now(timezone.utc).isoformat(),
            seed=cfg.seed, df=cfg.df, f_min=cfg.f_min, f_max=cfg.f_max,
            f_calc_min=cfg.f_calc_min, f_calc_max=cfg.f_calc_max,
            design="13 BBD impellers x 9 base configurations x 30 conditions",
            n_designs=len(D), n_runs=len(R), n_rejections=len(rejections),
            rejections_reasons=(pd.Series([r["reason"] for r in rejections]).value_counts().to_dict()
                                if rejections else {}),
            modules=FIDELITY,
            closures=dict(aero=self.closures.__dict__, sources=self.sources.__dict__),
            motor=asdict(MOTOR), lab=LAB,
            fidelity_mask=dict(array="spectra_fidelity_mask.npy",
                               shape=[len(masks), len(self.f_out)] if masks else None,
                               values={"0": "unresolved", "1": "closure", "2": "interpolated",
                                       "3": "direct_resolved"},
                               resolved_above_Hz=cfg.f_unresolved_above),
            spectrum_note=("Hann autopower Pa^2 per bin, dB re 20 uPa; "
                           "PSD = value - 10 lg(df); spectra_measured_dB is the "
                           "virtual-instrument output, not a recording."),
            physical_note=("spectra_physical_Pa2.npy is the ideal observation-point "
                           "per-bin mean-square pressure before the virtual instrument."),
            claim=("V5-L reduced-order synthesis. Not measured and not CFD/FEA. "
                   "V5-M/V5-H require CAD, external CFD/FEA and independent anchors; "
                   "they were not executed for this release."),
            high_frequency_note=("Bins above 10 kHz are present but flagged unresolved (mask=0). "
                                 "The broadband closure is not a scale-resolving LES result."),
            conditions=CONDITIONS,
            git_commit=_git_commit(),
        )
        with open(os.path.join(out, "metadata.json"), "w", encoding="utf-8") as fh:
            json.dump(meta, fh, ensure_ascii=False, indent=2, default=str)

    def _save_hdf5(self, out, R, manifests, src_psd_coarse=None,
                   op_data=None, plate_data=None, f_coarse=None):
        if h5py is None:
            raise RuntimeError(f"h5py is required for V5 archives: {_H5_ERR}")
        n = len(R)
        if n == 0:
            return
        names = ["trailing_edge", "leading_edge", "vortex", "core", "motor"]
        if f_coarse is None:
            f_coarse = np.geomspace(64.0, 20000.0, 256)
        with h5py.File(os.path.join(out, "sources.h5"), "w") as h:
            h.create_dataset("f_coarse_Hz", data=np.asarray(f_coarse, np.float32))
            h.create_dataset("source_names", data=np.array(names, dtype="S32"))
            h.create_dataset("run_id", data=R.run_id.to_numpy(np.int32))
            if src_psd_coarse:
                h.create_dataset("source_psd_W_per_Hz",
                                 data=np.stack(src_psd_coarse).astype(np.float32))
            for k in names:
                col = f"source_{k}_W"
                if col in R:
                    h.create_dataset(f"source_total_{k}_W", data=R[col].to_numpy(np.float32))
            h.attrs["note"] = ("source_psd_W_per_Hz[i, j, k] is the V5-L source "
                               "sound-power spectral density of mechanism j at "
                               "f_coarse_Hz[k] for run i. Mechanisms are "
                               "incoherent in the broadband assembly.")
        op_idx = np.linspace(0, len(self.f_calc) - 1, 512).astype(int)
        with h5py.File(os.path.join(out, "operators.h5"), "w") as h:
            h.create_dataset("f_operator_Hz", data=self.f_calc[op_idx].astype(np.float32))
            h.create_dataset("run_id", data=R.run_id.to_numpy(np.int32))
            if op_data:
                for key in ("H_out", "H_in", "H_case", "H_core", "Z_cav"):
                    h.create_dataset(key, data=np.stack([d[key] for d in op_data]).astype(np.complex64))
                if plate_data:
                    h.create_dataset("plate_freqs_Hz", data=np.stack([d["freqs"] for d in plate_data]).astype(np.float32))
                    h.create_dataset("plate_modes", data=np.stack([d["modes"] for d in plate_data]).astype(np.int16))
            h.attrs["note"] = ("H_* are microphone pressure per unit cavity volume "
                               "velocity (Pa/(m3/s)); Z_cav is cavity pressure per "
                               "unit volume velocity.  The full 4 Hz spectra are the "
                               "primary product; these 512-point operators support audit.")
        with h5py.File(os.path.join(out, "geometry.h5"), "w") as h:
            ids = [d["design_id"] for d in self.designs if d["design_id"] in set(R.design_id)]
            h.create_dataset("design_id", data=np.array(ids, dtype="S32"))
            cams, ups, lows, ths = [], [], [], []
            for did in ids:
                g = self.geoms[did]
                cams.append(np.column_stack([g.camber_x, g.camber_y]))
                ups.append(np.column_stack([g.upper_x, g.upper_y]))
                lows.append(np.column_stack([g.lower_x, g.lower_y]))
                ths.append(g.thickness_m)
            h.create_dataset("camber_xy_m", data=np.stack(cams).astype(np.float32))
            h.create_dataset("upper_xy_m", data=np.stack(ups).astype(np.float32))
            h.create_dataset("lower_xy_m", data=np.stack(lows).astype(np.float32))
            h.create_dataset("thickness_m", data=np.stack(ths).astype(np.float32))

def _git_commit() -> str | None:
    import subprocess
    try:
        return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=os.getcwd(),
                                       stderr=subprocess.DEVNULL, text=True).strip()
    except Exception:
        return None


def run(out: str, seed: int = 2026, limit: int | None = None,
        design_specs: list[dict] | None = None, verbose: bool = True,
        role: str = "main"):
    cfg = GenConfig(out_dir=out, seed=seed, limit=limit, role=role)
    study = V50Study(cfg, design_specs=design_specs)
    return study.generate(verbose=verbose)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join("data", "v50", "v50_L_rom"))
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--limit", type=int, default=None,
                    help="limit number of accepted runs (smoke test)")
    ap.add_argument("--quiet", action="store_true")
    a = ap.parse_args(argv)
    run(a.out, a.seed, a.limit, verbose=not a.quiet)


if __name__ == "__main__":
    main()
