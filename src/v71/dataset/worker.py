"""Process worker for V7 candidate dataset runs (review-fixed V6 successor)."""
from __future__ import annotations

import hashlib
import json
import numpy as np
import pandas as pd

from .. import (
    __version__, MODEL_VERSION, PARENT_MODEL_VERSION, PARENT_GIT_COMMIT,
    PARENT_RELEASE_TAG, RELEASE_ID, CSD_CONVENTION, ENERGY_LEDGER_VERSION,
)
from ..configs import (
    CLOSURES, DEFAULT_FLAGS, LAYOUT, MODULE_STATUS,
    F_DETERMINISTIC_MAX_HZ, F_STATISTICAL_MAX_HZ, F_OUT_MAX,
    broadcast_frequency_grid, DF_V51, VALIDITY_SECTOR_REGIME_FLAG,
)
from ..aero.system import solve_operating_point_v6
from ..geometry.graph import build_geometry_graph, validate_geometry_graph
from ..unsteady.sources import compute_local_flow
from ..coupling.solve import build_case, simulate_expected_spectrum
from ..measurement.metrics import (
    virtual_measurement, spectral_metrics_fast, validity_mask_for_run, mask_labels,
)
from ..kernel import line_bins, level, a_weight, PREF
from ...v51.aero.meanline import AeroClosures
from ...v51.aero.system import NoOperatingPoint
from ...v51.configs.platform import (
    LAB, MOTOR, FS_V51, DURATION_V51_S, NSEG_V51, N_AVERAGES_V51,
    F_CALC_MIN, F_CALC_MAX, F_OUT_MIN, P0, RHO0, C0, MU0,
)
from ...v51.geometry.factory import build_geometry, build_flow, PLATFORM
from ...v51.geometry.actual import blade_array
from ...v51.measurement.metrics import VirtualInstrument
from ...v51.measurement.sensors import observe_run_inputs, observation_differences
from ...v51.stochastic.realize import Realizer, actual_design, env_from_session
from ...v51.stochastic.registry import PriorRegistry
from ...v51.stochastic.reference import rng_for
from ...v51.dataset.common import (
    CONDITION_VERSION, FIDELITY_MASK_VERSION, PARAMETER_SOURCE_VERSION,
    Reject, _git_commit, _sha, _versions, _nominal_env, _geom_inputs,
)

_W: dict = {}


def worker_init(cfg: dict):
    _W.clear()
    _W["cfg"] = dict(cfg)
    f_calc = np.arange(cfg.get("f_calc_min", F_CALC_MIN),
                       cfg.get("f_calc_max", F_CALC_MAX) + 1e-9, cfg.get("df", 4.0))
    f_out = np.arange(cfg.get("f_min", F_OUT_MIN),
                      cfg.get("f_max", F_OUT_MAX) + 1e-9, cfg.get("df", 4.0))
    out_mask = ((f_calc >= cfg.get("f_min", F_OUT_MIN) - 1e-9) &
                (f_calc <= cfg.get("f_max", F_OUT_MAX) + 1e-9))
    if not np.allclose(f_out, f_calc[out_mask]):
        raise ValueError("frequency axis alignment failed")
    _W["f_calc"] = f_calc
    _W["f_out"] = f_out
    _W["out_mask"] = out_mask
    _W["f_det"] = broadcast_frequency_grid(F_OUT_MIN, F_DETERMINISTIC_MAX_HZ)
    _W["registry"] = PriorRegistry(scenario=cfg.get("scenario", "default"))
    _W["realizer"] = Realizer(int(cfg.get("seed", 2026)), _W["registry"])
    _W["platform_state"] = _W["realizer"].platform()
    _W["aero_closures"] = AeroClosures()
    _W["vi"] = VirtualInstrument(f_calc, float(cfg.get("df", 4.0)), LAB)
    _W["flags"] = dict(DEFAULT_FLAGS)
    _W["flags"].update(cfg.get("flags") or {})
    _W["rpm_settings"] = _W["registry"].rpm_settings()


def _source_coarse(f_det, W_class, f_coarse):
    """Interpolate per-class source power densities onto log coarse axis."""
    out = []
    for arr in W_class.values():
        out.append(np.interp(f_coarse, f_det, np.maximum(arr, 0.0), left=0.0, right=0.0))
    return np.asarray(out, float)


def worker_task(task: dict) -> dict:
    cfg = _W["cfg"]
    flags = dict(_W["flags"])
    if task.get("flags"):
        flags.update(task["flags"])
    d_nom = task["design"]
    cond = task["cond"]
    unit_index = int(task.get("unit_index", 1))
    replicate = int(task.get("replicate", 0))
    role = task.get("role", cfg.get("role", "main"))
    stage = "V7"
    seed = int(cfg.get("seed", 2026))
    parent_task_key = (f"{role}:{d_nom['design_id']}:C{cond['cond_id']}:"
                       f"U{unit_index:02d}:R{replicate}")
    unit_id_default = f"{d_nom['design_id']}_U{unit_index:02d}"
    f_calc = _W["f_calc"]
    f_out = _W["f_out"]
    f_det = _W["f_det"]
    out_mask = _W["out_mask"]
    df = float(cfg.get("df", 4.0))
    registry = _W["registry"]
    realizer = _W["realizer"]
    platform_state = _W["platform_state"]
    aero_cl = _W["aero_closures"]
    vi = _W["vi"]

    try:
        latent = bool(flags.get("priors", True))
        if latent:
            asm = realizer.assembly(d_nom, unit_index)
            ses = realizer.session(d_nom["design_id"], unit_index)
            d_act = actual_design(d_nom, asm, platform_state)
            env = env_from_session(ses)
            motor = platform_state.motor()
            blade_state = asm.impeller_part.blades
            imbalance = dict(
                imbalance_kgm=float(asm.impeller_part.params["imbalance_kgm"]),
                imbalance_phase_rad=float(asm.impeller_part.params["imbalance_phase_rad"]))
            assembly_dict = asm.params
            ses_params = ses.params
            unit_id = asm.unit_id
            assembly_id = asm.assembly_id
            session_id = ses.session_id
            session_key = ses.session_key
            part_ids = dict(impeller=asm.impeller_part.part_id,
                            volute=asm.volute_part.part_id,
                            core=asm.core_part.part_id,
                            case=asm.case_part.part_id)
            assembly_hash = asm.hash
        else:
            asm = ses = None
            d_act = dict(d_nom)
            env = _nominal_env()
            motor = MOTOR
            blade_state = None
            imbalance = dict(imbalance_kgm=0.0, imbalance_phase_rad=0.0)
            assembly_dict = None
            ses_params = dict(T_amb_C=env["T_amb_C"], mic_gain_bias_dB=0.0,
                              mic_pos_m=0.0, flow_bias_rel=0.0, dp_bias_rel=0.0)
            unit_id = f"{d_nom['design_id']}_U{unit_index:02d}"
            assembly_id = f"ASM-{d_nom['design_id']}-NOM"
            session_id = f"SES-{d_nom['design_id']}-NOM"
            session_key = session_id
            part_ids = dict(impeller=f"IMPD-{d_nom['impeller_id']}",
                            volute=f"VOL-G{float(d_nom['tongue_gap_ratio']) * 100:.0f}",
                            core=f"CORE-{float(d_nom['evap_thk_mm']):.1f}".replace(".", "p"),
                            case="CASE-PLAT-V51")
            assembly_hash = ""
        run_seed_key = f"{role}:{d_nom['design_id']}:C{cond['cond_id']}:U{unit_index:02d}:R{replicate}"
        jitter = 0.0
        if latent:
            jitter = registry.draw_normal(rng_for(seed, "run", run_seed_key),
                                          "run.voltage_jitter_V")
        cond_eff = dict(cond)
        cond_eff["V_set"] = float(cond["V_set"]) + float(jitter)
        mic_bias = float(ses_params.get("mic_gain_bias_dB", 0.0)) if latent else 0.0
        mic_offset = float(ses_params.get("mic_pos_m", 0.0)) if latent else 0.0

        # ---- geometry and explicit graph ----
        geom, volute, fit_ok, fit_note = build_geometry(
            d_act, "fixed_platform_crossed",
            blade_state=blade_state if latent else None)
        if not fit_ok or volute is None or not geom.geometry_ok:
            raise Reject(f"geometry:{fit_note or geom.geometry_note or 'fit_failed'}")
        flow = build_flow(d_act, cond_eff, geom, volute, "fixed_platform_crossed")
        graph = build_geometry_graph(d_act, cond_eff, geom, volute, flow, env)
        ok_g, failed_g = validate_geometry_graph(graph)
        if not ok_g:
            raise Reject("geometry_graph:" + "|".join(failed_g)[:240])

        # ---- coupled aero / motor operating point ----
        Qd = float(d_act["Q_target_max_m3h"]) / 3600.0
        try:
            op = solve_operating_point_v6(
                cond_eff["V_set"], flow, geom, volute, aero_cl, Qd, motor,
                T_amb_C=env["T_amb_C"], rho=env["rho"], mu=env["mu"],
                n_sector=12, env=env,
                use_collector_feedback=bool(flags.get("collector_feedback", True)),
                allow_meanflow_fallback=True,
                force_meanflow=bool(flags.get("force_meanflow", False)),
                check_stability=True)
        except NoOperatingPoint as exc:
            raise Reject(f"aero:{exc}")
        except ValueError as exc:
            raise Reject(f"aero_value:{exc}")
        flow.hot_fraction = float(op.hot_fraction)

        # ---- blade array state (frozen per impeller/unit, never per condition) ----
        blade_state_used = blade_state if latent else None
        blade_arr = blade_array(d_act, geom, blade_state_used)
        case = build_case(
            d_act, cond_eff, geom, volute, flow, op, env, graph,
            blade_arr, imbalance if latent else None,
            assembly_dict if latent else None,
            mic_offset_m=mic_offset)

        # ---- local flow / BL and acoustic radiation (V7 sector + regime) ----
        local = compute_local_flow(case, op, geom, volute, env, CLOSURES, flags)
        sep_unresolved = bool(local["goody_domain_fraction"] < 0.999999 or
                              float(local.get("separated_fraction", 0.0)) > 0.0)
        regime_fraction = dict(local.get("regime_fraction", {}))
        aero_diag = dict(
            collector_mode=str(getattr(op, "collector_mode_overall", "unknown")),
            collector_fallback_reason=str(getattr(op, "fallback_reason", "") or ""),
            collector_head_reference=str(getattr(op, "head_reference", "")),
            collector_nonuniformity_cv=float(op.collector.get("nonuniformity_cv", 0.0))
            if isinstance(op.collector, dict) else np.nan,
            collector_q_max_over_min=float(op.collector.get("q_max_over_min", 1.0))
            if isinstance(op.collector, dict) else np.nan,
            collector_stall_cell_flag=bool(op.collector.get("stall_cell_flag", False))
            if isinstance(op.collector, dict) else False,
            collector_residual=float(op.residual_info.get("collector_residual", np.nan)),
            mass_residual=float(op.residual_info.get("mass_residual", np.nan)),
            thermal_residual=float(op.residual_info.get("thermal_residual", np.nan)),
            thermal_converged=bool(op.residual_info.get("thermal_converged", False)),
            voltage_residual=float(op.residual_info.get("voltage_residual", np.nan)),
            system_balance_residual=float(op.residual_info.get("system_balance_residual", np.nan)),
            power_balance_rel=float(op.residual_info.get("power_balance_rel", np.nan)),
            solve_mode=str(op.residual_info.get("mode", "unknown")),
            fan_system_slope_ok=bool(op.stability.get("fan_system_slope_ok", False)),
            fan_system_slope_Pa_per_m3s=(float(op.stability["fan_system_slope_Pa_per_m3s"])
                                         if op.stability.get("fan_system_slope_Pa_per_m3s") is not None else np.nan),
            motor_slope_ok=bool(op.stability.get("motor_slope_ok", False)),
            fixed_q_branch_verified=bool(op.stability.get("fixed_q_branch_verified", False)),
            local_Q_tongue_equivalent_m3s=float(local["local_Q_tongue_equivalent_m3s"]),
            local_Q_mean_m3s=float(local["local_Q_mean_m3s"]),
            sector_energy_factor=float(local["sector_energy_factor"]),
            Q_sector_effective_m3s=float(local["Q_sector_effective_m3s"]),
            BL_valid_fraction=float(local["bl_valid_fraction"]),
            local_radial_fallback=bool(local.get("fallback_mean_flow", False)),
            U_tongue_mean_ms=float(np.mean(local["U_tongue"])),
            delta_tongue_mean_m=float(np.mean(local["delta_tongue"])),
            theta_tongue_mean_m=float(np.mean(local.get("theta_tongue", local["delta_tongue"] / 8.0))),
            n_sectors=int(local.get("n_sectors", 12)),
            n_sectors_evaluated=int(local.get("n_sectors_evaluated", 1)),
            n_strips=int(len(case.tongue_areas)),
            sector_flow_cv=float(local.get("sector_flow_cv", 0.0)),
            sector_U_te_cv=float(local.get("sector_U_te_cv", 0.0)),
            source_goody_domain_fraction=float(local.get("goody_domain_fraction", 0.0)),
            source_separated_fraction=float(local.get("separated_fraction", 0.0)),
            source_regime_turbulent_zpg_fraction=float(regime_fraction.get("turbulent_zpg", 0.0)),
            source_regime_turbulent_apg_fraction=float(regime_fraction.get("turbulent_apg_attached", 0.0)),
            source_regime_transitional_fraction=float(regime_fraction.get("transitional", 0.0)),
            source_regime_laminar_fraction=float(regime_fraction.get("laminar_attached", 0.0)),
            source_regime_separated_fraction=float(regime_fraction.get("separated_unresolved", 0.0)),
            bl_regime_dominant=str(local.get("bl_regime_dominant", "unknown")),
            wake_model=str(local.get("wake_model", "")),
            wake_regime=str(local.get("wake_regime", "")),
            wake_branch_feasible=bool(local.get("wake_branch_feasible", True)),
            wake_deficit_ratio=float(local.get("wake_deficit_ratio", np.nan)),
            wake_width_m=float(local.get("wake_width_m", np.nan)),
            wake_width_to_pitch=float(local.get("wake_width_m", np.nan) /
                                      max(np.pi * case.D2 / case.Z, 1e-12)),
            wake_drag_per_span_N_m=float(local.get("wake_drag_per_span_N_m", np.nan)),
            wake_theta_w_m=float(local.get("wake_theta_w_m", np.nan)),
            wake_momentum_residual_rel=float(local.get("wake_momentum_residual_rel", np.nan)),
            wake_M_max=float(local.get("wake_M_max", np.nan)),
            csd_convention=CSD_CONVENTION,
        )
        accents = simulate_expected_spectrum(
            case, op, local, f_det, f_calc, CLOSURES, flags)

        # ---- virtual time-series Welch measurement ----
        if flags.get("time_series_welch", True):
            rpm_sd_frac, rpm_tau = _W["rpm_settings"]
            rec = virtual_measurement(
                f_calc, accents["P_calc"], accents["expected_tones"], vi,
                mic_bias, float(op.N_rpm), seed, run_seed_key,
                rpm_sd=float(rpm_sd_frac) * float(op.N_rpm), rpm_tau_s=float(rpm_tau),
                fs=FS_V51, duration_s=DURATION_V51_S, df=df)
            P_obs_calc = np.asarray(rec["P_obs_calc"], float)
            P_obs_out = P_obs_calc[out_mask]
            record_diag = dict(rpm_trace_mean=rec["rpm_trace_mean"],
                               rpm_trace_std=rec["rpm_trace_std"],
                               n_samples=rec["n_samples"],
                               skipped_tones=rec["skipped_tones_extra"])
            rpm_trace_mean = rec["rpm_trace_mean"]
            measurement_mode = "virtual_time_series_welch"
        else:
            P_obs_calc = np.maximum(accents["bins_calc"], 0.0)
            P_obs_out = P_obs_calc[out_mask]
            record_diag = dict(note="time_series_welch_disabled_expected_bins")
            rpm_trace_mean = float(op.N_rpm)
            measurement_mode = "expected_bins_no_welch"

        # expected bin on output grid directly
        P_bin_out = line_bins(f_out, accents["P_calc"][out_mask],
                              accents["expected_tones"], df)
        P_psd_out = accents["P_calc"][out_mask].astype(np.float64)
        P_obs_out = np.maximum(P_obs_out, 0.0)
        SPL_obs = level(P_obs_out)

        # paired control observed spectrum: identical condition/measurement
        # realization with aerodynamic tones removed (mechanical tones kept).
        if flags.get("time_series_welch", True) and flags.get("save_control_spectrum", True):
            ctrl_by_order = {}
            for r in accents["tones_rows"]:
                sc = str(r.get("source_class", ""))
                gp = str(r.get("group", ""))
                if sc.startswith("aero") or gp.startswith("aero"):
                    continue
                k = int(r["order_k"])
                p = complex(r.get("p_complex_re_Pa", 0.0),
                            r.get("p_complex_im_Pa", 0.0))
                if abs(p) == 0.0:
                    continue
                if k not in ctrl_by_order:
                    ctrl_by_order[k] = dict(order_k=k, f_Hz=float(r["f_Hz"]),
                                            p_rms=0j, labels=[])
                ctrl_by_order[k]["p_rms"] += p
                ctrl_by_order[k]["labels"].append(str(r.get("label", "")))
            ctrl_tones = [ctrl_by_order[k] for k in sorted(ctrl_by_order)]
            rec_ctrl = virtual_measurement(
                f_calc, accents["P_calc"], ctrl_tones, vi,
                mic_bias, float(op.N_rpm), seed, run_seed_key,
                rpm_sd=float(rpm_sd_frac) * float(op.N_rpm), rpm_tau_s=float(rpm_tau),
                fs=FS_V51, duration_s=DURATION_V51_S, df=df)
            P_ctrl_out = np.maximum(np.asarray(rec_ctrl["P_obs_calc"], float)[out_mask], 0.0)
            SPL_control = level(P_ctrl_out)
        else:
            SPL_control = SPL_obs.copy()

        # ---- observation model (reuse V51 sensor model) ----
        # The supply command recorded in runs.csv is the nominal setpoint from
        # the condition table (cond), NOT cond_eff["V_set"] which includes the
        # per-run latent voltage jitter used only by the hidden simulation.
        # Passing cond_eff here leaked latent jitter into T2's
        # V_supply_command_V feature in V7.0/V7.1-dev and was fixed for V7.1.
        sensor_obs, sensor_truth = observe_run_inputs(
            seed, run_seed_key, op, cond, ses_params if latent else {},
            registry, rpm_trace_mean=rpm_trace_mean)

        row_metrics = spectral_metrics_fast(
            f_out, P_obs_out, f_calc, P_obs_calc, df=df,
            rpm_obs=float(sensor_obs["rpm_meas"]), Z=int(geom.Z))
        # BPF_Hz_from_rpm from metrics already present

        ok_energy = bool(accents["diagnostics"]["energy_ok"])
        led = accents["energy_ledger"]
        led_int = led["integrated"]
        led_st = led["statuses"]
        mask = validity_mask_for_run(
            f_out, separation_unresolved=sep_unresolved, energy_ok=ok_energy,
            interpolated_det=True, model_form_unvalidated=True)
        # model-form flags include mean-flow fallback / stall cell closure
        fallback = str(getattr(op, "collector_mode_overall", "")) != "sector_equilibrium"
        validity_global = int(mask[0]) & ~0x7 if len(mask) else 0
        if fallback:
            validity_global |= 32
            mask = (mask | np.uint8(32)).astype(np.uint8)
        if bool(aero_diag["collector_stall_cell_flag"]):
            validity_global |= 32
            mask = (mask | np.uint8(32)).astype(np.uint8)
        # V7 bit 128: sector-resolved / regime-routed source assembly active
        if bool(flags.get("sector_resolved_sources", True)) and \
                bool(flags.get("regime_routing", True)):
            validity_global |= int(VALIDITY_SECTOR_REGIME_FLAG)
            mask = (mask | np.uint8(VALIDITY_SECTOR_REGIME_FLAG)).astype(np.uint8)
        source_status = ("closure_candidate_v71_unvalidated" if not fallback
                         else "closure_candidate_v71_collector_meanflow_fallback")
        if sep_unresolved:
            source_status += "|separation_band_unresolved"
        # observed A-weighted energy fractions by validity band (P1-04)
        aw_out = 10.0 ** (a_weight(f_out) / 10.0)
        P_obs_A = np.maximum(P_obs_out, 0.0) * aw_out
        tot_A = float(np.sum(P_obs_A))
        if tot_A > 0:
            frac_det = float(np.sum(P_obs_A[f_out <= F_DETERMINISTIC_MAX_HZ + 1e-9]) / tot_A)
            frac_stat = float(np.sum(P_obs_A[(f_out > F_DETERMINISTIC_MAX_HZ + 1e-9) &
                                              (f_out <= F_STATISTICAL_MAX_HZ + 1e-9)]) / tot_A)
            frac_hf = float(np.sum(P_obs_A[f_out > F_STATISTICAL_MAX_HZ + 1e-9]) / tot_A)
        else:
            frac_det = frac_stat = frac_hf = np.nan

        # actual geometry hash incorporating graph + latent state
        geom_hash_act = _sha(dict(
            graph_hash=graph.geometry_hash,
            part_ids=part_ids,
            b2_actual_mm=d_act["b2_mm"], beta2_actual_deg=d_act["beta2_deg"],
            tongue_gap_actual_mm=float(d_act.get("tongue_gap_mm_actual",
                                                 d_act["tongue_gap_ratio"] * d_act["D2_mm"])),
            blade_thk_actual_mm=d_act["blade_thk_mm"],
            case_wall_actual_mm=d_act["case_wall_mm"],
            platform_hash=PLATFORM.hash,
            mic_actual=case.mic.round(6).tolist(),
            policy="fixed_platform_crossed",
        ))[:20]

        # ---- runs.csv row (observable inputs + labels only) ----
        fb_obs = float(geom.Z * float(sensor_obs["rpm_meas"]) / 60.0)
        row = dict(
            parent_task_key=parent_task_key,
            design_id=d_nom["design_id"], impeller_id=d_nom["impeller_id"],
            base_id=d_nom["base_id"], split=d_nom["split"],
            cond_id=int(cond["cond_id"]), cond_group=cond["cond_group"],
            unit_id=unit_id, assembly_id=assembly_id, assembly_hash=assembly_hash,
            session_id=session_id, session_key=session_key,
            replicate_id=replicate, library=role,
            mode=cond["mode"], intake=cond["intake"], blend_door=cond["blend"],
            blower_level=cond["blower_level"], motor_type=d_nom["motor_type"],
            V_supply_command_V=sensor_obs["V_supply_command_V"],
            V_motor_meas_V=sensor_obs["V_motor_meas_V"],
            rpm_meas=sensor_obs["rpm_meas"], Q_meas_m3h=sensor_obs["Q_meas_m3h"],
            dP_fan_total_meas_Pa=sensor_obs["dP_fan_total_meas_Pa"],
            dP_fan_static_meas_Pa=sensor_obs["dP_fan_static_meas_Pa"],
            I_meas_A=sensor_obs["I_meas_A"], P_elec_W=sensor_obs["P_elec_W"],
            BPF_Hz_from_rpm=round(fb_obs, 4),
            U2_tip_ms=round(float(np.pi * geom.D2_m * sensor_obs["rpm_meas"] / 60.0), 4),
            V_face_evap_ms=round(float(sensor_obs["Q_meas_m3h"] / 3600.0 /
                                       max(flow.evap.area_m2, 1e-9)), 5),
            V_outlet_main_ms=round(float(sensor_obs["Q_meas_m3h"] / 3600.0 /
                                         max(flow.outlet_mouth_area_m2, 1e-9)), 5),
            T_amb_C=round(float(env["T_amb_C"]), 4),
            RH_pct=45.0, p_atm_kPa=101.3,
            mic_r_command_m=float(LAB["r"]), mic_theta_deg=float(LAB["theta_deg"]),
            record_time_s=DURATION_V51_S if flags.get("time_series_welch", True) else 0.0,
            n_averages=N_AVERAGES_V51 if flags.get("time_series_welch", True) else 0,
            fs_Hz=FS_V51, df_Hz=df,
            qc_flag="ok_v71_candidate",
            data_origin="physics_hybrid_synthetic",
            model_version=MODEL_VERSION, physical_model_version=MODEL_VERSION,
            parent_model_version=PARENT_MODEL_VERSION,
            fidelity="L_rom_candidate",
            solver_status="coupled_reduced_order_closure_v71",
            calibration_status="uncalibrated_closure_priors",
            external_validation_status="not_externally_validated",
            layout_scenario=LAYOUT.name,
            source_closure_status=source_status,
            energy_status=("pass_source_and_cavity_screen_legacy_partial_bit64"
                           if ok_energy else "energy_screen_failed_legacy_partial"),
            energy_det_bb_status=str(led_st["energy_det_bb_status"]),
            energy_tone_status=str(led_st["energy_tone_status"]),
            energy_mech_status=str(led_st["energy_mech_status"]),
            energy_hf_status=str(led_st["energy_hf_status"]),
            energy_full_status=str(led_st["energy_full_status"]),
            energy_bb_power_in_det_W=float(led_int["bb_power_in_W"]),
            energy_bb_cavity_dissipation_W=float(led_int["bb_cavity_dissipation_W"]),
            energy_bb_rad_total_W=float(led_int["bb_rad_total_W"]),
            energy_bb_panel_struct_dissipation_W=float(led_int["bb_panel_struct_dissipation_W"]),
            energy_bb_duct_dissipation_balance_W=float(led_int["bb_duct_dissipation_balance_W"]),
            energy_bb_available_shaft_W=float(led_int["available_shaft_W"]),
            energy_bb_power_balance_residual_W=float(led_int["power_audit_residual_W"]),
            energy_bb_det_balance_status_note="duct_dissipation_balance_derived_not_independent",
            geometry_policy="fixed_platform_crossed_v71_reference_prior",
            geometry_evidence="reference_prior_no_cad_fluid_domain",
            source_policy="v71_sector_regime_distributed_sources",
            transfer_policy="v71_modal_multiport_coupled_stationary_medium_static_ewald",
            structure_policy=("two_way_panel" if bool(flags.get("panel_feedback", True))
                              else ("one_way_panel" if bool(flags.get("panel_one_way", False))
                                    else "rigid_no_panel_path")),
            measurement_mode=measurement_mode, stage=stage, seed=seed,
            seed_key=run_seed_key, condition_version=CONDITION_VERSION,
            prior_id=registry.registry_version,
            parameter_source_version="V71-PARAM-1.0",
            anchor_version="NONE_EXTERNAL_ANCHOR_UNAVAILABLE",
            geometry_hash=d_nom.get("geometry_hash", ""),
            part_instance_ids="|".join(f"{k}={v}" for k, v in part_ids.items()),
            uncertainty_id="U-V71-001",
            aero_fidelity="circumferential_collector_radial_motor_coupled_plus_sector_regime",
            tone_fidelity="momentum_conserving_wake_finite_dipole_closure",
            broadband_fidelity="regime_routed_goody_or_proxy_coherent_finite_patch_csd",
            transfer_fidelity="analytic_modal_cavity_with_static_ewald_modal_duct_network_stationary",
            cavity_green_version="v71-static-ewald-1.0",
            structure_fidelity="two_way_or_one_way_panel_modal_rayleigh_closure",
            motor_fidelity="lumped_dc_plus_explicit_commutation_mount_closure",
            measurement_fidelity=measurement_mode,
            stochastic_fidelity=("v51_hierarchical_prior_registry_reused" if latent else "priors_disabled_ablation"),
            csd_convention=CSD_CONVENTION,
            source_goody_domain_fraction=float(local.get("goody_domain_fraction", 0.0)),
            source_separated_fraction=float(local.get("separated_fraction", 0.0)),
            sector_flow_cv=float(local.get("sector_flow_cv", 0.0)),
            sector_U_te_cv=float(local.get("sector_U_te_cv", 0.0)),
            wake_deficit_ratio=float(local.get("wake_deficit_ratio", np.nan)),
            wake_momentum_residual_rel=float(local.get("wake_momentum_residual_rel", np.nan)),
            OBSERVED_A_energy_fraction_20_2500=frac_det,
            OBSERVED_A_energy_fraction_2500_10000=frac_stat,
            OBSERVED_A_energy_fraction_10000_20000=frac_hf,
            motor_id=d_nom["motor_id"], cond_version=d_nom["cond_version"],
        )
        row.update(row_metrics)
        row["validity_flags_global"] = int(validity_global)
        res_keys = ("collector_residual", "mass_residual", "thermal_residual",
                    "voltage_residual", "system_balance_residual")
        res_vals = [abs(float(aero_diag[k])) for k in res_keys
                    if k in aero_diag and np.isfinite(float(aero_diag[k]))]
        row["solver_residual"] = float(max(res_vals)) if res_vals else np.nan

        # ---- reference / latent truth row ----
        truth = dict(sensor_truth)
        ref = dict(
            parent_task_key=parent_task_key,
            design_id=d_nom["design_id"], cond_id=int(cond["cond_id"]),
            unit_id=unit_id, assembly_id=assembly_id, session_id=session_id,
            session_key=session_key, replicate_id=replicate,
            actual_geometry_hash=geom_hash_act, geometry_graph_hash=graph.geometry_hash,
            condition_key=graph.condition_key,
            layout_scenario=LAYOUT.name,
            data_origin="physics_hybrid_synthetic", model_version=MODEL_VERSION,
            parent_model_version=PARENT_MODEL_VERSION,
            geometry_policy="fixed_platform_crossed_v71_reference_prior",
            geometry_evidence="reference_prior_no_cad_fluid_domain",
            cad_fluid_domain="unresolved",
            V_set_command_V=float(cond["V_set"]),
            V_supply_jitter_V=float(jitter),
            V_supply_actual_V=float(cond_eff["V_set"]),
            true_mode=cond["mode"], true_intake=cond["intake"],
            T_amb_true_C=float(env["T_amb_C"]), rho_true=float(env["rho"]),
            c_true=float(env["c"]), mu_true=float(env["mu"]),
            mic_r_actual_m=float(np.linalg.norm(case.mic - np.asarray(graph.mouths["outlet"]["center"]))),
            mic_gain_bias_dB=float(mic_bias),
            session_flow_bias_rel=float(ses_params.get("flow_bias_rel", 0.0)),
            session_dp_bias_rel=float(ses_params.get("dp_bias_rel", 0.0)),
            phase_frictionless=0.0,
            rpm_trace_std=float(record_diag.get("rpm_trace_std", 0.0)),
            phi=float(op.Q_m3s / max(op.fan.U2 * np.pi * geom.D2_m * geom.b2_m, 1e-12)),
            psi=float(2.0 * op.dp_fan_static_Pa / max(env["rho"] * op.fan.U2 ** 2, 1e-12)),
            eta_fan=float(op.eta_fan), torque_Nm=float(op.T_load_Nm),
            P_shaft_W=float(op.P_shaft_W), eta_motor=float(op.eta_motor),
            T_winding_C=float(op.T_winding_C), hot_fraction=float(op.hot_fraction),
            current_limited=bool(op.current_limited),
            power_limited=bool(op.power_limited),
            dp_fan_static_true_Pa=float(op.dp_fan_static_Pa),
            dp_fan_total_true_Pa=float(op.dp_fan_total_Pa),
            dp_system_true_Pa=float(op.dp_system_Pa),
            dp_inlet_true_Pa=float(op.system.dp_inlet_Pa),
            dp_filter_true_Pa=float(op.system.dp_filter_Pa),
            dp_evap_true_Pa=float(op.system.dp_evap_Pa),
            dp_heater_true_Pa=float(op.system.dp_heater_branch_Pa),
            dp_case_true_Pa=float(op.system.dp_case_Pa),
            dp_turn_true_Pa=float(op.system.dp_turn_Pa),
            dp_outlet_true_Pa=float(op.system.dp_outlet_Pa),
            b2_actual_mm=float(d_act["b2_mm"]),
            beta2_actual_deg=float(d_act["beta2_deg"]),
            blade_thk_actual_mm=float(d_act["blade_thk_mm"]),
            tongue_gap_mm_actual=float(d_act.get(
                "tongue_gap_mm_actual",
                float(d_act["tongue_gap_ratio"]) * float(d_act["D2_mm"]))),
            tongue_gap_ratio_actual=float(d_act.get(
                "tongue_gap_ratio_actual", float(d_act["tongue_gap_ratio"]))),
            case_wall_actual_mm=float(d_act["case_wall_mm"]),
            case_damping_rel=float(d_act.get("case_damping_rel", 1.0)),
            mount_stiffness_rel=float(d_act.get("mount_stiffness_rel", 1.0)),
            core_permeability_rel=float(d_act.get("core_permeability_rel", 1.0)),
            platform_E_rel=float(d_act.get("platform_E_rel", 1.0)),
            platform_R20_rel=float(d_act.get("platform_R20_rel", 1.0)),
            imbalance_kgm=float(imbalance["imbalance_kgm"] if imbalance else 0.0),
            imbalance_phase_rad=float(imbalance["imbalance_phase_rad"] if imbalance else 0.0),
            has_2x=bool(assembly_dict.get("has_2x", False) if assembly_dict else False),
            f2x_ratio=float(assembly_dict.get("f2x_ratio", 0.0) if assembly_dict else 0.0),
            phase_2x_rad=float(assembly_dict.get("phase_2x_rad", 0.0) if assembly_dict else 0.0),
            blade_beta_std_deg=float(np.std(blade_state["beta_deg"]) if blade_state else 0.0),
            blade_pos_std_deg=float(np.std(blade_state["pos_deg"]) if blade_state else 0.0),
            blade_thk_std_mm=float(np.std(blade_state["thk_mm"]) if blade_state else 0.0),
            geometry_note=str(geom.geometry_note or ""),
            platform_clearance_mm=float(PLATFORM.b_v_m * 1e3 - float(d_act["b2_mm"])),
            source_closure_status=source_status,
            energy_status=row["energy_status"],
            external_validation_status="not_externally_validated",
        )
        ref.update(truth)
        ref.update(observation_differences(sensor_obs, sensor_truth))
        ref.update(aero_diag)
        # acoustic diagnostics (scalars)
        ad = accents["diagnostics"]
        tone_info_diag = ad.get("tone_diag", {})
        ref.update(dict(
            acoustic_source_power_det_W=float(ad["source_power_det_W"]),
            acoustic_cavity_loss_det_W=float(ad["cavity_loss_det_W"]),
            acoustic_source_over_shaft=float(ad["source_over_shaft_ratio"]),
            acoustic_energy_ok=bool(ad["energy_ok"]),
            acoustic_max_cond=float(ad["max_system_condition_number"]),
            acoustic_min_cond=float(ad["min_system_condition_number"]),
            acoustic_min_Gpp_eig=float(ad["min_Gpp_eigenvalue"]),
            acoustic_n_f_det=int(ad["f_det"]["n"]),
            acoustic_statistical_ratio=float(ad["statistical"].get("statistical_ratio", np.nan))
            if ad.get("statistical") else np.nan,
            source_psd_total_det_WperHz=float(ad["source_power_det_W"] /
                                             max(f_det[-1] - f_det[0], 1.0)),
            acoustic_microphone_cross_term_det_Pa2=float(
                ad.get("microphone_cross_term_det_Pa2", np.nan)),
            acoustic_csd_convention=str(ad.get("csd_convention", "")),
            acoustic_csd_corrected_minus_legacy_total_dB=float(
                ad.get("csd_impact", {}).get("corrected_minus_legacy_total_dB", 0.0)),
            validity_flags_global=int(validity_global),
            energy_det_bb_status=str(led_st["energy_det_bb_status"]),
            energy_tone_status=str(led_st["energy_tone_status"]),
            energy_mech_status=str(led_st["energy_mech_status"]),
            energy_hf_status=str(led_st["energy_hf_status"]),
            energy_full_status=str(led_st["energy_full_status"]),
            energy_bb_power_in_W=float(led_int["bb_power_in_W"]),
            energy_bb_cavity_source_in_W=float(led_int["bb_cavity_source_in_W"]),
            energy_bb_duct_source_in_W=float(led_int["bb_duct_source_in_W"]),
            energy_bb_cavity_dissipation_W=float(led_int["bb_cavity_dissipation_W"]),
            energy_bb_rad_mouth_in_W=float(led_int["bb_rad_mouth_in_W"]),
            energy_bb_rad_mouth_out_W=float(led_int["bb_rad_mouth_out_W"]),
            energy_bb_rad_panel_W=float(led_int["bb_rad_panel_W"]),
            energy_bb_rad_total_W=float(led_int["bb_rad_total_W"]),
            energy_bb_rad_cavity_sources_W=float(led_int["bb_rad_cavity_sources_W"]),
            energy_bb_rad_duct_sources_W=float(led_int["bb_rad_duct_sources_W"]),
            energy_bb_panel_struct_dissipation_W=float(led_int["bb_panel_struct_dissipation_W"]),
            energy_bb_duct_dissipation_balance_W=float(led_int["bb_duct_dissipation_balance_W"]),
            energy_bb_loss_total_W=float(led_int["bb_loss_total_W"]),
            energy_bb_available_shaft_W=float(led_int["available_shaft_W"]),
            energy_bb_power_audit_residual_W=float(led_int["power_audit_residual_W"]),
            energy_bb_passive_bounds_ok=bool(led_int["passive_bounds_ok"]),
            energy_bb_duct_dissipation_source=str(led_int["duct_dissipation_source"]),
            energy_ledger_version=ENERGY_LEDGER_VERSION,
            tone_power_ledger_status=str(tone_info_diag.get("tone_power_ledger", {}).get("power_status", "UNKNOWN")),
            tone_aero_input_power_sum_W=float(tone_info_diag.get("tone_power_ledger", {}).get("aero_input_power_sum_W", np.nan)),
            tone_mech_input_power_unique_groups_W=float(tone_info_diag.get("tone_power_ledger", {}).get("mech_input_power_unique_groups_W", np.nan)),
            tone_n_unknown_power_rows=int(tone_info_diag.get("tone_power_ledger", {}).get("n_unknown_power_rows", 0)),
            observed_A_energy_fraction_20_2500=frac_det,
            observed_A_energy_fraction_2500_10000=frac_stat,
            observed_A_energy_fraction_10000_20000=frac_hf,
        ))
        for k, v in ad["source_power_by_class_W"].items():
            ref[f"source_{k}_W"] = float(v)
            ref[f"source_{k}_over_shaft"] = float(v / max(op.P_shaft_W, 1e-12))
        for k, v in ad["microphone_power_by_class_det_W"].items():
            ref[f"mic_{k}_integral_det_Pa2"] = float(v)

        # diagnostics flat dict for parquet
        diag = dict(
            parent_task_key=parent_task_key,
            design_id=d_nom["design_id"], cond_id=int(cond["cond_id"]),
            unit_id=unit_id, replicate_id=replicate, library=role,
            condition_key=graph.condition_key,
            geometry_graph_hash=graph.geometry_hash,
            actual_geometry_hash=geom_hash_act,
            rejection_or_fallback=("mean_flow_fallback" if fallback else ""),
            validity_flags_global=int(validity_global),
            separation_unresolved=bool(sep_unresolved),
            energy_ok=bool(ok_energy),
            energy_det_bb_status=str(led_st["energy_det_bb_status"]),
            energy_tone_status=str(led_st["energy_tone_status"]),
            energy_mech_status=str(led_st["energy_mech_status"]),
            energy_hf_status=str(led_st["energy_hf_status"]),
            energy_full_status=str(led_st["energy_full_status"]),
            measurement_mode=measurement_mode,
            model_version=MODEL_VERSION,
            csd_convention=CSD_CONVENTION,
        )
        diag.update(aero_diag)
        diag.update({k: v for k, v in ad.items()
                     if isinstance(v, (int, float, bool, np.floating, np.integer))})
        diag.update(
            n_tones=int(len(accents["tones_rows"])),
            n_expected_tone_orders=int(len(accents["expected_tones"])),
        )
        # tone table rows get run_id in study
        tone_rows = []
        for t in accents["tones_rows"]:
            rr = dict(t)
            sc = str(rr.get("source_class", ""))
            grp = str(rr.get("group", ""))
            if "motor" in sc or "motor" in grp:
                rr["transfer_path"] = "rotor_mount_panel_cavity_port_outlet"
            elif sc.startswith("aero") or "aero" in grp:
                rr["transfer_path"] = "distributed_wake_dipole_cavity_port_outlet"
            else:
                rr["transfer_path"] = "source_to_cavity_port_outlet"
            rr.update(parent_task_key=parent_task_key,
                      design_id=d_nom["design_id"], cond_id=int(cond["cond_id"]),
                      unit_id=unit_id, replicate_id=replicate, library=role,
                      assembly_hash=assembly_hash)
            tone_rows.append(rr)

        f_coarse = np.geomspace(F_OUT_MIN, F_DETERMINISTIC_MAX_HZ, 48)
        src_coarse = _source_coarse(f_det, accents["source_W_class"], f_coarse)
        manifest = dict(
            parent_task_key=parent_task_key,
            design_id=d_nom["design_id"], cond_id=int(cond["cond_id"]),
            unit_id=unit_id, assembly_id=assembly_id, session_key=session_key,
            replicate_id=replicate, stage=stage, library=role,
            layout_scenario=LAYOUT.name, geometry_graph_hash=graph.geometry_hash,
            actual_geometry_hash=geom_hash_act, assembly_hash=assembly_hash,
            part_instance_ids=part_ids, seed=seed, seed_key=run_seed_key,
            model_version=MODEL_VERSION, parent_model_version=PARENT_MODEL_VERSION,
            parent_git_commit=PARENT_GIT_COMMIT, parent_release_tag=PARENT_RELEASE_TAG,
            release_id=RELEASE_ID,
            data_origin="physics_hybrid_synthetic",
            source_closure_status=source_status,
            energy_status=row["energy_status"],
            energy_det_bb_status=str(led_st["energy_det_bb_status"]),
            energy_tone_status=str(led_st["energy_tone_status"]),
            energy_mech_status=str(led_st["energy_mech_status"]),
            energy_hf_status=str(led_st["energy_hf_status"]),
            energy_full_status=str(led_st["energy_full_status"]),
            geometry_evidence="reference_prior_no_cad_fluid_domain",
            csd_convention=CSD_CONVENTION,
            flags=flags, closures=CLOSURES.to_dict(), layout=LAYOUT.__dict__,
            collector_mode=str(getattr(op, "collector_mode_overall", "unknown")),
            collector_fallback_reason=str(getattr(op, "fallback_reason", "") or ""),
            status="accepted", validation="v71_audit_pending",
            dependency_versions=_versions(), git_commit=_git_commit(),
            code_version=__version__,
            input_hash=_sha(dict(
                geo=_geom_inputs(d_act), cond=cond_eff,
                layout=LAYOUT.__dict__, closures=CLOSURES.to_dict(),
                flags=flags, seed=seed, seed_key=run_seed_key,
                part_hash=assembly_hash)),
        )
        out = dict(
            rejected=False, row=row, ref=ref, manifest=manifest, diag=diag,
            tones=tone_rows,
            P_psd_out=P_psd_out.astype(np.float32),
            P_bin_out=P_bin_out.astype(np.float32),
            P_obs_out=P_obs_out.astype(np.float32),
            SPL_obs=SPL_obs.astype(np.float32),
            SPL_control=SPL_control.astype(np.float32),
            mask_out=mask,
            source_coarse=src_coarse.astype(np.float32),
            f_coarse=f_coarse.astype(np.float32),
            graph_dict=graph.to_dict(),
            energy_ledger=dict(
                f_Hz=np.asarray(led["f_Hz"], float),
                bb_power_in_W_per_Hz=np.asarray(led["bb_power_in_W_per_Hz"], float),
                bb_cavity_source_in_W_per_Hz=np.asarray(led["bb_cavity_source_in_W_per_Hz"], float),
                bb_duct_source_in_W_per_Hz=np.asarray(led["bb_duct_source_in_W_per_Hz"], float),
                bb_cavity_dissipation_W_per_Hz=np.asarray(led["bb_cavity_dissipation_W_per_Hz"], float),
                bb_rad_mouth_in_W_per_Hz=np.asarray(led["bb_rad_mouth_in_W_per_Hz"], float),
                bb_rad_mouth_out_W_per_Hz=np.asarray(led["bb_rad_mouth_out_W_per_Hz"], float),
                bb_rad_panel_W_per_Hz=np.asarray(led["bb_rad_panel_W_per_Hz"], float),
                bb_panel_struct_dissipation_W_per_Hz=np.asarray(led["bb_panel_struct_dissipation_W_per_Hz"], float),
                bb_duct_dissipation_balance_W_per_Hz=np.asarray(led["bb_duct_dissipation_balance_W_per_Hz"], float),
                integrated=dict(led_int),
                statuses=dict(led_st),
                tone_power_ledger=dict(tone_info_diag.get("tone_power_ledger", {})),
                mech_power_ledger=dict(tone_info_diag.get("tone_power_ledger", {})),
            ),
        )
        if flags.get("diagnostic_return_objects"):
            out.update(case=case, op=op, local=local, flags=dict(flags))
        return out
    except Reject as exc:
        _uid = locals().get("unit_id", unit_id_default)
        return dict(rejected=True, rejection=dict(
            parent_task_key=parent_task_key,
            design_id=d_nom["design_id"], cond_id=int(cond["cond_id"]),
            unit_id=_uid, unit_index=unit_index,
            replicate_id=replicate, replicate=replicate, stage=stage,
            status="rejected", reason=str(exc),
            reason_class=str(exc).split(":")[0][:80],
            assembly_hash=locals().get("assembly_hash", ""),
            session_key=locals().get("session_key", "")))
    except Exception as exc:
        import traceback
        _uid = locals().get("unit_id", unit_id_default)
        return dict(rejected=True, rejection=dict(
            parent_task_key=parent_task_key,
            design_id=d_nom["design_id"], cond_id=int(cond["cond_id"]),
            unit_id=_uid, unit_index=unit_index,
            replicate_id=replicate, replicate=replicate, stage=stage,
            status="rejected",
            reason=f"exception:{type(exc).__name__}:{str(exc)[:200]}",
            reason_class=f"exception:{type(exc).__name__}",
            assembly_hash=locals().get("assembly_hash", ""),
            session_key=locals().get("session_key", ""),
            traceback=traceback.format_exc()[-1200:]))
