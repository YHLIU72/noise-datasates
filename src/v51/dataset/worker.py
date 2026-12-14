"""Process-pool worker for V5.1-S runs: physics, priors, time series, labels."""
from __future__ import annotations

import hashlib
import json

import numpy as np

from .. import __version__
from ..aero.meanline import AeroClosures
from ..aero.system import NoOperatingPoint, solve_operating_point
from ..acoustics.engine import TransferEngine
from ..configs.fidelity import (
    MODULE_FIDELITY_DEFAULT, V51_META, fidelity_mask, flags_for_stage,
)
from ..configs.platform import (
    DF_V51, DURATION_V51_S, F_CALC_MAX, F_CALC_MIN, F_OUT_MAX, F_OUT_MIN,
    FS_V51, LAB, MOTOR, N_AVERAGES_V51, P0, P_REF, RHO0, C0, MU0, SOURCES,
)
from ..coupling.response import (
    SOURCE_NAMES, assemble_broadband_psd, build_source_spectra, build_tones,
)
from ..coupling.sources import Tone, assemble_expected_spectrum, assemble_spectrum
from ..geometry.actual import blade_array
from ..geometry.factory import PLATFORM, build_flow, build_geometry, build_plate_legacy
from ..measurement.metrics import (
    VirtualInstrument, bpf_metrics, oaspl_from_bins, third_octave_from_bins,
)
from ..measurement.record import synthesize_record
from ..measurement.sensors import observation_differences, observe_run_inputs
from ..stochastic.frozen_reference import load_frozen
from ..stochastic.realize import Realizer, actual_design, env_from_session
from ..stochastic.registry import PriorRegistry
from ..stochastic.reference import rng_for
from ..structure.rayleigh import force_transfer
from .common import (
    CONDITION_VERSION, FIDELITY_MASK_VERSION, PARAMETER_SOURCE_VERSION, Reject,
    _geom_inputs, _git_commit, _nominal_env, _reject, _sha, _versions,
)

_W: dict = {}


def worker_init(cfg: dict):
    _W.clear()
    _W["cfg"] = cfg
    f_calc = np.arange(cfg["f_calc_min"], cfg["f_calc_max"] + 1e-9, cfg["df"])
    f_out = np.arange(cfg["f_min"], cfg["f_max"] + 1e-9, cfg["df"])
    out_mask = (f_calc >= cfg["f_min"] - 1e-9) & (f_calc <= cfg["f_max"] + 1e-9)
    if not np.allclose(f_out, f_calc[out_mask]):
        raise ValueError("frequency axis alignment failed")
    _W["f_calc"] = f_calc
    _W["f_out"] = f_out
    _W["out_mask"] = out_mask
    ov = dict(cfg.get("flag_overrides") or {})
    if cfg.get("geometry_policy_override"):
        ov["geometry_policy"] = cfg["geometry_policy_override"]
    _W["flags"] = flags_for_stage(cfg["stage"], ov)
    _W["registry"] = PriorRegistry(scenario=cfg["scenario"])
    _W["realizer"] = Realizer(cfg["seed"], _W["registry"])
    _W["platform_state"] = _W["realizer"].platform()
    frozen = load_frozen(cfg.get("frozen_path"))
    _W["frozen"] = frozen
    _W["frozen_policy"] = frozen["policies"][_W["flags"]["geometry_policy"]]
    _W["closures"] = AeroClosures()
    _W["engine"] = None
    _W["coarse_f"] = np.geomspace(64.0, 20000.0, 256)
    _W["op_idx"] = np.linspace(0, len(f_calc) - 1, 512).astype(int)
    _W["vi"] = VirtualInstrument(f_calc, cfg["df"], LAB)
    _W["nominal_flags"] = flags_for_stage("M5", {
        "geometry_policy": "fixed_platform_crossed",
        "latent_policy": "none",
    })
    _W["nominal_frozen"] = frozen["policies"]["fixed_platform_crossed"]
    _W["f_calc_hash"] = hashlib.sha256(
        f_calc.astype(np.float64).tobytes()).hexdigest()[:16]


def _get_engine() -> TransferEngine:
    if _W.get("engine") is None:
        _W["engine"] = TransferEngine(_W["f_calc"])
    return _W["engine"]


def _make_transfer_fns(engine, flow, modal, plate_legacy, op, env, r_mic, theta, legacy):
    if legacy:
        def transfer_at(freq, cache=False):
            return engine.transfer_legacy(freq, flow, plate_legacy, op, r_mic, theta, env)

        def force_at(freq):
            return np.zeros(len(np.atleast_1d(freq)), complex)
    else:
        def transfer_at(freq, cache=False):
            rad = engine.rad_mode(freq, r_mic, theta, env["rho"], env["c"])
            return engine.transfer_v51(freq, flow, modal, rad, op, r_mic, theta, env,
                                       cache_cavity=cache)

        def force_at(freq):
            rad = engine.rad_mode(freq, r_mic, theta, env["rho"], env["c"])
            return force_transfer(freq, rad, modal, engine.basis)
    return transfer_at, force_at


def _simulate_nominal(d: dict, cond: dict) -> np.ndarray:
    flags = _W["nominal_flags"]
    env = _nominal_env()
    geom, volute, fit_ok, note = build_geometry(d, "fixed_platform_crossed")
    if not fit_ok or volute is None or not geom.geometry_ok:
        raise Reject(f"nominal_geometry:{note}")
    flow = build_flow(d, cond, geom, volute, "fixed_platform_crossed")
    Qd = float(d["Q_target_max_m3h"]) / 3600.0
    try:
        op = solve_operating_point(cond["V_set"], flow, geom, volute, _W["closures"], Qd,
                                   MOTOR, T_amb_C=env["T_amb_C"], rho=env["rho"],
                                   mu=env["mu"])
    except NoOperatingPoint as exc:
        raise Reject(f"nominal_aero:{exc}")
    flow.hot_fraction = float(op.hot_fraction)
    eng = _get_engine()
    modal = eng.modal_properties(d)
    r_mic, theta = float(LAB["r"]), float(LAB["theta_deg"])
    rad = eng.rad_mode(_W["f_calc"], r_mic, theta, env["rho"], env["c"])
    tr = eng.transfer_v51(_W["f_calc"], flow, modal, rad, op, r_mic, theta, env,
                          cache_cavity=True)
    src, _ = build_source_spectra(_W["f_calc"], geom, volute, flow, op, env,
                                  SOURCES, flags, _W["nominal_frozen"],
                                  MOTOR.R20, MOTOR.V_brush)
    P_psd, _ = assemble_broadband_psd(_W["f_calc"], src, tr, flags, geom=geom,
                                      op=op, env=env)
    transfer_at, force_at = _make_transfer_fns(eng, flow, modal, None, op, env,
                                               r_mic, theta, False)
    tones, _ = build_tones(geom, volute, flow, op, env, SOURCES, flags,
                           blade_state=None, imbalance=None, assembly=None,
                           build_transfer_fn=lambda ft: transfer_at(ft, False),
                           force_transfer_fn=force_at)
    P_bins, _ = assemble_expected_spectrum(_W["f_calc"], P_psd * _W["cfg"]["df"],
                                           tones, rel_width=0.0)
    return P_bins


def _json_tone_table(table: list[dict]) -> str:
    return json.dumps(table, ensure_ascii=False, separators=(",", ":"), default=str)


def worker_task(task: dict) -> dict:
    cfg = _W["cfg"]
    flags = _W["flags"]
    d_nom = task["design"]
    cond = task["cond"]
    unit_index = int(task.get("unit_index", 1))
    replicate = int(task.get("replicate", 0))
    role = task.get("role", cfg.get("role", "main"))
    stage = flags["stage"]
    policy = flags["geometry_policy"]
    latent = flags["latent_policy"] == "hierarchical_priors"
    legacy_transfer = flags["transfer_policy"] == "legacy_diffuse_1200"
    f_calc = _W["f_calc"]
    f_out = _W["f_out"]
    out_mask = _W["out_mask"]
    df = float(cfg["df"])
    seed = int(cfg["seed"])
    registry = _W["registry"]
    eng = _get_engine()
    vi = _W["vi"]

    try:
        if latent:
            asm = _W["realizer"].assembly(d_nom, unit_index)
            ses = _W["realizer"].session(d_nom["design_id"], unit_index)
            d_act = actual_design(d_nom, asm, _W["platform_state"])
            env = env_from_session(ses)
            run_seed_key = f"{role}:{d_nom['design_id']}:C{cond['cond_id']}:U{unit_index:02d}:R{replicate}"
            jitter = registry.draw_normal(
                rng_for(seed, "run", run_seed_key), "run.voltage_jitter_V")
            cond_eff = dict(cond)
            cond_eff["V_set"] = float(cond["V_set"]) + float(jitter)
            motor = _W["platform_state"].motor()
            blade_state = asm.impeller_part.blades
            imbalance = dict(
                imbalance_kgm=float(asm.impeller_part.params["imbalance_kgm"]),
                imbalance_phase_rad=float(asm.impeller_part.params["imbalance_phase_rad"]))
            assembly_dict = asm.params
            r_mic = float(LAB["r"]) + float(ses.params["mic_pos_m"])
            mic_bias = float(ses.params["mic_gain_bias_dB"])
            unit_id = asm.unit_id
            assembly_id = asm.assembly_id
            session_id = ses.session_id
            session_key = ses.session_key
            part_ids = dict(impeller=asm.impeller_part.part_id,
                            volute=asm.volute_part.part_id,
                            core=asm.core_part.part_id, case=asm.case_part.part_id)
        else:
            asm = None
            ses = None
            d_act = dict(d_nom)
            env = _nominal_env()
            run_seed_key = f"{role}:{d_nom['design_id']}:C{cond['cond_id']}:U{unit_index:02d}:R{replicate}"
            jitter = 0.0
            cond_eff = dict(cond)
            motor = MOTOR
            blade_state = None
            imbalance = None
            assembly_dict = None
            r_mic = float(LAB["r"])
            mic_bias = 0.0
            unit_id = f"{d_nom['design_id']}_U{unit_index:02d}"
            assembly_id = f"ASM-{d_nom['design_id']}-NOM"
            session_id = f"SES-{d_nom['design_id']}-NOM"
            session_key = session_id
            part_ids = dict(impeller=f"IMPD-{d_nom['impeller_id']}",
                            volute=f"VOL-G{float(d_nom['tongue_gap_ratio']) * 100:.0f}",
                            core=f"CORE-{float(d_nom['evap_thk_mm']):.1f}".replace(".", "p"),
                            case="CASE-PLAT-V51")
        theta = float(LAB["theta_deg"])

        geom, volute, fit_ok, fit_note = build_geometry(
            d_act, policy, blade_state=blade_state if latent else None)
        if not fit_ok or volute is None or not geom.geometry_ok:
            raise Reject(f"geometry:{fit_note or geom.geometry_note or 'fit_failed'}")
        blade_array_state = (blade_array(d_act, geom, blade_state)
                             if latent and blade_state is not None else None)
        flow = build_flow(d_act, cond_eff, geom, volute, policy)
        Qd = float(d_act["Q_target_max_m3h"]) / 3600.0
        try:
            op = solve_operating_point(cond_eff["V_set"], flow, geom, volute,
                                       _W["closures"], Qd, motor,
                                       T_amb_C=env["T_amb_C"], rho=env["rho"],
                                       mu=env["mu"])
        except NoOperatingPoint as exc:
            raise Reject(f"aero:{exc}")
        flow.hot_fraction = float(op.hot_fraction)

        if legacy_transfer:
            plate_legacy = build_plate_legacy(d_act, volute, policy)
            modal = None
            tr = eng.transfer_legacy(f_calc, flow, plate_legacy, op, r_mic, theta, env)
            transfer_at, force_at = _make_transfer_fns(
                eng, flow, None, plate_legacy, op, env, r_mic, theta, True)
        else:
            plate_legacy = None
            modal = eng.modal_properties(d_act)
            rad = eng.rad_mode(f_calc, r_mic, theta, env["rho"], env["c"])
            tr = eng.transfer_v51(f_calc, flow, modal, rad, op, r_mic, theta, env,
                                  cache_cavity=True)
            transfer_at, force_at = _make_transfer_fns(
                eng, flow, modal, None, op, env, r_mic, theta, False)

        src_bb, sdiag = build_source_spectra(
            f_calc, geom, volute, flow, op, env, SOURCES, flags,
            _W["frozen_policy"], float(motor.R20), float(motor.V_brush))
        P_psd, bdiag = assemble_broadband_psd(
            f_calc, src_bb, tr, flags, geom=geom, op=op, env=env)
        tones, tdiag = build_tones(
            geom, volute, flow, op, env, SOURCES, flags,
            blade_state=blade_array_state if latent else None,
            imbalance=imbalance, assembly=assembly_dict,
            build_transfer_fn=lambda ft: transfer_at(ft, False),
            force_transfer_fn=force_at)
        tone_table = tdiag.get("tone_table", [])

        if flags["measurement_policy"] == "legacy_expected":
            if legacy_transfer:
                P_phys_calc, _ = assemble_spectrum(f_calc, P_psd * df, tones,
                                                   SOURCES.tone_rel_width)
            else:
                P_phys_calc, _ = assemble_expected_spectrum(
                    f_calc, P_psd * df, tones, rel_width=0.0)
            P_obs_calc = vi.apply(P_phys_calc, bias_db=mic_bias)
            P_act_calc = P_phys_calc
            P_virt_calc = P_obs_calc
            P_obs_final = P_obs_calc
            measurement_mode = "expected_spectrum_diagnostic"
            record_diag = {}
            rpm_trace_mean = float(op.N_rpm)
            sensor_obs = None
            sensor_truth = None
        else:
            P_act_calc, _ = assemble_expected_spectrum(
                f_calc, P_psd * df, tones, rel_width=0.0)
            gain_bins = vi.gain_at(f_calc, mic_bias)
            tones_virt = [
                Tone(f_Hz=t.f_Hz,
                     p_rms=t.p_rms * np.sqrt(vi.gain_at(np.array([t.f_Hz]), mic_bias)[0]),
                     label=t.label, group=t.group, order_k=t.order_k)
                for t in tones
            ]
            P_virt_calc, _ = assemble_expected_spectrum(
                f_calc, P_psd * df * gain_bins, tones_virt, rel_width=0.0)
            P_virt_calc = P_virt_calc + (vi.bg_psd + vi.self_psd) * df
            rpm_sd_frac, rpm_tau = registry.rpm_settings()
            rec_key = f"{role}:{d_nom['design_id']}:C{cond['cond_id']}:U{unit_index:02d}:R{replicate}"
            record = synthesize_record(
                f_calc, P_psd, tones, vi, mic_bias, float(op.N_rpm), seed, rec_key,
                rpm_sd=float(rpm_sd_frac) * float(op.N_rpm), rpm_tau_s=float(rpm_tau),
                fs=FS_V51, duration_s=DURATION_V51_S, df=df)
            P_obs_final = record["P_obs_calc"]
            measurement_mode = "virtual_time_series_welch"
            record_diag = dict(rpm_trace_mean=record["rpm_trace_mean"],
                               rpm_trace_std=record["rpm_trace_std"],
                               n_samples=record["n_samples"],
                               skipped_tones=record["skipped_tones"])
            rpm_trace_mean = record["rpm_trace_mean"]
            if flags["sensor_policy"] == "observation_model":
                sensor_obs, sensor_truth = observe_run_inputs(
                    seed, rec_key, op, cond, ses.params if ses else {},
                    registry, rpm_trace_mean=rpm_trace_mean)
            else:
                sensor_obs = None
                sensor_truth = None

        if task.get("compute_nominal"):
            try:
                P_nom_calc = _simulate_nominal(d_nom, cond)
            except Exception as exc:
                P_nom_calc = None
                nominal_error = f"{type(exc).__name__}:{str(exc)[:80]}"
            else:
                nominal_error = None
        else:
            P_nom_calc = None
            nominal_error = None

        if sensor_obs is None:
            sensor_obs = dict(
                V_supply_command_V=round(float(cond["V_set"]), 3),
                V_motor_meas_V=round(float(op.V_motor), 4),
                rpm_meas=round(float(op.N_rpm), 2),
                Q_meas_m3h=round(float(op.Q_m3s * 3600.0), 4),
                dP_fan_total_meas_Pa=round(float(op.dp_fan_total_Pa), 4),
                dP_fan_static_meas_Pa=round(float(op.dp_fan_static_Pa), 4),
                I_meas_A=round(float(op.I_A), 4),
                P_elec_W=round(float(op.P_elec_W), 4),
            )
        if sensor_truth is None:
            sensor_truth = dict(
                rpm_true=float(op.N_rpm), rpm_trace_mean=float(rpm_trace_mean),
                Q_true_m3h=float(op.Q_m3s * 3600.0),
                dP_fan_static_true_Pa=float(op.dp_fan_static_Pa),
                dP_fan_total_true_Pa=float(op.dp_fan_total_Pa),
                I_true_A=float(op.I_A), V_motor_true_V=float(op.V_motor),
                P_elec_true_W=float(op.P_elec_W),
            )

        P_act_out = P_act_calc[out_mask].astype(np.float32)
        P_virt_out = P_virt_calc[out_mask].astype(np.float32)
        P_obs_out = P_obs_final[out_mask].astype(np.float32)
        P_nom_out = (P_nom_calc[out_mask].astype(np.float32)
                     if P_nom_calc is not None else None)
        SPL = 10.0 * np.log10(np.maximum(P_obs_out / P_REF ** 2, 1e-300)).astype(np.float32)
        LZ, LA = oaspl_from_bins(f_out, P_obs_out)
        band10 = f_out <= 10000.0
        LZ_band, LA_band = oaspl_from_bins(f_out[band10], P_obs_out[band10])
        fc, TO_full, _, nominal_bands = third_octave_from_bins(f_calc, P_obs_final, df)
        _, TO_out, _, _ = third_octave_from_bins(f_out, P_obs_out, df)
        fb_obs = float(geom.Z * float(sensor_obs["rpm_meas"]) / 60.0)
        bpf = bpf_metrics(f_out, P_obs_out, fb_obs)
        bpf_cols = {}
        for j in range(1, 7):
            if j * fb_obs <= F_OUT_MAX:
                bj = bpf_metrics(f_out, P_obs_out, j * fb_obs)
                bpf_cols[f"BPF{j}_SPL_dB"] = float(bj["BPF_tone_SPL_dB"])
                bpf_cols[f"BPF{j}_prominence_dB"] = float(bj["BPF_prominence_dB"])
            else:
                bpf_cols[f"BPF{j}_SPL_dB"] = np.nan
                bpf_cols[f"BPF{j}_prominence_dB"] = np.nan

        geom_hash_act = _sha(dict(
            geo=_geom_inputs(d_act), part_ids=part_ids,
            blade_state=(None if blade_state is None else
                         {k: np.asarray(v, float).round(6).tolist()
                          for k, v in blade_state.items()}),
            platform_hash=PLATFORM.hash, policy=policy))[:16]
        row = dict(
            design_id=d_nom["design_id"], impeller_id=d_nom["impeller_id"],
            base_id=d_nom["base_id"], split=d_nom["split"],
            cond_id=int(cond["cond_id"]), cond_group=cond["cond_group"],
            unit_id=unit_id, assembly_id=assembly_id,
            session_id=session_id, session_key=session_key,
            replicate_id=replicate, library=role,
            mode=cond["mode"], intake=cond["intake"], blend_door=cond["blend"],
            blower_level=cond["blower_level"], motor_type=d_nom["motor_type"],
            V_supply_command_V=sensor_obs["V_supply_command_V"],
            V_motor_meas_V=sensor_obs["V_motor_meas_V"],
            rpm_meas=sensor_obs["rpm_meas"],
            Q_meas_m3h=sensor_obs["Q_meas_m3h"],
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
            mic_r_command_m=float(LAB["r"]),
            mic_theta_deg=float(LAB["theta_deg"]),
            record_time_s=DURATION_V51_S, n_averages=N_AVERAGES_V51,
            fs_Hz=FS_V51, df_Hz=df,
            qc_flag=("ok_rom_v51" if flags["measurement_policy"] == "time_series_welch"
                     else "ok_stage_diagnostic"),
            data_origin=V51_META["data_origin"], model_version=V51_META["model_version"],
            fidelity=V51_META["fidelity"], solver_status=V51_META["solver_status"],
            calibration_status=V51_META["calibration_status"],
            geometry_policy=policy, source_policy=flags["source_policy"],
            transfer_policy=flags["transfer_policy"],
            measurement_mode=measurement_mode, stage=stage,
            seed=int(seed), seed_key=run_seed_key,
            condition_version=CONDITION_VERSION,
            prior_id=registry.registry_version,
            parameter_source_version=PARAMETER_SOURCE_VERSION,
            anchor_version="NONE",
            geometry_hash=d_nom["geometry_hash"],
            part_instance_ids="|".join(f"{k}={v}" for k, v in part_ids.items()),
            uncertainty_id="U-V51S-001",
            aero_fidelity=MODULE_FIDELITY_DEFAULT["aero"],
            tone_fidelity=MODULE_FIDELITY_DEFAULT["tone"],
            broadband_fidelity=MODULE_FIDELITY_DEFAULT["broadband"],
            transfer_fidelity=MODULE_FIDELITY_DEFAULT["transfer"],
            structure_fidelity=MODULE_FIDELITY_DEFAULT["structure"],
            motor_fidelity=MODULE_FIDELITY_DEFAULT["motor"],
            measurement_fidelity=(MODULE_FIDELITY_DEFAULT["measurement"]
                                  if measurement_mode == "virtual_time_series_welch"
                                  else "expected_spectrum_stage_diagnostic"),
            stochastic_fidelity=(MODULE_FIDELITY_DEFAULT["stochastic"]
                                 if latent else "nominal_deterministic_stage"),
            motor_id=d_nom["motor_id"], cond_version=d_nom["cond_version"],
            OASPL_dB=round(float(LZ), 4), OASPL_dBA=round(float(LA), 4),
            OASPL_resolved_band_dB=round(float(LZ_band), 4),
            OASPL_resolved_band_dBA=round(float(LA_band), 4),
            OASPL_full_closure_dB=round(float(LZ), 4),
            OASPL_full_closure_dBA=round(float(LA), 4),
            OASPL_band_limit_Hz=10000.0, OASPL_full_limit_Hz=20000.0,
        )
        for nm, val in zip(nominal_bands, TO_full):
            row[f"TO_full_{nm}Hz"] = round(float(val), 4)
        for nm, val in zip(nominal_bands, TO_out):
            row[f"TO_{nm}Hz"] = round(float(val), 4)
        row.update({k: (round(float(v), 4) if np.isfinite(v) else np.nan)
                    for k, v in bpf.items()})
        row.update({k: (round(float(v), 4) if np.isfinite(v) else np.nan)
                    for k, v in bpf_cols.items()})

        truth = dict(sensor_truth)
        W_bb = float(sum(sdiag["source_power_bb"].values()))
        ref = dict(
            design_id=d_nom["design_id"], cond_id=int(cond["cond_id"]),
            actual_geometry_hash=geom_hash_act,
            assembly_hash=(asm.hash if asm is not None else ""),
            cond_group=cond["cond_group"], unit_id=unit_id,
            assembly_id=assembly_id, session_key=session_key,
            replicate_id=replicate, stage=stage,
            geometry_policy=policy, source_policy=flags["source_policy"],
            transfer_policy=flags["transfer_policy"],
            measurement_policy=flags["measurement_policy"],
            latent_policy=flags["latent_policy"],
            V_set_command_V=float(cond["V_set"]),
            V_supply_jitter_V=float(jitter),
            V_supply_actual_V=float(cond_eff["V_set"]),
            true_mode=cond["mode"], true_intake=cond["intake"],
            T_amb_true_C=float(env["T_amb_C"]),
            rho_true=float(env["rho"]), c_true=float(env["c"]),
            mic_r_actual_m=float(r_mic),
            mic_gain_bias_dB=float(mic_bias),
            session_flow_bias_rel=float((ses.params["flow_bias_rel"] if ses else 0.0)),
            session_dp_bias_rel=float((ses.params["dp_bias_rel"] if ses else 0.0)),
            rpm_trace_std=float(record_diag.get("rpm_trace_std", 0.0)),
            phi=float(op.Q_m3s / max(op.fan.U2 * np.pi * geom.D2_m * geom.b2_m, 1e-12)),
            psi=float(2.0 * op.dp_fan_static_Pa / max(env["rho"] * op.fan.U2 ** 2, 1e-12)),
            eta_fan=float(op.eta_fan), torque_Nm=float(op.T_load_Nm),
            P_shaft_W=float(op.P_shaft_W), eta_motor=float(op.eta_motor),
            T_winding_C=float(op.T_winding_C), hot_fraction=float(op.hot_fraction),
            current_limited=bool(op.current_limited),
            power_limited=bool(op.power_limited),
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
            local_margin_mm=(float(geom.local_margin_m * 1e3)
                             if hasattr(geom, "local_margin_m") else np.nan),
            geometry_note=(geom.geometry_note or ""),
            platform_clearance_mm=float(PLATFORM.b_v_m * 1e3 - float(d_act["b2_mm"])),
            W_source_screen_W=W_bb,
            W_source_over_shaft=float(W_bb / max(op.P_shaft_W, 1e-12)),
            wake_du_ms=float(sdiag.get("wake", {}).get("du_ms", np.nan)) if "wake" in sdiag else np.nan,
            csd_patches=float(bdiag.get("csd_patches", 0)),
            csd_Uc_ms=float(bdiag.get("csd_Uc_ms", np.nan)),
            csd_ax=float(bdiag.get("csd_ax", np.nan)),
            csd_az=float(bdiag.get("csd_az", np.nan)),
            model_tone_table_json=_json_tone_table(tone_table),
            **truth,
        )
        if ses is not None:
            ref.update(dict(
                session_T_amb_C=float(ses.params["T_amb_C"]),
                session_mic_pos_m=float(ses.params["mic_pos_m"]),
                session_mic_gain_bias_dB=float(ses.params["mic_gain_bias_dB"]),
            ))
        for k, v in observation_differences(sensor_obs, sensor_truth).items():
            ref[k] = v
        for k, v in sdiag["source_power_bb"].items():
            ref[f"source_{k}_W"] = float(v)
            ref[f"source_{k}_over_shaft"] = float(v / max(op.P_shaft_W, 1e-12))
        ref.update(dict(
            power_source_core_available_W=float(
                sdiag.get("available_power", {}).get("core", np.nan)),
            power_source_vortex_available_W=float(
                sdiag.get("available_power", {}).get("vortex", np.nan)),
            power_source_motor_loss_W=float(
                sdiag.get("available_power", {}).get("motor", np.nan)),
        ))
        if "wake" in tdiag:
            ws = tdiag["wake"]
            ref.update(dict(wake_du_ms=float(ws.get("du_ms", np.nan)),
                            wake_w_m=float(ws.get("w_m", np.nan)),
                            wake_delta_m=float(ws.get("delta_m", np.nan)),
                            wake_pitch_m=float(ws.get("pitch_m", np.nan)),
                            wake_x_m=float(ws.get("x_m", np.nan))))
        ref.update(dict(
            OASPL_clean_dB=float(LZ), OASPL_clean_dBA=float(LA),
            OASPL_resolved_band_dB=float(LZ_band),
            OASPL_resolved_band_dBA=float(LA_band),
        ))
        manifest = dict(
            design_id=d_nom["design_id"], cond_id=int(cond["cond_id"]),
            unit_id=unit_id, assembly_id=assembly_id, session_key=session_key,
            replicate_id=replicate, stage=stage, library=role,
            geometry_policy=policy, source_policy=flags["source_policy"],
            flow_state_policy=flags["flow_state_policy"],
            tone_policy=flags["tone_policy"], transfer_policy=flags["transfer_policy"],
            structure_policy=flags["structure_policy"], csd_policy=flags["csd_policy"],
            latent_policy=flags["latent_policy"],
            measurement_policy=flags["measurement_policy"],
            sensor_policy=flags["sensor_policy"],
            measurement_mode=measurement_mode,
            geometry_hash=d_nom["geometry_hash"],
            actual_geometry_hash=geom_hash_act,
            assembly_hash=(asm.hash if asm is not None else ""),
            part_instance_ids=part_ids,
            seed=int(seed), seed_key=run_seed_key,
            prior_registry_version=registry.registry_version,
            prior_scenario=registry.scenario,
            frozen_reference_hash=_W["frozen"].get("f_calc_hash"),
            f_calc_hash=_W["f_calc_hash"],
            parameter_source_version=PARAMETER_SOURCE_VERSION,
            fidelity_mask_version=FIDELITY_MASK_VERSION,
            input_hash=_sha(dict(
                geo=_geom_inputs(d_act), cond=cond_eff,
                motor=dict(Ke=motor.Ke, Kt=motor.Kt, R20=motor.R20,
                           I_limit=motor.I_limit, P_limit=motor.P_limit,
                           V_brush=motor.V_brush),
                closures=_W["closures"].__dict__, sources=SOURCES.__dict__,
                flags=flags, seed=seed, seed_key=run_seed_key,
                part_hash=(asm.hash if asm else "nominal"))),
            code_version=__version__, git_commit=_git_commit(),
            dependency_versions=_versions(),
            nominal_error=nominal_error,
            status="accepted", validation="unit_tests_pending",
            virtual_time_series=record_diag,
        )
        src_coarse = np.stack([
            np.interp(_W["coarse_f"], f_calc,
                      np.maximum(sdiag["source_psd_bb"][k], 0.0),
                      left=0.0, right=0.0)
            for k in SOURCE_NAMES]).astype(np.float32)
        op_snap = dict(
            H_out=tr.H_out[_W["op_idx"]].astype(np.complex64),
            H_in=tr.H_in[_W["op_idx"]].astype(np.complex64),
            H_case=tr.H_case[_W["op_idx"]].astype(np.complex64),
            H_core=tr.H_core[_W["op_idx"]].astype(np.complex64),
            Z_cav=tr.Z_cav[_W["op_idx"]].astype(np.complex64),
        )
        mask = fidelity_mask(f_out, resolved_above_hz=10000.0).astype(np.uint8)
        return dict(
            rejected=False, row=row, ref=ref, manifest=manifest,
            P_nominal_out=P_nom_out, P_actual_out=P_act_out,
            P_virtual_expected_out=P_virt_out, P_obs_dB=SPL,
            mask_out=mask, src_coarse=src_coarse, op_snap=op_snap,
            nominal_error=nominal_error,
        )
    except Reject as exc:
        return dict(rejected=True, rejection=_reject(
            d_nom["design_id"], cond["cond_id"], unit_index, replicate, stage, str(exc)))
    except Exception as exc:
        return dict(rejected=True, rejection=_reject(
            d_nom["design_id"], cond["cond_id"], unit_index, replicate, stage,
            f"exception:{type(exc).__name__}:{str(exc)[:120]}"))
