"""V5.1-S source assembly: reference/budget amplitudes, orders and CSD."""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np

from ..configs.platform import SourceClosures, LAB, RHO0, C0, MU0
from ..geometry.impeller import BladeGeometry
from ..geometry.volute import VoluteGeometry
from ..geometry.assembly import FlowPath
from ..aero.system import OperatingPoint
from ..stochastic.reference import integral, source_psd
from ..unsteady.wake import wake_state, wake_harmonics, tongue_source
from ..unsteady.orders import order_tones
from ..unsteady.broadband import (
    build_raw_sources, core_shape, core_available_power, vortex_shape,
    vortex_available_power, motor_shape, motor_loss_power,
)
from .sources import Tone
from .csd import distributed_source_psd

SOURCE_NAMES = ["trailing_edge", "leading_edge", "vortex", "core", "motor"]
LEGACY_FRACTIONS = {"trailing_edge": 0.62, "leading_edge": 0.05,
                    "vortex": 0.13, "core": 0.15, "motor": 0.05}
U2_REF = 30.65


def build_source_spectra(f_calc, geom, volute, flow, op, env, source_closures,
                         flags, frozen, motor_R_ohm, motor_V_brush):
    """Return (dict of source PSD W/Hz, diagnostics dict)."""
    f = np.asarray(f_calc, float)
    rho, c, mu = env["rho"], env["c"], env["mu"]
    raw = build_raw_sources(
        f, geom, volute, flow, op, source_closures, rho=rho, c=c, mu=mu,
        motor_R_ohm=motor_R_ohm, motor_V_brush=motor_V_brush,
    )
    policy = flags["source_policy"]
    eta_bb = source_closures.eta_bb
    speed_ratio = max(op.fan.U2 / U2_REF, 1e-3)
    if policy == "legacy_fixed_fraction":
        total_target = max(eta_bb * speed_ratio ** 2 * op.P_shaft_W, 1e-12)
        src_bb = {}
        for k, psd in raw.items():
            I = integral(f, np.maximum(psd, 0.0))
            src_bb[k] = psd * (LEGACY_FRACTIONS[k] * total_target) / I if I > 1e-30 else np.zeros_like(f)
        diag = dict(source_policy=policy, eta_bb_eff=float(eta_bb * speed_ratio ** 2))
    elif policy == "reference_scaled_a1":
        src_bb, W = source_psd(f, raw, frozen["scales"])
        diag = dict(source_policy=policy, reference_scales=frozen["scales"],
                    source_power_ref_target=frozen["W_ref"])
    elif policy == "independent_budget":
        # TE and LE keep the A1 reference scaling (no verified absolute
        # amplitude closure in this CPU release).
        tele_scales = {k: frozen["scales"][k] for k in ("trailing_edge", "leading_edge")}
        sub, _ = source_psd(f, {k: raw[k] for k in tele_scales}, tele_scales)
        src_bb = dict(sub)
        etas = frozen["etas"]
        # vortex: explicit local available power budget
        W_v = etas["vortex"] * vortex_available_power(geom, volute, op.fan, rho=rho)
        src_bb["vortex"] = W_v * vortex_shape(f, geom, volute, op.fan)
        # core: local evaporator pressure drop and flow (not total system pressure)
        W_c = etas["core"] * core_available_power(op.Q_m3s, op.system.dp_evap_Pa)
        src_bb["core"] = W_c * core_shape(f, flow, op.Q_m3s)
        # motor: electrical/brush/friction loss upper-bound driver, not P_elec
        W_m = etas["motor"] * motor_loss_power(op, motor_R_ohm, motor_V_brush)
        src_bb["motor"] = W_m * motor_shape(f, op)
        diag = dict(source_policy=policy, etas=etas,
                    available_power=dict(
                        vortex=vortex_available_power(geom, volute, op.fan, rho=rho),
                        core=core_available_power(op.Q_m3s, op.system.dp_evap_Pa),
                        motor=motor_loss_power(op, motor_R_ohm, motor_V_brush)))
    else:
        raise ValueError(f"unknown source_policy {policy}")
    powers = {k: float(integral(f, np.maximum(v, 0.0))) for k, v in src_bb.items()}
    diag.update(source_power_bb=powers, source_psd_bb=src_bb,
                total_source_power=float(sum(powers.values())))
    return src_bb, diag


def _legacy_tone_sources(geom, volute, aero, source_closures, env, op, motor_eta_tone):
    rho = env["rho"]
    ws = wake_state(geom, aero, volute.gap_m + 5e-3, rho=rho, nu=env["mu"] / rho)
    j = np.arange(1, 7)
    u_j = wake_harmonics(j, ws, geom, aero)
    f_bpf = j * geom.Z * aero.N_rpm / 60.0
    speed_ratio = max(aero.U2 / U2_REF, 1e-3)
    C_t_eff = source_closures.C_tongue * speed_ratio ** 2
    src = tongue_source(geom, volute, aero, u_j, f_bpf, rho=rho, C_tongue=C_t_eff)
    out = []
    for i, (fj, qj) in enumerate(zip(f_bpf, src["q_j"])):
        if 20.0 <= fj <= 20000.0:
            out.append(dict(kind="aero", f_Hz=float(fj), order_k=int(round(j[i] * geom.Z)),
                            q_k=complex(qj), label=f"BPF{i + 1}", group="aero_tone"))
    f_comm = aero.N_rpm / 60.0 * 10.0
    if 20.0 <= f_comm <= 20000.0:
        out.append(dict(kind="motor_comm", f_Hz=float(f_comm), order_k=10,
                        P_source=float(motor_eta_tone * op.P_elec_W),
                        label="MOTOR_COMM", group="motor_tone"))
    return out, dict(wake=ws, C_tongue_eff=C_t_eff, speed_ratio=speed_ratio)


def _order_tone_sources(geom, volute, aero, source_closures, env, op,
                        blade_state, imbalance, assembly, motor_eta_tone):
    rho = env["rho"]
    ws = wake_state(geom, aero, volute.gap_m + 5e-3, rho=rho, nu=env["mu"] / rho)
    ot = order_tones(geom, volute, aero, ws, blade_state,
                     C_tongue=source_closures.C_tongue, rho=rho)
    out = []
    for o in ot:
        out.append(dict(kind="aero_order", f_Hz=float(o["f_Hz"]), order_k=int(o["order_k"]),
                        q_k=complex(o["q_k"]), array_factor=o["array_factor"],
                        is_bpf=o["is_bpf_harmonic"], label=o["label"], group=o["group"]))
    f_comm = aero.N_rpm / 60.0 * 10.0
    if 20.0 <= f_comm <= 20000.0:
        out.append(dict(kind="motor_comm", f_Hz=float(f_comm), order_k=10,
                        P_source=float(motor_eta_tone * op.P_elec_W),
                        label="MOTOR_COMM", group="motor_tone"))
    if imbalance is not None and float(imbalance.get("imbalance_kgm", 0.0)) > 0.0:
        omega = 2.0 * np.pi * aero.N_rpm / 60.0
        F1 = float(imbalance["imbalance_kgm"]) * omega ** 2
        f1 = aero.N_rpm / 60.0
        if 20.0 <= f1 <= 20000.0 and F1 > 0:
            out.append(dict(kind="imbalance_force", f_Hz=float(f1), order_k=1,
                            F_N=float(F1), phase_rad=float(imbalance.get("imbalance_phase_rad", 0.0)),
                            label="1X_IMBALANCE", group="rotor_order"))
        if assembly is not None and assembly.get("has_2x", False):
            ratio = float(assembly.get("f2x_ratio", 0.0))
            f2 = 2.0 * f1
            if ratio > 0 and 20.0 <= f2 <= 20000.0:
                out.append(dict(kind="imbalance_force", f_Hz=float(f2), order_k=2,
                                F_N=float(F1 * ratio),
                                phase_rad=float(assembly.get("phase_2x_rad", 0.0)),
                                label="2X_MOUNT", group="rotor_order"))
    return out, dict(wake=ws, blade_state=blade_state)


def build_tones(geom, volute, flow, op, env, source_closures, flags,
                blade_state=None, imbalance=None, assembly=None,
                build_transfer_fn=None, force_transfer_fn=None,
                motor=None):
    """Collect synchronous tones and evaluate their microphone complex RMS pressure.

    build_transfer_fn(f_points) -> AcousticTransfer-like at those frequencies.
    force_transfer_fn(f_points) -> complex p_mic per unit point force (Pa/N).
    """
    if flags["tone_policy"] == "legacy_cluster":
        raw_tones, diag = _legacy_tone_sources(
            geom, volute, op.fan, source_closures, env, op,
            source_closures.eta_motor_tone)
        legacy = True
    elif flags["tone_policy"] == "order_synchronous":
        raw_tones, diag = _order_tone_sources(
            geom, volute, op.fan, source_closures, env, op, blade_state,
            imbalance, assembly, source_closures.eta_motor_tone)
        legacy = False
    else:
        raise ValueError(f"unknown tone_policy {flags['tone_policy']}")
    if not raw_tones:
        return [], dict(tone_table=[], **diag)
    f_tone = np.array([t["f_Hz"] for t in raw_tones], float)
    tr = build_transfer_fn(f_tone)
    tones = []
    table = []
    H_all = tr.H_out + tr.H_in + tr.H_case
    ReZ = np.maximum(tr.Z_cav.real, 1e-12)
    f_force = [t["f_Hz"] for t in raw_tones if t["kind"] == "imbalance_force"]
    H_force_vals = None
    if f_force and force_transfer_fn is not None:
        H_force_vals = np.asarray(force_transfer_fn(np.array(f_force, float)), complex)
    fi = 0
    for i, t in enumerate(raw_tones):
        if t["kind"] in ("aero", "aero_order"):
            p = t["q_k"] * H_all[i]
        elif t["kind"] == "motor_comm":
            if legacy:
                p = np.sqrt(1j * 0 + max(t["P_source"] * 2.0 * abs(tr.H_case[i]) ** 2 / ReZ[i], 0.0)) + 0j
            else:
                p = complex(np.sqrt(max(t["P_source"] * abs(tr.H_case[i]) ** 2 / ReZ[i], 0.0)))
        elif t["kind"] == "imbalance_force":
            if H_force_vals is None:
                p = 0j
            else:
                p = H_force_vals[fi] * t["F_N"] * np.exp(1j * t["phase_rad"])
                fi += 1
        else:
            raise ValueError(t["kind"])
        tone = Tone(f_Hz=float(t["f_Hz"]), p_rms=complex(p), label=t["label"],
                    group=t["group"], order_k=int(t["order_k"]))
        tones.append(tone)
        table.append(dict(f_Hz=float(t["f_Hz"]), order_k=int(t["order_k"]),
                          p_rms_Pa=float(abs(p)),
                          tone_SPL_dB=float(20.0 * np.log10(max(abs(p), 1e-12) / 2e-5)),
                          label=t["label"], group=t["group"]))
    if "wake" in diag:
        ws = diag["wake"]
        diag["wake"] = dict(du_ms=ws.du_ms, w_m=ws.w_m, delta_m=ws.delta_m,
                            pitch_m=ws.pitch_m, Uc_ms=ws.Uc_ms, x_m=ws.x_m)
    diag["tone_table"] = table
    return tones, diag


def build_csd_diag(geom, op, src_bb, tr, flags, env):
    """Return PatchCSD diagnostic or None for the TE distributed source."""
    if flags["csd_policy"] != "corcos_te_patches":
        return None
    Zreal = np.maximum(tr.Z_cav.real, 1e-12)
    H_all = tr.H_out + tr.H_in + tr.H_case
    H_w = H_all / np.sqrt(Zreal)
    Uc = max(0.8 * op.fan.w2, 1e-3)
    res = distributed_source_psd(
        tr.f_Hz, src_bb["trailing_edge"], H_w,
        length_m=geom.chord_m, span_m=geom.b2_m, Uc_ms=Uc,
        nx=8, nz=4, ax=0.10, az=0.70,
        c=env["c"], theta_deg=float(LAB["theta_deg"]),
    )
    return res


def assemble_broadband_psd(f_calc, src_bb, tr, flags, geom=None, op=None, env=None):
    f = np.asarray(f_calc, float)
    policy = flags["transfer_policy"]
    if policy == "legacy_diffuse_1200":
        P = np.zeros_like(f)
        P += src_bb["core"] * tr.power_transfer_core()
        P += src_bb["motor"] * tr.power_transfer_case()
        for k in ("trailing_edge", "leading_edge", "vortex"):
            P += src_bb[k] * (tr.power_transfer_out() + tr.power_transfer_in())
        return np.maximum(P, 0.0), dict(path_policy="legacy_power_sum")
    if policy == "modal_hybrid_v51":
        Zreal = np.maximum(tr.Z_cav.real, 1e-12)
        H_all = tr.H_out + tr.H_in + tr.H_case
        pt_all = np.abs(H_all) ** 2 / Zreal
        pt_case = np.abs(tr.H_case) ** 2 / Zreal
        pt_core = np.abs(tr.H_core) ** 2 / Zreal
        P = np.zeros_like(f)
        csd = build_csd_diag(geom, op, src_bb, tr, flags, env)
        if csd is not None:
            P += csd.S_pp
        else:
            P += src_bb["trailing_edge"] * pt_all
        P += src_bb["leading_edge"] * pt_all
        P += src_bb["vortex"] * pt_all
        P += src_bb["core"] * pt_core
        P += src_bb["motor"] * pt_case
        diag = dict(path_policy="coherent_paths_v51",
                    patched_te=bool(csd is not None),
                    csd_patches=(csd.n_patches if csd is not None else 0),
                    csd_Uc_ms=(csd.Uc_ms if csd is not None else np.nan),
                    csd_ax=(csd.ax if csd is not None else np.nan),
                    csd_az=(csd.az if csd is not None else np.nan),
                    te_scalar_power=float(integral(f, src_bb["trailing_edge"])))
        return np.maximum(P, 0.0), diag
    raise ValueError(f"unknown transfer_policy {policy}")
