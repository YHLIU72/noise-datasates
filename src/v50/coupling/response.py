"""Assemble coherent tonal and incoherent broadband contributions."""
from __future__ import annotations

import numpy as np

from ..aero.system import OperatingPoint
from ..acoustics.network import AcousticTransfer
from ..configs.platform import MotorParams, SourceClosures, RHO0
from ..geometry.assembly import FlowPath
from ..geometry.impeller import BladeGeometry
from ..geometry.volute import VoluteGeometry
from ..unsteady.wake import wake_state, wake_harmonics, tongue_source
from ..unsteady.broadband import (
    trailing_edge_power, leading_edge_power, vortex_shedding_power,
    core_noise_power, motor_noise_power,
)
from .sources import Tone


def build_tones_and_broadband(f_calc, f_tone, geom: BladeGeometry,
                              volute: VoluteGeometry, flow: FlowPath,
                              op: OperatingPoint,
                              tr_broadband: AcousticTransfer,
                              tr_tone: AcousticTransfer,
                              motor: MotorParams, closures: SourceClosures,
                              rho: float = RHO0) -> tuple[np.ndarray, list[Tone], dict]:
    """Return (broadband PSD Pa^2/Hz, tone list, diagnostics).

    ``f_tone`` must contain the six BPF harmonics followed by the motor
    commutation frequency, in that order.
    """
    f_calc = np.asarray(f_calc, float)
    aero = op.fan
    # --- blade-wake / tongue tones
    ws = wake_state(geom, aero, volute.gap_m + 5e-3, rho=rho)
    j = np.arange(1, 7)
    u_j = wake_harmonics(j, ws, geom, aero)
    f_bpf = j * geom.Z * aero.N_rpm / 60.0
    U2_ref = 30.65
    speed_ratio = max(aero.U2 / U2_ref, 1e-3)
    # Fan-law acoustic-efficiency scaling: W_ac/P_shaft proportional to U2^2,
    # i.e. W_ac proportional to U2^5 for a fixed geometry.  This is a physical
    # scaling closure, not a per-design dB correction.
    C_t_eff = closures.C_tongue * speed_ratio ** 2
    src = tongue_source(geom, volute, aero, u_j, f_bpf, rho=rho,
                        C_tongue=C_t_eff)
    tones = []
    for idx, (fj, qj) in enumerate(zip(f_bpf, src["q_j"])):
        if fj < 20.0 or fj > 20000.0:
            continue
        p = qj * (tr_tone.H_out[idx] + tr_tone.H_in[idx] + tr_tone.H_case[idx])
        tones.append(Tone(float(fj), complex(p), f"BPF{idx + 1}", "aero_tone"))
    # --- motor commutation tone (low-fidelity structural/airborne equivalent)
    f_comm = aero.N_rpm / 60.0 * 10.0
    if 20.0 <= f_comm <= 20000.0:
        idx = len(f_bpf)  # f_tone[-1] is f_comm
        p_case = np.sqrt(max(closures.eta_motor_tone * op.P_elec_W *
                             2.0 * abs(tr_tone.H_case[idx]) ** 2 /
                             max(tr_tone.Z_cav[idx].real, 1e-12), 0.0))
        tones.append(Tone(float(f_comm), complex(p_case), "MOTOR_COMM", "motor_tone"))

    # --- broadband mechanisms: physical shapes, one energy partition
    raw = {
        "trailing_edge": trailing_edge_power(f_calc, geom, aero, C_TE=closures.C_TE),
        "leading_edge": leading_edge_power(f_calc, geom, aero, C_LE=closures.C_LE),
        "vortex": vortex_shedding_power(f_calc, geom, volute, aero, C_VS=closures.C_VS),
        "core": core_noise_power(f_calc, flow, op.Q_m3s, op.dp_system_Pa,
                                 C_core=closures.C_core),
        "motor": motor_noise_power(f_calc, op, C_motor=closures.C_motor),
    }
    fractions = {"trailing_edge": 0.62, "leading_edge": 0.05, "vortex": 0.13,
                 "core": 0.15, "motor": 0.05}
    eta_bb_eff = closures.eta_bb * speed_ratio ** 2
    total_target = max(eta_bb_eff * op.P_shaft_W, 1e-12)
    src_bb = {}
    for key, psd in raw.items():
        integral = float(np.trapezoid(np.maximum(psd, 0.0), f_calc)) if len(f_calc) > 1 else 0.0
        src_bb[key] = psd * (fractions[key] * total_target) / integral if integral > 1e-30 else np.zeros_like(f_calc)
    P_psd = np.zeros_like(f_calc, dtype=float)
    for key, psd in src_bb.items():
        if key == "core":
            P_psd += psd * tr_broadband.power_transfer_core()
        elif key == "motor":
            P_psd += psd * tr_broadband.power_transfer_case()
        else:
            P_psd += psd * (tr_broadband.power_transfer_out() + tr_broadband.power_transfer_in())
    diag = dict(
        wake=dict(du_ms=ws.du_ms, w_m=ws.w_m, delta_m=ws.delta_m,
                  pitch_m=ws.pitch_m, Uc_ms=ws.Uc_ms, x_m=ws.x_m),
        speed_ratio=float(speed_ratio), eta_bb_eff=float(eta_bb_eff),
        C_tongue_eff=float(C_t_eff),
        source_power_bb={k: float(np.trapezoid(v, f_calc)) for k, v in src_bb.items()},
        source_psd_bb=src_bb,
        broadband_psd=P_psd,
        tone_source_q={f"BPF{i + 1}": complex(q) for i, q in enumerate(src["q_j"])},
        wake_harmonics={f"BPF{i + 1}": complex(u) for i, u in enumerate(u_j)},
    )
    return np.maximum(P_psd, 0.0), tones, diag
