"""Paired V6 mechanism ablations, gap/beta sweeps and speed sweep.

Paired tasks use identical nominal design, condition, unit realization,
assembly latent state, seed and observation model; only the named mechanism
flag changes.  V5.1 reference metrics are read (not modified) from data/v51.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
import json
import os
import sys
import time

import numpy as np
import pandas as pd

from .. import MODEL_VERSION, DATA_ORIGIN
from .. import configs as C
from ..configs import CLOSURES, DEFAULT_FLAGS, LAYOUT
from ..kernel import level, PREF, a_weight, herm
from ..coupling.solve import AcousticModel, build_case
from ..unsteady.sources import broadband_source_csd
from ..structure.coupled_panel import panel_geometry
from ..structure.coupled_panel import panel_geometry as _panel_geometry
from ..kernel import panel_modes
from ..dataset.study import StudyConfig, _cfg_dict, _build_designs
from ..dataset.worker import worker_init, worker_task
from ..measurement.metrics import bpf_local_score

VARIANTS = {
    "v7_full": {},
    "v7_legacy_csd": {"legacy_v60_csd": True},
    "v7_legacy_wake": {"legacy_v60_wake": True},
    "v7_incoherent_patches": {"patch_coherence": False},
    "v7_goody_unrouted": {"regime_routing": False},
    "v7_sector_single": {"sector_resolved_sources": False},
    "v7_source_centroid": {"corcos_area_integral": False},
    "v7_path_decoupled_ports": {"multiport_cavity": False},
    "v7_workpoint_meanflow": {"force_meanflow": True},
    "v7_panel_one_way": {"panel_feedback": False, "panel_one_way": True},
    "v7_panel_rigid": {"panel_feedback": False, "panel_one_way": False},
}
PAIR_DESIGNS = ["I13_B1", "I13_B2", "I13_B3", "I05_B2", "I06_B2"]
PAIR_CONDS = [1, 2, 3, 4, 5, 6]  # C1 cold: blower levels 1,2,4,5,7,8


def _extract_result(task, res):
    did = str(task.get("design_id", task.get("design", {}).get("design_id", "")))
    cid = int(task.get("cond_id", task.get("cond", {}).get("cond_id", -1)))
    if res.get("rejected"):
        return dict(rejected=True, variant=task.get("variant", ""), design_id=did,
                    cond_id=cid,
                    reason=str(res.get("rejection", {}).get("reason", ""))[:240])
    row, ref = res["row"], res["ref"]
    tones = res["tones"]
    Z = int(round(float(row.get("BPF_Hz_from_rpm", 38 * row["rpm_meas"] / 60.0)) /
                  max(row["rpm_meas"] / 60.0, 1e-12)))
    # BPF1 order complex amplitude sum from aero rows
    p_bpf = 0j
    for t in tones:
        sc = str(t.get("source_class", ""))
        if sc.startswith("aero") and int(t.get("order_k", -1)) == 38:
            p_bpf += complex(t.get("p_complex_re_Pa", 0.0),
                             t.get("p_complex_im_Pa", 0.0))
    P = res["P_psd_out"].astype(float)
    fgrid = np.asarray(res.get("_f_out", np.arange(20.0, 20000.0 + 1e-9, 4.0)), float)
    det = fgrid <= C.F_DETERMINISTIC_MAX_HZ + 1e-9
    Pdet = np.maximum(P[det], 0.0)
    bb_det_dB = float(level(float(np.sum(Pdet * 4.0))))
    aw = 10.0 ** (a_weight(fgrid[det]) / 10.0)
    bb_det_dBA = float(level(float(np.sum(Pdet * 4.0 * aw))))
    return dict(
        rejected=False, variant=task["variant"], design_id=did,
        cond_id=cid, unit_id=row["unit_id"],
        replicate_id=int(row["replicate_id"]),
        tongue_gap_ratio=float(task["tongue_gap_ratio"]),
        beta2_deg=float(task["beta2_deg"]), b2_mm=float(task["b2_mm"]),
        blower_level=int(task["blower_level"]),
        V_set_command_V=float(task["V_set"]),
        rpm_true=float(ref.get("rpm_true", np.nan)),
        rpm_meas=float(row["rpm_meas"]),
        Q_true_m3h=float(ref.get("Q_true_m3h", np.nan)),
        Q_meas_m3h=float(row["Q_meas_m3h"]),
        dp_fan_static_true_Pa=float(ref.get("dp_fan_static_true_Pa", np.nan)),
        dp_fan_total_true_Pa=float(ref.get("dp_fan_total_true_Pa", np.nan)),
        P_shaft_W=float(ref.get("P_shaft_W", np.nan)),
        collector_mode=str(ref.get("collector_mode", "")),
        collector_nonuniformity_cv=float(ref.get("collector_nonuniformity_cv", np.nan)),
        local_Q_tongue_equivalent_m3s=float(ref.get("local_Q_tongue_equivalent_m3s", np.nan)),
        local_Q_mean_m3s=float(ref.get("local_Q_mean_m3s", np.nan)),
        sector_energy_factor=float(ref.get("sector_energy_factor", np.nan)),
        U_tongue_mean_ms=float(ref.get("U_tongue_mean_ms", np.nan)),
        delta_tongue_mean_m=float(ref.get("delta_tongue_mean_m", np.nan)),
        BL_valid_fraction=float(ref.get("BL_valid_fraction", np.nan)),
        source_total_det_W=float(ref.get("acoustic_source_power_det_W", np.nan)),
        cavity_loss_det_W=float(ref.get("acoustic_cavity_loss_det_W", np.nan)),
        source_tongue_W=float(ref.get("source_tongue_W", np.nan)),
        source_trailing_edge_W=float(ref.get("source_trailing_edge_W", np.nan)),
        source_leading_edge_W=float(ref.get("source_leading_edge_W", np.nan)),
        source_filter_W=float(ref.get("source_filter_W", np.nan)),
        source_evaporator_W=float(ref.get("source_evaporator_W", np.nan)),
        source_heater_W=float(ref.get("source_heater_branch_W", np.nan)),
        source_damper_W=float(ref.get("source_damper_bypass_W", np.nan)),
        mic_tongue_Pa2=float(ref.get("mic_tongue_integral_det_Pa2", np.nan)),
        mic_trailing_edge_Pa2=float(ref.get("mic_trailing_edge_integral_det_Pa2", np.nan)),
        mic_leading_edge_Pa2=float(ref.get("mic_leading_edge_integral_det_Pa2", np.nan)),
        acoustic_energy_ok=bool(ref.get("acoustic_energy_ok", False)),
        solver_residual=float(row.get("solver_residual", np.nan)),
        OASPL_dB=float(row["OASPL_dB"]),
        OASPL_dBA=float(row["OASPL_dBA"]),
        OASPL_deterministic_dB=float(row["OASPL_deterministic_dB"]),
        OASPL_deterministic_dBA=float(row["OASPL_deterministic_dBA"]),
        broadband_det_dB=bb_det_dB,
        broadband_det_dBA=bb_det_dBA,
        BPF_W1_dB=float(row.get("BPF_W1_dB", np.nan)),
        BPF_local_score_dB=float(row.get("BPF_prominence_dB", np.nan)),
        BPF_peak_dB=float(row.get("BPF_peak_dB", np.nan)),
        BPF_background_dB=float(row.get("BPF_background_dB", np.nan)),
        BPF_tone_detected=bool(row.get("BPF_tone_detected", False)),
        BPF_net_tone_SPL_dB=float(row.get("BPF_tone_SPL_dB", np.nan)),
        BPF_complex_mag_Pa=float(abs(p_bpf)),
        BPF_complex_phase_rad=float(np.angle(p_bpf)) if abs(p_bpf) > 0 else np.nan,
        n_tones=int(len(tones)),
        validity_global=int(row.get("validity_flags_global", 0)),
        energy_det_bb_status=str(row.get("energy_det_bb_status", "")),
        energy_tone_status=str(row.get("energy_tone_status", "")),
        energy_hf_status=str(row.get("energy_hf_status", "")),
        energy_full_status=str(row.get("energy_full_status", "")),
        energy_bb_power_in_det_W=float(row.get("energy_bb_power_in_det_W", np.nan)),
        energy_bb_rad_total_W=float(row.get("energy_bb_rad_total_W", np.nan)),
        wake_model=str(row.get("wake_model", "")),
        wake_deficit_ratio=float(row.get("wake_deficit_ratio", np.nan)),
        wake_momentum_residual_rel=float(row.get("wake_momentum_residual_rel", np.nan)),
        source_goody_domain_fraction=float(row.get("source_goody_domain_fraction", np.nan)),
        source_separated_fraction=float(row.get("source_separated_fraction", np.nan)),
        sector_flow_cv=float(row.get("sector_flow_cv", np.nan)),
        csd_convention=str(row.get("csd_convention", "")),
    )


def _run_tasks(tasks, cfg_dict, workers):
    if workers <= 1:
        worker_init(cfg_dict)
        out = []
        for i, t in enumerate(tasks):
            out.append(_extract_result(t, worker_task(t)))
            if (i + 1) % 20 == 0:
                print(f"  ablation tasks {i + 1}/{len(tasks)}", flush=True)
        return out
    out = [None] * len(tasks)
    with ProcessPoolExecutor(max_workers=min(workers, len(tasks)),
                             initializer=worker_init,
                             initargs=(cfg_dict,)) as ex:
        fut = {ex.submit(worker_task, t): i for i, t in enumerate(tasks)}
        done = 0
        for f in as_completed(fut):
            i = fut[f]
            try:
                res = f.result()
            except Exception as exc:
                t = tasks[i]
                res = dict(rejected=True, rejection=dict(
                    reason=f"worker_exception:{type(exc).__name__}:{str(exc)[:160]}"))
            out[i] = _extract_result(tasks[i], res)
            done += 1
            if done % 25 == 0 or done == len(tasks):
                print(f"  ablation tasks {done}/{len(tasks)}", flush=True)
    return out


def _make_pair_tasks(designs, flags_extra: dict, role="ablation"):
    tasks = []
    from ...v51.configs.platform import CONDITIONS
    cond_by_id = {int(c["cond_id"]): c for c in CONDITIONS}
    for d in designs:
        for cid in PAIR_CONDS:
            c = cond_by_id[cid]
            for vname, vflags in VARIANTS.items():
                fl = dict(DEFAULT_FLAGS)
                fl.update(vflags)
                fl.update(flags_extra)
                tasks.append(dict(design=d, cond=dict(c), unit_index=1, replicate=0,
                                  role=role, flags=fl, variant=vname,
                                  tongue_gap_ratio=float(d["tongue_gap_ratio"]),
                                  beta2_deg=float(d["beta2_deg"]),
                                  b2_mm=float(d["b2_mm"]),
                                  blower_level=int(c["blower_level"]),
                                  V_set=float(c["V_set"])))
    return tasks


def _pair_summary(df, all_df=None):
    full = df[df.variant == "v7_full"].set_index(["design_id", "cond_id"])
    rows = []
    metrics = ["OASPL_dBA", "OASPL_deterministic_dBA", "broadband_det_dBA",
               "BPF_W1_dB", "BPF_net_tone_SPL_dB", "BPF_local_score_dB",
               "source_total_det_W", "source_trailing_edge_W",
               "source_leading_edge_W", "source_tongue_W",
               "source_tongue_W", "Q_true_m3h", "rpm_true",
               "dp_fan_static_true_Pa", "BPF_complex_mag_Pa"]
    for v in VARIANTS:
        sub = df[df.variant == v].set_index(["design_id", "cond_id"])
        common = full.index.intersection(sub.index)
        if len(common) == 0:
            continue
        rec = dict(variant=v, n_paired=int(len(common)))
        if all_df is not None and len(all_df):
            rec["n_tasks_including_rejected"] = int((all_df.variant == v).sum())
            rec["n_accepted_total"] = int(((all_df.variant == v) &
                                           (~all_df.rejected.astype(bool))).sum())
            rec["n_rejected_total"] = int(((all_df.variant == v) &
                                           (all_df.rejected.astype(bool))).sum())
        for m in metrics:
            if m in full.columns and m in sub.columns:
                a = full.loc[common, m].astype(float)
                b = sub.loc[common, m].astype(float)
                d = b - a
                if m.startswith("source_") and (a > 0).all():
                    d_rel_db = 10.0 * np.log10(np.maximum(b, 1e-300) / a)
                    rec[f"delta_{m}_dB_median"] = float(d_rel_db.median())
                rec[f"delta_{m}_median"] = float(d.median())
                rec[f"delta_{m}_iqr"] = float(d.quantile(0.75) - d.quantile(0.25))
        # phase difference circular
        pa = full.loc[common, "BPF_complex_phase_rad"].astype(float) if "BPF_complex_phase_rad" in full else pd.Series(dtype=float)
        pb = sub.loc[common, "BPF_complex_phase_rad"].astype(float) if "BPF_complex_phase_rad" in sub else pd.Series(dtype=float)
        if len(pa) and len(pb):
            dph = np.angle(np.exp(1j * (pb.to_numpy() - pa.to_numpy())))
            rec["delta_BPF_complex_phase_rad_median"] = float(np.nanmedian(dph))
            rec["delta_BPF_complex_phase_rad_max_abs"] = float(np.nanmax(np.abs(dph)))
        rows.append(rec)
    return pd.DataFrame(rows)


def _run_speed_sweep(design, cfg_dict, workers, out_dir):
    from ...v51.configs.platform import CONDITIONS
    base = dict(next(c for c in CONDITIONS if int(c["cond_id"]) == 1))
    voltages = np.linspace(4.0, 13.5, 24)
    tasks = []
    for i, V in enumerate(voltages):
        c = dict(base)
        c["cond_id"] = 100 + i
        c["cond_group"] = "SPEED_SWEEP"
        c["blower_level"] = 0
        c["V_set"] = float(V)
        fl = dict(DEFAULT_FLAGS)
        fl["save_control_spectrum"] = False
        tasks.append(dict(design=design, cond=c, unit_index=1, replicate=0,
                          role="speed_sweep", flags=fl, variant="v7_full",
                          tongue_gap_ratio=float(design["tongue_gap_ratio"]),
                          beta2_deg=float(design["beta2_deg"]),
                          b2_mm=float(design["b2_mm"]),
                          blower_level=0, V_set=float(V)))
    res = _run_tasks(tasks, cfg_dict, workers)
    rows = []
    for i, r in enumerate(res):
        if r.get("rejected"):
            rows.append(dict(sweep_index=i, V_set_command_V=float(voltages[i]),
                             rejected=True, reason=r.get("reason", "")))
        else:
            rr = dict(r)
            rr["sweep_index"] = i
            rr["V_set_command_V"] = float(voltages[i])
            rr["rejected"] = False
            rows.append(rr)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(out_dir, "speed_sweep.csv"), index=False)
    return df


def _representative_path_transfer(design, cond, cfg_dict, out_dir):
    """Compute path H and TE CSD coherence phase for representative variants."""
    rows_H, rows_C = [], []
    for vname, vflags in VARIANTS.items():
        flags = dict(DEFAULT_FLAGS)
        flags.update(vflags)
        flags.update({"diagnostic_return_objects": True,
                      "save_control_spectrum": False})
        r = worker_task(dict(design=design, cond=dict(cond), unit_index=1,
                             replicate=0, role="rep", flags=flags))
        if r.get("rejected"):
            continue
        case, op, local = r["case"], r["op"], r["local"]
        model = AcousticModel(case, CLOSURES, flags)
        fb = 38.0 * op.N_rpm / 60.0
        fcheck = np.array([fb, 1000.0, 1800.0, 2300.0])
        sol = model.solve(fcheck)
        H = sol["H"]
        classes = [("cavity_total", slice(0, model.ns_cav)),
                   ("one_duct_total", slice(model.ns_cav, model.ns_cav + 1)),
                   ("outlet_duct_total", slice(model.ns_cav + 1, model.ns))]
        for fi, fv in enumerate(fcheck):
            for cn, sl in classes:
                hv = H[fi, sl]
                rows_H.append(dict(variant=vname, f_Hz=float(fv),
                                   source_group=cn,
                                   rms_abs_H=float(np.sqrt(np.mean(np.abs(hv) ** 2))),
                                   mean_phase_rad=float(np.angle(np.sum(hv))),
                                   max_abs_H=float(np.max(np.abs(hv)))))
        S = broadband_source_csd(np.array([800.0]), case, local, CLOSURES, flags)[0]
        nt = len(case.tongue_areas)
        nte = len(case.te_areas)
        te = np.arange(nt, nt + nte)
        if len(te) >= 2:
            i, j = int(te[0]), int(te[1])
            coh = abs(S[i, j]) / max(np.sqrt(abs(S[i, i].real * S[j, j].real)), 1e-300)
            ph = float(np.angle(S[i, j]))
            rows_C.append(dict(variant=vname, f_Hz=800.0, pair=f"TE{i}-TE{j}",
                               coherence=float(coh), csd_phase_rad=ph,
                               S_ii=float(S[i, i].real), S_jj=float(S[j, j].real)))
        # mode frequencies from this representative case
        if vname == "v7_full":
            panel_mode_Hz = (model.panel_wn / (2.0 * np.pi)).tolist()
            room_modes_Hz = model.room._basis_cached()[1].tolist()
            with open(os.path.join(out_dir, "sweep_mode_reference.json"), "w",
                      encoding="utf-8") as fh:
                json.dump(dict(design_id=design["design_id"],
                               cond_id=int(cond["cond_id"]),
                               panel_modal_frequencies_Hz=panel_mode_Hz,
                               cavity_modal_frequencies_Hz=room_modes_Hz[:40],
                               note="equivalent simply-supported panel and rigid cavity modes"),
                          fh, indent=2)
    pd.DataFrame(rows_H).to_csv(os.path.join(out_dir, "path_transfer_H.csv"), index=False)
    pd.DataFrame(rows_C).to_csv(os.path.join(out_dir, "coherence_csd.csv"), index=False)


def run_paired_ablation(out_dir: str, workers: int = 8, seed: int = 2026):
    os.makedirs(out_dir, exist_ok=True)
    t0 = time.time()
    cfg = StudyConfig(role="ablation", seed=seed, verbose=False)
    cfg_dict = _cfg_dict(cfg)
    designs, _ = _build_designs(cfg)
    by_id = {d["design_id"]: d for d in designs}
    sel = [by_id[x] for x in PAIR_DESIGNS if x in by_id]
    tasks = _make_pair_tasks(sel, {"save_control_spectrum": False})
    print(f"paired ablation: {len(sel)} designs x {len(PAIR_CONDS)} conds x "
          f"{len(VARIANTS)} variants = {len(tasks)} tasks", flush=True)
    res = _run_tasks(tasks, cfg_dict, workers)
    ok = [x for x in res if not x.get("rejected")]
    bad = [x for x in res if x.get("rejected")]
    df = pd.DataFrame(ok)
    # preserve deterministic row order
    df = df.reset_index(drop=True)
    df.to_csv(os.path.join(out_dir, "paired_ablation_runs.csv"), index=False)
    pd.DataFrame(bad).to_csv(os.path.join(out_dir, "paired_ablation_rejects.csv"),
                             index=False)
    all_df = pd.DataFrame(res)
    if len(all_df) and "rejected" in all_df.columns:
        all_df["rejected"] = all_df["rejected"].astype(bool)
    summary = _pair_summary(df, all_df) if len(df) else pd.DataFrame()
    summary.to_csv(os.path.join(out_dir, "paired_summary.csv"), index=False)
    # gap and beta sweep summaries for full V7
    full = df[df.variant == "v7_full"].copy()
    agg_cols = ["OASPL_dBA", "OASPL_deterministic_dBA", "broadband_det_dBA",
                "BPF_W1_dB", "BPF_net_tone_SPL_dB", "source_total_det_W",
                "source_trailing_edge_W", "rpm_true", "Q_true_m3h"]
    sw = []
    if len(full):
        g = full.groupby("tongue_gap_ratio")[agg_cols].mean()
        for k, rr in g.iterrows():
            sw.append(dict(sweep="tongue_gap_ratio", value=float(k),
                           n=int((full.tongue_gap_ratio == k).sum()),
                           **{c: float(rr[c]) for c in agg_cols}))
        b = full.groupby("beta2_deg")[agg_cols].mean()
        for k, rr in b.iterrows():
            sw.append(dict(sweep="beta2_deg", value=float(k),
                           n=int((full.beta2_deg == k).sum()),
                           **{c: float(rr[c]) for c in agg_cols}))
        bl = full.groupby("blower_level")[agg_cols].mean()
        for k, rr in bl.iterrows():
            sw.append(dict(sweep="blower_level", value=float(k),
                           n=int((full.blower_level == k).sum()),
                           **{c: float(rr[c]) for c in agg_cols}))
        # non-monotonic step count for blower OASPL, reported not filtered
        mo = full.groupby("blower_level")["OASPL_dBA"].mean().sort_index().to_numpy()
        n_nonmono = int(np.sum(np.diff(mo) < 0))
    else:
        n_nonmono = 0
    pd.DataFrame(sw).to_csv(os.path.join(out_dir, "paired_sweep_gap_beta.csv"), index=False)
    # frozen V6 reference (accepted + rejected) for the same paired keys
    v6_dir = os.path.join("data", "v60_candidate", "v60.0_candidate", "v60_main")
    if os.path.isdir(v6_dir):
        cols6 = ["design_id", "cond_id", "unit_id", "replicate_id", "run_id",
                 "OASPL_dB", "OASPL_dBA", "OASPL_deterministic_dBA",
                 "BPF_W1_dB", "BPF_prominence_dB", "BPF_tone_SPL_dB",
                 "BPF_tone_detected", "rpm_meas", "Q_meas_m3h",
                 "source_closure_status", "energy_status"]
        v6r_path = os.path.join(v6_dir, "runs.csv")
        parts6 = []
        if os.path.isfile(v6r_path):
            v6r = pd.read_csv(v6r_path)
            c6 = [c for c in cols6 if c in v6r.columns]
            sub = v6r[v6r.design_id.isin(PAIR_DESIGNS) &
                      v6r.cond_id.isin(PAIR_CONDS) &
                      (v6r.replicate_id == 0)]
            s = sub[c6].copy()
            s["v6_status"] = "accepted"
            s["v6_reason"] = ""
            parts6.append(s)
        v6j_path = os.path.join(v6_dir, "rejects.csv")
        if os.path.isfile(v6j_path):
            v6j = pd.read_csv(v6j_path)
            subj = v6j[v6j.design_id.isin(PAIR_DESIGNS) &
                       v6j.cond_id.isin(PAIR_CONDS) &
                       (v6j.replicate == 0)]
            if len(subj):
                sj = pd.DataFrame(dict(
                    design_id=subj.design_id, cond_id=subj.cond_id,
                    unit_id=subj.design_id.astype(str) + "_U" +
                    subj.unit_index.astype(int).astype(str).str.zfill(2),
                    replicate_id=subj.replicate, run_id=np.nan,
                    v6_status="rejected", v6_reason=subj.reason))
                parts6.append(sj)
        if parts6:
            v6ref = pd.concat(parts6, ignore_index=True).rename(
                columns={c: f"v6_{c}" for c in cols6
                         if c not in ("design_id", "cond_id", "unit_id", "replicate_id")})
            v6ref.to_csv(os.path.join(out_dir, "v6_reference.csv"), index=False)
            for v in VARIANTS:
                df.loc[df.variant == v, "v6_parent_status"] = "missing"
    # V51 frozen reference metrics for the same paired keys
    v51_path = os.path.join("data", "v51", "v51_main", "runs.csv")
    if os.path.isfile(v51_path):
        v51 = pd.read_csv(v51_path)
        cols = [c for c in ["design_id", "cond_id", "unit_id", "replicate_id",
                            "OASPL_dB", "OASPL_dBA", "OASPL_resolved_band_dB",
                            "BPF_prominence_dB", "BPF_tone_SPL_dB",
                            "BPF_tone_detected", "rpm_meas", "Q_meas_m3h"]
                if c in v51.columns]
        ref = v51[v51.design_id.isin(PAIR_DESIGNS) & v51.cond_id.isin(PAIR_CONDS)][cols]
        ref = ref.rename(columns={c: f"v51_{c}" for c in cols
                                  if c not in ("design_id", "cond_id", "unit_id", "replicate_id")})
        ref.to_csv(os.path.join(out_dir, "v51_reference.csv"), index=False)
    # representative H and CSD coherence phase (main process worker init)
    worker_init(cfg_dict)
    rep_design = by_id.get("I13_B2", sel[0])
    from ...v51.configs.platform import CONDITIONS
    rep_cond = next(c for c in CONDITIONS if int(c["cond_id"]) == 2)
    _representative_path_transfer(rep_design, rep_cond, cfg_dict, out_dir)
    # speed sweep
    sweep_df = _run_speed_sweep(rep_design, cfg_dict, workers, out_dir)
    ok_sweep = sweep_df[~sweep_df.rejected.astype(bool)] if "rejected" in sweep_df else sweep_df
    sweep_summary = dict(
        design_id=rep_design["design_id"], voltage_min_V=4.0, voltage_max_V=13.5,
        n_grid=24, n_accepted=int(len(ok_sweep)),
        n_rejected=int(len(sweep_df) - len(ok_sweep)),
        rpm_range=[float(ok_sweep.rpm_true.min()), float(ok_sweep.rpm_true.max())]
        if len(ok_sweep) and "rpm_true" in ok_sweep else None,
        bpf_range_Hz=[float((38 * ok_sweep.rpm_true / 60.0).min()),
                      float((38 * ok_sweep.rpm_true / 60.0).max())]
        if len(ok_sweep) and "rpm_true" in ok_sweep else None,
        note=("Closed-loop voltage sweep on representative I13_B2; BPF passes "
              "through cavity/panel modal regions; all points retained, no "
              "monotonicity filtering."),
    )
    with open(os.path.join(out_dir, "speed_sweep_summary.json"), "w", encoding="utf-8") as fh:
        json.dump(sweep_summary, fh, ensure_ascii=False, indent=2, default=str)
    out = dict(
        release_id="v71.0_candidate", model_version=MODEL_VERSION,
        data_origin=DATA_ORIGIN,
        generated_utc=datetime.now(timezone.utc).isoformat(),
        designs=PAIR_DESIGNS, conditions=PAIR_CONDS,
        variants={k: v for k, v in VARIANTS.items()},
        n_tasks=len(tasks), n_accepted=len(ok), n_rejected=len(bad),
        n_tasks_denominator=len(tasks),
        summary_file="paired_summary.csv", runs_file="paired_ablation_runs.csv",
        gap_beta_sweep_file="paired_sweep_gap_beta.csv",
        v6_reference_file=("v6_reference.csv" if os.path.isfile(
            os.path.join(out_dir, "v6_reference.csv")) else None),
        v51_reference_file=("v51_reference.csv" if os.path.isfile(
            os.path.join(out_dir, "v51_reference.csv")) else None),
        path_transfer_file="path_transfer_H.csv",
        coherence_csd_file="coherence_csd.csv",
        speed_sweep_file="speed_sweep.csv",
        speed_sweep_summary=sweep_summary,
        blower_oaspl_nonmonotonic_steps=int(n_nonmono),
        note=("Paired feature ablations are computed on identical nominal "
              "design/condition/unit/seed realizations. v7_full is the reference "
              "for mechanism deltas; frozen V6 and V5.1 metrics are joined "
              "separately by the same pairing keys. Source/path/workpoint/panel/"
              "regime/wake/coherence ablations are single-mechanism simplifications "
              "relative to full V7, not a full V5.1 hybrid solver. Rejected tasks "
              "are retained in paired_ablation_rejects.csv and in per-variant "
              "denominators. Fixed-RPM/fixed-local-flow controlled re-solves remain "
              "explicitly outside this candidate run and are not claimed."),
        limitations=[
            "Ablations are synthetic numerical self-consistency diagnostics, not hardware validation.",
            "Fixed-RPM re-solve Q and fixed-local-flow controlled modes are not separately solved here; gap/beta/gap-speed sweeps use the full closed-loop V7 under identical voltage conditions.",
            "Legacy CSD ablation has zero impact on the current broadband CSD because all z-stacked patches give a real symmetric S_qq; the P0-01 rank-one/complex-CSD test is in verify.py.",
            "Speed sweep retains non-monotonic points; no monotonic screening is applied.",
        ],
        elapsed_s=round(time.time() - t0, 1),
    )
    with open(os.path.join(out_dir, "paired_ablation_summary.json"), "w",
              encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=2, default=str)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description="V7.1 paired ablation and sweeps")
    ap.add_argument("--out-dir", default=os.path.join("results", "v71_audit", "paired_ablation"))
    ap.add_argument("--workers", type=int, default=8)
    a = ap.parse_args(argv)
    out = run_paired_ablation(a.out_dir, a.workers)
    print(json.dumps({k: out[k] for k in
                      ("n_tasks", "n_accepted", "n_rejected", "blower_oaspl_nonmonotonic_steps",
                       "elapsed_s")}, indent=2))
    print("note: rejected paired runs are saved in paired_ablation_rejects.csv; "
          "wake-deficit domain guard is documented, not silently clipped.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
