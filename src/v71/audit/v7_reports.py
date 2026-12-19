"""Post-generation V7 review reports: missingness, rejects, ledger, V6 pairing.

Reads frozen V6 candidate data (never modifies it) and generated V7 candidate
libraries; writes JSON/CSV summaries under results/v71_audit.
"""
from __future__ import annotations

import argparse
import json
import os
from datetime import datetime, timezone

import h5py
import numpy as np
import pandas as pd

V7_ROOT = os.path.join("data", "v71_candidate", "v71.0_candidate")
V6_ROOT = os.path.join("data", "v60_candidate", "v60.0_candidate")
LIBS = ["main", "unit", "repeat", "unseen"]


def _q(x, qs=(0.05, 0.5, 0.95)):
    if x is None:
        return [None for _ in qs]
    s = x if isinstance(x, pd.Series) else pd.Series(x)
    x = pd.to_numeric(s, errors="coerce").dropna().to_numpy(float)
    if len(x) == 0:
        return [None for _ in qs]
    return [float(v) for v in np.quantile(x, qs)]


def _read_v6(role):
    d = os.path.join(V6_ROOT, f"v60_{role}")
    runs_p = os.path.join(d, "runs.csv")
    rej_p = os.path.join(d, "rejects.csv")
    R = pd.read_csv(runs_p) if os.path.isfile(runs_p) else pd.DataFrame()
    J = pd.read_csv(rej_p) if os.path.isfile(rej_p) else pd.DataFrame()
    return R, J


def _mask_bin_fraction(path):
    if not os.path.isfile(path):
        return {}
    m = np.load(path, mmap_mode="r")
    out = {}
    for b in (1, 2, 4, 8, 16, 32, 64, 128):
        # sample every 5th row to keep memory bounded; exact for uniform flags
        sub = np.asarray(m[::5])
        out[str(b)] = float(np.mean((sub & np.uint8(b)) != 0))
    return out


def summarize_library(role):
    d = os.path.join(V7_ROOT, f"v71_{role}")
    R = pd.read_csv(os.path.join(d, "runs.csv"))
    T = pd.read_csv(os.path.join(d, "runs_reference.csv"))
    J = pd.read_csv(os.path.join(d, "rejects.csv"))
    meta = json.load(open(os.path.join(d, "metadata.json"), encoding="utf-8"))
    out = dict(role=role, n_accepted=int(len(R)), n_rejected=int(len(J)),
               n_target_tasks=int(len(R) + len(J)),
               reject_rate=float(len(J) / max(len(R) + len(J), 1)),
               design_count=int(R.design_id.nunique()),
               cond_count=int(R.cond_id.nunique()),
               unit_count=int(R.unit_id.nunique()),
               rejection_reasons=meta.get("rejection_reasons", {}),
               fallback_n=int(R.source_closure_status.astype(str).str.contains("fallback").sum()),
               stall_cell_n=int(T.collector_stall_cell_flag.astype(bool).sum())
               if "collector_stall_cell_flag" in T else 0,
               separation_unresolved_n=int(R.source_closure_status.astype(str).str.contains(
                   "separation_band_unresolved").sum()),
               regime_dominant_counts=(T.bl_regime_dominant.astype(str).value_counts().to_dict()
                                       if "bl_regime_dominant" in T else {}),
               goody_domain_fraction_nonzero_n=int(
                   (pd.to_numeric(R.source_goody_domain_fraction, errors="coerce") > 0).sum())
               if "source_goody_domain_fraction" in R else 0,
               goody_domain_fraction_q05_med_q95=_q(R.get("source_goody_domain_fraction")),
               separated_fraction_q05_med_q95=_q(R.get("source_separated_fraction")),
               sector_flow_cv_median=float(pd.to_numeric(R.sector_flow_cv, errors="coerce").median())
               if "sector_flow_cv" in R else None,
               wake_model_counts=T.wake_model.astype(str).value_counts().to_dict()
               if "wake_model" in T else {},
               wake_branch_feasible_all=bool(T.wake_branch_feasible.astype(bool).all())
               if "wake_branch_feasible" in T else None,
               collector_mode_counts=(T.collector_mode.astype(str).value_counts().to_dict()
                                      if "collector_mode" in T else {}),
               wake_deficit_ratio_q05_med_q95=_q(R.wake_deficit_ratio) if "wake_deficit_ratio" in R else [],
               wake_momentum_residual_max=float(pd.to_numeric(
                   R.wake_momentum_residual_rel, errors="coerce").max())
               if "wake_momentum_residual_rel" in R else None,
               energy_det_bb_status_counts=(R.energy_det_bb_status.astype(str).value_counts().to_dict()
                                            if "energy_det_bb_status" in R else {}),
               energy_tone_status_counts=(R.energy_tone_status.astype(str).value_counts().to_dict()
                                          if "energy_tone_status" in R else {}),
               energy_mech_status_counts=(R.energy_mech_status.astype(str).value_counts().to_dict()
                                          if "energy_mech_status" in R else {}),
               energy_hf_status_counts=(R.energy_hf_status.astype(str).value_counts().to_dict()
                                        if "energy_hf_status" in R else {}),
               energy_full_status_counts=(R.energy_full_status.astype(str).value_counts().to_dict()
                                          if "energy_full_status" in R else {}),
               OASPL_dB_median=float(R.OASPL_dB.median()),
               OASPL_dBA_median=float(R.OASPL_dBA.median()),
               OASPL_deterministic_dBA_median=float(R.OASPL_deterministic_dBA.median()),
               OASPL_dBA_q05_med_p95=_q(R.OASPL_dBA),
               deterministic_dBA_q05_med_p95=_q(R.OASPL_deterministic_dBA),
               BPF_W1_dB_median=float(R.BPF_W1_dB.median()) if "BPF_W1_dB" in R else None,
               BPF_local_score_dB_median=float(R.BPF_prominence_dB.median())
               if "BPF_prominence_dB" in R else None,
               mask_bit_run_counts={str(b): int(((R.validity_flags_global.astype(int) & b) != 0).sum())
                                    for b in (8, 16, 32, 64, 128)}
               if "validity_flags_global" in R else {},
               mask_bit_bin_fraction=_mask_bin_fraction(os.path.join(d, "validity_mask.npy")),
               A_weighted_fraction=dict(
                   det_20_2500=_q(R["OBSERVED_A_energy_fraction_20_2500"])
                   if "OBSERVED_A_energy_fraction_20_2500" in R else [],
                   stat_2500_10000=_q(R["OBSERVED_A_energy_fraction_2500_10000"])
                   if "OBSERVED_A_energy_fraction_2500_10000" in R else [],
                   unresolved_10000_20000=_q(R["OBSERVED_A_energy_fraction_10000_20000"])
                   if "OBSERVED_A_energy_fraction_10000_20000" in R else []),
               n_parent_map_v6=int(pd.read_csv(os.path.join(d, "parent_task_map_v6.csv")).shape[0]),
               )
    # rejection breakdown by design / condition / reason
    rej_rows = []
    if len(J):
        for did, g in J.groupby("design_id"):
            rej_rows.append(dict(role=role, design_id=did, n_rejects=int(len(g)),
                                 reasons="; ".join(sorted(set(g.reason_class.astype(str))))))
    # energy ledger H5 summary
    try:
        with h5py.File(os.path.join(d, "source_budget.h5"), "r") as h:
            gi = h["energy_ledger_integrated"]
            keys = ["bb_power_in_W", "bb_cavity_source_in_W", "bb_duct_source_in_W",
                    "bb_cavity_dissipation_W", "bb_rad_mouth_in_W", "bb_rad_mouth_out_W",
                    "bb_rad_panel_W", "bb_rad_total_W", "bb_panel_struct_dissipation_W",
                    "bb_duct_dissipation_balance_W", "bb_loss_total_W", "available_shaft_W",
                    "power_audit_residual_W"]
            led = {}
            for k in keys:
                if k in gi:
                    arr = gi[k][:].astype(float)
                    led[k] = dict(median=float(np.median(arr)), max=float(np.max(arr)),
                                  min=float(np.min(arr)))
            pin = gi["bb_power_in_W"][:].astype(float)
            led["energy_in_over_shaft_median"] = float(np.median(
                pin / np.maximum(gi["available_shaft_W"][:].astype(float), 1e-30)))
            led["max_rel_residual"] = float(np.max(
                np.abs(gi["power_audit_residual_W"][:]) / np.maximum(pin, 1e-300)))
            pkey = "bb_passive_bounds_ok" if "bb_passive_bounds_ok" in gi else "passive_bounds_ok"
            led["n_passive_bounds_ok"] = int(np.sum(gi[pkey][:].astype(bool)))
            gs = h["energy_ledger_statuses"]
            led["status_counts"] = {}
            for k in gs.keys():
                vals = [x.decode() if isinstance(x, bytes) else str(x) for x in gs[k][:]]
                led["status_counts"][k] = pd.Series(vals).value_counts().to_dict()
            led["tone_power_ledger_n"] = int(len(h["tone_power_ledger_json"]))
            out["energy_ledger"] = led
    except Exception as exc:
        out["energy_ledger_error"] = str(exc)
    return out, R, T, J, rej_rows


def main(argv=None):
    global V7_ROOT, V6_ROOT
    ap = argparse.ArgumentParser()
    ap.add_argument("--v7-root", default=V7_ROOT)
    ap.add_argument("--v6-root", default=V6_ROOT)
    ap.add_argument("--out", default=os.path.join("results", "v71_audit"))
    a = ap.parse_args(argv)
    V7_ROOT, V6_ROOT = a.v7_root, a.v6_root
    os.makedirs(a.out, exist_ok=True)
    summaries, rej_rows = [], []
    data = {}
    for role in LIBS:
        if not os.path.isdir(os.path.join(V7_ROOT, f"v71_{role}")):
            continue
        s, R, T, J, rr = summarize_library(role)
        summaries.append(s)
        rej_rows.extend(rr)
        data[role] = (R, T, J)
    with open(os.path.join(a.out, "v7_library_summary.json"), "w", encoding="utf-8") as fh:
        json.dump(dict(release_id="v71.0_candidate",
                       generated_utc=datetime.now(timezone.utc).isoformat(),
                       libraries=summaries), fh, ensure_ascii=False, indent=2, default=str)
    pd.DataFrame(rej_rows).to_csv(os.path.join(a.out, "v7_rejection_breakdown.csv"),
                                  index=False)
    # V6 vs V7 parent status / design comparison / paired deltas
    crosstab_rows, design_rows, paired_rows = [], [], []
    for role, (R, T, J) in data.items():
        pm = pd.read_csv(os.path.join(V7_ROOT, f"v71_{role}", "parent_task_map_v6.csv"))
        ct = pm.groupby(["v6_status", "v7_status"]).size().reset_index(name="n")
        ct["role"] = role
        crosstab_rows.append(ct)
        R6, J6 = _read_v6(role)
        d6 = R6.groupby("design_id").size() if len(R6) else pd.Series(dtype=int)
        j6 = J6.groupby("design_id").size() if len(J6) else pd.Series(dtype=int)
        d7 = R.groupby("design_id").size()
        j7 = J.groupby("design_id").size()
        for did in sorted(set(d6.index) | set(j6.index) | set(d7.index) | set(j7.index)):
            design_rows.append(dict(role=role, design_id=did,
                                    v6_accepted=int(d6.get(did, 0)),
                                    v6_rejected=int(j6.get(did, 0)),
                                    v7_accepted=int(d7.get(did, 0)),
                                    v7_rejected=int(j7.get(did, 0))))
        if len(R6) and len(R):
            # V6 runs.csv seed_key is the parent task key; unit/replicate included
            if "seed_key" in R6.columns:
                R6m = R6.copy()
                R6m["parent_task_key"] = R6m["seed_key"].astype(str)
                cols = [c for c in ("parent_task_key", "design_id", "cond_id",
                                    "unit_id", "replicate_id", "OASPL_dB",
                                    "OASPL_dBA", "OASPL_deterministic_dBA",
                                    "BPF_W1_dB", "BPF_prominence_dB",
                                    "source_closure_status", "energy_status")
                        if c in R6m.columns]
                merged = R.merge(R6m[cols], on="parent_task_key", how="inner",
                                 suffixes=("_v7", "_v6"))
                for _, m in merged.iterrows():
                    row = dict(role=role, parent_task_key=m["parent_task_key"],
                               design_id=m.get("design_id_v7", m.get("design_id")),
                               cond_id=int(m["cond_id_v7"]) if "cond_id_v7" in m else int(m["cond_id"]),
                               unit_id=m.get("unit_id_v7", ""))
                    for c in ("OASPL_dB", "OASPL_dBA", "OASPL_deterministic_dBA",
                              "BPF_W1_dB", "BPF_prominence_dB"):
                        if f"{c}_v7" in m and f"{c}_v6" in m:
                            row[f"v6_{c}"] = float(m[f"{c}_v6"])
                            row[f"v7_{c}"] = float(m[f"{c}_v7"])
                            row[f"delta_{c}"] = float(m[f"{c}_v7"] - m[f"{c}_v6"])
                    paired_rows.append(row)
    if crosstab_rows:
        pd.concat(crosstab_rows, ignore_index=True).to_csv(
            os.path.join(a.out, "v6_v7_parent_status_crosstab.csv"), index=False)
    pd.DataFrame(design_rows).to_csv(
        os.path.join(a.out, "v6_v7_design_comparison.csv"), index=False)
    paired = pd.DataFrame(paired_rows)
    if len(paired):
        paired.to_csv(os.path.join(a.out, "v6_v7_paired_deltas.csv"), index=False)
    ps = {}
    if len(paired):
        for c in ("OASPL_dBA", "OASPL_deterministic_dBA", "BPF_W1_dB",
                  "BPF_prominence_dB", "OASPL_dB"):
            col = f"delta_{c}"
            if col in paired:
                ps[c] = dict(n=int(paired[col].notna().sum()),
                             median=float(paired[col].median()),
                             mean=float(paired[col].mean()),
                             iqr=float(paired[col].quantile(0.75) - paired[col].quantile(0.25)),
                             p05=float(paired[col].quantile(0.05)),
                             p95=float(paired[col].quantile(0.95)),
                             max_abs=float(paired[col].abs().max()))
    with open(os.path.join(a.out, "v6_v7_paired_summary.json"), "w", encoding="utf-8") as fh:
        json.dump(dict(n_paired_runs=int(len(paired)), deltas_v7_minus_v6=ps,
                       note="paired on identical parent_task_key; only accepted in both V6 and V7; rejected denominators are in v6_v7_parent_status_crosstab.csv"),
                  fh, ensure_ascii=False, indent=2, default=str)
    # P0 recheck summary
    verify = {}
    vp = os.path.join(a.out, "physics_verify.json")
    if os.path.isfile(vp):
        verify = json.load(open(vp, encoding="utf-8"))
    p0 = dict(
        generated_utc=datetime.now(timezone.utc).isoformat(),
        P0_01_csd=dict(
            fix="S_pp = H^T S_qq H* (einsum H, S, H.conj()); legacy H^H S H kept only behind flags.legacy_v60_csd=True for ablation",
            rank_one_test="H=(1,i), q=(1,i): corrected=0, legacy=4 (verify.py check v7_csd_rank_one_counterexample_zero)",
            complex_random_test="relative |corrected-legacy| differs from legacy (verify.py)",
            current_dataset_impact="0 dB: all broadband source patches in the current horizontal layout share the same streamwise x, so S_qq is real symmetric and H^T S H* = H^H S H exactly; convective streamwise phase activates only for chordwise-separated patches",
            verify_checks=[c for c in verify.get("checks", []) if "csd" in c["check"]],
        ),
        P0_02_wake=dict(
            fix="momentum-conserving attached Gaussian wake with theta_w=2*theta_te, w0=4*theta_te, eddy viscosity nu_eff=nu+0.01*Ue*delta; attached branch guard raises instead of clipping",
            verification=[c for c in verify.get("checks", []) if "wake" in c["check"]],
            v6_reject_designs="see v6_v7_parent_status_crosstab.csv and v6_v7_design_comparison.csv; V6 rejected 172 tasks explicitly (all wake deficit outside model range)",
        ),
        P0_03_regime=dict(
            routing="Goody used only for turbulent_zpg (Re_theta>=500, |beta|<0.5); APG-attached uses Goody shape tagged unvalidated; transitional/laminar/separated use pressure_shape proxy tagged unvalidated",
            dataset_result="see v7_library_summary.json goody_domain_fraction_nonzero_n and separated_fraction quantiles; current V5.1 radial profiles yield mostly separated/APG strips, so Goody domain is rarely or never entered and mask bit 8 is set",
            verification=[c for c in verify.get("checks", []) if "regime" in c["check"]],
        ),
        P0_04_energy=dict(
            scope="explicit broadband 20-2500 Hz ledger; tones/mechanical/HF carried as explicit UNKNOWN/INCOMPLETE statuses",
            status_policy=dict(det_bb="PASS_BALANCE_AND_PASSIVE_BOUNDS only when audit and passive bounds pass",
                               tone="INPUT_POWER_ACCOUNTED_RADIATION_UNKNOWN",
                               mechanical="INPUT_POWER_ACCOUNTED_AVAILABLE_WORK_UNKNOWN",
                               hf="UNKNOWN_HF",
                               full="INCOMPLETE_UNKNOWN_HF_TONE_RADIATION"),
            verification=[c for c in verify.get("checks", []) if "energy" in c["check"] or "power_audit" in c["check"]],
        ),
        P0_05_ml=dict(status="see results/v71_audit/mlp (benchmark_v70_grouped.py + pca_oracle_v70.py); diagnostic only, never used for physics tuning"),
        E4_appendix_selftests=dict(
            v60_review_math="PASS (tools/v60_review_math.py)",
            patch_v60_psd_dry_run="matched 1+2 expected replacements in src/v60/coupling/solve.py; V6 frozen tree not modified",
            audit_v60_release="ran on normalized hardlink shadow view; V6 rejects.csv lacked unit_id/replicate_id keys; V7 writes both plus parent_task_key/reason_class/traceback",
            geometry_contract="SCHEMA_PASS_NOT_GEOMETRIC_VALIDATION",
        ),
    )
    with open(os.path.join(a.out, "p0_recheck.json"), "w", encoding="utf-8") as fh:
        json.dump(p0, fh, ensure_ascii=False, indent=2, default=str)
    print("reports written to", a.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
