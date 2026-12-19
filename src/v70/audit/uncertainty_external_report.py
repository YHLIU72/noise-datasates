"""Generate P2-03 uncertainty/measurement and external-validation reports."""
from __future__ import annotations

import argparse
import json
import os
from datetime import datetime, timezone

import numpy as np
import pandas as pd

LIBS = ["main", "unit", "repeat", "unseen"]


def _q(x, qs=(0.05, 0.5, 0.95)):
    x = pd.to_numeric(pd.Series(x), errors="coerce").dropna().to_numpy(float)
    return [float(v) for v in np.quantile(x, qs)] if len(x) else [None] * len(qs)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=os.path.join("data", "v70_candidate", "v70.0_candidate"))
    ap.add_argument("--out-dir", default=os.path.join("results", "v70_audit"))
    ap.add_argument("--v6-independent-audit",
                    default=os.path.join("results", "independent_v60_raw_audit",
                                         "independent_audit.json"))
    a = ap.parse_args(argv)
    os.makedirs(a.out_dir, exist_ok=True)
    R = {}
    T = {}
    for role in LIBS:
        d = os.path.join(a.root, f"v70_{role}")
        if os.path.isdir(d):
            R[role] = pd.read_csv(os.path.join(d, "runs.csv"))
            T[role] = pd.read_csv(os.path.join(d, "runs_reference.csv"))
    summary = dict(generated_utc=datetime.now(timezone.utc).isoformat(),
                   uncertainty_layers={}, assembly_overlaps={},
                   measurement_layers=None, external_validation={})
    # unit-level / replicate-level repeatability
    if "repeat" in R:
        rr = R["repeat"]
        g = rr.groupby(["design_id", "cond_id"]).agg(
            n=("OASPL_dBA", "size"), sd=("OASPL_dBA", "std"),
            w1sd=("BPF_W1_dB", "std"))
        g = g[g.n >= 2]
        summary["uncertainty_layers"]["repeat_within_cell_OASPL_dBA_sd"] = dict(
            n_cells=int(len(g)), median=float(g.sd.median()),
            p05=float(g.sd.quantile(0.05)), p95=float(g.sd.quantile(0.95)),
            max=float(g.sd.max()))
    if "unit" in R:
        ru = R["unit"]
        g = ru.groupby(["design_id", "cond_id"]).agg(
            n=("OASPL_dBA", "size"), sd=("OASPL_dBA", "std"))
        g = g[g.n >= 2]
        summary["uncertainty_layers"]["unit_conditional_OASPL_dBA_sd"] = dict(
            n_cells=int(len(g)), median=float(g.sd.median()),
            p05=float(g.sd.quantile(0.05)), p95=float(g.sd.quantile(0.95)),
            max=float(g.sd.max()))
    # assembly hash reuse across libraries (not model error; provenance warning)
    sets = {role: set(df.assembly_hash.astype(str)) for role, df in R.items()}
    for i, arole in enumerate(LIBS):
        for brole in LIBS[i + 1:]:
            if arole in sets and brole in sets:
                summary["assembly_overlaps"][f"{arole}_{brole}"] = len(
                    sets[arole] & sets[brole])
    # physical operating envelope (dimensionless) for external trend comparison only
    env = {}
    for role, t in T.items():
        for col in ("phi", "psi", "rpm_true", "Q_true_m3h", "P_shaft_W"):
            if col in t:
                env[f"{role}_{col}"] = _q(t[col])
        env[f"{role}_n"] = int(len(t))
    summary["operating_envelope_for_external_trend_comparison_only"] = env
    mlp = os.path.join(a.out_dir, "measurement_layers.json")
    if os.path.isfile(mlp):
        summary["measurement_layers"] = json.load(open(mlp, encoding="utf-8"))
    v6aud = {}
    if os.path.isfile(a.v6_independent_audit):
        try:
            v6aud = json.load(open(a.v6_independent_audit, encoding="utf-8"))
        except Exception:
            v6aud = {}
    summary["independent_v6_audit"] = {
        "path": a.v6_independent_audit,
        "available": bool(v6aud),
        "note": "Appendix C independent raw V6 audit on normalized hardlink view; see results/independent_v60_raw_audit",
        "assembly_overlaps": v6aud.get("assembly_overlaps"),
        "A_weighted_energy_fractions": v6aud.get("A_weighted_energy_fractions"),
    }
    summary["external_validation"] = dict(
        status="not_externally_validated",
        own_experimental_anchor=False,
        cfd_fea_anchor=False,
        allowed_claim=("candidate synthetic reduced-order forward model; qualitative "
                       "dimensionless trend comparison with open literature only"),
        forbidden_claim=("validated absolute SPL, validated per-spectrum accuracy, "
                         "or use as measured/CFD/FEA labels"),
        literature_refs=[
            "R1-R4: published fan/HVAC noise mechanisms and scaling (see review references; not pointwise aligned)",
            "R3: Corcos (1964) wall-pressure spatial coherence (attached TBL; not full separation/rotation)",
            "R5-R7: public fan/HVAC experimental/numerical studies for qualitative phi/psi/BPF trends only",
            "R8-R9: non-equilibrium/APG wall-pressure models (motivate regime routing; not calibrated here)",
        ],
        note=("No matched geometry/measurement reference is available. Operating envelopes are "
              "reported only for dimensionless trend comparison; no literature digitization or "
              "pointwise fit is claimed. Literature-informed priors are not independent validation."),
    )
    with open(os.path.join(a.out_dir, "uncertainty_external_report.json"), "w",
              encoding="utf-8") as fh:
        json.dump(summary, fh, ensure_ascii=False, indent=2, default=str)
    # human-readable markdown
    ul = summary["uncertainty_layers"]
    lines = [
        "# V7.0 P2-03 uncertainty, measurement layers and external validation",
        "",
        "**External validation status: `not_externally_validated`.** This dataset is candidate synthetic data "
        "from an uncalibrated reduced-order forward model. No own experimental, CFD or FEA anchor exists.",
        "",
        "## Uncertainty layers (kept separate, not white-noise inflation)",
        "",
        "- **Unit-level (manufacturing) layer:** frozen per physical unit/assembly across all conditions; "
        "priors are the reused V5.1 hierarchical registry; no per-condition refresh.",
        "- **Session/replicate layer:** ambient temperature, installation, microphone gain/position, flow/DP "
        "bias and slow RPM fluctuation are session/replicate indexed; virtual record uses independent "
        "rpm/phase/broadband random substreams (regression tested in verify.py).",
        "- **Model-form layer:** explicit in `uncertainty.csv` (`V70-M-*`), including layout hypothesis, "
        "collector, wake momentum closure, BL regime routing, sector loads, patch coherence, cavity/panel, "
        "HF statistical extension, tone power and unavailable external anchor. These are scenarios/UNKNOWN, "
        "not independent Gaussian uncertainties.",
        "",
        f"- Repeat within-cell OASPL dBA SD: {json.dumps(ul.get('repeat_within_cell_OASPL_dBA_sd'))}",
        f"- Unit conditional OASPL dBA SD: {json.dumps(ul.get('unit_conditional_OASPL_dBA_sd'))}",
        f"- Assembly hash overlap counts (main↔unit, main↔repeat, main↔unseen, ...): "
        f"{json.dumps(summary['assembly_overlaps'])}",
        "",
        "Assembly hashes are shared by design in the prior generator (same nominal design across libraries); "
        "this is a provenance/leakage caveat for naive pooling, documented rather than hidden. Use "
        "design/impeller/base/condition group splits, not random row splits.",
        "",
        "## Measurement layers (I13_B5/C2 seed 2026 representative)",
        "",
    ]
    if summary["measurement_layers"]:
        ly = summary["measurement_layers"]["layers"]
        lines += [
            "| Layer | OASPL dB | OASPL dBA | det 20–2500 dB | det dBA |",
            "|---|---:|---:|---:|---:|",
        ]
        for k, v in ly.items():
            if v:
                lines.append(f"| {k} | {v['OASPL_dB']:.3f} | {v['OASPL_dBA']:.3f} | "
                             f"{v['OASPL_deterministic_dB']:.3f} | {v['OASPL_deterministic_dBA']:.3f} |")
        sh = summary["measurement_layers"]["det_band_shifts"]
        lines += ["", f"Det-band shifts: no-background − expected = "
                      f"{sh['no_background_minus_expected_dB']:.3f} dB; full − no-background = "
                      f"{sh['full_minus_no_background_dB']:.3f} dB.", ""]
    else:
        lines += ["measurement_layers.json not found (run `python -m src.v70.audit.measurement_layers`).", ""]
    lines += [
        "## A-weighted energy fractions by validity band",
        "",
        "`runs.csv` retains p05/median/p95 fractions for deterministic (20–2500 Hz), statistical extension "
        "(2.5–10 kHz) and unresolved (>10 kHz) bands; see `v7_library_summary.json`.",
        "",
        "## External validation / literature comparison",
        "",
        "The model may be compared **qualitatively** with public fan/HVAC literature using dimensionless "
        "flow/pressure coefficients and BPF–rpm linear scaling (BPF=Z*rpm/60). Because blade count, geometry, "
        "duct/measurement environment and reference surface differ, no pointwise alignment or 'measured' label "
        "is made. Literature used for prior motivation (R1–R9 in the review) is not an independent validation "
        "set. Without matched experimental/CFD/FEA data, absolute SPL and per-spectrum accuracy remain "
        "unvalidated and uncalibrated.",
        "",
        "Operating envelope (for trend comparison only):",
        "```json",
        json.dumps(env, indent=2, ensure_ascii=False),
        "```",
    ]
    with open(os.path.join(a.out_dir, "uncertainty_external_report.md"), "w",
              encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    print("wrote", os.path.join(a.out_dir, "uncertainty_external_report.json"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
