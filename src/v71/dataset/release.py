"""Build V7.1 candidate release manifest and aggregate geometry files."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import sys
from datetime import datetime, timezone

import numpy as np
import pandas as pd

from .. import (
    __version__, MODEL_VERSION, PARENT_MODEL_VERSION, PARENT_GIT_COMMIT,
    PARENT_RELEASE_TAG, RELEASE_ID, DATA_ORIGIN, FIDELITY, SOLVER_STATUS,
    CALIBRATION_STATUS, EXTERNAL_VALIDATION_STATUS, CSD_CONVENTION,
    ENERGY_LEDGER_VERSION,
)
from .. import configs as C
from ..configs import CLOSURES, LAYOUT, DEFAULT_FLAGS, MODULE_STATUS
from ..measurement.metrics import mask_labels
from ...v51.dataset.common import _git_commit, _versions, _sha
from ...v51.geometry.factory import PLATFORM

LIB_DIRS = ["v71_main", "v71_unit", "v71_repeat", "v71_unseen"]


def _sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _write_checksums(root: str):
    """SHA-256 checksums for every file under the release root (sorted)."""
    rows = []
    for base, dirs, files in os.walk(root):
        dirs.sort()
        for fn in sorted(files):
            if fn == "checksums_sha256.txt":
                continue
            fp = os.path.join(base, fn)
            rel = os.path.relpath(fp, root).replace("\\", "/")
            rows.append(f"{_sha256_file(fp)}  {rel}")
    with open(os.path.join(root, "checksums_sha256.txt"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(rows) + "\n")
    return len(rows)


def build_release(root: str, copy_audit_from: str | None = None):
    root = os.path.abspath(root)
    os.makedirs(os.path.join(root, "geometry"), exist_ok=True)
    os.makedirs(os.path.join(root, "audit"), exist_ok=True)
    # copy the contract graph documentation/validation into the release root
    repo_geo = os.path.join(os.getcwd(), "geometry_v70")
    if os.path.isdir(repo_geo):
        dst_geo = os.path.join(root, "geometry_v70")
        if os.path.isdir(dst_geo):
            shutil.rmtree(dst_geo)
        shutil.copytree(repo_geo, dst_geo)
    platform = dict(
        platform_hash=PLATFORM.hash,
        dimensions=dict(b_v_m=PLATFORM.b_v_m,
                        cavity_dims_m=list(PLATFORM.cavity_dims_m),
                        case_volume_m3=PLATFORM.case_volume_m3,
                        plate_a_m=PLATFORM.plate_a_m,
                        plate_b_m=PLATFORM.plate_b_m),
        note=PLATFORM.note,
        origin="V5.1 fixed virtual platform + V6/V7 reference-prior layout hypothesis",
        hypothesis=LAYOUT.__dict__,
        geometry_evidence="reference_prior_no_cad_fluid_domain",
        cad_fluid_domain="unresolved",
        cad_structure_report="geometry_structure/README.md @ git 4e2f0a9 (solids only)",
        contract_graph="geometry_v70/platform_graph.json",
    )
    with open(os.path.join(root, "geometry", "platform.json"), "w",
              encoding="utf-8") as fh:
        json.dump(platform, fh, ensure_ascii=False, indent=2, default=str)
    with open(os.path.join(root, "geometry", "layout_hypothesis.json"), "w",
              encoding="utf-8") as fh:
        json.dump(dict(layout=LAYOUT.__dict__, status="layout_hypothesis",
                       source_support_status="equivalent_virtual_support",
                       note=("Rectangular cavity/duct cross-sections, source "
                             "support positions, panel/radiation and single "
                             "baffled microphone are explicit layout hypotheses.")),
                  fh, ensure_ascii=False, indent=2, default=str)
    all_geom = []
    libraries = {}
    lib_files = {}
    for ld in LIB_DIRS:
        lp = os.path.join(root, ld)
        if not os.path.isdir(lp):
            continue
        meta_p = os.path.join(lp, "metadata.json")
        meta = json.load(open(meta_p, encoding="utf-8")) if os.path.isfile(meta_p) else {}
        gp = os.path.join(lp, "geometry", "graph_hashes.csv")
        n_graph = 0
        if os.path.isfile(gp):
            gd = pd.read_csv(gp)
            gd.insert(0, "library", ld)
            all_geom.append(gd)
            n_graph = len(gd)
        # copy example geometry graph if this library has one
        eg = os.path.join(lp, "geometry", "example_geometry_graph.json")
        if os.path.isfile(eg):
            shutil.copy2(eg, os.path.join(root, "geometry",
                                          f"example_geometry_graph_{ld}.json"))
        oaspl_med = meta.get("oaspl_dba_median")
        runs_p = os.path.join(lp, "runs.csv")
        if oaspl_med is None and os.path.isfile(runs_p):
            try:
                oaspl_med = float(pd.read_csv(runs_p, usecols=["OASPL_dBA"]).OASPL_dBA.median())
            except Exception:
                oaspl_med = None
        libraries[ld] = dict(
            role=meta.get("role", ld.replace("v71_", "")),
            path=ld, n_runs=int(meta.get("n_runs", 0)),
            n_designs=int(meta.get("n_designs", 0)),
            n_units=int(meta.get("n_units", 0)),
            n_assemblies=int(meta.get("n_assemblies", 0)),
            n_sessions=int(meta.get("n_sessions", 0)),
            n_rejections=int(meta.get("n_rejections", 0)),
            n_geometry_hashes=int(n_graph),
            seed=meta.get("seed"), scenario=meta.get("scenario"),
            metadata=f"{ld}/metadata.json", run_config=f"{ld}/run_config.json",
            split=f"{ld}/split.json", designs=f"{ld}/designs.csv",
            runs=f"{ld}/runs.csv", runs_reference=f"{ld}/runs_reference.csv",
            rejections=f"{ld}/rejects.csv", freq=f"{ld}/freq_Hz.npy",
            observed_spectra=f"{ld}/spectra_observed_dB.npy",
            control_no_aero_spectra=f"{ld}/spectra_control_no_aero_dB.npy",
            expected_psd=f"{ld}/expected_psd_Pa2_Hz.h5",
            expected_bin=f"{ld}/expected_bin_Pa2.h5",
            tone_table=f"{ld}/tone_table.parquet",
            source_budget=f"{ld}/source_budget.h5",
            validity_mask=f"{ld}/validity_mask.npy",
            diagnostics=f"{ld}/diagnostics.parquet",
            manifest_jsonl=f"{ld}/case_manifest.jsonl",
            uncertainty=f"{ld}/uncertainty.csv",
            parts=f"{ld}/parts.csv", assemblies=f"{ld}/assemblies.csv",
            sessions=f"{ld}/sessions.csv",
            geometry_hashes=f"{ld}/geometry/graph_hashes.csv",
            parent_task_map=f"{ld}/parent_task_map_v6.csv",
            oaspl_dba_median=oaspl_med,
            energy_det_bb_status_counts=meta.get("energy_det_bb_status_counts", {}),
            energy_full_status=meta.get("claims", {}).get("energy_full_status",
                                                          "INCOMPLETE_UNKNOWN_HF_TONE_RADIATION"),
        )
        # small files checksums for provenance
        files = {}
        for rel in (f"{ld}/metadata.json", f"{ld}/run_config.json",
                    f"{ld}/split.json", f"{ld}/runs.csv",
                    f"{ld}/runs_reference.csv", f"{ld}/designs.csv",
                    f"{ld}/validity_mask.npy",
                    f"{ld}/expected_psd_Pa2_Hz.h5",
                    f"{ld}/expected_bin_Pa2.h5",
                    f"{ld}/tone_table.parquet", f"{ld}/source_budget.h5",
                    f"{ld}/diagnostics.parquet",
                    f"{ld}/spectra_observed_dB.npy",
                    f"{ld}/spectra_control_no_aero_dB.npy",
                    f"{ld}/rejects.csv",
                    f"{ld}/parent_task_map_v6.csv"):
            fp = os.path.join(root, rel)
            if os.path.isfile(fp):
                files[rel] = dict(size_bytes=os.path.getsize(fp),
                                  sha256=_sha256_file(fp))
        lib_files[ld] = files
        if meta.get("rejections"):
            pass
    if all_geom:
        gdf = pd.concat(all_geom, ignore_index=True)
        gdf.to_csv(os.path.join(root, "geometry", "graph_hashes.csv"), index=False)
        geom_hash = _sha({"rows": len(gdf),
                          "hashes": sorted(gdf.actual_geometry_hash.astype(str).unique().tolist()),
                          "graph_hashes": sorted(gdf.geometry_graph_hash.astype(str).unique().tolist())})[:32]
    else:
        geom_hash = ""
    # copy external audit outputs into release/audit if given
    audit_copied = []
    if copy_audit_from and os.path.isdir(copy_audit_from):
        for fn in os.listdir(copy_audit_from):
            src = os.path.join(copy_audit_from, fn)
            dst = os.path.join(root, "audit", fn)
            if os.path.isdir(src):
                if os.path.exists(dst):
                    shutil.rmtree(dst)
                shutil.copytree(src, dst)
                audit_copied.append(fn + "/")
            elif os.path.isfile(src) and fn.endswith((".json", ".csv", ".md")):
                shutil.copy2(src, dst)
                audit_copied.append(fn)
    # split manifest summary (does not fit anything; A/B not fitted)
    split_manifest = {}
    for ld in libraries:
        sp_path = os.path.join(root, ld, "split.json")
        if os.path.isfile(sp_path):
            sp = json.load(open(sp_path, encoding="utf-8"))
            split_manifest[ld] = dict(
                designs={k: len(v) for k, v in sp.get("designs", {}).items()},
                run_ids={k: len(v) for k, v in sp.get("run_ids", {}).items()},
                fold_types=[k for k in sp.keys() if k.startswith("leave_") or k.startswith("joint_")],
                a_b_fitted=sp.get("a_b_fitted", False),
                note=sp.get("note", ""))
    with open(os.path.join(root, "audit", "split_manifest.json"), "w",
              encoding="utf-8") as fh:
        json.dump(dict(libraries=split_manifest,
                       rule="grouped by design/impeller/base/condition; A/B never fitted; four libraries never row-mixed"),
                  fh, ensure_ascii=False, indent=2, default=str)
    config_payload = dict(
        closures=CLOSURES.to_dict(), closure_hash=CLOSURES.hash(),
        layout=LAYOUT.__dict__, flags=DEFAULT_FLAGS,
        model_version=MODEL_VERSION, platform_hash=PLATFORM.hash,
        csd_convention=CSD_CONVENTION,
        energy_ledger_version=ENERGY_LEDGER_VERSION,
        deterministic_max_hz=2500.0, statistical_max_hz=10000.0,
        output_grid=dict(f_min=20.0, f_max=20000.0, df=4.0, n=4996),
        adaptive_grid="1/72-octave above 400 Hz + 4 Hz below",
    )
    manifest = dict(
        release_id=RELEASE_ID,
        parent_release_id="v70.0_candidate",
        parent_model_version=PARENT_MODEL_VERSION,
        parent_git_commit=PARENT_GIT_COMMIT,
        parent_release_tag=PARENT_RELEASE_TAG,
        ancestor_release_id="v60.0_candidate",
        schema_version="v71-candidate-1.0",
        data_origin=DATA_ORIGIN,
        model_version=MODEL_VERSION,
        physical_model_version=MODEL_VERSION,
        fidelity=FIDELITY,
        solver_status=SOLVER_STATUS,
        calibration_status=CALIBRATION_STATUS,
        external_validation_status=EXTERNAL_VALIDATION_STATUS,
        csd_convention=CSD_CONVENTION,
        energy_ledger_version=ENERGY_LEDGER_VERSION,
        cavity_green_version="v71-static-ewald-1.0",
        cavity_static_ewald=dict(
            alpha_rad_per_m=float(C.CAVITY_STATIC_EWALD_ALPHA),
            quad_face=int(C.CAVITY_STATIC_QUAD_FACE),
            quad_panel=int(C.CAVITY_STATIC_QUAD_PANEL),
            quad_source=int(C.CAVITY_STATIC_QUAD_SOURCE),
            method="Ewald static singularity subtraction on Gpp/Gps; corrected eigenfunction normalization; analytic modal projections",
        ),
        geometry_evidence="reference_prior_no_cad_fluid_domain",
        cad_fluid_domain="unresolved",
        generated_utc=datetime.now(timezone.utc).isoformat(),
        package_version=__version__,
        git_commit=_git_commit(),
        dependency_versions=_versions(),
        config_hash=_sha(config_payload)[:32],
        closure_hash=CLOSURES.hash(),
        layout_name=LAYOUT.name,
        platform_hash=PLATFORM.hash,
        geometry_aggregate_hash=geom_hash,
        seed_by_library={ld: libraries[ld]["seed"] for ld in libraries},
        units=dict(
            frequency="Hz", pressure="Pa", pressure_level="dB re 20e-6 Pa",
            psd="Pa^2/Hz one-sided per-bin center", bin_power="Pa^2 per 4 Hz bin",
            angle="deg", position="m", source_power="W", flow="m^3/s",
            temperature="degC (unless true field says K; see runs_reference)",
            validity_mask="uint8 bits: 1 det<=2.5k,2 stat 2.5-10k,4 unresolved>10k,8 separation/BL-regime screen,16 adaptive interp,32 model-form/closure unvalidated,64 legacy partial energy screen ok,128 V7 sector/regime source assembly active",
        ),
        frequency_policy=dict(
            output_grid=dict(f_min_Hz=20.0, f_max_Hz=20000.0, df_Hz=4.0, n=4996),
            deterministic_modal_max_Hz=2500.0,
            statistical_extension_max_Hz=10000.0,
            unresolved_above_Hz=10000.0,
            cavity_mode_margin=3.6, duct_mode_margin=1.2,
            broadband_grid="4 Hz for 20-400 Hz, 1/72-octave for 400-2500 Hz (n=287)",
        ),
        libraries=libraries,
        library_file_checksums=lib_files,
        geometry=dict(
            platform="geometry/platform.json",
            layout_hypothesis="geometry/layout_hypothesis.json",
            graph_hashes="geometry/graph_hashes.csv",
            aggregate_hash=geom_hash,
            evidence="reference_prior_no_cad_fluid_domain",
            cad_fluid_domain="unresolved",
            contract_graph="geometry_v70/platform_graph.json",
            contract_validation="geometry_v70/validation.json",
            labels=dict(known_design="V5.1 DOE + fixed virtual platform",
                        derived_geometry="actual parametric impeller/volute/core at realized assembly",
                        layout="explicit hypothesis; not measured production geometry",
                        cad_structure="geometry_structure/ README/JSON @ 4e2f0a9 reports solids only; no closed air domain",
                        source_support="equivalent virtual supports; positions are layout hypothesis"),
        ),
        audit_files=audit_copied,
        module_status=MODULE_STATUS,
        validity_mask=mask_labels(),
        claims=dict(
            synthetic_only=True, not_measured=True, not_cfd=True, not_fea=True,
            externally_validated=False, absolute_levels_calibrated=False,
            candidate_only=True,
            deterministic_band_Hz=2500.0,
            high_frequency_extension_unvalidated=True,
            above_10khz_unresolved=True,
            collector_meanflow_fallback_flagged=True,
            csd_conjugation_fixed=True,
            wake_momentum_conserving=True,
            sector_resolved_sources=True,
            regime_routed_broadband=True,
            energy_det_bb_status_scope="broadband deterministic 20-2500 Hz only",
            energy_tone_status="INPUT_POWER_ACCOUNTED_RADIATION_UNKNOWN",
            energy_hf_status="UNKNOWN_HF",
            energy_full_status="INCOMPLETE_UNKNOWN_HF_TONE_RADIATION",
            geometry_cad_fluid_domain_resolved=False,
            external_anchor_status="unavailable",
            finite_area_dipole_projection=True,
            cavity_static_ewald_subtraction=True,
            cavity_green_version="v71-static-ewald-1.0",
            cavity_eigenfunction_normalization_fixed=True,
            analytic_modal_projection=True,
            modal_truncation_convergence_verified=True,
            modal_truncation_convergence_status=("PASS_V71_EWALD_STATIC: detailed representative + 24/24 stratified tasks pass; "
                                                "max cavity margin diff 0.00031 dB total / 0.0311 dB 200-2500 Hz core band; "
                                                "max duct margin diff 0.390 dB core band; grid 24/24; all 21 nominal bands "
                                                "25-2500 Hz pass grid/cavity/duct tolerances; see results/v71_audit/convergence.json "
                                                "and convergence_stratified_bands.csv"),
            deterministic_modal_claim_caveat=("The deterministic modal band <=2.5 kHz is a truncated rigid-box modal "
                                              "Neumann Green-function ROM with V7.1 static/Ewald singularity subtraction "
                                              "(Gpp/Gps; the Gss static term is anti-Hermitian and cancels in Hermitian "
                                              "power), fixed eigenfunction normalization and analytic modal projections. "
                                              "The pre-registered truncation tolerances (default margin 3.6 vs +20% 4.32) "
                                              "are met by all 24 stratified tasks and all 21 nominal bands 25-2500 Hz; "
                                              "this is numerical self-consistency over the tested stratified sample, not "
                                              "external accuracy certification or hardware validation. 2.5-10 kHz remains "
                                              "a smooth unvalidated statistical extension and >10 kHz unresolved."),
            explicit_blocked=[
                "Not a measurement, not CFD, not FEA, not a recording.",
                "No external experimental/CFD/FEA anchor; no 'validated' claim.",
                "Absolute source amplitudes/damping/closure priors are uncalibrated.",
                "2.5-10 kHz is smooth statistical extension, not converged deterministic modal solution; >10 kHz unresolved.",
                "Source supports, rectangular duct/cavity layout, microphones and panel are hypotheses; CAD solids were not converted to a closed air domain.",
                "Broadband deterministic ledger PASS does not close tone radiation, mechanical available work, or high-frequency statistical energy; full-spectrum energy status is INCOMPLETE_UNKNOWN_HF_TONE_RADIATION.",
            ],
        ),
        description="V7.1 static/Ewald-fixed coupled reduced-order physical candidate generator (L_rom_candidate)",
        release_notes=("See CHANGELOG_V71.md, docs/29_v71_static_ewald_convergence.md and results/v71_audit; "
                       "V5.1, V6.0 and V7.0 source/data/releases remain frozen and unchanged."),
    )
    manifest["checksums_file"] = "checksums_sha256.txt"
    with open(os.path.join(root, "manifest.json"), "w", encoding="utf-8") as fh:
        json.dump(manifest, fh, ensure_ascii=False, indent=2, default=str)
    _write_checksums(root)
    return manifest


def main(argv=None):
    ap = argparse.ArgumentParser(description="Build V7.1 candidate release manifest")
    ap.add_argument("--root", default=os.path.join("data", "v71_candidate", "v71.0_candidate"))
    ap.add_argument("--copy-audit-from", default=None)
    a = ap.parse_args(argv)
    m = build_release(a.root, a.copy_audit_from)
    print("manifest built:", os.path.join(os.path.abspath(a.root), "manifest.json"))
    print("libraries:", {k: v["n_runs"] for k, v in m["libraries"].items()})
    return 0


if __name__ == "__main__":
    sys.exit(main())
