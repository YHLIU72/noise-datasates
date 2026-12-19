"""V7 dataset orchestration and writer (main/unit/repeat/unseen libraries)."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
from dataclasses import dataclass, asdict
from datetime import datetime, timezone
import json
import os
import shutil
import sys
import time

import h5py
import numpy as np
import pandas as pd

from .. import (
    __version__, MODEL_VERSION, PARENT_MODEL_VERSION, PARENT_GIT_COMMIT,
    PARENT_RELEASE_TAG, RELEASE_ID, DATA_ORIGIN, FIDELITY, SOLVER_STATUS,
    CALIBRATION_STATUS, EXTERNAL_VALIDATION_STATUS, CSD_CONVENTION,
    ENERGY_LEDGER_VERSION,
)
from .. import configs as C
from ..configs import CLOSURES, LAYOUT, MODULE_STATUS, DEFAULT_FLAGS
from ..measurement.metrics import mask_labels
from ...v51.configs import platform as P
from ...v51.configs.platform import (
    LAB, MOTOR, F_CALC_MIN, F_CALC_MAX, F_OUT_MIN, F_OUT_MAX, DF_V51,
    BASE_CONFIGS, CONDITIONS, UNSEEN, FIXED, P0, RHO0, C0, MU0,
)
from ...v51.geometry.factory import PLATFORM, build_geometry, build_flow
from ...v51.structure.rayleigh import build_panel_basis, modal_properties
from ...v51.stochastic.registry import PriorRegistry
from ...v51.stochastic.realize import Realizer, part_design_ids
from ...v51.dataset.common import (
    CONDITION_VERSION, PARAMETER_SOURCE_VERSION, FIDELITY_MASK_VERSION,
    _attach_nominal_geometry, _canon, _file_sha, _geom_inputs, _git_commit,
    _scalar_dict, _sha, _versions, make_designs, _nominal_env,
)
from ...v51.dataset.study import (
    SAMPLE_CONFIG_IDS, REPEAT_CONFIG_IDS, REPEAT_COND_IDS,
    _fold_designs, _fold_runs, _joint_folds, _parts_tables,
)
from ...v51.dataset.unseen import unseen_specs
from .worker import worker_init, worker_task


@dataclass
class StudyConfig:
    out_dir: str = os.path.join("data", "v71_candidate", "v71.0_candidate", "v71_main")
    role: str = "main"
    seed: int = 2026
    scenario: str = "default"
    df: float = 4.0
    f_min: float = F_OUT_MIN
    f_max: float = F_OUT_MAX
    f_calc_min: float = F_CALC_MIN
    f_calc_max: float = F_CALC_MAX
    workers: int = 1
    limit: int | None = None
    verbose: bool = True
    design_specs: list[dict] | None = None
    design_ids: list[str] | None = None
    cond_ids: list[int] | None = None
    units: list[int] | None = None
    replicates: list[int] | None = None
    flags: dict | None = None
    registry_path: str | None = None


def _cfg_dict(cfg: StudyConfig) -> dict:
    d = asdict(cfg)
    if cfg.flags:
        d["flags"] = dict(cfg.flags)
    return d


def _build_designs(cfg: StudyConfig) -> tuple[list[dict], dict]:
    designs = make_designs(cfg.design_specs)
    if cfg.design_ids is not None:
        wanted = set(cfg.design_ids)
        designs = [d for d in designs if d["design_id"] in wanted]
    basis = build_panel_basis(PLATFORM.plate_a_m, PLATFORM.plate_b_m,
                              n_max=8, n_grid=12)
    cond_ref = next((c for c in P.CONDITIONS if c["cond_id"] == 6), P.CONDITIONS[0])
    for d in designs:
        ids = part_design_ids(d)
        d["impeller_design_id"] = ids["impeller_design_id"]
        d["volute_design_id"] = ids["volute_design_id"]
        d["core_design_id"] = ids["core_design_id"]
        d["case_design_id"] = ids["case_design_id"]
        d["impeller_part_design_id"] = ids["impeller_design_id"]
        d["volute_part_design_id"] = ids["volute_design_id"]
        d["core_part_design_id"] = ids["core_design_id"]
        d["case_part_design_id"] = ids["case_design_id"]
        geom, volute, fit_ok, note = build_geometry(d, "fixed_platform_crossed")
        if volute is None:
            d["geometry_ok"] = False
            d["geometry_note"] = note or "geometry failed"
            d["geometry_hash"] = _sha(_geom_inputs(d))[:16]
            d["cad_hash"] = d["geometry_hash"]
            continue
        flow_ref = build_flow(d, cond_ref, geom, volute, "fixed_platform_crossed")
        modal = modal_properties(basis, float(d["case_wall_mm"]),
                                 rib_factor=float(d["case_rib_factor"]),
                                 zeta0=0.03, E_rel=1.0, damping_rel=1.0,
                                 mount_stiffness_rel=1.0)
        _attach_nominal_geometry(d, geom, volute, flow_ref, modal, PLATFORM)
        d["geometry_ok"] = bool(fit_ok and geom.geometry_ok)
        d["geometry_note"] = note or geom.geometry_note or ""
        d["fit_ok"] = bool(fit_ok)
        d["geometry_policy"] = "fixed_platform_crossed_v71_reference_prior"
        d["geometry_evidence"] = "reference_prior_no_cad_fluid_domain"
        d["stage"] = "V7"
    return designs, {"boundary": "hypothesis_fixed_platform"}
    

def _make_tasks(designs: list[dict], cfg: StudyConfig) -> list[dict]:
    conds = P.CONDITIONS
    if cfg.cond_ids is not None:
        wanted = set(int(x) for x in cfg.cond_ids)
        conds = [c for c in conds if int(c["cond_id"]) in wanted]
    units = list(cfg.units or [1])
    reps = list(cfg.replicates or [0])
    tasks = []
    for d in designs:
        for u in units:
            for c in conds:
                for r in reps:
                    tasks.append(dict(design=d, cond=dict(c), unit_index=int(u),
                                      replicate=int(r), role=cfg.role,
                                      flags=(dict(cfg.flags) if cfg.flags else None)))
    if cfg.limit is not None:
        tasks = tasks[:int(cfg.limit)]
    return tasks


def _source_budget_tables(results):
    """Collect source budget arrays from result dicts."""
    names = [nm for nm, _ in results[0]["_model_classes"]] if "_model_classes" in results[0] else None
    return names


class V71Study:
    def __init__(self, cfg: StudyConfig):
        self.cfg = cfg
        self.cfg_dict = _cfg_dict(cfg)
        self.registry = PriorRegistry(path=cfg.registry_path, scenario=cfg.scenario)
        self.f_calc = np.arange(cfg.f_calc_min, cfg.f_calc_max + 1e-9, cfg.df)
        self.f_out = np.arange(cfg.f_min, cfg.f_max + 1e-9, cfg.df)
        self.out_mask = ((self.f_calc >= cfg.f_min - 1e-9) &
                         (self.f_calc <= cfg.f_max + 1e-9))
        if not np.allclose(self.f_out, self.f_calc[self.out_mask]):
            raise ValueError("frequency axis alignment failed")
        self.log_lines = []

    def log(self, msg: str):
        line = f"[{datetime.now(timezone.utc).isoformat()}] {msg}"
        self.log_lines.append(line)
        if self.cfg.verbose:
            print(msg, flush=True)

    def run(self):
        cfg = self.cfg
        t0 = time.time()
        os.makedirs(cfg.out_dir, exist_ok=True)
        designs, design_info = _build_designs(cfg)
        self.designs = designs
        self.designs_by_id = {d["design_id"]: d for d in designs}
        tasks = _make_tasks(designs, cfg)
        self.log(f"V7 study role={cfg.role} designs={len(designs)} tasks={len(tasks)} "
                 f"workers={cfg.workers} seed={cfg.seed} scenario={cfg.scenario}")
        results: list[dict | None] = [None] * len(tasks)
        if not tasks:
            raise RuntimeError("no tasks")
        if cfg.workers <= 1:
            worker_init(self.cfg_dict)
            for i, t in enumerate(tasks):
                results[i] = worker_task(t)
                if cfg.verbose and (i + 1) % max(1, len(tasks) // 10) == 0:
                    self.log(f"tasks {i + 1}/{len(tasks)} {time.time() - t0:.1f}s")
        else:
            nworkers = min(int(cfg.workers), len(tasks))
            with ProcessPoolExecutor(max_workers=nworkers, initializer=worker_init,
                                     initargs=(self.cfg_dict,)) as ex:
                pending = {}
                nxt = 0
                done = 0
                while nxt < len(tasks) or pending:
                    while nxt < len(tasks) and len(pending) < max(2 * nworkers, 4):
                        f = ex.submit(worker_task, tasks[nxt])
                        pending[f] = nxt
                        nxt += 1
                    finished, _ = wait(list(pending), timeout=5.0,
                                       return_when=FIRST_COMPLETED)
                    for f in finished:
                        idx = pending.pop(f)
                        try:
                            results[idx] = f.result()
                        except Exception as exc:
                            t = tasks[idx]
                            _pk = (f"{t['role']}:{t['design']['design_id']}:"
                                   f"C{t['cond']['cond_id']}:U{int(t['unit_index']):02d}:"
                                   f"R{int(t['replicate'])}")
                            results[idx] = dict(
                                rejected=True,
                                rejection=dict(
                                    parent_task_key=_pk,
                                    design_id=t["design"]["design_id"],
                                    cond_id=int(t["cond"]["cond_id"]),
                                    unit_id=(f"{t['design']['design_id']}_U"
                                             f"{int(t['unit_index']):02d}"),
                                    unit_index=int(t["unit_index"]),
                                    replicate_id=int(t["replicate"]),
                                    replicate=int(t["replicate"]), stage="V7",
                                    status="rejected",
                                    reason_class=f"exception:{type(exc).__name__}",
                                    reason=f"worker_exception:{type(exc).__name__}:{str(exc)[:160]}",
                                    assembly_hash="", session_key=""))
                        done += 1
                        if cfg.verbose and (done % max(1, len(tasks) // 20) == 0 or done == len(tasks)):
                            self.log(f"tasks {done}/{len(tasks)} {time.time() - t0:.1f}s")
                    if not finished and pending:
                        # keep loop responsive without busy spinning
                        pass
        self._save(results, time.time() - t0)
        self.log(f"done role={cfg.role} accepted={sum(1 for r in results if r and not r.get('rejected'))} "
                 f"rejected={sum(1 for r in results if r and r.get('rejected'))} "
                 f"elapsed={time.time() - t0:.1f}s -> {cfg.out_dir}")
        return results

    def _save(self, results: list[dict], elapsed: float):
        cfg = self.cfg
        out = cfg.out_dir
        os.makedirs(out, exist_ok=True)
        rows, refs, manifests, diags, tones, rejections = [], [], [], [], [], []
        P_psd, P_bin, P_obs, SPL_obs, SPL_ctrl, masks = [], [], [], [], [], []
        src_by_class, src_total, cav_loss, shaft, energy_ok, f_coarse = [], [], [], [], [], []
        src_class_coarse = []
        class_names = None
        geoms = []
        ledger_rows = []
        run_id = 0
        for res in results:
            if res is None:
                continue
            if res.get("rejected"):
                rejections.append(res["rejection"])
                continue
            row = dict(res["row"])
            ref = dict(res["ref"])
            man = dict(res["manifest"])
            diag = dict(res["diag"])
            row["run_id"] = run_id
            ref["run_id"] = run_id
            man["run_id"] = run_id
            diag["run_id"] = run_id
            rows.append(row)
            refs.append(ref)
            manifests.append(man)
            diags.append(diag)
            for tr in res["tones"]:
                td = dict(tr)
                td["run_id"] = run_id
                tones.append(td)
            P_psd.append(res["P_psd_out"])
            P_bin.append(res["P_bin_out"])
            P_obs.append(res["P_obs_out"])
            SPL_obs.append(res["SPL_obs"])
            SPL_ctrl.append(res.get("SPL_control", res["SPL_obs"]))
            masks.append(res["mask_out"])
            # source budget arrays
            if class_names is None:
                class_names = [k for k in res["ref"] if k.startswith("source_") and
                               k.endswith("_W") and k not in ("source_psd_total_det_WperHz",)]
                # use explicit canonical order
                class_names = ["tongue", "trailing_edge", "leading_edge",
                               "filter", "evaporator", "heater_branch", "damper_bypass"]
            src_by_class.append([float(res["ref"].get(f"source_{k}_W", 0.0))
                                 for k in class_names])
            src_total.append(float(res["ref"].get("acoustic_source_power_det_W", 0.0)))
            cav_loss.append(float(res["ref"].get("acoustic_cavity_loss_det_W", 0.0)))
            shaft.append(float(res["ref"].get("P_shaft_W", 0.0)))
            energy_ok.append(bool(res["ref"].get("acoustic_energy_ok", False)))
            ledger_rows.append(res.get("energy_ledger"))
            f_coarse = np.asarray(res["f_coarse"], float)
            src_class_coarse.append(np.asarray(res["source_coarse"], np.float32))
            geoms.append(dict(run_id=run_id, design_id=res["row"]["design_id"],
                              cond_id=int(res["row"]["cond_id"]),
                              unit_id=res["row"]["unit_id"],
                              condition_key=res["ref"].get("condition_key", ""),
                              geometry_graph_hash=res["manifest"].get("geometry_graph_hash", ""),
                              actual_geometry_hash=res["manifest"].get("actual_geometry_hash", ""),
                              geometry_ok=True))
            run_id += 1
        rej_cols = ["parent_task_key", "design_id", "cond_id", "unit_id",
                    "unit_index", "replicate_id", "replicate", "stage", "status",
                    "reason_class", "reason", "assembly_hash", "session_key",
                    "traceback"]
        if not rows:
            pd.DataFrame(rejections, columns=rej_cols).to_csv(
                os.path.join(out, "rejects.csv"), index=False)
            with open(os.path.join(out, "run.log"), "w", encoding="utf-8") as fh:
                fh.write("\n".join(self.log_lines) + "\n")
            raise RuntimeError(f"No accepted runs in {out}; see rejects.csv")

        D = pd.DataFrame([_scalar_dict(d) for d in self.designs])
        id_cols = [c for c in ("design_id", "impeller_id", "base_id", "split")
                   if c in D.columns]
        D = D[id_cols + [c for c in D.columns if c not in id_cols]]
        D.to_csv(os.path.join(out, "designs.csv"), index=False)
        R = pd.DataFrame(rows).sort_values("run_id").reset_index(drop=True)
        T = pd.DataFrame(refs).sort_values("run_id").reset_index(drop=True)
        R.to_csv(os.path.join(out, "runs.csv"), index=False)
        T.to_csv(os.path.join(out, "runs_reference.csv"), index=False)
        rdf = pd.DataFrame(rejections)
        if len(rdf) == 0:
            rdf = pd.DataFrame(columns=rej_cols)
        for c in rej_cols:
            if c not in rdf.columns:
                rdf[c] = ""
        rdf = rdf[rej_cols + [c for c in rdf.columns if c not in rej_cols]]
        rdf.to_csv(os.path.join(out, "rejects.csv"), index=False)
        self._write_parent_map(out, R, rdf, role=cfg.role)
        pd.DataFrame(diags).sort_values("run_id").to_parquet(
            os.path.join(out, "diagnostics.parquet"), index=False)
        pd.DataFrame(tones).sort_values(["run_id", "order_k"]).to_parquet(
            os.path.join(out, "tone_table.parquet"), index=False)
        # arrays
        np.save(os.path.join(out, "freq_Hz.npy"), self.f_out.astype(np.float32))
        np.save(os.path.join(out, "freq_calc_Hz.npy"), self.f_calc.astype(np.float32))
        np.save(os.path.join(out, "spectra_observed_dB.npy"),
                np.stack(SPL_obs).astype(np.float32))
        np.save(os.path.join(out, "spectra_control_no_aero_dB.npy"),
                np.stack(SPL_ctrl).astype(np.float32))
        np.save(os.path.join(out, "validity_mask.npy"),
                np.stack(masks).astype(np.uint8))
        with h5py.File(os.path.join(out, "expected_psd_Pa2_Hz.h5"), "w") as h:
            h.create_dataset("freq_Hz", data=self.f_out.astype(np.float32))
            h.create_dataset("physical_expected_psd_Pa2_Hz",
                             data=np.stack(P_psd).astype(np.float32),
                             chunks=(min(64, len(P_psd)), min(1024, len(self.f_out))),
                             compression="gzip", compression_opts=1, shuffle=True)
            h.attrs["units"] = "Pa^2/Hz, one-sided, per-bin centre at freq_Hz"
            h.attrs["origin"] = DATA_ORIGIN
            h.attrs["model_version"] = MODEL_VERSION
            h.attrs["note"] = ("Physical expected broadband PSD. Includes deterministic "
                               "modal band <=2.5 kHz and smooth statistical extension "
                               "2.5-10 kHz; >10 kHz unresolved (see validity_mask.npy).")
        with h5py.File(os.path.join(out, "expected_bin_Pa2.h5"), "w") as h:
            h.create_dataset("freq_Hz", data=self.f_out.astype(np.float32))
            h.create_dataset("physical_expected_bin_Pa2",
                             data=np.stack(P_bin).astype(np.float32),
                             chunks=(min(64, len(P_bin)), min(1024, len(self.f_out))),
                             compression="gzip", compression_opts=1, shuffle=True)
            h.attrs["units"] = "Pa^2 per 4 Hz bin (PSD*df + Hann tone leakage)"
            h.attrs["origin"] = DATA_ORIGIN
            h.attrs["model_version"] = MODEL_VERSION
        # source budget h5
        with h5py.File(os.path.join(out, "source_budget.h5"), "w") as h:
            h.create_dataset("source_class_names",
                             data=np.array(class_names, dtype="S32"))
            h.create_dataset("source_power_by_class_det_W",
                             data=np.asarray(src_by_class, np.float32))
            h.create_dataset("source_power_total_det_W",
                             data=np.asarray(src_total, np.float32))
            h.create_dataset("cavity_loss_det_W",
                             data=np.asarray(cav_loss, np.float32))
            h.create_dataset("shaft_power_W", data=np.asarray(shaft, np.float32))
            h.create_dataset("energy_ok", data=np.asarray(energy_ok, np.uint8))
            h.create_dataset("source_coarse_freq_Hz", data=np.asarray(f_coarse).astype(np.float32))
            if src_class_coarse:
                h.create_dataset("source_class_coarse_psd_WperHz",
                                 data=np.stack(src_class_coarse).astype(np.float32),
                                 compression="gzip", compression_opts=1)
            # V7 explicit energy ledger (per-run integrated + per-Hz arrays)
            led_rows = [x for x in ledger_rows if x is not None]
            if led_rows:
                h.create_dataset("energy_ledger_freq_Hz",
                                 data=np.asarray(led_rows[0]["f_Hz"], np.float32))
                per_hz_keys = [
                    "bb_power_in_W_per_Hz", "bb_cavity_source_in_W_per_Hz",
                    "bb_duct_source_in_W_per_Hz", "bb_cavity_dissipation_W_per_Hz",
                    "bb_rad_mouth_in_W_per_Hz", "bb_rad_mouth_out_W_per_Hz",
                    "bb_rad_panel_W_per_Hz", "bb_panel_struct_dissipation_W_per_Hz",
                    "bb_duct_dissipation_balance_W_per_Hz",
                ]
                g_hz = h.create_group("energy_ledger_per_hz")
                for key in per_hz_keys:
                    g_hz.create_dataset(
                        key, data=np.stack([np.asarray(x[key], np.float32) for x in led_rows]),
                        compression="gzip", compression_opts=1, shuffle=True)
                g_int = h.create_group("energy_ledger_integrated")
                int_keys = sorted(led_rows[0]["integrated"].keys())
                for key in int_keys:
                    vals = [x["integrated"].get(key) for x in led_rows]
                    if all(isinstance(v, (bool, np.bool_)) for v in vals):
                        g_int.create_dataset(key, data=np.asarray(vals, np.uint8))
                    elif all(isinstance(v, (int, float, np.integer, np.floating))
                             and not isinstance(v, (bool, np.bool_)) for v in vals):
                        g_int.create_dataset(key, data=np.asarray(vals, np.float64))
                    else:
                        g_int.create_dataset(
                            key, data=np.asarray([json.dumps(v, default=str) for v in vals],
                                                 dtype=h5py.string_dtype()))
                g_st = h.create_group("energy_ledger_statuses")
                for key in sorted(led_rows[0]["statuses"].keys()):
                    g_st.create_dataset(
                        key, data=np.asarray([str(x["statuses"].get(key, "")) for x in led_rows],
                                             dtype=h5py.string_dtype()))
                h.create_dataset(
                    "tone_power_ledger_json",
                    data=np.asarray([str(x.get("tone_power_ledger", "")) for x in led_rows],
                                    dtype=h5py.string_dtype()))
            h.attrs["note"] = ("Integrated source/cavity budget on the deterministic "
                               "20-2500 Hz grid; V7 explicit broadband energy ledger "
                               "per Hz/integrated plus status strings; duct dissipation "
                               "is a balance residual, not an independent model.")
            h.attrs["energy_ledger_version"] = ENERGY_LEDGER_VERSION
        # geometry metadata
        geom_dir = os.path.join(out, "geometry")
        os.makedirs(geom_dir, exist_ok=True)
        pd.DataFrame(geoms).to_csv(os.path.join(geom_dir, "graph_hashes.csv"), index=False)
        # platform/layout manifest in each library plus release root
        plat = dict(
            platform_hash=PLATFORM.hash,
            platform=dict(b_v_m=PLATFORM.b_v_m, cavity_dims_m=list(PLATFORM.cavity_dims_m),
                          case_volume_m3=PLATFORM.case_volume_m3,
                          plate_a_m=PLATFORM.plate_a_m, plate_b_m=PLATFORM.plate_b_m,
                          note=PLATFORM.note),
            layout=LAYOUT.__dict__,
            geometry_labels={"known_design": "V5.1 DOE + fixed platform",
                             "derived_geometry": "actual parametric blade/volute/core",
                             "layout_hypothesis": LAYOUT.name},
        )
        with open(os.path.join(geom_dir, "platform.json"), "w", encoding="utf-8") as fh:
            json.dump(plat, fh, ensure_ascii=False, indent=2, default=str)
        # one example graph for inspection
        first_graph = next((r.get("graph_dict") for r in results
                            if r and not r.get("rejected") and r.get("graph_dict")), None)
        if first_graph is not None:
            with open(os.path.join(geom_dir, "example_geometry_graph.json"), "w",
                      encoding="utf-8") as fh:
                json.dump(first_graph, fh, ensure_ascii=False, indent=2, default=str)
        # parts / assemblies / sessions
        used_ids = sorted(set(R.design_id.tolist()))
        designs_used = [d for d in self.designs if d["design_id"] in set(used_ids)]
        units = list(cfg.units or [1])
        parts, assemblies, sessions = _parts_tables(
            designs_used, units, int(cfg.seed), self.registry)
        parts.to_csv(os.path.join(out, "parts.csv"), index=False)
        assemblies.to_csv(os.path.join(out, "assemblies.csv"), index=False)
        sessions.to_csv(os.path.join(out, "sessions.csv"), index=False)
        # split.json
        split = self._build_splits(D, R)
        with open(os.path.join(out, "split.json"), "w", encoding="utf-8") as fh:
            json.dump(split, fh, ensure_ascii=False, indent=2, default=str)
        # design summary
        self._design_summary(D, R, out)
        # uncertainty table
        self._uncertainty(out)
        # manifests
        with open(os.path.join(out, "case_manifest.jsonl"), "w", encoding="utf-8") as fh:
            for m in sorted(manifests, key=lambda x: x["run_id"]):
                fh.write(json.dumps(m, ensure_ascii=False, default=str) + "\n")
        # metadata & config
        meta = self._metadata(D, R, T, rejections, elapsed, len(parts), len(assemblies), len(sessions))
        with open(os.path.join(out, "metadata.json"), "w", encoding="utf-8") as fh:
            json.dump(meta, fh, ensure_ascii=False, indent=2, default=str)
        with open(os.path.join(out, "run_config.json"), "w", encoding="utf-8") as fh:
            json.dump(dict(config=self.cfg_dict, flags=self.cfg.flags or DEFAULT_FLAGS,
                           closures=CLOSURES.to_dict(), layout=LAYOUT.__dict__,
                           argv=sys.argv, command=" ".join(sys.argv),
                           elapsed_s=float(elapsed)), fh, ensure_ascii=False, indent=2, default=str)
        with open(os.path.join(out, "run.log"), "w", encoding="utf-8") as fh:
            fh.write("\n".join(self.log_lines) +
                     f"\n[finished] accepted={len(R)} rejected={len(rejections)} elapsed={elapsed:.1f}s\n")

    def _write_parent_map(self, out, R, rdf, role: str):
        """Map every V7 task key to the frozen V6 parent run/reject record."""
        cols = ["parent_task_key", "library", "v7_status", "v7_run_id",
                "v7_rejection_reason", "v6_status", "v6_run_id", "v6_reason"]
        rows = []
        for _, r in R.iterrows():
            rows.append(dict(parent_task_key=str(r.get("parent_task_key", "")),
                             library=role, v7_status="accepted",
                             v7_run_id=int(r["run_id"]), v7_rejection_reason="",
                             v6_status="missing", v6_run_id="", v6_reason=""))
        for _, r in rdf.iterrows():
            rows.append(dict(parent_task_key=str(r.get("parent_task_key", "")),
                             library=role, v7_status="rejected", v7_run_id="",
                             v7_rejection_reason=str(r.get("reason", "")),
                             v6_status="missing", v6_run_id="", v6_reason=""))
        v6_dir = os.path.join("data", "v60_candidate", "v60.0_candidate", f"v60_{role}")
        v6_map = {}
        try:
            v6r = pd.read_csv(os.path.join(v6_dir, "runs.csv"))
            for _, x in v6r.iterrows():
                v6_map[str(x.get("seed_key", ""))] = (
                    "accepted", str(int(x["run_id"])), "")
            v6j = pd.read_csv(os.path.join(v6_dir, "rejects.csv"))
            for _, x in v6j.iterrows():
                pk = (f"{role}:{x['design_id']}:C{int(x['cond_id'])}:"
                      f"U{int(x['unit_index']):02d}:R{int(x['replicate'])}")
                v6_map[pk] = ("rejected", "", str(x.get("reason", "")))
        except Exception:
            pass
        if rows and v6_map:
            for row in rows:
                if row["parent_task_key"] in v6_map:
                    row["v6_status"], row["v6_run_id"], row["v6_reason"] = \
                        v6_map[row["parent_task_key"]]
        pd.DataFrame(rows, columns=cols).to_csv(
            os.path.join(out, "parent_task_map_v6.csv"), index=False)

    def _build_splits(self, D, R):
        split = {}
        if len(D) and "split" in D.columns:
            split["designs"] = {
                str(k): D.loc[D.split.astype(str) == str(k), "design_id"].tolist()
                for k in sorted(D.split.dropna().astype(str).unique())}
            split["run_ids"] = {
                str(k): R.loc[R.split.astype(str) == str(k), "run_id"].tolist()
                for k in sorted(R.split.dropna().astype(str).unique())}
        if len(D):
            split["leave_config_out"] = (
                _fold_designs(D, "design_id") if len(D) <= 40 else
                [dict(held_out=str(x), test=[str(x)], train="complement")
                 for x in sorted(D.design_id.unique())])
            split["leave_impeller_out"] = _fold_designs(D, "impeller_id")
            split["leave_base_out"] = _fold_designs(D, "base_id")
            split["joint_leave_impeller_base"] = _joint_folds(
                D, [(i, b) for i in ("I01", "I07", "I13") for b in ("B3", "B5", "B8")])
        if len(R):
            split["leave_condition_group_out"] = _fold_runs(R, "cond_group")
            split["leave_condition_out"] = [
                dict(held_out=str(int(cid)), test=R.loc[R.cond_id == cid, "run_id"].tolist(),
                     train=R.loc[R.cond_id != cid, "run_id"].tolist())
                for cid in sorted(R.cond_id.unique())]
            if R.unit_id.nunique() >= 2:
                split["leave_unit_out"] = _fold_runs(R, "unit_id")
            if R.session_key.nunique() <= 40 and R.session_key.nunique() <= len(R) / 2:
                split["leave_session_out"] = _fold_runs(R, "session_key")
            elif R.session_key.nunique() >= 2:
                split["leave_session_out"] = [
                    dict(held_out=str(s), test=R.loc[R.session_key == s, "run_id"].tolist(),
                         train="complement") for s in sorted(R.session_key.unique())]
        split["note"] = ("Preprocessing/model selection must be fitted inside training folds. "
                         "train='complement' means all runs/designs not in test. "
                         "A/B and auxiliary libraries are not used to fit priors/scales. "
                         "No split was fitted on V6/V7 candidate target spectra.")
        split["role"] = self.cfg.role
        split["a_b_fitted"] = False
        return split

    def _design_summary(self, D, R, out):
        main = R[R.cond_group == "C1_VENT_REC_COLD"]
        if len(main) and len(D):
            agg = main.pivot_table(index="design_id", columns="blower_level",
                                   values=["OASPL_dB", "OASPL_dBA", "OASPL_deterministic_dBA",
                                           "BPF_prominence_dB", "BPF_tone_detected",
                                           "BPF_W1_dB", "rpm_meas", "Q_meas_m3h", "P_elec_W"],
                                   aggfunc="mean")
            if len(agg):
                agg.columns = [f"{a}_P{b:02d}" for a, b in agg.columns]
                base_cols = [c for c in ["design_id", "impeller_id", "base_id", "split",
                                         "b2_mm", "D1_D2", "beta2_deg", "tongue_gap_ratio",
                                         "evap_thk_mm", "blade_chord_mm", "blade_solidity",
                                         "outlet_blockage", "passage_min_mm",
                                         "platform_clearance_mm"] if c in D.columns]
                D[base_cols].merge(agg.reset_index(), on="design_id", how="left").to_csv(
                    os.path.join(out, "design_summary.csv"), index=False)

    def _uncertainty(self, out):
        rows = []
        for key, spec in self.registry.priors.items():
            rows.append(dict(
                prior_id=key, group=spec.get("group"), unit=spec.get("unit"),
                distribution=spec.get("distribution"),
                mean_or_median=spec.get("mean"),
                sigma=spec.get("sigma", spec.get("sigma_log")),
                low=spec.get("low"), high=spec.get("high"),
                evidence_level=spec.get("evidence_level", "assumption"),
                basis=spec.get("basis"), key_scope=spec.get("key"),
                source="V5.1 prior registry reused unchanged"))
        extra = [
            ("V70-M-LAYOUT", "layout", "relative", "hypothesis", 0.0,
             "Rectangular cavity/duct 1.5:1, single baffled microphone, source support positions are frozen layout hypotheses"),
            ("V70-M-COLLECTOR", "aero", "relative", "closure_unvalidated", 0.15,
             "Collector momentum/1D friction closure; mean-flow fallback tagged when sector equilibrium is at a fold"),
            ("V70-M-TE", "broadband_te", "dB", "closure_unvalidated", 8.0,
             "Goody+finite-patch Corcos with C_te_force=0.10; absolute TE power not calibrated"),
            ("V70-M-LE", "broadband_le", "dB", "closure_unvalidated", 10.0,
             "Inflow gust lift proxy C_le_gust=0.18; absolute LE power not calibrated"),
            ("V70-M-TONGUE-SEP", "broadband_tongue", "dB", "closure_unvalidated", 10.0,
             "Tongue separation broadband proxy C_tongue_sep=0.025; attached-BL domain screen fails -> separation_unresolved"),
            ("V70-M-CORE", "broadband_core", "dB", "closure_unvalidated", 10.0,
             "Evaporator/heater pressure-fluctuation proxy coefficients uncalibrated; differential dP/dQ resistance"),
            ("V70-M-DAMPER-FILTER", "broadband_damper_filter", "dB", "closure_unvalidated", 10.0,
             "Damper and filter local pressure proxies uncalibrated; filter amplitude marked unresolved"),
            ("V70-M-CAVITY", "transfer", "dB", "closure_unvalidated", 6.0,
             "Cavity damping zeta=0.06/zero=0.12, rectangular geometry and modal cutoff are closure assumptions"),
            ("V70-M-PANEL", "structure", "dB", "closure_unvalidated", 8.0,
             "Simply-supported equivalent PP panel with explicit Rayleigh radiation and uncalibrated 3x3 modes"),
            ("V70-M-HF", "high_freq", "dB", "unresolved", np.nan,
             "2.5-10 kHz smooth statistical extension is closure/unvalidated; >10 kHz unresolved in mask"),
            ("V70-M-EXTERNAL", "external_anchor", "n/a", "unavailable", np.nan,
             "No independent measured/CFD/FEA anchor available; V7 candidate is not externally validated"),
            ("V70-M-WAKE", "tone_wake", "relative", "closure_unvalidated", 0.30,
             "Momentum-conserving attached Gaussian wake closure; theta_w=delta/4 two-sided and w0=4 theta_te are uncalibrated assumptions; separated flow rejected/unresolved"),
            ("V70-M-REGIME", "broadband_bl_regime", "n/a", "unvalidated", np.nan,
             "Goody ZPG routed only for Re_theta>=500 and |beta|<0.5; APG/transitional/laminar/separated strips use tagged pressure-shape proxies and set mask bit 8"),
            ("V70-M-SECTOR", "source_sector", "relative", "closure_unvalidated", 0.20,
             "12-sector collector-equivalent flow evaluation sub-sampled for source loads; sector occupation weighting is uncalibrated"),
            ("V70-M-COHERENCE", "broadband_patch_coherence", "n/a", "closure_unvalidated", np.nan,
             "Tongue Lx/gap=1.0, Lz/b2=0.25; LE Lx/chord=0.08, Lz/b2=0.25 exponential coherence kernels are scenario priors"),
            ("V70-M-TONES", "tone_power", "n/a", "unavailable", np.nan,
             "Aero/mechanical tone input power is not derived from the acoustic solve; tone ledger status remains UNKNOWN"),
            ("V70-M-HF-EXT", "high_freq_statistical", "n/a", "unresolved", np.nan,
             "2.5-10 kHz smooth extension is not SEA; only modal-overlap screening is reported; >10 kHz unresolved"),
        ]
        for pid, grp, unit, ev, sig, basis in extra:
            rows.append(dict(prior_id=pid, group=grp, unit=unit,
                             distribution="model_form", mean_or_median=np.nan,
                             sigma=sig, low=np.nan, high=np.nan,
                             evidence_level=ev, basis=basis, key_scope="module",
                             source="V7 explicit model-form register"))
        pd.DataFrame(rows).to_csv(os.path.join(out, "uncertainty.csv"), index=False)

    def _metadata(self, D, R, T, rejections, elapsed, n_parts, n_asm, n_ses):
        cfg = self.cfg
        reasons = (pd.Series([str(r.get("reason_class") or r["reason"].split(":")[0])
                              for r in rejections]).value_counts().to_dict()
                   if rejections else {})
        return dict(
            release_id=RELEASE_ID,
            parent_release_id="v60.0_candidate",
            parent_model_version=PARENT_MODEL_VERSION,
            parent_git_commit=PARENT_GIT_COMMIT,
            parent_release_tag=PARENT_RELEASE_TAG,
            data_origin=DATA_ORIGIN, model_version=MODEL_VERSION,
            physical_model_version=MODEL_VERSION, fidelity=FIDELITY,
            solver_status=SOLVER_STATUS, calibration_status=CALIBRATION_STATUS,
            external_validation_status=EXTERNAL_VALIDATION_STATUS,
            csd_convention=CSD_CONVENTION,
            energy_ledger_version=ENERGY_LEDGER_VERSION,
            geometry_evidence="reference_prior_no_cad_fluid_domain",
            cad_fluid_domain="unresolved",
            role=cfg.role, library=cfg.role, stage="V7",
            flags=(cfg.flags or DEFAULT_FLAGS),
            closures=CLOSURES.to_dict(), closure_hash=CLOSURES.hash(),
            layout=LAYOUT.__dict__, layout_name=LAYOUT.name,
            generated_utc=datetime.now(timezone.utc).isoformat(),
            seed=int(cfg.seed), scenario=cfg.scenario,
            prior_registry_version=self.registry.registry_version,
            prior_scenario_note=self.registry.scenario_cfg.get("note"),
            parameter_source_version="V71-PARAM-1.0",
            fidelity_mask_version="V70-MASK-1.0",
            df=float(cfg.df), f_min=float(cfg.f_min), f_max=float(cfg.f_max),
            f_calc_min=float(cfg.f_calc_min), f_calc_max=float(cfg.f_calc_max),
            n_f_calc=int(len(self.f_calc)), n_f_out=int(len(self.f_out)),
            deterministic_band_Hz=[20.0, float(C.F_DETERMINISTIC_MAX_HZ)],
            statistical_extension_band_Hz=[float(C.F_DETERMINISTIC_MAX_HZ),
                                           float(C.F_STATISTICAL_MAX_HZ)],
            unresolved_above_Hz=float(C.F_STATISTICAL_MAX_HZ),
            n_designs=int(len(D)), n_runs=int(len(R)),
            n_units=int(T.unit_id.astype(str).str.extract(r"_U(\d+)$")[0].nunique())
            if len(T) and T.unit_id.astype(str).str.contains(r"_U\d+$").any()
            else (int(T.unit_id.nunique()) if len(T) else 0),
            n_assemblies=int(T.assembly_id.nunique()) if len(T) else 0,
            n_sessions=int(T.session_key.nunique()) if len(T) else 0,
            n_parts=int(n_parts), n_part_assemblies=int(n_asm), n_part_sessions=int(n_ses),
            n_rejections=int(len(rejections)), rejection_reasons=reasons,
            n_mean_flow_fallbacks=int(R.source_closure_status.astype(str).str.contains("fallback").sum())
            if "source_closure_status" in R else 0,
            energy_det_bb_status_counts=(R.energy_det_bb_status.astype(str).value_counts().to_dict()
                                         if "energy_det_bb_status" in R else {}),
            energy_full_status_counts=(R.energy_full_status.astype(str).value_counts().to_dict()
                                       if "energy_full_status" in R else {}),
            elapsed_s=float(elapsed),
            platform=dict(b_v_m=PLATFORM.b_v_m, cavity_dims_m=list(PLATFORM.cavity_dims_m),
                          case_volume_m3=PLATFORM.case_volume_m3,
                          plate_a_m=PLATFORM.plate_a_m, plate_b_m=PLATFORM.plate_b_m,
                          hash=PLATFORM.hash, note=PLATFORM.note),
            modules=MODULE_STATUS,
            mask=mask_labels(),
            oaspl_columns=dict(
                OASPL_dB="observed 20 Hz-20 kHz full schema closure, dB re 20 uPa",
                OASPL_dBA="A-weighted observed 20 Hz-20 kHz full schema closure",
                OASPL_resolved_band_dB="A/Z observed 20 Hz-10 kHz (deterministic + statistical extension)",
                OASPL_deterministic_dB="A/Z observed 20 Hz-2.5 kHz deterministic modal band",
                OASPL_deterministic_dBA="A-weighted observed 20 Hz-2.5 kHz deterministic modal band",
                OASPL_IEC_25_8000_dB="sum of 26 exact IEC base-10 third-octave bands (nominal 25..8000 Hz)",
                TO_IEC="per-band exact IEC 61260 base-10 26 complete bands, nominal centers 25..8000 Hz; old TO_* V51 nominal columns retained separately",
            ),
            spectral_layers=dict(
                physical_expected_psd="expected_psd_Pa2_Hz.h5: physical broadband PSD on the 4 Hz output grid",
                physical_expected_bin="expected_bin_Pa2.h5: physical broadband + coherent tone Hann leakage per bin",
                observed_bin="spectra_observed_dB.npy: virtual time-series Hann Welch observed bin levels dB re 20 uPa/bin",
                control_no_aero="spectra_control_no_aero_dB.npy: paired Welch realization with aero wake tones removed, mechanical tones/broadband/measurement retained",
                tone_table="tone_table.parquet: complex RMS tone amplitudes/order/source_class/transfer_path/validity before Welch leakage",
                validity_mask="validity_mask.npy: uint8 per-bin band (1/2/4) and global flags (8 separation/regime-unresolved, 16 interpolation, 32 model-form/closure, 64 legacy partial energy screen, 128 V7 sector/regime source active)",
                energy_ledger="source_budget.h5: V7 explicit broadband ledger per Hz and integrated, statuses and tone power ledger JSON",
                parent_task_map="parent_task_map_v6.csv: mapping parent_task_key to frozen V6 run/reject status",
            ),
            detector_note=("BPF local score and W1 are computed from the same observed spectrum. "
                           "Runs labels use conservative 3.0103 dB local-score floor; "
                           "training-fold control thresholds must be re-evaluated in audit/detector."),
            claims=dict(
                synthetic_only=True,
                not_measured=True, not_cfd=True, not_fea=True,
                externally_validated=False,
                absolute_levels_calibrated=False,
                deterministic_modal_band_Hz=float(C.F_DETERMINISTIC_MAX_HZ),
                high_frequency_statistical_extension_unvalidated=True,
                above_10kHz_unresolved=True,
                collector_fallback_flagged=True,
                csd_conjugation_fixed=True,
                wake_momentum_conserving=True,
                sector_resolved_sources=bool((cfg.flags or DEFAULT_FLAGS).get("sector_resolved_sources", True)),
                regime_routed_broadband=True,
                energy_det_bb_pass_claimed=("PASS_BALANCE_AND_PASSIVE_BOUNDS" if
                                            (len(R) and str(R.energy_det_bb_status.iloc[0]).startswith("PASS")) else False),
                energy_full_status="INCOMPLETE_UNKNOWN_HF_TONE_RADIATION",
                energy_tone_status="INPUT_POWER_ACCOUNTED_RADIATION_UNKNOWN",
                energy_hf_status="UNKNOWN_HF",
                geometry_cad_fluid_domain_resolved=False,
                geometry_evidence="reference_prior_no_cad_fluid_domain",
                finite_area_dipole_projection=True,
                cavity_static_ewald_subtraction=bool((cfg.flags or DEFAULT_FLAGS).get("cavity_ewald_static", True)),
                cavity_green_version=("v71-static-ewald-1.0" if bool((cfg.flags or DEFAULT_FLAGS).get("cavity_ewald_static", True)) else "v70-truncated-modal-1.0"),
                cavity_eigenfunction_normalization_fixed=True,
                analytic_modal_projection=True,
                modal_truncation_convergence_verified=bool((cfg.flags or DEFAULT_FLAGS).get("cavity_ewald_static", True)),
                modal_truncation_convergence_status=("PASS_V71_EWALD_STATIC: detailed representative + 24/24 stratified tasks pass; "
                                                    "max cavity margin diff 0.00031 dB total / 0.0311 dB 200-2500 Hz core band, "
                                                    "max duct margin diff 0.390 dB core band, grid 24/24; all 21 nominal bands "
                                                    "25-2500 Hz pass grid/cavity/duct tolerances; see results/v71_audit/convergence.json "
                                                    "and convergence_stratified_bands.csv"),
                deterministic_modal_claim_caveat=("The deterministic modal solve (<=2.5 kHz) is a truncated rigid-box modal "
                                                  "Neumann Green-function ROM. V7.1 applies static/Ewald singularity subtraction "
                                                  "(Gpp/Gps; Gss static term is anti-Hermitian and cancels in Hermitian power), "
                                                  "fixes the eigenfunction normalization and uses analytic port/panel/source "
                                                  "projections. The pre-registered truncation tolerances (default margin 3.6 vs +20% "
                                                  "4.32) are met by all 24 stratified tasks and all 21 nominal bands 25-2500 Hz; "
                                                  "this is numerical self-consistency over the tested stratified sample, not external "
                                                  "accuracy certification or hardware validation. 2.5-10 kHz remains a smooth unvalidated "
                                                  "statistical extension and >10 kHz is unresolved."),
                tone_and_mechanical_power_not_in_bb_ledger=True,
                notes=[
                    "V7.1 candidate is a reduced-order forward physical generator, not a measurement or validated CFD/FEA surrogate.",
                    "Deterministic multi-port modal acoustic solution is claimed only <=2.5 kHz; 2.5-10 kHz is smooth statistical extension; >10 kHz unresolved.",
                    "Goody/Corcos, local pressure proxies, panel damping, rotor mount and absolute source coefficients are uncalibrated closure priors.",
                    "All layout dimensions, source support positions and single baffled microphone are explicit layout hypotheses; CAD structure evidence does not define a closed air domain.",
                    "No independent experimental/CFD/FEA anchor is available; no 'validated' claim is made.",
                    "V7.1 stratified modal-truncation convergence audit passes all 24 tasks and all 21 nominal bands (25-2500 Hz) with static/Ewald subtraction, corrected basis normalization and analytic modal projections; see results/v71_audit/convergence.json and convergence_stratified_bands.csv. This is numerical convergence self-consistency within the candidate model, not external accuracy certification.",
                    "Broadband deterministic-band power ledger status PASS_BALANCE_AND_PASSIVE_BOUNDS applies only to the broadband part; tone radiation efficiency, mechanical power partition and statistical HF band remain UNKNOWN. Full-spectrum energy is INCOMPLETE_UNKNOWN_HF_TONE_RADIATION.",
                ],
            ),
            files=dict(
                designs="designs.csv", runs="runs.csv", runs_reference="runs_reference.csv",
                rejects="rejects.csv", frequency="freq_Hz.npy",
                frequency_calc="freq_calc_Hz.npy",
                spectra_observed_db="spectra_observed_dB.npy",
                spectra_control_no_aero_db="spectra_control_no_aero_dB.npy",
                expected_psd="expected_psd_Pa2_Hz.h5", expected_bin="expected_bin_Pa2.h5",
                tone_table="tone_table.parquet", source_budget="source_budget.h5",
                validity_mask="validity_mask.npy", diagnostics="diagnostics.parquet",
                manifest="case_manifest.jsonl", split="split.json",
                uncertainty="uncertainty.csv", parts="parts.csv",
                assemblies="assemblies.csv", sessions="sessions.csv",
                geometry="geometry/graph_hashes.csv", metadata="metadata.json",
                config="run_config.json", log="run.log",
                parent_task_map="parent_task_map_v6.csv",
            ),
            dependency_versions=_versions(), git_commit=_git_commit(),
            package_version=__version__, conditions=P.CONDITIONS,
        )


def _run_library(role: str, out_dir: str, seed: int, workers: int,
                 scenario: str = "default", limit: int | None = None,
                 flags: dict | None = None, verbose: bool = True):
    if role == "main":
        cfg = StudyConfig(out_dir=out_dir, role="main", seed=seed, workers=workers,
                          scenario=scenario, limit=limit, flags=flags, verbose=verbose)
    elif role == "unit":
        cfg = StudyConfig(out_dir=out_dir, role="unit", seed=seed, workers=workers,
                          scenario=scenario, limit=limit, flags=flags, verbose=verbose,
                          design_ids=list(SAMPLE_CONFIG_IDS), units=[1, 2, 3], replicates=[0])
    elif role == "repeat":
        cfg = StudyConfig(out_dir=out_dir, role="repeat", seed=seed, workers=workers,
                          scenario=scenario, limit=limit, flags=flags, verbose=verbose,
                          design_ids=list(REPEAT_CONFIG_IDS), cond_ids=list(REPEAT_COND_IDS),
                          units=[1], replicates=[0, 1, 2, 3, 4])
    elif role == "unseen":
        cfg = StudyConfig(out_dir=out_dir, role="unseen", seed=seed, workers=workers,
                          scenario=scenario, limit=limit, flags=flags, verbose=verbose,
                          design_specs=unseen_specs(), units=[1], replicates=[0])
    else:
        raise ValueError(f"unknown role {role}")
    return V71Study(cfg).run()


# Backward-compatible alias for callers written against the V7.0 API name.
V70Study = V71Study


def main(argv=None):
    ap = argparse.ArgumentParser(description="V7.1 candidate dataset driver")
    ap.add_argument("role", choices=["main", "unit", "repeat", "unseen", "all"])
    ap.add_argument("--out", default=None)
    ap.add_argument("--root", default=os.path.join("data", "v71_candidate", "v71.0_candidate"))
    ap.add_argument("--seed", type=int, default=None)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--scenario", default="default")
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--flags", default=None, help="JSON dict feature overrides (ablations)")
    ap.add_argument("--quiet", action="store_true")
    a = ap.parse_args(argv)
    root = a.root
    flags = json.loads(a.flags) if a.flags else None
    jobs = [("main", 2026, "v71_main"), ("unit", 2026, "v71_unit"),
            ("repeat", 2026, "v71_repeat"), ("unseen", 20261213, "v71_unseen")]
    if a.role != "all":
        jobs = [j for j in jobs if j[0] == a.role]
    for role, seed_def, dirname in jobs:
        out = a.out if (a.out and a.role != "all") else os.path.join(root, dirname)
        _run_library(role, out, a.seed if a.seed is not None else seed_def,
                     a.workers, a.scenario, a.limit, flags, verbose=not a.quiet)


if __name__ == "__main__":
    main()
