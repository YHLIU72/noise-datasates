"""Parent study runner and dataset writer for V5.1-S."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass, asdict
import json
import os
import shutil
import sys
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
from ..configs import platform as P
from ..configs.fidelity import (
    CLOSURE, UNRESOLVED, FIDELITY_LABELS, MODULE_FIDELITY_DEFAULT, V51_META,
    flags_for_stage,
)
from ..geometry.factory import PLATFORM, build_flow, build_geometry
from ..stochastic.frozen_reference import load_frozen
from ..stochastic.realize import Realizer, part_design_ids
from ..stochastic.registry import PriorRegistry
from ..structure.rayleigh import build_panel_basis, modal_properties
from .common import (
    CONDITION_VERSION, FIDELITY_MASK_VERSION, PARAMETER_SOURCE_VERSION,
    _attach_nominal_geometry, _canon, _file_sha, _geom_inputs, _git_commit,
    _scalar_dict, _sha, _versions, make_designs,
)
from .worker import worker_init, worker_task

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEFAULT_FROZEN = os.path.join(HERE, "configs", "frozen_reference.json")
DEFAULT_PRIORS = os.path.join(HERE, "configs", "prior_registry.json")


@dataclass
class StudyConfig:
    out_dir: str = os.path.join("data", "v51", "v51_main")
    stage: str = "M5"
    seed: int = 2026
    scenario: str = "default"
    role: str = "main"
    library: str | None = None
    df: float = 4.0
    f_min: float = 20.0
    f_max: float = 20000.0
    f_calc_min: float = 16.0
    f_calc_max: float = 22500.0
    limit: int | None = None
    workers: int = 1
    verbose: bool = True
    design_specs: list[dict] | None = None
    design_ids: list[str] | None = None
    cond_ids: list[int] | None = None
    units: list[int] | None = None
    replicates: list[int] | None = None
    nominal_cache_dir: str | None = None
    geometry_policy_override: str | None = None
    flag_overrides: dict | None = None
    frozen_path: str | None = None
    registry_path: str | None = None
    max_workers_cap: int = 48


def _cfg_dict(cfg: StudyConfig) -> dict:
    d = asdict(cfg)
    d["frozen_path"] = cfg.frozen_path or DEFAULT_FROZEN
    return d


def _fold_designs(D: pd.DataFrame, col: str) -> list[dict]:
    folds = []
    ids = D.design_id.tolist()
    for val in sorted(D[col].dropna().unique()):
        test = D.loc[D[col] == val, "design_id"].tolist()
        train = [x for x in ids if x not in set(test)]
        folds.append(dict(held_out=str(val), test=test, train=train))
    return folds


def _fold_runs(R: pd.DataFrame, col: str) -> list[dict]:
    folds = []
    ids = R.run_id.tolist()
    for val in sorted(R[col].dropna().unique()):
        test = R.loc[R[col] == val, "run_id"].tolist()
        tset = set(test)
        train = [x for x in ids if x not in tset]
        folds.append(dict(held_out=str(val), test=test, train=train))
    return folds


def _joint_folds(D: pd.DataFrame, pairs: list[tuple[str, str]]) -> list[dict]:
    folds = []
    all_ids = D.design_id.tolist()
    for imp, base in pairs:
        test = D.loc[(D.impeller_id == imp) & (D.base_id == base), "design_id"].tolist()
        if not test:
            continue
        exclude = set(D.loc[(D.impeller_id == imp) | (D.base_id == base), "design_id"].tolist())
        train = [x for x in all_ids if x not in exclude]
        excluded = [x for x in all_ids if x in exclude and x not in set(test)]
        folds.append(dict(held_out=f"{imp}+{base}", test=test, train=train,
                          excluded_designs=excluded))
    return folds


def _parts_tables(designs: list[dict], units: list[int], seed: int,
                  registry: PriorRegistry) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    realizer = Realizer(seed, registry)
    parts = {}
    assemblies = []
    sessions = {}
    for d in designs:
        for u in units:
            asm = realizer.assembly(d, u)
            ses = realizer.session(d["design_id"], u)
            for p in (asm.impeller_part, asm.volute_part, asm.core_part, asm.case_part):
                if p.part_id in parts:
                    continue
                row = dict(
                    part_instance_id=p.part_id, part_type=p.part_type,
                    part_design_id=p.design_id, unit_index=int(p.unit_index),
                    part_hash=p.hash,
                    params_json=json.dumps(p.params, sort_keys=True, default=str),
                )
                if p.blades is not None:
                    row["blades_json"] = json.dumps(
                        {k: np.asarray(v, float).round(6).tolist()
                         for k, v in p.blades.items()}, separators=(",", ":"))
                else:
                    row["blades_json"] = ""
                for k, v in p.params.items():
                    if isinstance(v, (float, int, bool, np.floating, np.integer)):
                        row[k] = v
                parts[p.part_id] = row
            assemblies.append(dict(
                assembly_id=asm.assembly_id, design_id=asm.design_id,
                unit_id=asm.unit_id, unit_index=int(asm.unit_index),
                impeller_part_id=asm.impeller_part.part_id,
                volute_part_id=asm.volute_part.part_id,
                core_part_id=asm.core_part.part_id,
                case_part_id=asm.case_part.part_id,
                assembly_hash=asm.hash,
                gap_assembly_mm=asm.params["gap_assembly_mm"],
                mount_stiffness_rel=asm.params["mount_stiffness_rel"],
                has_2x=bool(asm.params["has_2x"]),
                f2x_ratio=asm.params["f2x_ratio"],
                phase_2x_rad=asm.params["phase_2x_rad"],
                params_json=json.dumps(asm.params, sort_keys=True, default=str),
            ))
            if ses.session_key not in sessions:
                sessions[ses.session_key] = dict(
                    session_id=ses.session_id, session_key=ses.session_key,
                    design_id=d["design_id"], unit_id=f"{d['design_id']}_U{u:02d}",
                    params_json=json.dumps(ses.params, sort_keys=True, default=str),
                    **{k: v for k, v in ses.params.items()},
                )
    return (pd.DataFrame(list(parts.values())),
            pd.DataFrame(assemblies),
            pd.DataFrame(list(sessions.values())))


class V51Study:
    def __init__(self, cfg: StudyConfig):
        self.cfg = cfg
        if not cfg.library:
            cfg.library = cfg.role
        d = _cfg_dict(cfg)
        self.cfg_dict = d
        self.f_calc = np.arange(cfg.f_calc_min, cfg.f_calc_max + 1e-9, cfg.df)
        self.f_out = np.arange(cfg.f_min, cfg.f_max + 1e-9, cfg.df)
        self.out_mask = ((self.f_calc >= cfg.f_min - 1e-9) &
                         (self.f_calc <= cfg.f_max + 1e-9))
        if not np.allclose(self.f_out, self.f_calc[self.out_mask]):
            raise ValueError("frequency grid mismatch")
        ov = dict(cfg.flag_overrides or {})
        if cfg.geometry_policy_override:
            ov["geometry_policy"] = cfg.geometry_policy_override
        self.flags = flags_for_stage(cfg.stage, ov)
        self.policy = self.flags["geometry_policy"]
        self.registry = PriorRegistry(path=cfg.registry_path, scenario=cfg.scenario)
        self.frozen = load_frozen(cfg.frozen_path or DEFAULT_FROZEN)
        self.frozen_policy = self.frozen["policies"][self.policy]
        self.f_calc_hash = _sha({"f": self.f_calc.tolist()})[:16]
        self.designs: list[dict] = []
        self.units: list[int] = list(cfg.units or [1])
        self.replicates: list[int] = list(cfg.replicates or [0])
        self.cond_ids = list(cfg.cond_ids) if cfg.cond_ids is not None else None
        self.log_lines: list[str] = []

    def log(self, msg: str):
        self.log_lines.append(f"[{datetime.now(timezone.utc).isoformat()}] {msg}")
        if self.cfg.verbose:
            print(msg, flush=True)

    def build_designs(self) -> list[dict]:
        all_designs = make_designs(self.cfg.design_specs)
        if self.cfg.design_ids is not None:
            wanted = set(self.cfg.design_ids)
            all_designs = [d for d in all_designs if d["design_id"] in wanted]
        basis = build_panel_basis(PLATFORM.plate_a_m, PLATFORM.plate_b_m,
                                  n_max=8, n_grid=12)
        cond_ref = next((c for c in P.CONDITIONS if c["cond_id"] == 6), P.CONDITIONS[0])
        for d in all_designs:
            ids = part_design_ids(d)
            d["impeller_design_id"] = ids["impeller_design_id"]
            d["volute_design_id"] = ids["volute_design_id"]
            d["core_design_id"] = ids["core_design_id"]
            d["case_design_id"] = ids["case_design_id"]
            d["impeller_part_design_id"] = ids["impeller_design_id"]
            d["volute_part_design_id"] = ids["volute_design_id"]
            d["core_part_design_id"] = ids["core_design_id"]
            d["case_part_design_id"] = ids["case_design_id"]
            geom, volute, fit_ok, note = build_geometry(d, self.policy)
            if volute is None:
                d["geometry_ok"] = False
                d["geometry_note"] = note or "geometry failed"
                d["cad_hash"] = _sha(_geom_inputs(d))[:16]
                d["geometry_hash"] = d["cad_hash"]
                self.designs.append(d)
                continue
            try:
                flow_ref = build_flow(d, cond_ref, geom, volute, self.policy)
            except Exception as exc:
                d["geometry_ok"] = False
                d["geometry_note"] = f"flow_ref:{type(exc).__name__}:{exc}"
                d["cad_hash"] = _sha(_geom_inputs(d))[:16]
                d["geometry_hash"] = d["cad_hash"]
                self.designs.append(d)
                continue
            modal = modal_properties(
                basis, float(d["case_wall_mm"]), rib_factor=float(d["case_rib_factor"]),
                zeta0=0.03, E_rel=1.0, damping_rel=1.0, mount_stiffness_rel=1.0)
            _attach_nominal_geometry(d, geom, volute, flow_ref, modal, PLATFORM)
            d["geometry_ok"] = bool(fit_ok and geom.geometry_ok)
            d["geometry_note"] = note or geom.geometry_note or ""
            d["fit_ok"] = bool(fit_ok)
            d["geometry_policy"] = self.policy
            d["stage"] = self.cfg.stage
            self.designs.append(d)
        self.designs_by_id = {d["design_id"]: d for d in self.designs}
        self.log(f"built {len(self.designs)} nominal designs under {self.policy}")
        return self.designs

    def make_tasks(self) -> list[dict]:
        conds = P.CONDITIONS
        if self.cond_ids is not None:
            wanted = set(int(x) for x in self.cond_ids)
            conds = [c for c in conds if int(c["cond_id"]) in wanted]
        tasks = []
        for d in self.designs:
            for u in self.units:
                for c in conds:
                    for r in self.replicates:
                        tasks.append(dict(
                            design=d, cond=dict(c), unit_index=int(u),
                            replicate=int(r), role=self.cfg.role,
                            compute_nominal=bool(
                                self.cfg.stage == "M5"
                                and not self.cfg.nominal_cache_dir
                                and self.cfg.role != "ablation"),
                        ))
        if self.cfg.limit is not None:
            tasks = tasks[: int(self.cfg.limit)]
        return tasks

    def _load_nominal_cache(self):
        if not self.cfg.nominal_cache_dir:
            return None, None
        path = os.path.join(self.cfg.nominal_cache_dir, "spectra_nominal_expected_Pa2.npy")
        idx_path = os.path.join(self.cfg.nominal_cache_dir, "nominal_index.csv")
        if not (os.path.isfile(path) and os.path.isfile(idx_path)):
            raise FileNotFoundError(f"nominal cache missing in {self.cfg.nominal_cache_dir}")
        arr = np.load(path, mmap_mode="r")
        idx = pd.read_csv(idx_path)
        lookup = {(str(r.design_id), int(r.cond_id)): int(r.nominal_index)
                  for r in idx.itertuples()}
        return arr, lookup

    def run(self):
        cfg = self.cfg
        t0 = time.time()
        os.makedirs(cfg.out_dir, exist_ok=True)
        log_path = os.path.join(cfg.out_dir, "run.log")
        self.build_designs()
        tasks = self.make_tasks()
        self.log(f"stage={cfg.stage} role={cfg.role} tasks={len(tasks)} "
                 f"workers={cfg.workers} seed={cfg.seed} scenario={cfg.scenario}")

        nom_arr, nom_lookup = self._load_nominal_cache()
        if nom_lookup is not None:
            for t in tasks:
                key = (t["design"]["design_id"], int(t["cond"]["cond_id"]))
                t["nominal_idx"] = nom_lookup.get(key, -1)
                t["compute_nominal"] = bool(t["nominal_idx"] < 0 and cfg.stage == "M5")
        else:
            for t in tasks:
                t["nominal_idx"] = -1

        results = []
        if cfg.workers <= 1:
            worker_init(self.cfg_dict)
            for i, t in enumerate(tasks):
                res = worker_task(t)
                res["_task"] = t
                results.append(res)
                if cfg.verbose and (i + 1) % max(1, len(tasks) // 10) == 0:
                    self.log(f"tasks {i + 1}/{len(tasks)} {time.time() - t0:.1f}s")
        else:
            nworkers = min(int(cfg.workers), int(cfg.max_workers_cap), len(tasks))
            with ProcessPoolExecutor(max_workers=nworkers, initializer=worker_init,
                                     initargs=(self.cfg_dict,)) as ex:
                fut = {ex.submit(worker_task, t): t for t in tasks}
                done = 0
                for f in as_completed(fut):
                    res = f.result()
                    res["_task"] = fut[f]
                    results.append(res)
                    done += 1
                    if cfg.verbose and (done % max(1, len(tasks) // 20) == 0 or done == len(tasks)):
                        self.log(f"tasks {done}/{len(tasks)} {time.time() - t0:.1f}s")
        # preserve task order
        order = {id(t): i for i, t in enumerate(tasks)}
        results.sort(key=lambda r: order[id(r["_task"])])

        rows, refs, manifests, rejections = [], [], [], []
        P_nom, P_act, P_virt, P_obs, masks = [], [], [], [], []
        src_coarse, op_snaps = [], []
        run_id = 0
        for res in results:
            t = res["_task"]
            if res.get("rejected"):
                rejections.append(res["rejection"])
                continue
            if cfg.stage == "M5":
                if nom_lookup is not None and t.get("nominal_idx", -1) >= 0:
                    Pn = np.asarray(nom_arr[int(t["nominal_idx"])], dtype=np.float32)
                else:
                    Pn = res.get("P_nominal_out")
                if Pn is None and cfg.role == "ablation":
                    Pn = np.full(len(self.f_out), np.nan, dtype=np.float32)
                if Pn is None:
                    rejections.append(dict(
                        design_id=t["design"]["design_id"],
                        cond_id=int(t["cond"]["cond_id"]),
                        unit_index=int(t["unit_index"]),
                        replicate=int(t["replicate"]), stage=cfg.stage,
                        reason=f"nominal_layer_missing:{res.get('nominal_error')}"))
                    continue
            else:
                Pn = res.get("P_nominal_out")
                if Pn is None:
                    Pn = np.full(len(self.f_out), np.nan, dtype=np.float32)
            row = dict(res["row"])
            ref = dict(res["ref"])
            man = dict(res["manifest"])
            row["run_id"] = run_id
            ref["run_id"] = run_id
            man["run_id"] = run_id
            rows.append(row)
            refs.append(ref)
            manifests.append(man)
            P_nom.append(Pn)
            P_act.append(res["P_actual_out"])
            P_virt.append(res["P_virtual_expected_out"])
            P_obs.append(res["P_obs_dB"])
            masks.append(res["mask_out"])
            src_coarse.append(res["src_coarse"])
            op_snaps.append(res["op_snap"])
            run_id += 1

        if not rows:
            rej_path = os.path.join(cfg.out_dir, "rejections.csv")
            pd.DataFrame(rejections, columns=[
                "design_id", "cond_id", "unit_index", "replicate", "stage", "reason"
            ]).to_csv(rej_path, index=False)
            with open(log_path, "w", encoding="utf-8") as fh:
                fh.write("\n".join(self.log_lines) + "\n")
            raise RuntimeError(f"No accepted runs; see {rej_path}")

        self._save(rows, refs, manifests, rejections, P_nom, P_act, P_virt,
                   P_obs, masks, src_coarse, op_snaps, time.time() - t0)
        with open(log_path, "w", encoding="utf-8") as fh:
            fh.write("\n".join(self.log_lines) +
                     f"\n[finished] accepted={len(rows)} rejected={len(rejections)} "
                     f"elapsed={time.time() - t0:.1f}s\n")
        self.log(f"done: accepted={len(rows)} rejected={len(rejections)} "
                 f"-> {cfg.out_dir} ({time.time() - t0:.1f}s)")
        return rows, refs

    def _save(self, rows, refs, manifests, rejections, P_nom, P_act, P_virt,
              P_obs, masks, src_coarse, op_snaps, elapsed):
        cfg = self.cfg
        out = cfg.out_dir
        os.makedirs(out, exist_ok=True)
        accepted_ids = sorted({r["design_id"] for r in rows})
        D = pd.DataFrame([_scalar_dict(d) for d in self.designs
                          if d["design_id"] in set(accepted_ids)])
        id_cols = [c for c in ("design_id", "impeller_id", "base_id", "split")
                   if c in D.columns]
        D = D[id_cols + [c for c in D.columns if c not in id_cols]]
        R = pd.DataFrame(rows).sort_values("run_id").reset_index(drop=True)
        T = pd.DataFrame(refs).sort_values("run_id").reset_index(drop=True)
        D.to_csv(os.path.join(out, "designs.csv"), index=False)
        R.to_csv(os.path.join(out, "runs.csv"), index=False)
        T.to_csv(os.path.join(out, "runs_reference.csv"), index=False)
        rej_cols = ["design_id", "cond_id", "unit_index", "replicate", "stage", "reason"]
        pd.DataFrame(rejections, columns=rej_cols).to_csv(
            os.path.join(out, "rejections.csv"), index=False)
        np.save(os.path.join(out, "freq_Hz.npy"), self.f_out.astype(np.float32))
        nom_stack = np.stack(P_nom).astype(np.float32)
        act_stack = np.stack(P_act).astype(np.float32)
        virt_stack = np.stack(P_virt).astype(np.float32)
        obs_stack = np.stack(P_obs).astype(np.float32)
        mask_stack = np.stack(masks).astype(np.uint8)
        np.save(os.path.join(out, "spectra_nominal_expected_Pa2.npy"), nom_stack)
        np.save(os.path.join(out, "spectra_actual_expected_Pa2.npy"), act_stack)
        np.save(os.path.join(out, "spectra_virtual_expected_Pa2.npy"), virt_stack)
        np.save(os.path.join(out, "spectra_virtual_instrument_dB.npy"), obs_stack)
        np.save(os.path.join(out, "spectra_measured_dB.npy"), obs_stack)
        np.save(os.path.join(out, "spectra_fidelity_mask.npy"), mask_stack)
        # nominal cache index (unique per design/cond for main)
        if cfg.library == "main" or cfg.role == "main":
            idx_rows = [dict(design_id=r["design_id"], cond_id=int(r["cond_id"]),
                             nominal_index=int(r["run_id"])) for r in rows]
            pd.DataFrame(idx_rows).drop_duplicates(
                subset=["design_id", "cond_id"]).to_csv(
                os.path.join(out, "nominal_index.csv"), index=False)
        with open(os.path.join(out, "case_manifest.jsonl"), "w", encoding="utf-8") as fh:
            for m in sorted(manifests, key=lambda x: x["run_id"]):
                fh.write(json.dumps(m, ensure_ascii=False, default=str) + "\n")
        # parts / assemblies / sessions (latent stages)
        if self.flags["latent_policy"] == "hierarchical_priors":
            designs_used = [d for d in self.designs if d["design_id"] in set(accepted_ids)]
            parts, assemblies, sessions = _parts_tables(
                designs_used, self.units, int(cfg.seed), self.registry)
            parts.to_csv(os.path.join(out, "parts.csv"), index=False)
            assemblies.to_csv(os.path.join(out, "assemblies.csv"), index=False)
            sessions.to_csv(os.path.join(out, "sessions.csv"), index=False)
            n_parts, n_asm, n_ses = len(parts), len(assemblies), len(sessions)
        else:
            pd.DataFrame(columns=["part_instance_id", "part_type", "part_design_id",
                                  "unit_index", "part_hash", "params_json",
                                  "blades_json"]).to_csv(os.path.join(out, "parts.csv"), index=False)
            pd.DataFrame(columns=["assembly_id", "design_id", "unit_id",
                                  "assembly_hash"]).to_csv(os.path.join(out, "assemblies.csv"), index=False)
            pd.DataFrame(columns=["session_id", "session_key", "design_id",
                                  "params_json"]).to_csv(os.path.join(out, "sessions.csv"), index=False)
            n_parts = n_asm = n_ses = 0
        # splits
        split = self._build_splits(D, R)
        with open(os.path.join(out, "split.json"), "w", encoding="utf-8") as fh:
            json.dump(split, fh, ensure_ascii=False, indent=2, default=str)
        # design summary
        self._design_summary(D, R, out)
        # HDF5 archives
        self._save_hdf5(out, R, src_coarse, op_snaps, D)
        # uncertainty table
        self._uncertainty(out)
        # copy frozen reference and prior registry
        frozen_src = cfg.frozen_path or DEFAULT_FROZEN
        priors_src = cfg.registry_path or DEFAULT_PRIORS
        if os.path.isfile(frozen_src):
            shutil.copyfile(frozen_src, os.path.join(out, "frozen_reference.json"))
        if os.path.isfile(priors_src):
            shutil.copyfile(priors_src, os.path.join(out, "prior_registry.json"))
        meta = self._metadata(rows, D, T, rejections, elapsed, n_parts, n_asm, n_ses)
        with open(os.path.join(out, "metadata.json"), "w", encoding="utf-8") as fh:
            json.dump(meta, fh, ensure_ascii=False, indent=2, default=str)
        with open(os.path.join(out, "run_config.json"), "w", encoding="utf-8") as fh:
            json.dump(dict(config=_cfg_dict(cfg), flags=self.flags,
                           argv=sys.argv, command=" ".join(sys.argv),
                           elapsed_s=elapsed), fh, ensure_ascii=False, indent=2, default=str)

    def _build_splits(self, D: pd.DataFrame, R: pd.DataFrame) -> dict:
        role = self.cfg.role
        split = {}
        if len(D) and "split" in D.columns:
            sp = {k: D.loc[D.split == k, "design_id"].tolist()
                  for k in ("train", "val", "test")}
            sp_runs = {k: R.loc[R.split == k, "run_id"].tolist()
                       for k in ("train", "val", "test")}
            split["designs"] = sp
            split["run_ids"] = sp_runs
        if len(D):
            split["leave_config_out"] = _fold_designs(D, "design_id") if len(D) <= 40 else None
            if split["leave_config_out"] is None:
                # compact: for main 117 configs list test design ids only; train is complement
                split["leave_config_out"] = [
                    dict(held_out=str(x), test=[str(x)], train="complement")
                    for x in sorted(D.design_id.unique())
                ]
            split["leave_impeller_out"] = _fold_designs(D, "impeller_id")
            split["leave_base_out"] = _fold_designs(D, "base_id")
            pairs = [(i, b) for i in ("I01", "I07", "I13")
                     for b in ("B3", "B5", "B8")]
            split["joint_leave_impeller_base"] = _joint_folds(D, pairs)
        if len(R):
            split["leave_condition_group_out"] = _fold_runs(R, "cond_group")
            split["leave_condition_out"] = [
                dict(held_out=str(int(cond_id)),
                     test=R.loc[R.cond_id == cond_id, "run_id"].tolist(),
                     train=R.loc[R.cond_id != cond_id, "run_id"].tolist())
                for cond_id in sorted(R.cond_id.unique())
            ]
            if R.unit_id.nunique() >= 2:
                split["leave_unit_out"] = _fold_runs(R, "unit_id")
            if R.session_key.nunique() <= 40 and R.session_key.nunique() <= len(R) / 2:
                split["leave_session_out"] = _fold_runs(R, "session_key")
            elif R.session_key.nunique() >= 2:
                # derive session folds by session key without duplicating large train lists
                split["leave_session_out"] = [
                    dict(held_out=str(s), test=R.loc[R.session_key == s, "run_id"].tolist(),
                         train="complement")
                    for s in sorted(R.session_key.unique())
                ]
        split["note"] = (
            "Preprocessing and hyperparameter selection must be fitted inside each "
            "training fold.  `train='complement'` means all runs/designs not in test.  "
            "A/B and auxiliary libraries are not used to fit priors or scales.")
        split["role"] = role
        split["a_b_fitted"] = False
        return split

    def _design_summary(self, D, R, out):
        ref_group = "C1_VENT_REC_COLD"
        main = R[R.cond_group == ref_group]
        if len(main) and len(D):
            agg = main.pivot_table(index="design_id", columns="blower_level",
                                   values=["OASPL_dB", "OASPL_dBA",
                                           "BPF_prominence_dB", "rpm_meas",
                                           "Q_meas_m3h", "P_elec_W"],
                                   aggfunc="mean")
            if len(agg):
                agg.columns = [f"{a}_P{b:02d}" for a, b in agg.columns]
                base_cols = [c for c in [
                    "design_id", "impeller_id", "base_id", "split", "b2_mm",
                    "D1_D2", "beta2_deg", "tongue_gap_ratio", "evap_thk_mm",
                    "blade_chord_mm", "blade_solidity", "outlet_blockage",
                    "passage_min_mm", "platform_clearance_mm"] if c in D.columns]
                summ = D[base_cols].merge(agg.reset_index(), on="design_id", how="left")
                summ.to_csv(os.path.join(out, "design_summary.csv"), index=False)

    def _save_hdf5(self, out, R, src_coarse, op_snaps, D):
        if h5py is None:
            raise RuntimeError(f"h5py required: {_H5_ERR}")
        names = ["trailing_edge", "leading_edge", "vortex", "core", "motor"]
        coarse_f = np.geomspace(64.0, 20000.0, 256)
        with h5py.File(os.path.join(out, "sources.h5"), "w") as h:
            h.create_dataset("f_coarse_Hz", data=coarse_f.astype(np.float32))
            h.create_dataset("source_names", data=np.array(names, dtype="S32"))
            h.create_dataset("run_id", data=R.run_id.to_numpy(np.int32))
            h.create_dataset("source_psd_W_per_Hz",
                             data=np.stack(src_coarse).astype(np.float32))
            for k in names:
                col = f"source_{k}_W"
                if col in R:
                    h.create_dataset(f"source_total_{k}_W",
                                     data=R[col].to_numpy(np.float32))
            h.attrs["note"] = (
                "source_psd_W_per_Hz[i,j,k] is the V5.1-S source sound-power "
                "spectral density for mechanism j at f_coarse_Hz[k].  TE/LE are "
                "A1 reference-scaled closures; core/vortex/motor are independent "
                "budgets (M2+).  Mechanisms are incoherent across mechanisms, "
                "while TE TE patches use a Corcos CSD and common-source paths are "
                "combined coherently before squaring.")
        op_idx = np.linspace(0, len(self.f_calc) - 1, 512).astype(int)
        with h5py.File(os.path.join(out, "operators.h5"), "w") as h:
            h.create_dataset("f_operator_Hz",
                             data=self.f_calc[op_idx].astype(np.float32))
            h.create_dataset("run_id", data=R.run_id.to_numpy(np.int32))
            for key in ("H_out", "H_in", "H_case", "H_core", "Z_cav"):
                h.create_dataset(key, data=np.stack(
                    [d[key] for d in op_snaps]).astype(np.complex64))
            h.attrs["note"] = (
                "H_* are microphone pressure per unit cavity volume velocity "
                "(Pa/(m3/s)) using unified RMS conventions (M3+): far-field "
                "baffled-piston radiation and Z_cav impedance.  power transfer = "
                "|H|^2/Re(Z_cav); 512-point snapshots support audit only.")
        with h5py.File(os.path.join(out, "geometry.h5"), "w") as h:
            ids = [str(x) for x in D.design_id.tolist()]
            h.create_dataset("design_id", data=np.array(ids, dtype="S32"))
            cams, ups, lows, ths = [], [], [], []
            for did in ids:
                d = self.designs_by_id[did]
                geom, _, _, _ = build_geometry(d, self.policy)
                cams.append(np.column_stack([geom.camber_x, geom.camber_y]))
                ups.append(np.column_stack([geom.upper_x, geom.upper_y]))
                lows.append(np.column_stack([geom.lower_x, geom.lower_y]))
                ths.append(geom.thickness_m)
            h.create_dataset("camber_xy_m", data=np.stack(cams).astype(np.float32))
            h.create_dataset("upper_xy_m", data=np.stack(ups).astype(np.float32))
            h.create_dataset("lower_xy_m", data=np.stack(lows).astype(np.float32))
            h.create_dataset("thickness_m", data=np.stack(ths).astype(np.float32))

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
                basis=spec.get("basis"),
                key_scope=spec.get("key"),
            ))
        # model-form / structural uncertainty entries (not stochastic priors)
        extra = [
            ("M-A1-TE", "broadband_te", "dB", "closure", 8.0,
             "A1 reference scaling; no calibrated absolute TE source power"),
            ("M-A1-LE", "broadband_le", "dB", "closure", 10.0,
             "A1 reference scaling; no calibrated absolute LE source power"),
            ("M-M2-CORE", "broadband_core", "dB", "closure", 10.0,
             "independent local available-power closure; eta assumption"),
            ("M-M2-VORTEX", "broadband_vortex", "dB", "closure", 8.0,
             "vortex shedding Strouhal closure; eta assumption"),
            ("M-M2-MOTOR", "broadband_motor", "dB", "closure", 8.0,
             "motor loss driver + lumped closure; upper-bound estimate"),
            ("M-CAVITY-DAMP", "transfer", "dB", "assumption", 6.0,
             "cavity modal damping zeta 0.08 and zero-mode zeta0 0.20 are assumptions"),
            ("M-CAVITY-PANEL", "structure", "dB", "assumption", 8.0,
             "panel modal properties and Rayleigh radiation are closure-level"),
            ("M-CSD-CORCOS", "csd", "dB", "assumption", 3.0,
             "Corcos ax=0.10 az=0.70 are generic boundary-layer assumptions"),
            ("M-OBS-SENSOR", "observation", "relative", "assumption", 0.012,
             "uncalibrated sensor observation priors; see prior_registry"),
            ("M-ANCHOR", "external_anchor", "n/a", "unavailable", np.nan,
             "no measured, CFD or FEA anchor was available; not validated externally"),
        ]
        for pid, grp, unit, ev, sig, basis in extra:
            rows.append(dict(prior_id=pid, group=grp, unit=unit,
                             distribution="model_form", mean_or_median=np.nan,
                             sigma=sig, low=np.nan, high=np.nan,
                             evidence_level=ev, basis=basis, key_scope="module"))
        pd.DataFrame(rows).to_csv(os.path.join(out, "uncertainty.csv"), index=False)

    def _metadata(self, rows, D, T, rejections, elapsed, n_parts, n_asm, n_ses):
        cfg = self.cfg
        R = pd.DataFrame(rows)
        reasons = (pd.Series([r["reason"].split(":")[0] for r in rejections])
                   .value_counts().to_dict() if rejections else {})
        platform_info = dict(
            b_v_m=PLATFORM.b_v_m, b_v_mm=PLATFORM.b_v_m * 1e3,
            b_v_over_b2=1.30, reference_b2_mm=65.0,
            cavity_dims_m=list(PLATFORM.cavity_dims_m),
            case_volume_m3=PLATFORM.case_volume_m3,
            plate_a_m=PLATFORM.plate_a_m, plate_b_m=PLATFORM.plate_b_m,
            b2_max_allowed_mm=PLATFORM.b2_max_allowed_mm,
            min_axial_clearance_mm=4.0,
            ref_volute_r_outer_max_m=PLATFORM.reference_volute_r_outer_max_m,
            hash=PLATFORM.hash, note=PLATFORM.note,
            check_70mm_impeller_clearance_mm=float(PLATFORM.b_v_m * 1e3 - 70.0),
        )
        meta = dict(
            data_origin=V51_META["data_origin"],
            model_version=V51_META["model_version"],
            fidelity=V51_META["fidelity"],
            solver_status=V51_META["solver_status"],
            calibration_status=V51_META["calibration_status"],
            role=cfg.role, library=cfg.role, stage=cfg.stage,
            flags=self.flags, geometry_policy=self.policy,
            source_policy=self.flags["source_policy"],
            transfer_policy=self.flags["transfer_policy"],
            latent_policy=self.flags["latent_policy"],
            measurement_policy=self.flags["measurement_policy"],
            sensor_policy=self.flags["sensor_policy"],
            measurement_mode=("virtual_time_series_welch"
                              if self.flags["measurement_policy"] == "time_series_welch"
                              else "expected_spectrum_diagnostic"),
            generated_utc=datetime.now(timezone.utc).isoformat(),
            seed=int(cfg.seed), scenario=cfg.scenario,
            prior_registry_version=self.registry.registry_version,
            prior_scenario_note=self.registry.scenario_cfg.get("note"),
            parameter_source_version=PARAMETER_SOURCE_VERSION,
            fidelity_mask_version=FIDELITY_MASK_VERSION,
            df=float(cfg.df), f_min=float(cfg.f_min), f_max=float(cfg.f_max),
            f_calc_min=float(cfg.f_calc_min), f_calc_max=float(cfg.f_calc_max),
            n_f_calc=len(self.f_calc), n_f_out=len(self.f_out),
            f_calc_hash=self.f_calc_hash,
            frozen_reference_hash=self.frozen.get("f_calc_hash"),
            frozen_reference_note=self.frozen.get("note"),
            frozen_reference=dict(
                W_ref=self.frozen_policy["W_ref"],
                scales=self.frozen_policy["scales"],
                etas=self.frozen_policy["etas"],
                raw_integrals=self.frozen_policy["raw_integrals"],
                reference_design=self.frozen_policy["reference_design"],
                reference_cond_id=self.frozen_policy["reference_cond_id"],
                f_calc_hash=self.frozen_policy["f_calc_hash"],
                geometry_policy=self.frozen_policy["geometry_policy"],
                source_functions=self.frozen_policy.get("source_functions"),
                refit_on_this_dataset=False,
            ),
            n_designs=int(len(D)), n_runs=int(len(R)),
            n_units=int(T.unit_id.nunique()) if len(T) else 0,
            n_assemblies=int(T.assembly_id.nunique()) if len(T) else 0,
            n_sessions=int(T.session_key.nunique()) if len(T) else 0,
            n_parts=int(n_parts), n_part_assemblies=int(n_asm), n_part_sessions=int(n_ses),
            n_rejections=int(len(rejections)), rejection_reasons=reasons,
            elapsed_s=float(elapsed),
            platform=platform_info,
            parts_shared_across_crossed_designs=(
                "Impeller units are keyed by (impeller_design_id, unit_index), "
                "volute/tongue units by (gap design, unit_index), core units by "
                "(thickness design, unit_index), and casing by platform+unit.  "
                "The same part instance therefore appears in every crossed base "
                "configuration."),
            geometry_policy_note=(
                "fixed_platform_crossed freezes cavity envelope, plate dimensions "
                "and volute width b_v=1.30*65 mm from the centre I13_B5 impeller; "
                "70 mm impeller clearance is 14.5 mm >= 4 mm minimum.  legacy_v50 "
                "is kept only as a control for paired ablations."),
            source_policy_note=(
                "No per-condition renormalisation of total source power.  A1 "
                "freezes c_i0=W_i0/I_i0 at I13_B5/C1 P08; M2 keeps TE/LE at A1 "
                "and uses local independent budgets for vortex/core/motor.  "
                "Absolute TE/LE levels remain closure assumptions."),
            measurement_note=(
                "M5 synthesizes a 20 s, 51200 Hz record from the expected PSD and "
                "synchronous integer-order complex tones, applies one fixed virtual "
                "instrument gain/background/self-noise, and computes Hann Welch "
                "bins (nperseg=12800, 50% overlap, 159 segments).  All labels in "
                "runs.csv are computed from this same observed spectrum.  It is a "
                "virtual observation, not a real microphone recording."),
            frequency_grid_note=(
                "f_calc is 16-22500 Hz at 4 Hz used for time-series synthesis and "
                "full-closure band integration; spectra arrays, freq_Hz.npy and "
                "labels use the 20-20000 Hz subset at the same 4 Hz spacing.  "
                "TO_full_* integrates the full closure f_calc; TO_* uses the "
                "20-20 kHz output grid; edge bands may differ."),
            spectral_layers=dict(
                nominal_expected="spectra_nominal_expected_Pa2.npy: nominal design, "
                                 "nominal environment, no manufacturing/assembly/session "
                                 "perturbation, ideal microphone plane (physical Pa^2/bin)",
                actual_expected="spectra_actual_expected_Pa2.npy: realized sample and "
                                "session physics, ideal microphone plane (Pa^2/bin)",
                virtual_expected="spectra_virtual_expected_Pa2.npy: actual sample plus "
                                 "one virtual instrument gain/background/self-noise "
                                 "expectation (Pa^2/bin)",
                virtual_instrument_dB="spectra_virtual_instrument_dB.npy: realized "
                                      "Welch bin level from the synthesized time series "
                                      "(dB re 20 uPa per bin); spectra_measured_dB.npy "
                                      "is a compatibility alias only",
            ),
            mask=dict(array="spectra_fidelity_mask.npy",
                      shape=[int(len(R)), int(len(self.f_out))],
                      values={str(CLOSURE): FIDELITY_LABELS[CLOSURE],
                              str(UNRESOLVED): FIDELITY_LABELS[UNRESOLVED],
                              "2": FIDELITY_LABELS[2], "3": FIDELITY_LABELS[3]},
                      resolved_above_Hz=10000.0,
                      note=("Per-frequency four-level mask: <=10 kHz closure=1, "
                            ">10 kHz unresolved=0.  Levels 2/3 are reserved for "
                            "verified solver interpolation/direct evidence and are "
                            "not set in this release.")),
            oaspl_columns=dict(
                OASPL_dB="20 Hz-20 kHz full closure, dB re 20 uPa",
                OASPL_dBA="A-weighted 20 Hz-20 kHz full closure",
                OASPL_resolved_band_dB="20 Hz-10 kHz resolved closure band",
                OASPL_resolved_band_dBA="A-weighted 20 Hz-10 kHz resolved closure band",
                OASPL_full_closure_dB="20 Hz-20 kHz full closure (same as OASPL_dB)",
                OASPL_full_closure_dBA="A-weighted 20 Hz-20 kHz full closure",
            ),
            labels_note=(
                "OASPL, third-octave levels, BPF prominence and BPF harmonic SPL "
                "columns are all derived from the same observed spectrum in runs.csv "
                "labels; analytic model tone amplitudes are kept only in "
                "runs_reference.csv for audit."),
            sensor_model=dict(
                policy=self.flags["sensor_policy"],
                description=("runs.csv holds observed/quantised inputs; "
                             "runs_reference.csv holds true workpoint and latent "
                             "manufacturing/session variables; command voltage is "
                             "also retained."),
                observables=["rpm_meas", "Q_meas_m3h", "dP_fan_static_meas_Pa",
                             "dP_fan_total_meas_Pa", "I_meas_A",
                             "V_motor_meas_V", "P_elec_W", "V_supply_command_V"],
            ),
            time_series=dict(
                fs_Hz=float(P.FS_V51), duration_s=float(P.DURATION_V51_S),
                n_samples=int(round(P.FS_V51 * P.DURATION_V51_S)),
                welch_window="hann", nperseg=int(P.NSEG_V51),
                noverlap=int(P.NSEG_V51 // 2), n_averages=int(P.N_AVERAGES_V51),
                df_Hz=float(cfg.df), rpm_ou_sd_frac=self.registry.rpm_settings()[0],
                rpm_ou_tau_s=self.registry.rpm_settings()[1],
                note=("Default strict mode sets run.rpm_sd_frac=0; the optional "
                      "sensitivity_rpm scenario uses the documented assumption."),
            ),
            modules=dict(MODULE_FIDELITY_DEFAULT,
                         measurement=("virtual_time_series_welch"
                                      if self.flags["measurement_policy"] == "time_series_welch"
                                      else "expected_spectrum_stage_diagnostic"),
                         stochastic=("hierarchical_prior_assumption"
                                     if self.flags["latent_policy"] == "hierarchical_priors"
                                     else "nominal_deterministic_stage")),
            csd_model=dict(
                model="Corcos cell-averaged homogeneous block",
                alpha_x=0.10, alpha_z=0.70, Uc="0.8*w2",
                nx=8, nz=4, quadrature_order=3,
                variable="source sound-power PSD W/Hz distributed over TE wall-pressure patches",
                coordinates="panel chord (x) x span (z), normal radiation direction theta=30 deg",
                normalization="uniform in-phase coherent block radiates total |H|^2*S_W_total",
                total_power_conserved=True,
            ),
            source_variables=dict(
                trailing_edge="sound power PSD W/Hz (A1 reference scaling closure)",
                leading_edge="sound power PSD W/Hz (A1 reference scaling closure)",
                vortex="sound power PSD W/Hz (M2 local available power eta*0.5*rho*Ug^3*Agap)",
                core="sound power PSD W/Hz (M2 local Q*dp_evap budget)",
                motor="sound power PSD W/Hz (M2 electrical/brush/friction loss budget)",
            ),
            closure_parameters=dict(
                aero=self._closure_dict(),
                sources=P.SOURCES.__dict__,
                lab=P.LAB,
                motor=dict(Ke=P.MOTOR.Ke, Kt=P.MOTOR.Kt, R20=P.MOTOR.R20,
                           alpha_cu=P.MOTOR.alpha_cu, I_limit=P.MOTOR.I_limit,
                           P_limit=P.MOTOR.P_limit, V_brush=P.MOTOR.V_brush,
                           J=P.MOTOR.J, R_th0=P.MOTOR.R_th0, C_th=P.MOTOR.C_th,
                           T_fric0=P.MOTOR.T_fric0, k_fric=P.MOTOR.k_fric,
                           rpm_limit=P.MOTOR.rpm_limit),
            ),
            prior_registry=dict(version=self.registry.registry_version,
                                scenario=self.registry.scenario,
                                scenario_cfg=self.registry.scenario_cfg,
                                file="prior_registry.json",
                                parameter_sources="docs/21_v51_parameter_sources.md",
                                evidence_level="assumption (not manufacturer tolerances)"),
            claims=dict(
                data_origin="physics_hybrid_synthetic",
                measured=False, cfd=False, fea=False,
                external_validation=False,
                statement=("V5.1-S is a reduced-order stochastic closure synthesis. "
                           "It is not measured data, not CFD/FEA, and not externally "
                           "validated.  A/B are same-family unseen designs, not a "
                           "cross-platform external validation."),
                unfinished_or_blocked=[
                    "V5-M/V5-H external CFD/FEA/measured anchors: not executed (no data).",
                    "Direct solver-resolved/interpolated fidelity levels 2/3: reserved, unused.",
                    "Frequency bins >10 kHz: present but unresolved (mask=0).",
                    "Manufacturing/session prior sigmas: assumptions, not factory tolerances.",
                    "Cavity/panel damping and modal properties: closure assumptions.",
                    "A/B: same-family interpolation; not independent platform validation.",
                ],
                mlp_role=("MLP/PCA probes are diagnostic only and are not release "
                          "acceptance criteria; no coefficient was tuned to an MLP."),
            ),
            conditions=P.CONDITIONS,
            dependency_versions=_versions(),
            git_commit=_git_commit(),
            package_version=__version__,
            files=dict(
                designs="designs.csv", runs="runs.csv",
                runs_reference="runs_reference.csv", rejections="rejections.csv",
                parts="parts.csv", assemblies="assemblies.csv",
                sessions="sessions.csv", uncertainty="uncertainty.csv",
                manifest="case_manifest.jsonl", split="split.json",
                spectra_nominal="spectra_nominal_expected_Pa2.npy",
                spectra_actual="spectra_actual_expected_Pa2.npy",
                spectra_virtual="spectra_virtual_expected_Pa2.npy",
                spectra_measured="spectra_virtual_instrument_dB.npy",
                spectra_measured_alias="spectra_measured_dB.npy",
                fidelity_mask="spectra_fidelity_mask.npy",
                sources="sources.h5", operators="operators.h5",
                geometry="geometry.h5", frequency="freq_Hz.npy",
                frozen_reference="frozen_reference.json",
                prior_registry="prior_registry.json",
                log="run.log", config="run_config.json",
            ),
            report_reference="docs/22_v51_implementation_and_review.md",
        )
        return meta

    def _closure_dict(self):
        from ..aero.meanline import AeroClosures
        return dict(AeroClosures().__dict__)


LEGACY_SAMPLE_CONFIGS = None

SAMPLE_CONFIG_IDS = (
    [f"{imp}_B1" for imp in ("I01", "I02", "I03", "I04", "I05", "I06",
                             "I07", "I08", "I09", "I10", "I11", "I12")]
    + [f"{imp}_B9" for imp in ("I01", "I02", "I03", "I04", "I05", "I06",
                               "I07", "I08", "I09", "I10", "I11", "I12")]
    + ["I13_B1", "I13_B5", "I13_B9"]
)
REPEAT_CONFIG_IDS = [
    "I13_B5", "I13_B1", "I13_B9", "I01_B5", "I04_B5",
    "I02_B5", "I08_B5", "I13_B3", "I05_B5",
]
REPEAT_COND_IDS = [2, 5, 8, 12, 16, 23]


def main(argv=None):
    ap = argparse.ArgumentParser(description="V5.1-S dataset driver")
    ap.add_argument("--out", default=os.path.join("data", "v51", "v51_main"))
    ap.add_argument("--stage", default="M5", choices=["M0", "M1", "M2", "M3", "M4", "M5"])
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--scenario", default="default")
    ap.add_argument("--role", default="main")
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--quiet", action="store_true")
    ap.add_argument("--design-id", "--design-ids", dest="design_ids", default=None,
                    help="comma list of design ids")
    ap.add_argument("--cond-id", "--cond-ids", dest="cond_ids", default=None,
                    help="comma list of condition ids")
    ap.add_argument("--units", default=None, help="comma list of unit indices")
    ap.add_argument("--replicates", default=None, help="comma list of replicate ids")
    ap.add_argument("--nominal-cache", default=None)
    ap.add_argument("--geometry-policy", default=None,
                    choices=["legacy_v50", "fixed_platform_crossed"])
    ap.add_argument("--override", default=None,
                    help="JSON dict of stage flag overrides for single-factor ablations")
    ap.add_argument("--frozen-path", default=None)
    ap.add_argument("--registry-path", default=None)
    a = ap.parse_args(argv)
    units = [int(x) for x in a.units.split(",")] if a.units else None
    reps = [int(x) for x in a.replicates.split(",")] if a.replicates else None
    dids = a.design_ids.split(",") if a.design_ids else None
    cids = [int(x) for x in a.cond_ids.split(",")] if a.cond_ids else None
    ov = json.loads(a.override) if a.override else None
    cfg = StudyConfig(
        out_dir=a.out, stage=a.stage, seed=a.seed, scenario=a.scenario,
        role=a.role, limit=a.limit, workers=a.workers, verbose=not a.quiet,
        units=units, replicates=reps, design_ids=dids, cond_ids=cids,
        nominal_cache_dir=a.nominal_cache, geometry_policy_override=a.geometry_policy,
        flag_overrides=ov, frozen_path=a.frozen_path, registry_path=a.registry_path,
    )
    study = V51Study(cfg)
    return study.run()


if __name__ == "__main__":
    main()
