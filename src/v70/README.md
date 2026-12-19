# `src/v70` — V7.0 review-fixed coupled reduced-order physical candidate generator

V7.0 is a **candidate** synthetic forward physical generator (`L_rom_candidate`,
`physics_hybrid_synthetic`). It is **not** measured data, CFD, FEA or a recording,
is **not externally validated**, and its absolute source amplitudes/closure priors
are **not calibrated**. V5.1 data and the released V6.0 candidate remain frozen;
V7 writes only under `data/v70_candidate/`, `results/v70_audit/`, `geometry_v70/`.

## What changed relative to frozen V6 (`1962a08` / release `dataset-v6.0-candidate`)

| Review ID | V7 implementation |
|---|---|
| P0-01 | `kernel.pressure_psd`: `S_pp = H^T S_qq H*`; legacy `H^H S H` only behind `flags.legacy_v60_csd=True` for ablation/impact measurement |
| P0-02 | `kernel.wake_state`, `attached_wake_amplitude`, `wake_tone`: momentum-conserving attached Gaussian wake (`theta_w=2*theta_te`, `w0=4*theta_te`, eddy diffusion); infeasible branch raises, never clips |
| P0-03 | `aero.passage.classify_bl_regime`; `unsteady.sources._te_wall_scaled`: Goody only for `turbulent_zpg`; APG-attached shape tagged unvalidated; transitional/laminar/separated strips use tagged `pressure_shape` proxy; mask bit 8 set for non-ZPG |
| P0-04 | `coupling.solve.simulate_expected_spectrum`: explicit broadband 20–2500 Hz power ledger (input, cavity/duct source split, cavity dissipation, terminal radiation matrices, panel radiation/structural dissipation, balance-derived duct dissipation, passive bounds); `statuses` keep tone/mechanical/HF/full energy explicitly `UNKNOWN`/`INCOMPLETE` |
| P0-05 | `tools/benchmark_v70_grouped.py` (fair T1/T2 grouped protocol, `bands_det`, tone/wideband/order-aligned diagnostics, rank & PCA oracle) and `analysis/pca_oracle_v70.py`; diagnostic only, never used to tune physics |
| P1-01 | `geometry_v70/platform_graph.json` (Appendix E contract), `src/v70/geometry/platform.py`, explicit `geometry_evidence=reference_prior_no_cad_fluid_domain`, `cad_fluid_domain=unresolved`; all per-run graphs labelled |
| P1-02 | `unsteady.sources.compute_local_flow`: 12-sector collector-equivalent local flow, sector arrays and occupation-weighted source averaging; `sector_flow_cv`/`sector_U_te_cv` diagnostics |
| P1-03 | `kernel.coherent_patch_force_csd` + stable analytic `_line_pair_integral`: finite-area exponential coherence kernels for tongue/LE and analytic Corcos for TE; refinement invariant; patch coherence ablation flag |
| P1-04 | Modal-overlap screening for HF band centres `3150..10000 Hz`; generic `sea_band_energy` kernel with reciprocity; HF band remains smooth statistical extension with `ENERGY_HF_STATUS=UNKNOWN_HF` (no calibrated SEA) |
| P1-05/P2-02 | `audit/paired_ablation.py` 11 V7 variants including legacy CSD/wake, incoherent patches, unrouted Goody, single-sector, panel one-way/rigid; `audit/convergence.py` detailed representative + 24-task stratified grid/cavity/duct convergence, retain rejects/denominators |
| P2-03 | `virtual_record` independent rpm/phase/broadband substreams regression test; A-weighted energy fractions in observed spectra; uncertainty register expanded; external validation status remains unavailable/unvalidated |

## Module map (V7)

`configs.py` (V70Closures, new closure priors, `VALIDITY_SECTOR_REGIME_FLAG=128`,
`MASK_VERSION=V70-MASK-1.0`), `kernel.py` (V6 kernels plus pressure/CSD/power/SEA/
coherent patch/wake momentum), `aero/passage.py` (regime classification),
`unsteady/sources.py` (sector local flow, regime routing, coherent patch CSD,
momentum wake), `coupling/solve.py` (CSD fix, terminal radiation matrices,
one-way/rigid panel options, tone/mech ledger, explicit broadband energy ledger),
`dataset/worker.py`, `dataset/study.py`, `dataset/release.py` (V7 provenance,
parent task map, rejection schema, binary/energy ledger outputs, checksums),
`audit/verify.py` (72 checks), `audit/convergence.py`, `audit/audit_dataset.py`,
`audit/detector_v60.py` (V7 paths; V7 thresholds), `audit/paired_ablation.py`,
`audit/v7_reports.py`, `measurement/metrics.py` (bit 128), `tests/`.

## Key conventions and honest limits

- Output frequency grid and validity bits 1/2/4/8/16/32/64 are preserved from V6;
  bit 128 marks V7 sector/regime source assembly active. Bit 8 means any non-ZPG
  strip regime is present (V7 routing rule), not necessarily flow separation.
- Deterministic modal acoustic claim is still **≤2.5 kHz only**. 2.5–10 kHz is a
  smooth statistical extension (`UNKNOWN_HF`), >10 kHz unresolved.
- Broadband deterministic energy ledger `PASS_BALANCE_AND_PASSIVE_BOUNDS` applies
  only to the broadband 20–2500 Hz part; tone radiation, mechanical available work,
  HF statistical energy and the full spectrum are explicitly `UNKNOWN`/`INCOMPLETE`.
- Duct/core dissipation is a balance residual, not an independent loss model.
- Current laid-out source patches only vary along z, so broadband `S_qq` is real
  symmetric and the P0-01 conjugation error has zero numerical impact on current
  spectra; the corrected kernel and rank-one/complex-CSD tests still enforce the
  right convention for chordwise/phase-bearing sources.
- Most V5.1 radial strip states classify outside turbulent ZPG (`beta_end` high);
  Goody is therefore rarely/never entered and the uncalibrated separated/APG proxy
  dominates broadband TE power. This is reported, not hidden.
- CAD structure report (`geometry_structure/`, commit `4e2f0a9`) contains solids
  only; no closed air volume was extracted. `geometry_v70` is a reference-prior
  graph passing only the schema contract.
- No external experimental/CFD/FEA anchor exists; `external_validation_status =
  not_externally_validated`.

## Commands

```powershell
python -m src.v70.dataset.study all --workers 60
python -m src.v70.audit.verify --out results\v70_audit\physics_verify.json
python -m src.v70.audit.convergence --out-dir results\v70_audit --workers 12
python -m src.v70.audit.audit_dataset --root data\v70_candidate\v70.0_candidate --expect-full --out results\v70_audit\dataset_audit.json
python -m src.v70.audit.detector_v60 --library-dir data\v70_candidate\v70.0_candidate\v70_main --out results\v70_audit\detector
python -m src.v70.audit.paired_ablation --out-dir results\v70_audit\paired_ablation --workers 60
python -m src.v70.audit.v7_reports --out results\v70_audit
python -m src.v70.dataset.release --root data\v70_candidate\v70.0_candidate --copy-audit-from results\v70_audit
python -m pytest src\v70\tests -q
```
