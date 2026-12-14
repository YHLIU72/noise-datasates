# `src/v60` — V6.0 coupled reduced-order physical candidate generator

V6.0 is a **candidate** reduced-order forward physical generator (`L_rom_candidate`,
`physics_hybrid_synthetic`). It is **not** measured data, CFD, FEA or a recording, and
is **not externally validated or absolutely calibrated**. V5.1 source and data are
frozen and unchanged; V6 writes only under `data/v60_candidate/`.

## Module map

| Path | Role |
|---|---|
| `configs.py` | frequency policy (4 Hz output; deterministic modal ≤2.5 kHz; smooth statistical extension 2.5–10 kHz; >10 kHz unresolved), layout hypothesis, closure priors, validity bits |
| `kernel.py` | passive modal matrices, rectangular cavity Green function, finite-area face/dipole projections, modal duct admittance, baffled Rayleigh radiation, finite-patch Corcos CSD (analytic Hermitian line integral), Goody pressure, wake tone, Hann line bins, A/IEC utilities |
| `geometry/graph.py` | unified global-coordinate `GeometryGraph`; true adjacent blade-contour minimum passage; port/mouth/source-support/panel/branch checks; serialisable geometry hash |
| `aero/collector.py`, `aero/passage.py`, `aero/system.py` | circumferential sector collector momentum/friction, radial strips/endwall loss, coupled fan–system–DC-motor–thermal operating point, stability checks, explicit mean-flow fallback |
| `acoustics/modal_duct.py`, `acoustics/core.py` | batched multi-modal nodal duct networks with Schur reduction and internal source maps (validated against scalar reference); Scheme A differential `d(dp)/dQ` core resistance + Scheme B viscothermal slit comparator |
| `unsteady/sources.py` | local BL/turbulence state; distributed Goody+Corcos trailing-edge, inflow-gust leading-edge, tongue separation, filter/evap/heater/damper broadband sources; periodic wake/tongue tones; source ablation flags |
| `structure/coupled_panel.py` | equivalent simply-supported panel modes, baffled Rayleigh radiation, explicit rotor-mount SDOF transfer, 1X/2X imbalance and commutation force proxies |
| `coupling/solve.py` | multi-port cavity + modal duct network coupling, two-way panel feedback, external panel forces, complex tone synthesis, expected PSD/bins, HF statistical extension, source/cavity energy diagnostics |
| `measurement/metrics.py` | V5.1 virtual-instrument/time-series Welch measurement reuse, observed OASPL/A-weighted/31-band plus exact IEC base-10 26-band columns, BPF local excess/W1, validity mask |
| `dataset/worker.py` | one-run worker: latent realization → geometry graph → coupled op → local flow → acoustics → virtual Welch + paired no-aero control → metrics → rows/manifest |
| `dataset/study.py` | four-library parallel driver (`v60_main`, `v60_unit`, `v60_repeat`, `v60_unseen`) and writer |
| `dataset/release.py` | release manifest, geometry aggregate/hash, split manifest, checksums |
| `audit/verify.py` | 59-check numerical/analytic self-consistency matrix (§15.1) |
| `audit/convergence.py` | detailed adaptive-vs-direct-4Hz grid, cavity/duct modal truncation, dipole, CSD convergence |
| `audit/audit_dataset.py` | independent dataset schema/provenance/metrics/residual/paired-key audit |
| `audit/detector_v60.py` | fold-wise V6 no-aero control BPF thresholds, control FP, synthetic injection |
| `audit/paired_ablation.py` | paired feature ablations, gap/beta/blower sweeps, V5.1 frozen reference join, path-H/CSD phase, speed sweep |
| `tests/` | focused unit and integration tests |

## Key model conventions (must be read with results)

- **Head convention:** collector static-redistribution head uses local total-to-total
  impeller head (`dp_total_no_volute_Pa = dp_total + dp_volute`) with fan–system
  balance `H_total = system dp_total`; reported fan static pressure subtracts outlet
  mouth dynamic head. Sector equilibrium is solved with 12 circumferential sectors;
  if a fold/unstable/no-solution sector state occurs, a homogeneous mean-flow
  fallback is used and **explicitly flagged** (`collector_mode=mean_flow_fallback`,
  `source_closure_status=...fallback`, validity bit 32). It is never silently mixed.
- **Acoustics:** cavity modes include evanescent truncation margin
  `CAVITY_MODE_MARGIN=3.0` (convergence checked vs 3.6; 3.6 vs default <0.2 dB total on
  representative case); duct modes margin 1.2 (checked vs 1.5, band diff <0.5 dB).
  Deterministic modal claim is **≤2.5 kHz only**. 2.5–10 kHz is a smooth statistical
  extension calibrated on the top deterministic band using the same source shape
  (validity bit 2, unvalidated); >10 kHz is unresolved (bit 4).
- **Sources:** all coefficients (`C_te_force`, `C_le_gust`, `C_tongue_sep`,
  `C_filter/evap/heater/damper`, panel damping, mount closure) are **uncalibrated
  closure priors**; absolute spectra are not identifiable from external data.
  Corcos TE finite-patch integration uses the signed convective phase and an exact
  analytic Hermitian line integral (the former quadrature was inaccurate at high kL).
- **Layout:** rectangular cavity/duct cross-sections 1.5:1, 3×3 equivalent panel
  modes, 6/6/4 tongue/TE/LE patches, 0.5 m / 30° single baffled microphone, dipole
  separation 1 mm — all are explicit `layout_hypothesis`, not production geometry.
- **Outputs:** `spectra_observed_dB.npy` is the virtual Welch observed bin level
  (dB re 20 µPa/bin); `expected_psd_Pa2_Hz.h5` is physical broadband PSD [Pa²/Hz];
  `expected_bin_Pa2.h5` adds coherent tone Hann leakage; `tone_table.parquet` stores
  complex RMS tone amplitudes/order/source/path/validity; `source_budget.h5` stores
  deterministic-band integrated source/cavity powers; `validity_mask.npy` uint8
  per-bin band bits and global flags.
- **Metrics:** old V51 `TO_*` nominal columns are retained; exact IEC 61260 base-10
  26 complete bands (nominal 25–8000 Hz, exact edges `fc*10^±0.05`) are added as
  `TO_IEC_*` and `OASPL_IEC_25_8000_dB`. `BPF_W1_dB` is total energy in BPF ±1.5%
  window; `BPF_prominence_dB` is local 5-bin excess; `BPF_tone_SPL_dB` is net excess
  above local background; detector thresholds must be fit per training fold on V6
  no-aero control spectra (`audit/detector_v60.py`).

## Commands

```powershell
# regenerate all four candidate libraries (Windows ProcessPool max 61 workers)
python -m src.v60.dataset.study all --workers 60

# numerical self-consistency + convergence + dataset audit + detector + ablations
python -m src.v60.audit.verify --out results\v60_audit\physics_verify.json
python -m src.v60.audit.convergence --out-dir results\v60_audit
python -m src.v60.audit.audit_dataset --root data\v60_candidate\v60.0_candidate --expect-full --out results\v60_audit\dataset_audit.json
python -m src.v60.audit.detector_v60 --library-dir data\v60_candidate\v60.0_candidate\v60_main --out results\v60_audit\detector
python -m src.v60.audit.paired_ablation --out-dir results\v60_audit\paired_ablation --workers 60
python -m src.v60.dataset.release --root data\v60_candidate\v60.0_candidate --copy-audit-from results\v60_audit
python analysis\mlp_probe_v60.py --out-dir results\v60_audit\mlp
python -m pytest src\v60\tests -q
```

## Flags / ablations

`DEFAULT_FLAGS` includes `collector_feedback`, `panel_feedback`,
`multiport_cavity`, `corcos_area_integral`, `highfreq_statistical_extension`,
`time_series_welch`, `priors`, `save_control_spectrum`, `force_meanflow`. Not every
flag corresponds to a separate V5.1 hybrid solver; paired ablation variants are
single-mechanism simplifications relative to full V6 and are documented in
`results/v60_audit/paired_ablation/paired_ablation_summary.json`.

## Status

Candidate only. No external experimental, CFD or FEA validation exists in this
repository; validation reports certify numerical/analytic self-consistency and
dataset integrity, not real-world accuracy.

Candidate run snapshot (`results/v60_audit/`): physics verification 59/59 pass;
convergence all pass (adaptive vs 4 Hz total 0.0019 dB, max IEC26 band 0.0156 dB,
peak 1 bin; cavity core band 0.32 dB; duct band 0.18 dB); dataset audit PASS
0 error/0 warning. Actual libraries: `v60_main` 3368 accepted + 142 rejected,
`v60_unit` 2400 + 30, `v60_repeat` 270 + 0, `v60_unseen` 60 + 0 = **6098
accepted + 172 rejected** target 6270; all rejects are explicit
`wake_tone` domain-guard `wake deficit outside model range` entries in each
library's `rejects.csv` (not clipped/filled). All accepted runs pass the
source/cavity energy screen. See `docs/25_v60_implementation_and_review.md`.
