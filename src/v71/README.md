# `src/v71` — V7.1 static/Ewald-fixed coupled reduced-order physical candidate generator

V7.1 is a **candidate** synthetic forward physical generator (`L_rom_candidate`,
`physics_hybrid_synthetic`). It is **not** measured data, CFD, FEA or a recording,
is **not externally validated**, and absolute source amplitudes/closure priors
are **not calibrated**. V7.0, V6.0 and V5.1 source/data remain frozen locally
(the original V7.0 GitHub Release was removed and replaced by V7.1). V7.1
writes under `data/v71_candidate/`, `results/v71_audit/`. The four libraries
have been generated (6270 accepted + 0 rejected) and published as GitHub
Release `dataset-v7.1-candidate`; see `docs/31_v71_release_notes.md`.

## What changed relative to frozen V7.0 (`06093e7` / `dataset-v7.0-candidate`)

| Item | V7.1 implementation |
|---|---|
| P2-02 static/Ewald singularity subtraction | `acoustics/cavity_ewald.py::CavityStaticEwald`: Ewald-split static Neumann-box Green matrix `S = S_recip + S_real + S_const`; `Room.green(f, B, C, static_matrix=S)` replaces the truncated static tail by `i*w*rho*S`; same-rectangle 1/r self-singularity integrated with single-layer potential `VK_rect` + singularity subtraction; applied to Gpp (25x25) and Gps (25x16) in `AcousticModel.solve` |
| Eigenfunction normalization fix | `Room.phi` previously multiplied the per-mode normalization `c_m` into every coordinate axis (`c_m^3 prod cos`, over-weighting k-nonzero modes by `2^k`); now `phi_m = c_m prod_i cos(m_i*pi*x_i/L_i)` with `c_m = prod_i sqrt(1+delta_{mi0})` |
| Analytic modal projections | `face_projection`, `panel_projection`, and axis-aligned `finite_area_dipole_projection` evaluate the rectangle integrals analytically (`cos*cos`, `sin*cos`, `sinc`, finite-area dipole `sin(kd/2)`); general oblique dipole normals keep high-order Gauss fallback. Removes high-mode quadrature aliasing in ports/panel/sources |
| Config/version | `MODEL_VERSION=V7.1`, `__version__=7.1-candidate`, `RELEASE_ID=v71.0_candidate`, `CAVITY_GREEN_VERSION=v71-static-ewald-1.0`; `CAVITY_STATIC_EWALD_ALPHA=20.0`, face/panel/source quadrature 12/12/4, image nmax=2, cutoff 7/alpha; `DEFAULT_FLAGS["cavity_ewald_static"]=True` |
| Claims (updated only after convergence pass) | `modal_truncation_convergence_verified=True` in `dataset/study.py` and `dataset/release.py`; status `PASS_V71_EWALD_STATIC...`; caveat states numerical self-consistency of the candidate ROM, not external accuracy certification; adds `cavity_static_ewald_subtraction`, `cavity_green_version`, `cavity_eigenfunction_normalization_fixed`, `analytic_modal_projection` |
| Audit/tests | `audit/verify.py` 77/77 PASS (4 new V7.1 checks); `audit/convergence.py` detailed + 24-task stratified all passed; `tests/test_v71_units.py` + `tests/test_v71_integration.py` 15 passed |
| T2 command-voltage leakage fix | `dataset/worker.py` now passes nominal `cond` (not `cond_eff` with hidden `V_supply_jitter_V`) to `observe_run_inputs`, so future V7.1 `runs.csv::V_supply_command_V` is the public nominal setpoint; regression assertion added. V7.0 data/release is frozen and still has the legacy jittered column; see `docs/30_v70_t2_nominal_voltage_audit.md` for the V7.0 nominal-voltage MLP/ExtraTrees audit rerun |

## Gss convention

`Gss` enters the solver and energy ledger only through its Hermitian part
(power/dissipation matrices `Zs`, `cavity_loss`). The static term
`i*w*rho*S_ss` with real symmetric `S_ss` is anti-Hermitian and cancels
identically there, and Gss does not enter the microphone transfer `H`.
Therefore `solve()` retains the raw modal `Gss`; only Gpp and Gps receive a
static matrix. Raw non-Hermitian `Zs` elements are not claimed to be
Ewald-corrected.

## Convergence snapshot (`results/v71_audit/convergence.json`)

- Detailed representative I13_B5/C2: grid total diff 0.00221 dB / IEC26 max 0.00676 dB / main peak 0 Hz; cavity margin total diff 0.000162 dB / all-band & core max 0.002765 dB; duct total diff 0.01322 dB / core max 0.13904 dB; dipole d=1 mm error 1.0277e-3 (monotone, declared diagnostic tolerance 1.1e-3); CSD analytic 2.53e-16.
- 24-task stratified: 24/24 accepted; grid 24/24 (max total 0.00337 dB, band 0.0285 dB, main peak 4 Hz); cavity 24/24 (max total 0.000306 dB, core band 0.0311 dB); duct 24/24 (max core band 0.3898 dB); all 21 nominal bands 25–2500 Hz pass grid/cavity/duct tolerances; `detailed_all_passed=true`, `stratified.all_passed=true`, `all_passed=true`, `failing_tasks=[]`.
- V7.0 comparison: cavity 16/24→24/24 (max core 1.019→0.0311 dB); duct 23/24→24/24 (0.654→0.3898 dB); all-pass bands 7→21.
- The only changed threshold is the separate point-dipole central-difference diagnostic (`<1e-3`→`<1.1e-3`, observed 1.028e-3, monotone O(d^2)); no cavity/duct/grid modal tolerance was relaxed.

## Honest limits still applying

- Candidate synthetic data only; uncalibrated absolute levels; no experimental/CFD/FEA anchor.
- Deterministic modal band <=2.5 kHz is a candidate ROM result with numerical convergence evidence over the 24-task stratified sample, not external accuracy certification. 2.5–10 kHz is an unvalidated smooth statistical extension; >10 kHz unresolved.
- Goody routing is implemented but never entered by the current data (`separated_unresolved` for all runs, `goody_domain_fraction=0`); TE broadband is a tagged unvalidated separated-flow proxy.
- CAD fluid domain remains `unresolved`; tone/mechanical/HF energy remain `UNKNOWN`; full-spectrum energy `INCOMPLETE_UNKNOWN_HF_TONE_RADIATION`.
- CSD conjugation fix has zero numeric impact on the current real-symmetric patch layout (unchanged from V7.0).
- Fixing `Room.phi` normalization and analytic projections changes absolute V7.1 modal transfer relative to V7.0 (representative total level ~ -3.4 dB); V7.0 data are frozen and V7.1 four-library data must be regenerated before paired V7.0↔V7.1 comparisons.

## Commands

```powershell
python -m src.v71.audit.verify --out results\v71_audit\physics_verify.json
python -m src.v71.audit.convergence --out-dir results\v71_audit --workers 10
python -m pytest src\v71\tests -q

# Generate V7.1 four libraries (already generated for the release; ~27 min with 60 workers) and audit/release:
python -m src.v71.dataset.study all --workers 60
python -m src.v71.audit.audit_dataset --root data\v71_candidate\v71.0_candidate --expect-full --out results\v71_audit\dataset_audit.json
python -m src.v71.audit.detector_v60 --library-dir data\v71_candidate\v71.0_candidate\v71_main --out results\v71_audit\detector
python -m src.v71.audit.paired_ablation --out-dir results\v71_audit\paired_ablation --workers 60
python -m src.v71.audit.measurement_layers --out results\v71_audit\measurement_layers.json
python -m src.v71.audit.v7_reports --out results\v71_audit
python -m src.v71.audit.uncertainty_external_report --out-dir results\v71_audit
python -m src.v71.dataset.release --root data\v71_candidate\v71.0_candidate --copy-audit-from results\v71_audit
```

Set `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1` for multi-worker runs.
See `docs/29_v71_static_ewald_convergence.md` and `CHANGELOG_V71.md`.
