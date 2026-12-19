# V7.0 P2-03 uncertainty, measurement layers and external validation

**External validation status: `not_externally_validated`.** This dataset is candidate synthetic data from an uncalibrated reduced-order forward model. No own experimental, CFD or FEA anchor exists.

## Uncertainty layers (kept separate, not white-noise inflation)

- **Unit-level (manufacturing) layer:** frozen per physical unit/assembly across all conditions; priors are the reused V5.1 hierarchical registry; no per-condition refresh.
- **Session/replicate layer:** ambient temperature, installation, microphone gain/position, flow/DP bias and slow RPM fluctuation are session/replicate indexed; virtual record uses independent rpm/phase/broadband random substreams (regression tested in verify.py).
- **Model-form layer:** explicit in `uncertainty.csv` (`V70-M-*`), including layout hypothesis, collector, wake momentum closure, BL regime routing, sector loads, patch coherence, cavity/panel, HF statistical extension, tone power and unavailable external anchor. These are scenarios/UNKNOWN, not independent Gaussian uncertainties.

- Repeat within-cell OASPL dBA SD: {"n_cells": 54, "median": 0.10659402771553592, "p05": 0.023260875836087255, "p95": 0.2962061074430561, "max": 0.47503121265870724}
- Unit conditional OASPL dBA SD: {"n_cells": 810, "median": 0.27216209005621544, "p05": 0.06304255789924045, "p95": 0.7181474443423441, "max": 3.0495506045973375}
- Assembly hash overlap counts (main↔unit, main↔repeat, main↔unseen, ...): {"main_unit": 27, "main_repeat": 9, "main_unseen": 0, "unit_repeat": 3, "unit_unseen": 0, "repeat_unseen": 0}

Assembly hashes are shared by design in the prior generator (same nominal design across libraries); this is a provenance/leakage caveat for naive pooling, documented rather than hidden. Use design/impeller/base/condition group splits, not random row splits.

## Measurement layers (I13_B5/C2 seed 2026 representative)

| Layer | OASPL dB | OASPL dBA | det 20–2500 dB | det dBA |
|---|---:|---:|---:|---:|
| physical_expected | 44.666 | 40.391 | 44.295 | 39.350 |
| virtual_no_background | 50.590 | 46.688 | 50.149 | 45.456 |
| virtual_full_instrument | 50.613 | 46.693 | 50.172 | 45.457 |
| virtual_full_instrument_no_aero_control | 50.785 | 46.720 | 50.359 | 45.511 |

Det-band shifts: no-background − expected = 5.854 dB; full − no-background = 0.022 dB.

## A-weighted energy fractions by validity band

`runs.csv` retains p05/median/p95 fractions for deterministic (20–2500 Hz), statistical extension (2.5–10 kHz) and unresolved (>10 kHz) bands; see `v7_library_summary.json`.

## External validation / literature comparison

The model may be compared **qualitatively** with public fan/HVAC literature using dimensionless flow/pressure coefficients and BPF–rpm linear scaling (BPF=Z*rpm/60). Because blade count, geometry, duct/measurement environment and reference surface differ, no pointwise alignment or 'measured' label is made. Literature used for prior motivation (R1–R9 in the review) is not an independent validation set. Without matched experimental/CFD/FEA data, absolute SPL and per-spectrum accuracy remain unvalidated and uncalibrated.

Operating envelope (for trend comparison only):
```json
{
  "main_phi": [
    0.1176568683314413,
    0.17490759438882647,
    0.2532194784251967
  ],
  "main_psi": [
    0.7316725351066871,
    1.1005596819535008,
    1.893830910246705
  ],
  "main_rpm_true": [
    1066.6204338083674,
    2339.9183092827825,
    3715.681620004423
  ],
  "main_Q_true_m3h": [
    146.050144829122,
    430.4751439439626,
    603.8737292190655
  ],
  "main_P_shaft_W": [
    3.5774167542731035,
    51.356466213243976,
    137.06597781477072
  ],
  "main_n": 3510,
  "unit_phi": [
    0.11787553679125497,
    0.17335308344699385,
    0.24604328341211013
  ],
  "unit_psi": [
    0.734636826491242,
    1.1108737074332584,
    1.8297672315363436
  ],
  "unit_rpm_true": [
    1072.7304604737146,
    2364.2674813847066,
    3715.914872919942
  ],
  "unit_Q_true_m3h": [
    144.88764595480598,
    428.3601474643429,
    604.5485518652921
  ],
  "unit_P_shaft_W": [
    3.5664179056809124,
    51.05920057838051,
    137.24329055777812
  ],
  "unit_n": 2430,
  "repeat_phi": [
    0.14761957007492227,
    0.188589135725177,
    0.22215771688070948
  ],
  "repeat_psi": [
    0.8089834368035889,
    1.13577843507321,
    1.543123025091992
  ],
  "repeat_rpm_true": [
    1446.273224424531,
    2611.290832469842,
    3531.1055871945314
  ],
  "repeat_Q_true_m3h": [
    252.50930175615147,
    490.689957273535,
    620.3401555050648
  ],
  "repeat_P_shaft_W": [
    11.748790001885617,
    84.9136568030612,
    134.82349828824152
  ],
  "repeat_n": 270,
  "unseen_phi": [
    0.13491304558295417,
    0.18506455528336244,
    0.20853681388234316
  ],
  "unseen_psi": [
    0.8913947629624924,
    1.1178725199326354,
    1.436864819597586
  ],
  "unseen_rpm_true": [
    1068.3674851586238,
    2364.328877417094,
    3365.7039132044706
  ],
  "unseen_Q_true_m3h": [
    156.4157813163757,
    423.7368454430952,
    611.4795729507476
  ],
  "unseen_P_shaft_W": [
    3.820106341781685,
    48.60141509569617,
    136.7625589970017
  ],
  "unseen_n": 60
}
```
