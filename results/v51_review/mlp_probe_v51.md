# V5.1-S corrected complexity and MLP probe

Generated: 2026-12-14T09:28:52.649943+00:00
Diagnostic only; no ML metric is a release gate.

## Data

- Main directory: `data\v51\v51_main`
- Runs: 3510, designs: 117
- Spectrum band: 20-10 kHz, df = 4.0 Hz, 2496 bins

## Complexity (corrected definitions)

| PCA variant | rank95 | rank99 | effective rank | top1 share |
|---|---:|---:|---:|---:|
| row_centered | 20 | 153 | 3.6 | 0.793 |
| column_centered | 16 | 137 | 3.2 | 0.818 |
| detrended_residual | 77 | 307 | 12.8 | 0.513 |

- Roughness (second-difference abs mean): raw=0.562 dB, tone-masked=0.492 dB (median run values 0.495 dB).
- Local peaks (prominence>3.0 dB, distance=3, width=1): median 29.0 per run.
- Tone mask: 15.28% of bins per run (2-D per-run mask, not union).

## Task results (test split)

### T1_observed_workpoint::OASPL_dB (T1_observed_workpoint)
- ridge: MAE=2.399 dB, by-design 95% CI half-width=0.115 dB, n_groups=26
- mlp: MAE=2.980 dB, by-design 95% CI half-width=0.313 dB, n_groups=26
- residual_mlp: MAE=1.243 dB, by-design 95% CI half-width=0.194 dB, n_groups=26

### T1_observed_workpoint::OASPL_dBA (T1_observed_workpoint)
- ridge: MAE=3.232 dB, by-design 95% CI half-width=0.093 dB, n_groups=26
- mlp: MAE=3.323 dB, by-design 95% CI half-width=0.189 dB, n_groups=26
- residual_mlp: MAE=0.790 dB, by-design 95% CI half-width=0.042 dB, n_groups=26

### T1_observed_workpoint::BPF_prominence_dB (T1_observed_workpoint)
- ridge: MAE=6.342 dB, by-design 95% CI half-width=0.393 dB, n_groups=26
- mlp: MAE=4.815 dB, by-design 95% CI half-width=0.341 dB, n_groups=26
- residual_mlp: MAE=2.223 dB, by-design 95% CI half-width=0.196 dB, n_groups=26

### T1_observed_workpoint::BPF1_SPL_dB (T1_observed_workpoint)
- ridge: MAE=5.090 dB, by-design 95% CI half-width=0.195 dB, n_groups=26
- mlp: MAE=4.988 dB, by-design 95% CI half-width=0.233 dB, n_groups=26
- residual_mlp: MAE=1.786 dB, by-design 95% CI half-width=0.113 dB, n_groups=26

### T1_observed_workpoint::bands_31 (T1_observed_workpoint)
- ridge: band MAE=1.717 dB
- mlp: band MAE=2.338 dB
- residual_mlp: band MAE=0.952 dB
- pca_mlp: band MAE=1.316 dB

### T2_design_command::OASPL_dB (T2_design_command)
- ridge: MAE=2.768 dB, by-design 95% CI half-width=0.160 dB, n_groups=26
- mlp: MAE=3.677 dB, by-design 95% CI half-width=0.511 dB, n_groups=26
- residual_mlp: MAE=1.244 dB, by-design 95% CI half-width=0.174 dB, n_groups=26

### T2_design_command::OASPL_dBA (T2_design_command)
- ridge: MAE=3.633 dB, by-design 95% CI half-width=0.099 dB, n_groups=26
- mlp: MAE=4.020 dB, by-design 95% CI half-width=0.268 dB, n_groups=26
- residual_mlp: MAE=0.949 dB, by-design 95% CI half-width=0.058 dB, n_groups=26

### T2_design_command::BPF_prominence_dB (T2_design_command)
- ridge: MAE=6.342 dB, by-design 95% CI half-width=0.403 dB, n_groups=26
- mlp: MAE=6.382 dB, by-design 95% CI half-width=0.396 dB, n_groups=26
- residual_mlp: MAE=2.418 dB, by-design 95% CI half-width=0.186 dB, n_groups=26

### T2_design_command::BPF1_SPL_dB (T2_design_command)
- ridge: MAE=5.699 dB, by-design 95% CI half-width=0.181 dB, n_groups=26
- mlp: MAE=5.594 dB, by-design 95% CI half-width=0.233 dB, n_groups=26
- residual_mlp: MAE=2.026 dB, by-design 95% CI half-width=0.120 dB, n_groups=26

### T2_design_command::bands_31 (T2_design_command)
- ridge: band MAE=2.387 dB
- mlp: band MAE=2.701 dB
- residual_mlp: band MAE=1.013 dB
- pca_mlp: band MAE=1.498 dB

## Few-shot and probabilistic diagnostics

- T4 leave-impeller-out: zero-shot MAE=3.041 dB; 5-shot MAE=3.008 dB (folds=13).
- T5_probabilistic_T1: NLL=8.022, 90% coverage=48.2%, MSE=12.970, mean predicted variance=3.954, sample-library conditional std median=0.601 dB
- T5_probabilistic_T2: NLL=5.065, 90% coverage=49.6%, MSE=20.363, mean predicted variance=5.334, sample-library conditional std median=0.601 dB

## A/B unseen-family diagnostic (not external validation)

- T1_observed_workpoint / OASPL_dB: MAE=3.916 dB; by-design CI half-width=3.556 dB
- T1_observed_workpoint / OASPL_dBA: MAE=3.667 dB; by-design CI half-width=1.643 dB
- T1_observed_workpoint / BPF_prominence_dB: MAE=5.110 dB; by-design CI half-width=1.347 dB
- T2_design_command / OASPL_dB: MAE=4.943 dB; by-design CI half-width=0.950 dB
- T2_design_command / OASPL_dBA: MAE=4.731 dB; by-design CI half-width=0.461 dB
- T2_design_command / BPF_prominence_dB: MAE=6.446 dB; by-design CI half-width=0.716 dB

## Notes

- MLP/PCA metrics are diagnostic only and were not used to tune coefficients.
- 10-20 kHz bins are outside the high-fidelity closure band and are not scored here.
- A/B are same-family unseen designs; they are not independent-platform validation.
