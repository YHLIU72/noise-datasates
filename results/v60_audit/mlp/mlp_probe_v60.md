# V6.0 candidate MLP / baseline diagnostic

Generated: 2026-12-14T15:24:43.380677+00:00  
Main: `F:\lyh\noise dataset\data\v60_candidate\v60.0_candidate\v60_main`; runs=3368, designs=117.

Diagnostic only; MLP accuracy is not a V6 release gate.

## Scalar test-split metrics (MAE dB)

| task | model | MAE | RMSE | by-design 95% CI half-width |
|---|---|---:|---:|---:|
| T1_observed_workpoint__OASPL_dB | ridge | 0.640 | 0.816 | 0.057 |
| T1_observed_workpoint__OASPL_dB | random_forest | 0.389 | 0.548 | 0.043 |
| T1_observed_workpoint__OASPL_dB | mlp_s | 2.074 | 2.587 | 0.304 |
| T1_observed_workpoint__OASPL_dB | mlp_m | 1.995 | 2.414 | 0.316 |
| T1_observed_workpoint__OASPL_dBA | ridge | 0.715 | 0.935 | 0.047 |
| T1_observed_workpoint__OASPL_dBA | random_forest | 0.379 | 0.572 | 0.029 |
| T1_observed_workpoint__OASPL_dBA | mlp_s | 2.003 | 2.519 | 0.290 |
| T1_observed_workpoint__OASPL_dBA | mlp_m | 1.932 | 2.355 | 0.295 |
| T1_observed_workpoint__OASPL_deterministic_dBA | ridge | 0.626 | 0.785 | 0.045 |
| T1_observed_workpoint__OASPL_deterministic_dBA | random_forest | 0.292 | 0.387 | 0.034 |
| T1_observed_workpoint__OASPL_deterministic_dBA | mlp_s | 1.890 | 2.378 | 0.281 |
| T1_observed_workpoint__OASPL_deterministic_dBA | mlp_m | 1.766 | 2.162 | 0.266 |
| T1_observed_workpoint__BPF_W1_dB | ridge | 2.861 | 3.633 | 0.141 |
| T1_observed_workpoint__BPF_W1_dB | random_forest | 0.876 | 1.272 | 0.073 |
| T1_observed_workpoint__BPF_W1_dB | mlp_s | 2.920 | 3.645 | 0.180 |
| T1_observed_workpoint__BPF_W1_dB | mlp_m | 2.093 | 2.698 | 0.155 |
| T1_observed_workpoint__BPF_tone_SPL_dB | ridge | 2.666 | 3.389 | 0.176 |
| T1_observed_workpoint__BPF_tone_SPL_dB | random_forest | 0.900 | 1.383 | 0.093 |
| T1_observed_workpoint__BPF_tone_SPL_dB | mlp_s | 2.794 | 3.565 | 0.224 |
| T1_observed_workpoint__BPF_tone_SPL_dB | mlp_m | 2.420 | 3.186 | 0.223 |
| T2_design_command__OASPL_dB | ridge | 2.232 | 2.686 | 0.147 |
| T2_design_command__OASPL_dB | random_forest | 0.365 | 0.510 | 0.050 |
| T2_design_command__OASPL_dB | mlp_s | 3.704 | 4.605 | 0.442 |
| T2_design_command__OASPL_dB | mlp_m | 2.623 | 3.325 | 0.286 |
| T2_design_command__OASPL_dBA | ridge | 2.534 | 3.047 | 0.190 |
| T2_design_command__OASPL_dBA | random_forest | 0.364 | 0.552 | 0.052 |
| T2_design_command__OASPL_dBA | mlp_s | 3.837 | 4.762 | 0.378 |
| T2_design_command__OASPL_dBA | mlp_m | 2.215 | 2.802 | 0.429 |
| T2_design_command__OASPL_deterministic_dBA | ridge | 2.399 | 2.898 | 0.170 |
| T2_design_command__OASPL_deterministic_dBA | random_forest | 0.310 | 0.423 | 0.042 |
| T2_design_command__OASPL_deterministic_dBA | mlp_s | 3.634 | 4.513 | 0.351 |
| T2_design_command__OASPL_deterministic_dBA | mlp_m | 2.063 | 2.595 | 0.386 |
| T2_design_command__BPF_W1_dB | ridge | 4.294 | 5.243 | 0.199 |
| T2_design_command__BPF_W1_dB | random_forest | 0.884 | 1.405 | 0.088 |
| T2_design_command__BPF_W1_dB | mlp_s | 3.599 | 4.538 | 0.220 |
| T2_design_command__BPF_W1_dB | mlp_m | 2.395 | 3.014 | 0.173 |
| T2_design_command__BPF_tone_SPL_dB | ridge | 4.011 | 4.919 | 0.392 |
| T2_design_command__BPF_tone_SPL_dB | random_forest | 1.072 | 1.776 | 0.138 |
| T2_design_command__BPF_tone_SPL_dB | mlp_s | 3.794 | 4.734 | 0.342 |
| T2_design_command__BPF_tone_SPL_dB | mlp_m | 2.979 | 3.773 | 0.229 |

## Band / spectrum task summary

- T1_observed_workpoint__iec26_bands / ridge: band MAE=1.275 dB
- T1_observed_workpoint__iec26_bands / mlp_s: band MAE=2.200 dB
- T1_observed_workpoint__iec26_bands / pca_mlp: band MAE=1.296 dB
- T1_observed_workpoint__spectrum_det / ridge: line MAE=1.238 dB, off-tone MAE=1.185 dB, BPF1 peak err median=40.00 Hz, W1 err median=4.888 dB
- T1_observed_workpoint__spectrum_det / pca_mlp: line MAE=1.182 dB, off-tone MAE=1.129 dB, BPF1 peak err median=44.00 Hz, W1 err median=5.035 dB
- T2_design_command__iec26_bands / ridge: band MAE=2.495 dB
- T2_design_command__iec26_bands / mlp_s: band MAE=3.660 dB
- T2_design_command__iec26_bands / pca_mlp: band MAE=1.363 dB
- T2_design_command__spectrum_det / ridge: line MAE=2.660 dB, off-tone MAE=2.614 dB, BPF1 peak err median=44.00 Hz, W1 err median=5.853 dB
- T2_design_command__spectrum_det / pca_mlp: line MAE=1.194 dB, off-tone MAE=1.144 dB, BPF1 peak err median=44.00 Hz, W1 err median=4.859 dB

## Same-family unseen A/B diagnostic (not external validation)

- T1_observed_workpoint / OASPL_dBA / ridge: MAE=0.719 dB
- T1_observed_workpoint / OASPL_dBA / mlp_s: MAE=3.580 dB
- T1_observed_workpoint / OASPL_deterministic_dBA / ridge: MAE=0.618 dB
- T1_observed_workpoint / OASPL_deterministic_dBA / mlp_s: MAE=3.345 dB
- T1_observed_workpoint / BPF_W1_dB / ridge: MAE=3.005 dB
- T1_observed_workpoint / BPF_W1_dB / mlp_s: MAE=3.321 dB
- T1_observed_workpoint / BPF_tone_SPL_dB / ridge: MAE=3.094 dB
- T1_observed_workpoint / BPF_tone_SPL_dB / mlp_s: MAE=3.861 dB
- T2_design_command / OASPL_dBA / ridge: MAE=2.609 dB
- T2_design_command / OASPL_dBA / mlp_s: MAE=6.171 dB
- T2_design_command / OASPL_deterministic_dBA / ridge: MAE=2.356 dB
- T2_design_command / OASPL_deterministic_dBA / mlp_s: MAE=5.824 dB
- T2_design_command / BPF_W1_dB / ridge: MAE=4.387 dB
- T2_design_command / BPF_W1_dB / mlp_s: MAE=6.066 dB
- T2_design_command / BPF_tone_SPL_dB / ridge: MAE=4.675 dB
- T2_design_command / BPF_tone_SPL_dB / mlp_s: MAE=6.283 dB
