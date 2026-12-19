# V7.0 P0-05 fair baseline / PCA-oracle summary (diagnostic only)

These are synthetic-data diagnostics on `v70_main`; **never use them to tune physical closures**. Protocol: 11-dim T2 / 19-dim T1 features, in-fold standardization, validation-selected hyperparameters, train+val refit, single test evaluation. `line` is observed 20–2500 Hz 4 Hz level (621 bins). Pilots are marked `pilot` and are not formal full-protocol results.

## Benchmark runs

| file | task | target | policy | models | n_rows | mean test MAE (dB) | notes |
|---|---|---|---|---|---:|---|---|
| T1_bands_det_fixed.json | T1 | bands_det | fixed | ridge=1.019, mlp=0.668, rf=0.589, extra=0.555, pca_ridge=1.022, pca_mlp=0.782 | 18 | 0.555 | PCA-oracle K8=0.568, K16=0.099, K32=0.000, K64=0.000, K128=0.000 |
| T1_det_level_fixed.json | T1 | det_level | fixed | ridge=0.609, mlp=0.361, rf=0.274, extra=0.235 | 12 | 0.235 |  |
| T1_full_level_fixed.json | T1 | full_level | fixed | ridge=0.696, mlp=0.395, rf=0.321, extra=0.240 | 12 | 0.240 |  |
| T1_line_fixed_pilot.json | T1 | line | fixed | ridge=1.193, mlp=0.599, pca_ridge=1.194, pca_mlp=0.721 | 4 | 0.599 | PCA-oracle K8=0.615, K16=0.473, K32=0.418, K64=0.376, K128=0.302; tone=2.67, wide=0.88, W1cond=5.26, peak_err_med=54.0 Hz; PILOT (1 seed or single-split) |
| T2_bands_det_fixed.json | T2 | bands_det | fixed | ridge=2.291, mlp=0.681, rf=0.575, extra=0.685, pca_ridge=2.292, pca_mlp=0.799 | 18 | 0.575 | PCA-oracle K8=0.568, K16=0.099, K32=0.000, K64=0.000, K128=0.000 |
| T2_det_level_base_pilot.json | T2 | det_level | base | ridge=2.365, mlp=0.442, rf=0.261, extra=0.257 | 36 | 0.257 | PILOT (1 seed or single-split) |
| T2_det_level_condition_pilot.json | T2 | det_level | condition | ridge=2.710, mlp=1.783, rf=1.596, extra=1.627 | 20 | 1.596 | PILOT (1 seed or single-split) |
| T2_det_level_fixed.json | T2 | det_level | fixed | ridge=2.363, mlp=0.428, rf=0.299, extra=0.280 | 12 | 0.280 |  |
| T2_det_level_impeller_pilot.json | T2 | det_level | impeller | ridge=2.395, mlp=0.712, rf=0.565, extra=0.428 | 52 | 0.428 | PILOT (1 seed or single-split) |
| T2_full_level_fixed.json | T2 | full_level | fixed | ridge=2.411, mlp=0.437, rf=0.315, extra=0.284 | 12 | 0.284 |  |
| T2_line_fixed_pilot.json | T2 | line | fixed | ridge=2.597, mlp=0.649, pca_ridge=2.598, pca_mlp=0.840 | 4 | 0.649 | PCA-oracle K8=0.615, K16=0.473, K32=0.418, K64=0.376, K128=0.302; tone=3.35, wide=1.63, W1cond=5.60, peak_err_med=50.0 Hz; PILOT (1 seed or single-split) |

## PCA-oracle / effective rank

| file | task | policy | target | n_folds | n_targets | r_eff | PCA-oracle MAE (dB) K=8/16/32/64/128 | direct Ridge test MAE |
|---|---|---|---|---:|---:|---:|---|---:|
| pca_oracle_T1_fixed.json | T1 | fixed | det_level | 1 | 1 | 1.00 | -/-/-/-/- | 0.609 |
| pca_oracle_T1_fixed.json | T1 | fixed | full_level | 1 | 1 | 1.00 | -/-/-/-/- | 0.696 |
| pca_oracle_T1_fixed.json | T1 | fixed | bands_det | 1 | 20 | 1.23 | 0.568/0.099/0.000/0.000/0.000 | 1.019 |
| pca_oracle_T1_fixed.json | T1 | fixed | bands | 1 | 26 | 1.23 | 0.684/0.204/0.000/0.000/0.000 | 1.143 |
| pca_oracle_T1_fixed.json | T1 | fixed | line | 1 | 621 | 1.25 | 0.615/0.473/0.418/0.376/0.302 | 1.193 |
| pca_oracle_T2_base.json | T2 | base | det_level | 9 | 1 | 1.00 | -/-/-/-/- | 2.365 |
| pca_oracle_T2_base.json | T2 | base | bands_det | 9 | 20 | 1.23 | 0.597/0.102/0.000/0.000/0.000 | 2.306 |
| pca_oracle_T2_condition.json | T2 | condition | det_level | 5 | 1 | 1.00 | -/-/-/-/- | 2.710 |
| pca_oracle_T2_condition.json | T2 | condition | bands_det | 5 | 20 | 1.22 | 1.378/0.510/0.000/0.000/0.000 | 2.691 |
| pca_oracle_T2_condition.json | T2 | condition | line | 5 | 621 | 1.24 | 1.807/1.596/1.442/1.271/1.029 | 3.262 |
| pca_oracle_T2_fixed.json | T2 | fixed | det_level | 1 | 1 | 1.00 | -/-/-/-/- | 2.363 |
| pca_oracle_T2_fixed.json | T2 | fixed | full_level | 1 | 1 | 1.00 | -/-/-/-/- | 2.411 |
| pca_oracle_T2_fixed.json | T2 | fixed | bands_det | 1 | 20 | 1.23 | 0.568/0.099/0.000/0.000/0.000 | 2.291 |
| pca_oracle_T2_fixed.json | T2 | fixed | bands | 1 | 26 | 1.23 | 0.684/0.204/0.000/0.000/0.000 | 2.413 |
| pca_oracle_T2_fixed.json | T2 | fixed | line | 1 | 621 | 1.25 | 0.615/0.473/0.418/0.376/0.302 | 2.597 |
| pca_oracle_T2_impeller.json | T2 | impeller | det_level | 13 | 1 | 1.00 | -/-/-/-/- | 2.395 |
| pca_oracle_T2_impeller.json | T2 | impeller | bands_det | 13 | 20 | 1.24 | 0.609/0.104/0.000/0.000/0.000 | 2.349 |

## Key observations (E2, diagnostic)

- Fair nonlinear models (MLP, RF, ExtraTrees) predict T1/T2 deterministic-band OASPL to ~0.24–0.44 dB MAE in-distribution; V6's reported MLP-M 2.2 dB was an artifact of the defective probe (no y scaling/under-training).
- Ridge on T2 (design+condition only) is ~2.36 dB because the latent realization/physics is nonlinear; Ridge on T1 (with observed rpm/Q/etc.) drops to ~0.61 dB.
- Held-out condition groups are harder (T2 det_level MLP ~1.78 dB, RF ~1.60 dB, pilot); held-out base is similar to fixed (pilot), held-out impeller intermediate (~0.43–0.71 dB, pilot).
- 20-band deterministic spectra have r_eff~1.23 and 8 PCA components capture ~99% variance; 8-component oracle MAE ~0.57 dB, 16-component ~0.10 dB, 32-component ~0 dB. Observed bands are nearly low-rank in design/condition space.
- 621-bin line spectra have r_eff~1.25; a direct MLP pilot reaches ~0.60–0.65 dB overall MAE but tone-window/peak metrics are much harder (W1 conditional MAE ~5.5–6.2 dB, peak within one bin ~4–6%).
- All of this is on synthetic data whose labels are generated by the same reduced-order model family; it does not measure real-world learnability or physical accuracy.

