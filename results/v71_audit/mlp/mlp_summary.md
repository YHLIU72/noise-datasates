# V7.1 P0-05 fair baseline / PCA-oracle summary (diagnostic only)

These are synthetic-data diagnostics on `v71_main`; **never use them to tune physical closures**. Protocol: 11-dim T2 / 19-dim T1 features, in-fold standardization, validation-selected hyperparameters, train+val refit, single test evaluation. `line` is observed 20–2500 Hz 4 Hz level (621 bins). Pilots are marked `pilot` and are not formal full-protocol results.

## Benchmark runs

| file | task | target | policy | models | n_rows | mean test MAE (dB) | notes |
|---|---|---|---|---|---:|---|---|
| T1_bands_det_fixed.json | T1 | bands_det | fixed | ridge=1.013, mlp=0.689, rf=0.568, extra=0.581, pca_ridge=1.014, pca_mlp=0.722 | 18 | 0.568 | PCA-oracle K8=0.649, K16=0.068, K32=0.000, K64=0.000, K128=0.000 |
| T1_det_level_fixed.json | T1 | det_level | fixed | ridge=0.565, mlp=0.316, rf=0.239, extra=0.218 | 12 | 0.218 |  |
| T1_full_level_fixed.json | T1 | full_level | fixed | ridge=0.574, mlp=0.323, rf=0.241, extra=0.218 | 12 | 0.218 |  |
| T1_line_fixed_pilot.json | T1 | line | fixed | ridge=0.944, mlp=0.563, pca_ridge=0.944, pca_mlp=0.679 | 4 | 0.563 | PCA-oracle K8=0.517, K16=0.416, K32=0.364, K64=0.335, K128=0.283; tone=1.96, wide=0.75, W1cond=3.57, peak_err_med=49.0 Hz; PILOT (1 seed or single-split) |
| T2_bands_det_fixed.json | T2 | bands_det | fixed | ridge=2.202, mlp=0.669, rf=0.596, extra=0.632, pca_ridge=2.202, pca_mlp=0.862 | 18 | 0.596 | PCA-oracle K8=0.649, K16=0.068, K32=0.000, K64=0.000, K128=0.000 |
| T2_det_level_base_pilot.json | T2 | det_level | base | ridge=2.441, mlp=0.414, rf=0.239, extra=0.244 | 36 | 0.239 | PILOT (1 seed or single-split) |
| T2_det_level_condition_pilot.json | T2 | det_level | condition | ridge=2.825, mlp=2.613, rf=1.652, extra=1.659 | 20 | 1.652 | PILOT (1 seed or single-split) |
| T2_det_level_fixed.json | T2 | det_level | fixed | ridge=2.441, mlp=0.417, rf=0.263, extra=0.267 | 12 | 0.263 |  |
| T2_det_level_impeller_pilot.json | T2 | det_level | impeller | ridge=2.469, mlp=0.757, rf=0.565, extra=0.429 | 52 | 0.429 | PILOT (1 seed or single-split) |
| T2_full_level_fixed.json | T2 | full_level | fixed | ridge=2.455, mlp=0.432, rf=0.276, extra=0.278 | 12 | 0.276 |  |
| T2_line_fixed_pilot.json | T2 | line | fixed | ridge=2.547, mlp=0.611, pca_ridge=2.547, pca_mlp=0.772 | 4 | 0.611 | PCA-oracle K8=0.517, K16=0.416, K32=0.364, K64=0.335, K128=0.283; tone=2.78, wide=1.59, W1cond=4.22, peak_err_med=50.0 Hz; PILOT (1 seed or single-split) |

## PCA-oracle / effective rank

| file | task | policy | target | n_folds | n_targets | r_eff | PCA-oracle MAE (dB) K=8/16/32/64/128 | direct Ridge test MAE |
|---|---|---|---|---:|---:|---:|---|---:|
| pca_oracle_T1_fixed.json | T1 | fixed | det_level | 1 | 1 | 1.00 | -/-/-/-/- | 0.565 |
| pca_oracle_T1_fixed.json | T1 | fixed | bands_det | 1 | 20 | 1.26 | 0.649/0.068/0.000/0.000/0.000 | 1.013 |
| pca_oracle_T1_fixed.json | T1 | fixed | bands | 1 | 26 | 1.29 | 0.639/0.164/0.000/0.000/0.000 | 0.971 |
| pca_oracle_T1_fixed.json | T1 | fixed | line | 1 | 621 | 1.24 | 0.517/0.416/0.364/0.335/0.283 | 0.944 |
| pca_oracle_T2_base.json | T2 | base | det_level | 9 | 1 | 1.00 | -/-/-/-/- | 2.441 |
| pca_oracle_T2_base.json | T2 | base | bands_det | 9 | 20 | 1.26 | 0.654/0.069/0.000/0.000/0.000 | 2.232 |
| pca_oracle_T2_base.json | T2 | base | bands | 9 | 26 | 1.29 | 0.659/0.175/0.000/0.000/0.000 | 2.319 |
| pca_oracle_T2_base.json | T2 | base | line | 9 | 621 | 1.25 | 0.527/0.430/0.379/0.344/0.289 | 2.543 |
| pca_oracle_T2_condition.json | T2 | condition | det_level | 5 | 1 | 1.00 | -/-/-/-/- | 2.825 |
| pca_oracle_T2_condition.json | T2 | condition | bands_det | 5 | 20 | 1.25 | 1.415/0.360/0.000/0.000/0.000 | 2.591 |
| pca_oracle_T2_condition.json | T2 | condition | bands | 5 | 26 | 1.28 | 1.749/0.731/0.000/0.000/0.000 | 2.711 |
| pca_oracle_T2_condition.json | T2 | condition | line | 5 | 621 | 1.23 | 1.993/1.374/1.283/1.179/0.974 | 3.315 |
| pca_oracle_T2_fixed.json | T2 | fixed | det_level | 1 | 1 | 1.00 | -/-/-/-/- | 2.441 |
| pca_oracle_T2_fixed.json | T2 | fixed | bands_det | 1 | 20 | 1.26 | 0.649/0.068/0.000/0.000/0.000 | 2.202 |
| pca_oracle_T2_fixed.json | T2 | fixed | bands | 1 | 26 | 1.29 | 0.639/0.164/0.000/0.000/0.000 | 2.293 |
| pca_oracle_T2_fixed.json | T2 | fixed | line | 1 | 621 | 1.24 | 0.517/0.416/0.364/0.335/0.283 | 2.547 |
| pca_oracle_T2_impeller.json | T2 | impeller | det_level | 13 | 1 | 1.00 | -/-/-/-/- | 2.469 |
| pca_oracle_T2_impeller.json | T2 | impeller | bands_det | 13 | 20 | 1.27 | 0.657/0.070/0.000/0.000/0.000 | 2.263 |
| pca_oracle_T2_impeller.json | T2 | impeller | bands | 13 | 26 | 1.30 | 0.663/0.179/0.000/0.000/0.000 | 2.349 |
| pca_oracle_T2_impeller.json | T2 | impeller | line | 13 | 621 | 1.24 | 0.534/0.429/0.380/0.349/0.295 | 2.551 |

## Key observations (E2, diagnostic)

- Read the numbers from the tables above for this library/version; older hard-coded prose numbers must not be carried over between versions.
- Fair nonlinear models (MLP, RF, ExtraTrees) predict T1/T2 deterministic-band OASPL well in-distribution; Ridge on T2 (design+condition only) is much worse because the latent realization and physics are nonlinear, while Ridge on T1 (with observed rpm/Q/etc.) improves substantially.
- Held-out condition groups are harder than fixed-split in-distribution results; base/impeller group holdouts are intermediate. Pilot rows use one seed (and one fold per group) and are not formal full-protocol estimates.
- 20-band deterministic spectra are nearly low-rank in design/condition space: a small number of PCA components reconstructs them with low oracle MAE; this measures low label rank, not model skill.
- 621-bin line spectra: overall per-bin MLP error can look modest while tone-window / W1 / peak metrics are much harder; conditional W1/peak metrics use observed rpm and are not blind T2 predictions.
- All of this is on synthetic data whose labels are generated by the same reduced-order model family; it does not measure real-world learnability or physical accuracy. Never tune physics from ML metrics.

