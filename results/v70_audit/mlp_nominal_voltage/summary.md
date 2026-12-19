# V7.0 T2 nominal-voltage leakage audit: MLP / ExtraTrees rerun

Original V7.0 `runs.csv` wrote `V_supply_command_V = round(nominal V_set + hidden per-run voltage jitter, 3)`; the T2 baseline used it as an 11th feature. The rerun replaces that column by the public nominal V_set mapped from `cond_id` (V51 CONDITIONS, 3 decimals). Labels, splits, seeds, folds and training grids are unchanged; only `mlp` and `extra` were rerun. Diagnostic only — never tune physics.

Jitter in `v70_main`: SD 0.0433 V, range [-0.0999, 0.0999] V; only 26/3510 runs have command == nominal; within-condition unique command values 77–91.

| File | Model | Old contaminated test MAE dB (mean [min, max]) | Nominal-voltage test MAE dB (mean [min, max]) | Δ (new−old) dB | Old params → new params | Split identical |
|---|---|---:|---:|---:|---|---|
| T2_det_level_fixed.json | extra | 0.2796 [0.2795, 0.2797] | 0.3074 [0.3072, 0.3077] | +0.0278 | ['3'] → ['5'] | True |
| T2_det_level_fixed.json | mlp | 0.4278 [0.4236, 0.4317] | 0.4466 [0.4434, 0.4514] | +0.0188 | ['[256, 256]'] → ['[256, 256]'] | True |
| T2_full_level_fixed.json | extra | 0.2837 [0.2831, 0.2841] | 0.3376 [0.3370, 0.3383] | +0.0539 | ['1'] → ['3'] | True |
| T2_full_level_fixed.json | mlp | 0.4375 [0.4288, 0.4439] | 0.4637 [0.4553, 0.4701] | +0.0262 | ['[256, 256]'] → ['[256, 256]'] | True |
| T2_bands_det_fixed.json | extra | 0.6849 [0.6843, 0.6857] | 0.6874 [0.6869, 0.6879] | +0.0025 | ['5'] → ['5'] | True |
| T2_bands_det_fixed.json | mlp | 0.6810 [0.6646, 0.6942] | 0.6874 [0.6799, 0.6995] | +0.0065 | ['[256, 256]'] → ['[256, 256]'] | True |
| T2_det_level_base_pilot.json | extra | 0.2573 [0.2236, 0.2947] | 0.2783 [0.2434, 0.3078] | +0.0210 | ['1', '3'] → ['3', '5'] | True |
| T2_det_level_base_pilot.json | mlp | 0.4424 [0.3610, 0.5296] | 0.4517 [0.3662, 0.5393] | +0.0093 | ['[256, 256]'] → ['[256, 256]'] | True |
| T2_det_level_impeller_pilot.json | extra | 0.4280 [0.2526, 0.7003] | 0.4350 [0.2355, 0.7118] | +0.0069 | ['1', '3'] → ['3', '5'] | True |
| T2_det_level_impeller_pilot.json | mlp | 0.7119 [0.3365, 1.0339] | 0.7450 [0.3282, 1.1037] | +0.0331 | ['[256, 256]'] → ['[256, 256]', '[64, 64]'] | True |
| T2_det_level_condition_pilot.json | extra | 1.6275 [0.7203, 3.0414] | 1.5962 [0.7226, 3.0539] | -0.0313 | ['1', '3'] → ['3'] | True |
| T2_det_level_condition_pilot.json | mlp | 1.7829 [1.3303, 2.4351] | 2.1867 [1.0362, 5.0425] | +0.4038 | ['[128, 128, 128]', '[256, 256]'] → ['[256, 256]', '[64, 64]'] | True |
| T2_line_fixed_pilot.json | mlp | 0.6487 [0.6487, 0.6487] | 0.6629 [0.6629, 0.6629] | +0.0142 | ['[256, 256]'] → ['[256, 256]'] | True |

Notes: `T2_bands_det_fixed` is multi-output 20-band MAE; `T2_line_fixed_pilot` is the 621-bin pilot where original budget had only `mlp` (no ExtraTrees). The condition-policy pilot has only 5 held-out condition groups and one seed; its MLP mean change is dominated by one fold/hyperparameter selection change, so do not interpret it as precision.
