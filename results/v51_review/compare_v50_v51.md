# V5.0-L vs V5.1-S corrected comparison

Generated: 2026-12-14T09:31:11.952351+00:00

Diagnostic comparison only; V5.0 used legacy expected spectra while V5.1-S uses Welch time-series observation.

## v50

- runs=3510
- PCA row-centered rank95=5, column-centered=1, detrended=7
- roughness raw=0.019 dB, tone-masked=0.015 dB
- median peaks/run=4.00
- T2 OASPL Ridge MAE=1.905 dB, MLP MAE=3.423 dB

## v51

- runs=3510
- PCA row-centered rank95=20, column-centered=16, detrended=77
- roughness raw=0.562 dB, tone-masked=0.492 dB
- median peaks/run=29.00
- T2 OASPL Ridge MAE=2.768 dB, MLP MAE=3.981 dB
- virtual-expected layer roughness masked=0.143 dB, row rank95=21

