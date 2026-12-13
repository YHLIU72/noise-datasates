#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Trend comparison of V5.0-L against the digitised Grigg et al. curve.

This is a speed-slope/trend check only.  The Grigg data are a different HVAC
unit, 1 m rear array, foot/full-recirculation; V5 C3 is foot/recirculation at
0.5 m.  Absolute levels are not directly comparable.
"""
from __future__ import annotations

import argparse
import json
import os

import numpy as np
import pandas as pd


def slope_db_per_decade(rpm, level):
    x = np.log10(np.asarray(rpm, float))
    y = np.asarray(level, float)
    m, b = np.polyfit(x, y, 1)
    return float(m), float(b)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default=os.path.join("data", "v50", "v50_L_rom"))
    ap.add_argument("--grigg", default=os.path.join("metadata", "grigg_fig5b.csv"))
    ap.add_argument("--out", default=None)
    a = ap.parse_args(argv)
    g = pd.read_csv(a.grigg)
    R = pd.read_csv(os.path.join(a.data, "runs.csv"))
    v = R[R.cond_group == "C3_FOOT_REC_COLD"].copy()
    # Median across designs in 100 rpm bins.
    v["rpm_bin"] = (v.rpm_meas / 100).round() * 100
    med = v.groupby("rpm_bin")["OASPL_dBA"].median().reset_index()
    med = med[(med.rpm_bin >= 1000) & (med.rpm_bin <= 4000)]
    gs, gb = slope_db_per_decade(g.rpm, g.LpA_dB_digitized)
    vs, vb = slope_db_per_decade(med.rpm_bin, med.OASPL_dBA)
    out = dict(
        note=("Trend-only comparison; different unit, distance and mode. "
              "Not a physical validation."),
        grigg=dict(n=len(g), slope_dB_per_decade=gs, intercept=gb,
                   doi=str(g.source_doi.iloc[0]), data_type=str(g.data_type.iloc[0])),
        v5=dict(n=len(med), slope_dB_per_decade=vs, intercept=vb,
                condition="C3_FOOT_REC_COLD, median across designs, 0.5 m"),
        slope_difference_dB_per_decade=vs - gs,
        distance_note="Grigg is 1 m rear array; V5 is 0.5 m. A 6 dB free-field offset is not applied to the slope comparison.",
    )
    print(json.dumps(out, ensure_ascii=False, indent=2))
    if a.out:
        os.makedirs(os.path.dirname(a.out), exist_ok=True)
        with open(a.out, "w", encoding="utf-8") as fh:
            json.dump(out, fh, ensure_ascii=False, indent=2)
    return out


if __name__ == "__main__":
    main()
