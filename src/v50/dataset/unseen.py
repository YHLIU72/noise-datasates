#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Generate the sealed HVAC-NEW-A/B unseen structures with the same V5-L model.

A and B reuse the exact nominal motor file and the same 30 conditions as the
main dataset.  They are sealed: no V5-L parameter was fitted on them.
"""
from __future__ import annotations

import argparse
import os

from ..configs.platform import UNSEEN
from .bbd import GenConfig, V50Study, run


def unseen_specs() -> list[dict]:
    specs = []
    for name, c in UNSEEN.items():
        specs.append(dict(
            design_id=name, impeller_id=c["impeller_id"], base_id=c["base_id"],
            split="unseen", b2_mm=c["b2_mm"], D1_D2=c["D1_D2"],
            beta2_deg=c["beta2_deg"], tongue_gap_ratio=c["tongue_gap_ratio"],
            evap_thk_mm=c["evap_thk_mm"],
        ))
    return specs


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join("data", "v50", "v50_L_rom_unseen_ab"))
    ap.add_argument("--seed", type=int, default=2027)
    a = ap.parse_args(argv)
    run(a.out, seed=a.seed, design_specs=unseen_specs(), role="unseen_ab", verbose=True)


if __name__ == "__main__":
    main()
