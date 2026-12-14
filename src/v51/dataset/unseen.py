"""V5.1-S sealed unseen A/B dataset driver.

A/B reads the frozen main reference scales/priors and is never fitted on A/B.
"""
from __future__ import annotations

import argparse
import os

from ..configs.platform import UNSEEN
from .study import StudyConfig, V51Study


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
    ap.add_argument("--out", default=os.path.join("data", "v51", "v51_unseen_ab"))
    ap.add_argument("--stage", default="M5")
    ap.add_argument("--seed", type=int, default=20261213)
    ap.add_argument("--scenario", default="default")
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--quiet", action="store_true")
    ap.add_argument("--reference", default=os.path.join("data", "v51", "v51_main"),
                    help="main dataset directory whose frozen scales/priors are reused")
    a = ap.parse_args(argv)
    cfg = StudyConfig(
        out_dir=a.out, stage=a.stage, seed=a.seed, scenario=a.scenario,
        role="ab", library="ab", limit=a.limit, workers=a.workers,
        verbose=not a.quiet, design_specs=unseen_specs(),
        nominal_cache_dir=None,
    )
    return V51Study(cfg).run()


if __name__ == "__main__":
    main()
