"""V5.1-S auxiliary libraries: sample library (2430) and repeat library (270)."""
from __future__ import annotations

import argparse
import os

from .study import (
    REPEAT_COND_IDS, REPEAT_CONFIG_IDS, SAMPLE_CONFIG_IDS, StudyConfig, V51Study,
)


def build_sample(out: str, reference: str, seed: int = 2026, stage: str = "M5",
                 scenario: str = "default", workers: int = 1, limit: int | None = None,
                 quiet: bool = False):
    cfg = StudyConfig(
        out_dir=out, stage=stage, seed=seed, scenario=scenario,
        role="sample_library", library="sample_library", limit=limit,
        workers=workers, verbose=not quiet, design_ids=list(SAMPLE_CONFIG_IDS),
        units=[1, 2, 3], replicates=[0], nominal_cache_dir=reference,
    )
    return V51Study(cfg).run()


def build_repeat(out: str, reference: str, seed: int = 2026, stage: str = "M5",
                 scenario: str = "default", workers: int = 1, limit: int | None = None,
                 quiet: bool = False):
    cfg = StudyConfig(
        out_dir=out, stage=stage, seed=seed, scenario=scenario,
        role="repeat_library", library="repeat_library", limit=limit,
        workers=workers, verbose=not quiet, design_ids=list(REPEAT_CONFIG_IDS),
        cond_ids=list(REPEAT_COND_IDS), units=[1],
        replicates=[0, 1, 2, 3, 4], nominal_cache_dir=reference,
    )
    return V51Study(cfg).run()


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("which", choices=["sample", "repeat", "all"])
    ap.add_argument("--reference", default=os.path.join("data", "v51", "v51_main"))
    ap.add_argument("--sample-out", default=os.path.join("data", "v51", "v51_sample_library"))
    ap.add_argument("--repeat-out", default=os.path.join("data", "v51", "v51_repeat_library"))
    ap.add_argument("--stage", default="M5")
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--scenario", default="default")
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--quiet", action="store_true")
    a = ap.parse_args(argv)
    if a.which in ("sample", "all"):
        build_sample(a.sample_out, a.reference, a.seed, a.stage, a.scenario,
                     a.workers, a.limit, a.quiet)
    if a.which in ("repeat", "all"):
        build_repeat(a.repeat_out, a.reference, a.seed, a.stage, a.scenario,
                     a.workers, a.limit, a.quiet)


if __name__ == "__main__":
    main()
