"""Multi-fidelity anchor interface (V5-M/V5-H).

No high-fidelity anchor is bundled with the V5-L release.  The class refuses
to silently extrapolate: ``predict`` raises when a query is outside the
anchor convex hull or when no anchors exist.  This is deliberate; the V5-L
dataset must not be presented as a calibrated high-fidelity database.
"""
from __future__ import annotations

from dataclasses import dataclass, field
import numpy as np
import pandas as pd


@dataclass
class AnchorSet:
    x: np.ndarray
    z: np.ndarray
    ids: list[str] = field(default_factory=list)
    fidelity: str = "H_direct_scale_resolving"


class MultiFidelityModel:
    def __init__(self, anchors: AnchorSet | None = None):
        self.anchors = anchors

    def predict(self, x_query: np.ndarray) -> np.ndarray:
        if self.anchors is None or len(self.anchors.x) == 0:
            raise RuntimeError("no high-fidelity anchors: refusing to extrapolate")
        # A nearest-anchor / inverse-distance placeholder is intentionally not
        # used as a calibrated correction.  Implement a verified regression and
        # independent validation before calling this a multi-fidelity model.
        raise NotImplementedError(
            "multi-fidelity interpolation requires paired H/M samples and "
            "independent anchor validation; not available in the V5-L release"
        )


def load_anchor_csv(path: str) -> AnchorSet:
    df = pd.read_csv(path)
    feature_cols = [c for c in df.columns if c.startswith("x_")]
    target_cols = [c for c in df.columns if c.startswith("z_")]
    if not feature_cols or not target_cols:
        raise ValueError("anchor CSV needs x_* features and z_* targets")
    return AnchorSet(
        x=df[feature_cols].to_numpy(float),
        z=df[target_cols].to_numpy(float),
        ids=df.get("anchor_id", pd.Series(range(len(df)))).astype(str).tolist(),
    )
