"""V5-M/V5-H CFD adapter interface (not executed by the V5-L release).

The V5-L driver never calls this module.  It exists so that a future RANS/
URANS/LES workflow can be plugged in without silently reusing the reduced-order
fan curve.  A real adapter must verify units, coordinate systems, sign
conventions, frequency/RMS conventions, mesh IDs and the resolved band.
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np
import pandas as pd


@dataclass
class PerformanceMap:
    Q_m3s: np.ndarray
    N_rpm: np.ndarray
    dp_total_Pa: np.ndarray
    torque_Nm: np.ndarray
    source: str
    solver_version: str
    status: str = "direct_rans"


def load_performance_map(path: str) -> PerformanceMap:
    df = pd.read_csv(path)
    need = {"Q_m3s", "N_rpm", "dp_total_Pa", "torque_Nm"}
    if not need.issubset(df.columns):
        raise ValueError(f"performance map needs columns {sorted(need)}")
    for c in need:
        if not np.all(np.isfinite(df[c])):
            raise ValueError(f"non-finite values in {c}")
    if (df.Q_m3s < 0).any() or (df.N_rpm < 0).any():
        raise ValueError("negative flow or speed")
    return PerformanceMap(
        Q_m3s=df.Q_m3s.to_numpy(float), N_rpm=df.N_rpm.to_numpy(float),
        dp_total_Pa=df.dp_total_Pa.to_numpy(float),
        torque_Nm=df.torque_Nm.to_numpy(float),
        source=path, solver_version=str(df.get("solver_version", "unknown").iloc[0]),
    )


def solve_rans(*args, **kwargs):
    raise NotImplementedError(
        "V5-M RANS/URANS adapter is not implemented. Provide a verified "
        "performance map or unsteady surface-pressure export; do not fall back "
        "to the V5-L meanline model while labelling the result as CFD."
    )
