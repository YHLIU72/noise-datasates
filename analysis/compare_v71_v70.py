"""Paired comparison V7.1 - V7.0 candidate libraries (diagnostic only)."""
from __future__ import annotations

import argparse
import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

LIBS = ["main", "unit", "repeat", "unseen"]
COLS = ["OASPL_dB", "OASPL_dBA", "OASPL_deterministic_dBA",
        "BPF_W1_dB", "BPF_prominence_dB"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--v70", default="data/v70_candidate/v70.0_candidate")
    ap.add_argument("--v71", default="data/v71_candidate/v71.0_candidate")
    ap.add_argument("--out", default="results/v71_audit")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    counts = []
    for role in LIBS:
        p0 = Path(a.v70) / f"v70_{role}" / "runs.csv"
        p1 = Path(a.v71) / f"v71_{role}" / "runs.csv"
        r0 = pd.read_csv(p0)
        r1 = pd.read_csv(p1)
        key0 = r0["parent_task_key"].astype(str) if "parent_task_key" in r0.columns else r0["seed_key"].astype(str)
        key1 = r1["parent_task_key"].astype(str)
        r0 = r0.assign(parent_task_key=key0)
        r1 = r1.assign(parent_task_key=key1)
        merged = r1.merge(r0[["parent_task_key"] + COLS].drop_duplicates("parent_task_key"),
                          on="parent_task_key", how="inner", suffixes=("_v71", "_v70"))
        counts.append(dict(role=role, n_v70=int(len(r0)), n_v71=int(len(r1)), n_paired=int(len(merged))))
        for _, m in merged.iterrows():
            row = dict(role=role, parent_task_key=m["parent_task_key"],
                       design_id=m.get("design_id_v71", m.get("design_id")),
                       cond_id=int(m["cond_id_v71"]) if "cond_id_v71" in m else int(m["cond_id"]))
            for c in COLS:
                if f"{c}_v71" in m and f"{c}_v70" in m:
                    row[f"v70_{c}"] = float(m[f"{c}_v70"])
                    row[f"v71_{c}"] = float(m[f"{c}_v71"])
                    row[f"delta_{c}"] = float(m[f"{c}_v71"] - m[f"{c}_v70"])
            rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv(out / "v71_v70_paired_deltas.csv", index=False)
    summary = {}
    for c in COLS:
        col = f"delta_{c}"
        if col in df:
            x = df[col].dropna()
            summary[c] = dict(n=int(len(x)), median=float(x.median()), mean=float(x.mean()),
                              iqr=float(x.quantile(.75) - x.quantile(.25)),
                              p05=float(x.quantile(.05)), p95=float(x.quantile(.95)),
                              max_abs=float(x.abs().max()))
    payload = dict(generated_utc=datetime.now(timezone.utc).isoformat(),
                   counts=counts, deltas_v71_minus_v70=summary,
                   note="paired on identical parent_task_key; accepted in both; diagnostic only")
    (out / "v71_v70_paired_summary.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
    pd.DataFrame(counts).to_csv(out / "v71_v70_pair_counts.csv", index=False)
    print(json.dumps(payload, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
