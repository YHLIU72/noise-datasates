"""Export human-readable structure and operating-condition indexes for a v4.2 database."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np


def _write_csv(path: Path, rows: list[dict], fields: list[str]) -> None:
    with path.open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def export_tables(database: Path) -> dict[str, int]:
    manifest_path = database / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if manifest.get("data_kind") != "frequency_domain_synthetic":
        raise ValueError("Input manifest is not labeled as v4.2 frequency-domain synthetic data")

    geometry_fields = list(manifest["geometry_fields"])
    operating_fields = list(manifest["operating_fields"])
    mode_names = list(manifest["mode_names"])
    speed_levels = list(manifest["speed_levels_rpm"])
    pressure_fractions = list(manifest["pressure_fractions"])
    models = manifest["models"]

    units = []
    records = []
    for model in models:
        geometry = dict(zip(geometry_fields, model["geometry"]))
        units.append({
            "unit_id": model["unit"],
            "split": model["split"],
            "accepted_records": model["accepted"],
            "rejected_records": len(model["rejected"]),
            **geometry,
        })
        if not model["file"]:
            continue
        with np.load(database / model["file"], allow_pickle=False) as part:
            keys = part["sample_keys"]
            operating = part["operating"]
            if keys.shape[0] != operating.shape[0]:
                raise ValueError(f"sample_keys/operating row mismatch in {model['file']}")
            if operating.shape[1] != len(operating_fields):
                raise ValueError(f"Unexpected operating column count in {model['file']}")
            for key, values in zip(keys, operating):
                uid, mode_index, speed_index, pressure_index = map(int, key)
                if uid != int(model["unit"]):
                    raise ValueError(f"Unit ID mismatch in {model['file']}")
                records.append({
                    "unit_id": uid,
                    "split": model["split"],
                    "mode_index": mode_index,
                    "mode": mode_names[mode_index],
                    "speed_index": speed_index,
                    "nominal_rpm": speed_levels[speed_index],
                    "pressure_index": pressure_index,
                    "pressure_fraction": pressure_fractions[pressure_index],
                    **geometry,
                    **dict(zip(operating_fields, map(float, values))),
                })

    condition_keys = sorted({
        (row["mode_index"], row["speed_index"], row["pressure_index"])
        for row in records
    })
    conditions = [
        {
            "mode_index": mode,
            "mode": mode_names[mode],
            "speed_index": speed,
            "nominal_rpm": speed_levels[speed],
            "pressure_index": pressure,
            "pressure_fraction": pressure_fractions[pressure],
        }
        for mode, speed, pressure in condition_keys
    ]
    expected_records = int(manifest["summary"]["accepted"])
    if len(records) != expected_records:
        raise ValueError(f"Expected {expected_records} records but read {len(records)}")
    if len(conditions) != 84 and len(models) == 60:
        raise ValueError(f"Expected 84 unique conditions for a full database, got {len(conditions)}")

    _write_csv(database / "units_60.csv", units,
               ["unit_id", "split", "accepted_records", "rejected_records", *geometry_fields])
    _write_csv(database / "conditions_84.csv", conditions,
               ["mode_index", "mode", "speed_index", "nominal_rpm",
                "pressure_index", "pressure_fraction"])
    _write_csv(database / "records_5040.csv", records,
               ["unit_id", "split", "mode_index", "mode", "speed_index", "nominal_rpm",
                "pressure_index", "pressure_fraction", *geometry_fields, *operating_fields])
    return {"units": len(units), "conditions": len(conditions), "records": len(records)}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("database", type=Path, help="v4.2 database directory")
    args = parser.parse_args()
    print(json.dumps(export_tables(args.database), indent=2))


if __name__ == "__main__":
    main()
