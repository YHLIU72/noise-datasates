"""Export the v4.3 narrowband observed spectrum (4 Hz grid, 20-10000 Hz) to
long-format CSV tables split by train/validation/test.

Each output row = one record x one frequency point:
  unit, split, mode_name, nominal_rpm, pressure_index, freq_Hz, spec_nb_Z_db, spec_nb_A_db

Only the observed narrowband levels (spec_nb_Z_db / spec_nb_A_db) are exported to
keep the tables manageable; all other narrowband fields remain in unit_XXX.npz.

Run:
  python export_narrowband.py                 # -> v43_narrowband/
  python export_narrowband.py SRC OUT
"""
from __future__ import annotations

import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "src" / "legacy"))
import hvac_generator_v4 as v41  # noqa: E402

MODES = list(v41.MODES)
SPEEDS = list(v41.SPEEDS)


def main() -> None:
    src = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "data" / "legacy" / "v43_reference_full"
    out = Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / "data" / "legacy" / "v43_narrowband"
    if not (src / "manifest.json").is_file():
        raise SystemExit(f"未找到 v4.3 数据: {src}")
    out.mkdir(parents=True, exist_ok=True)
    man = json.loads((src / "manifest.json").read_text(encoding="utf-8"))

    with np.load(src / "axes.npz", allow_pickle=False) as ax:
        freq = ax["nb_Hz"].astype(np.int32)
    header = "unit,split,mode_name,nominal_rpm,pressure_index,freq_Hz,spec_nb_Z_db,spec_nb_A_db"

    handles = {}
    wrote_header = set()
    for split in ("train", "validation", "test"):
        handles[split] = (out / f"narrowband_{split}.csv").open("w", encoding="utf-8-sig", newline="")

    written = {"train": 0, "validation": 0, "test": 0}
    try:
        for model in man["models"]:
            uid = int(model["unit"])
            split = model["split"]
            with np.load(src / model["file"], allow_pickle=False) as d:
                keys = d["sample_keys"]
                z = np.round(d["spec_nb_Z_db"].astype(float), 2)
                a = np.round(d["spec_nb_A_db"].astype(float), 2)
            n_rec = keys.shape[0]
            n_f = freq.size
            # long-format identity columns
            unit_col = np.repeat(keys[:, 0].astype(int), n_f)
            mode_col = np.tile(np.array([MODES[m] for m in keys[:, 1]]), (n_f, 1)).T.reshape(-1)
            rpm_col = np.tile(np.array([SPEEDS[s] for s in keys[:, 2]], dtype=int), (n_f, 1)).T.reshape(-1)
            pres_col = np.repeat(keys[:, 3].astype(int), n_f)
            freq_col = np.tile(freq, n_rec)
            split_col = np.full(n_rec * n_f, split)
            frame = np.column_stack([unit_col, split_col, mode_col, rpm_col,
                                     pres_col, freq_col, z.reshape(-1), a.reshape(-1)])
            np.savetxt(handles[split], frame, delimiter=",", fmt="%s",
                       header=header if split not in wrote_header else "",
                       comments="")
            wrote_header.add(split)
            written[split] += n_rec * n_f
            if uid % 10 == 0 or uid == len(man["models"]) - 1:
                print(f"narrowband units {uid:03d}/{len(man['models'])-1:03d}", flush=True)
    finally:
        for h in handles.values():
            h.close()

    for split in ("train", "validation", "test"):
        size_mb = (out / f"narrowband_{split}.csv").stat().st_size / 1e6
        print(f"{split}: rows={written[split]}, size={size_mb:.1f} MB", flush=True)
    print("done ->", out.resolve())


if __name__ == "__main__":
    main()
