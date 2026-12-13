#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Write SHA256 checksums for a generated V5 dataset directory."""
from __future__ import annotations

import argparse
import hashlib
import os


def sha256(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("data_dir")
    ap.add_argument("--out", default=None)
    a = ap.parse_args(argv)
    out = a.out or os.path.join(os.path.dirname(a.data_dir.rstrip("/\\")),
                                "checksums_v50_dataset.txt")
    rows = []
    for root, dirs, files in os.walk(a.data_dir):
        dirs.sort()
        for name in sorted(files):
            p = os.path.join(root, name)
            rel = os.path.relpath(p, a.data_dir)
            rows.append((rel.replace("\\", "/"), sha256(p), os.path.getsize(p)))
    with open(out, "w", encoding="utf-8") as fh:
        for rel, h, size in rows:
            fh.write(f"{h}  {size:>12d}  {rel}\n")
    print(f"wrote {out} ({len(rows)} files)")


if __name__ == "__main__":
    main()
