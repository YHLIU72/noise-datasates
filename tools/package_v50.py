#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Assemble the V5.0-L deliverable folders from the generated data directories."""
from __future__ import annotations

import argparse
import os
import shutil


SMALL = ["designs.csv", "runs.csv", "runs_reference.csv", "design_summary.csv",
         "split.json", "metadata.json", "uncertainty.csv", "case_manifest.jsonl"]
LARGE = ["freq_Hz.npy", "spectra_measured_dB.npy",
         "spectra_virtual_instrument_dB.npy", "spectra_physical_Pa2.npy",
         "spectra_fidelity_mask.npy"]
H5 = ["sources.h5", "operators.h5", "geometry.h5"]


def copy_set(src, dst, include_large=True, include_h5=True):
    os.makedirs(dst, exist_ok=True)
    names = SMALL + (LARGE if include_large else []) + (H5 if include_h5 else [])
    for n in names:
        p = os.path.join(src, n)
        if os.path.exists(p):
            shutil.copy2(p, os.path.join(dst, n))
    v = os.path.join(src, "validation")
    if os.path.isdir(v):
        shutil.copytree(v, os.path.join(dst, "validation"), dirs_exist_ok=True)


def write_readme(dst, title, n_runs, note):
    text = f"""# {title}

> **数据性质：`physics_hybrid_synthetic` / `fidelity = L_rom`。**
> 本包是 V5.0-L 多物理场降阶合成数据，**不是实测、不是 CFD/FEA、不是录音**。
> V5-M（RANS/URANS）与 V5-H（LES/IDDES 锚点）未执行；绝对声级由单次标定闭合决定，未与具体样机标定。

- 记录数：{n_runs}
- 频率：20–20000 Hz，df=4 Hz，4996 点
- 主谱：`spectra_measured_dB.npy`（虚拟仪器输出，dB re 20 µPa/bin）
- 物理谱：`spectra_physical_Pa2.npy`（仪器前逐频点均方声压）
- 保真度掩码：`spectra_fidelity_mask.npy`（1=closure ≤10 kHz；0=unresolved >10 kHz）
- 声源/算子/几何：`sources.h5`、`operators.h5`、`geometry.h5`（大文件，可走 Release）
- 字段说明：`field_dictionary_zh.md`
- 验证/审计：`validation/verification.json`、`validation/audit_report.json`

{note}

~~~python
import numpy as np, pandas as pd
runs = pd.read_csv("runs.csv")
f = np.load("freq_Hz.npy")
Lp = np.load("spectra_measured_dB.npy")
i = 0
oaspl = 10*np.log10(np.sum(10**(Lp[i]/10)))   # ≈ runs.OASPL_dB[i]
~~~
"""
    with open(os.path.join(dst, "README.md"), "w", encoding="utf-8") as fh:
        fh.write(text)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--main", default=os.path.join("data", "v50", "v50_L_rom"))
    ap.add_argument("--unseen", default=os.path.join("data", "v50", "v50_L_rom_unseen_ab"))
    ap.add_argument("--out", default=os.path.join("data", "deliverable"))
    a = ap.parse_args(argv)
    main_out = os.path.join(a.out, "dataset_v50_public")
    copy_set(a.main, main_out, include_large=True, include_h5=True)
    shutil.copy2(os.path.join("docs", "15_field_dictionary_v50.md"),
                 os.path.join(main_out, "field_dictionary_zh.md"))
    n_main = sum(1 for _ in open(os.path.join(a.main, "runs.csv"), encoding="utf-8")) - 1
    write_readme(main_out, "HVAC V5.0-L 公共数据集", n_main,
                 "主数据为 117 配置 × 30 工况；划分见 `split.json`。")
    unseen_out = os.path.join(a.out, "dataset_v50_unseen_ab")
    copy_set(a.unseen, unseen_out, include_large=True, include_h5=True)
    shutil.copy2(os.path.join("docs", "15_field_dictionary_v50.md"),
                 os.path.join(unseen_out, "field_dictionary_zh.md"))
    n_un = sum(1 for _ in open(os.path.join(a.unseen, "runs.csv"), encoding="utf-8")) - 1
    write_readme(unseen_out, "HVAC V5.0-L 未见结构 A/B 验证包", n_un,
                 "A/B 使用同一名义电机；未参与 V5-L 参数拟合或调参。")
    print("packaged", main_out, unseen_out)


if __name__ == "__main__":
    main()
