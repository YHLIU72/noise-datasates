#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""从 v4bbd_dataset 画两张代表性频谱图.

用法: python plot_spectra.py [数据目录]   (默认 ../data/v40/v4bbd_dataset)
"""
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib as mpl
mpl.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
mpl.rcParams["axes.unicode_minus"] = False

o = sys.argv[1] if len(sys.argv) > 1 else "data/v40/v4bbd_dataset"
R = pd.read_csv(f"{o}/runs.csv")
S = np.load(f"{o}/spectra_measured_dB.npy").astype(float)
f = np.load(f"{o}/freq_Hz.npy").astype(float)
D = pd.read_csv(f"{o}/designs.csv")

def rid_of(base, imp, level, grp="C1_VENT_REC_COLD"):
    m = R[(R.base_id == base) & (R.impeller_id == imp) & (R.blower_level == level) & (R.cond_group == grp)]
    return int(m.run_id.values[0]) if len(m) else None

# ---------- 图1: 同一基座 B5、主工况最高档，对比不同叶轮 ----------
fig, ax = plt.subplots(figsize=(10, 4.6))
sel = [("I01", ), ("I05",), ("I13",), ("I08",)]
labels = {"I01": "I01 (b2=60, D1/D2=0.76)", "I05": "I05 (b2=60, β2=150)",
          "I13": "I13 中心 (b2=65, β2=157)", "I08": "I08 (b2=70, β2=164)"}
for (imp,) in sel:
    rid = rid_of("B5", imp, 8)
    if rid is None:
        continue
    ax.semilogx(f, S[rid], lw=1.0, label=labels.get(imp, imp))
bp = R[(R.base_id == "B5") & (R.impeller_id == "I13") & (R.blower_level == 8) & (R.cond_group == "C1_VENT_REC_COLD")].BPF_Hz_from_rpm.values[0]
ax.axvline(bp, color="k", ls="--", lw=1.0, alpha=0.6)
ax.text(bp, ax.get_ylim()[1]*0.98, f" BPF≈{bp:.0f} Hz", va="top", fontsize=9, rotation=90)
ax.set_xlim(20, 20000); ax.set_xlabel("频率 (Hz)"); ax.set_ylabel("声压级 (dB re 20µPa / bin)")
ax.set_title("图1  同一基座 B5、主工况(吹面/内循环/最高档) 不同叶轮的窄带谱")
ax.grid(True, which="both", alpha=0.25); ax.legend(fontsize=9, loc="upper right")
plt.tight_layout(); plt.savefig("fig_spectrum_impellers.png", dpi=160, bbox_inches="tight"); plt.close()

# ---------- 图2: 同一叶轮 I13_B5，不同档位(转速) 谱 ----------
fig, ax = plt.subplots(figsize=(10, 4.6))
for lv in [1, 2, 4, 6, 8]:
    rid = rid_of("B5", "I13", lv)
    if rid is None:
        continue
    rpm = R.run_id.eq(rid)
    rpmv = float(R.loc[rpm, "rpm_meas"].values[0])
    bpf = float(R.loc[rpm, "BPF_Hz_from_rpm"].values[0])
    ax.semilogx(f, S[rid], lw=1.0, label=f"档{lv}: {rpmv:.0f} r/min, BPF≈{bpf:.0f} Hz")
ax.set_xlim(20, 20000); ax.set_xlabel("频率 (Hz)"); ax.set_ylabel("声压级 (dB re 20µPa / bin)")
ax.set_title("图2  同一叶轮 I13_B5、主工况 不同转速的窄带谱 (BPF 随转速右移)")
ax.grid(True, which="both", alpha=0.25); ax.legend(fontsize=9, loc="upper right")
plt.tight_layout(); plt.savefig("fig_spectrum_speeds.png", dpi=160, bbox_inches="tight"); plt.close()
print("saved fig_spectrum_impellers.png, fig_spectrum_speeds.png")
