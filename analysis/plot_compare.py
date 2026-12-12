#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""v4bbd 数据集对比图: 工作模式 / 叶轮 / 基座. Z 计权窄带谱.

用法: python plot_compare.py [数据目录]   (默认 data/v40/v4bbd_dataset)
"""
import sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib as mpl
mpl.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
mpl.rcParams["axes.unicode_minus"] = False

o = sys.argv[1] if len(sys.argv) > 1 else "data/v40/v4bbd_dataset"
R = pd.read_csv(f"{o}/runs.csv")
S = np.load(f"{o}/spectra_measured_dB.npy").astype(float)
f = np.load(f"{o}/freq_Hz.npy").astype(float)
D = pd.read_csv(f"{o}/designs.csv")

def rid(base, imp, lv, grp):
    m = R[(R.base_id == base) & (R.impeller_id == imp) & (R.blower_level == lv) & (R.cond_group == grp)]
    return int(m.run_id.values[0]) if len(m) else None

def fmt(name, rid_):
    m = R[R.run_id == rid_]
    rpm = float(m.rpm_meas.values[0]); bpf = float(m.BPF_Hz_from_rpm.values[0])
    return f"{name}  ({rpm:.0f} r/min, BPF≈{bpf:.0f} Hz)"

# ---------------- 图A: 不同工作模式 (I13_B5, 最高档 level8) ----------------
modes = [("C1_VENT_REC_COLD", "C1 吹面/内循环/全冷"),
         ("C2_VENT_FRE_COLD", "C2 吹面/外循环/全冷"),
         ("C3_FOOT_REC_COLD", "C3 吹脚/内循环/全冷"),
         ("C4_DEF_FRE_HOT",   "C4 除霜/外循环/全热"),
         ("C5_VENT_REC_HOT",  "C5 吹面/内循环/全热")]
fig, ax = plt.subplots(figsize=(10, 4.8))
for grp, lab in modes:
    r = rid("B5", "I13", 8, grp)
    if r is None: continue
    ax.semilogx(f, S[r], lw=1.0, label=fmt(lab, r))
ax.set_xlim(20, 20000); ax.set_xlabel("频率 (Hz)"); ax.set_ylabel("声压级 (dB re 20µPa/bin)")
ax.set_title("图A  不同工作模式对比 (叶轮 I13, 基座 B5, 最高档)")
ax.grid(True, which="both", alpha=0.25); ax.legend(fontsize=8, loc="upper right")
plt.tight_layout(); plt.savefig("fig_cmp_modes.png", dpi=160, bbox_inches="tight"); plt.close()

# ---------------- 图B: 不同叶轮 (B5, C1, level8) ----------------
imps = ["I01", "I05", "I13", "I08"]
imlab = {"I01": "I01 (b2=60,D1/D2=0.76,β=157)", "I05": "I05 (b2=60,β=150)",
         "I13": "I13 中心 (b2=65,β=157)", "I08": "I08 (b2=70,β=164)"}
fig, ax = plt.subplots(figsize=(10, 4.8))
for imp in imps:
    r = rid("B5", imp, 8, "C1_VENT_REC_COLD")
    if r is None: continue
    ax.semilogx(f, S[r], lw=1.0, label=imlab.get(imp, imp))
ax.set_xlim(20, 20000); ax.set_xlabel("频率 (Hz)"); ax.set_ylabel("声压级 (dB re 20µPa/bin)")
ax.set_title("图B  不同叶轮对比 (基座 B5, 吹面/内循环/全冷, 最高档)")
ax.grid(True, which="both", alpha=0.25); ax.legend(fontsize=8, loc="upper right")
plt.tight_layout(); plt.savefig("fig_cmp_impellers.png", dpi=160, bbox_inches="tight"); plt.close()

# ---------------- 图C: 不同基座 (I13, C1, level8) 两面板 ----------------
fig, axs = plt.subplots(1, 2, figsize=(14, 4.8), sharey=True)
# (a) 蜗舌间隙 0.04/0.06/0.08 (evap=47.5): B4,B5,B6
for b, tg in [("B4", 0.04), ("B5", 0.06), ("B6", 0.08)]:
    r = rid(b, "I13", 8, "C1_VENT_REC_COLD")
    if r is not None: axs[0].semilogx(f, S[r], lw=1.0, label=f"{b}  δt/D2={tg}")
axs[0].set_title("(a) 蜗舌间隙效应 (换热器 47.5mm)")
# (b) 换热器厚度 35/47.5/60 (tongue=0.06): B2,B5,B8
for b, th in [("B2", 35.0), ("B5", 47.5), ("B8", 60.0)]:
    r = rid(b, "I13", 8, "C1_VENT_REC_COLD")
    if r is not None: axs[1].semilogx(f, S[r], lw=1.0, label=f"{b}  换热器 {th}mm")
axs[1].set_title("(b) 换热器厚度效应 (蜗舌 δt/D2=0.06)")
for a in axs:
    a.set_xlim(20, 20000); a.set_xlabel("频率 (Hz)"); a.grid(True, which="both", alpha=0.25); a.legend(fontsize=8)
axs[0].set_ylabel("声压级 (dB re 20µPa/bin)")
fig.suptitle("图C  不同基座对比 (叶轮 I13, 吹面/内循环/全冷, 最高档)", y=1.02)
plt.tight_layout(); plt.savefig("fig_cmp_bases.png", dpi=160, bbox_inches="tight"); plt.close()
print("saved fig_cmp_modes.png, fig_cmp_impellers.png, fig_cmp_bases.png")

