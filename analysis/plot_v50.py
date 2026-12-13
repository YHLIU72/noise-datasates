#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Quick-look plots for the V5.0-L dataset (not part of model fitting)."""
from __future__ import annotations

import argparse
import os

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

P_REF = 20e-6


def _load(data_dir):
    f = np.load(os.path.join(data_dir, "freq_Hz.npy")).astype(float)
    S = np.load(os.path.join(data_dir, "spectra_measured_dB.npy")).astype(float)
    R = pd.read_csv(os.path.join(data_dir, "runs.csv"))
    return f, S, R


def _center_run(R):
    q = R[(R.design_id == "I13_B5") & (R.cond_group == "C1_VENT_REC_COLD")
          & (R.blower_level == 8)]
    if len(q):
        return int(q.run_id.iloc[0])
    q = R[(R.cond_group == "C1_VENT_REC_COLD") & (R.blower_level == 8)]
    return int(q.run_id.iloc[0]) if len(q) else int(R.run_id.iloc[0])


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default=os.path.join("data", "v50", "v50_L_rom"))
    ap.add_argument("--v41", default=os.path.join("data", "deliverable", "dataset_v41_public"))
    ap.add_argument("--out", default=os.path.join("results", "figures", "v50"))
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    f, S, R = _load(a.data)
    i = _center_run(R)
    L = S[i]
    fb = float(R.BPF_Hz_from_rpm.iloc[i])
    fig, ax = plt.subplots(figsize=(10, 5))
    ax.plot(f, L, lw=0.7, color="C0", label=f"V5.0-L run {i} ({R.design_id.iloc[i]}, C1 P08)")
    ax.axvline(fb, color="C3", ls="--", lw=1.0, label=f"BPF {fb:.1f} Hz")
    ax.axvspan(10000, 20000, color="0.85", alpha=0.6, label="unresolved (>10 kHz)")
    ax.set_xscale("log")
    ax.set_xlim(20, 20000)
    ax.set_xlabel("Frequency / Hz")
    ax.set_ylabel("SPL / dB re 20 µPa per bin")
    ax.set_title("V5.0-L centre spectrum (virtual instrument)")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(a.out, "v50_center_spectrum.png"), dpi=160)
    plt.close(fig)

    c1 = R[R.cond_group == "C1_VENT_REC_COLD"]
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for sp, color in [("train", "C0"), ("val", "C2"), ("test", "C3")]:
        d = c1[c1.split == sp]
        ax.scatter(d.rpm_meas, d.OASPL_dBA, s=8, alpha=0.5, color=color, label=sp)
    ax.set_xlabel("Speed / r/min")
    ax.set_ylabel("OASPL / dB(A)")
    ax.set_title("V5.0-L C1 speed sweep (all designs)")
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(a.out, "v50_oaspl_vs_rpm.png"), dpi=160)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7, 4.5))
    v = R.BPF_prominence_dB.dropna().to_numpy(float)
    ax.hist(v, bins=np.arange(0, 25, 1), color="C4", alpha=0.8)
    ax.axvline(np.median(v), color="k", ls="--", lw=1, label=f"median {np.median(v):.1f} dB")
    ax.set_xlabel("BPF prominence / dB")
    ax.set_ylabel("count")
    ax.set_title(f"V5.0-L BPF prominence (detected {R.BPF_tone_detected.mean()*100:.0f}%)")
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(a.out, "v50_bpf_prominence.png"), dpi=160)
    plt.close(fig)

    v41_runs = os.path.join(a.v41, "runs.csv")
    v41_spec = os.path.join(a.v41, "spectra_measured_dB.npy")
    if os.path.exists(v41_runs) and os.path.exists(v41_spec):
        R4 = pd.read_csv(v41_runs)
        S4 = np.load(v41_spec)
        q4 = R4[(R4.design_id == "I13_B5") & (R4.cond_group == "C1_VENT_REC_COLD")
                & (R4.blower_level == 8)]
        if len(q4):
            j = int(q4.run_id.iloc[0])
            f4 = np.load(os.path.join(a.v41, "freq_Hz.npy")).astype(float)
            fig, ax = plt.subplots(figsize=(10, 5))
            ax.plot(f4, S4[j], lw=0.6, color="0.5", label="V4.1 trim6")
            ax.plot(f, L, lw=0.7, color="C0", label="V5.0-L")
            ax.axvline(fb, color="C3", ls="--", lw=1.0, label=f"V5 BPF {fb:.1f} Hz")
            ax.axvspan(10000, 20000, color="0.85", alpha=0.5, label="unresolved")
            ax.set_xscale("log")
            ax.set_xlim(20, 20000)
            ax.set_xlabel("Frequency / Hz")
            ax.set_ylabel("SPL / dB re 20 µPa per bin")
            ax.set_title("Centre C1 P08: V4.1 vs V5.0-L (not a validation)")
            ax.grid(True, which="both", alpha=0.25)
            ax.legend(fontsize=8)
            fig.tight_layout()
            fig.savefig(os.path.join(a.out, "v50_vs_v41_center.png"), dpi=160)
            plt.close(fig)
    print("wrote", a.out)


if __name__ == "__main__":
    main()
