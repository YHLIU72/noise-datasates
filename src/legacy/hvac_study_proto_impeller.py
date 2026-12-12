#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
HVAC 鼓风机 · 3D打印叶轮数据集生成器  hvac_study_proto_impeller.py  v3
=====================================================================
与 hvac_generator_proto.py 同目录。基于"1 台捐赠试验台 + 60 个 3D 打印叶轮"方案:
  * 5 个叶轮设计变量: 叶片数 Z / 出口角 beta2 / 内外径比 D1_D2 / 叶片高度 b2 / 叶片不等距
  * 60 个叶轮变体来自 maximin LHS (doe_impeller_lhs60.csv)
  * 电机/换热器/壳体/风道/内衬固定为捐赠台基准 (BASELINE)
  * 每个叶轮扫 ~52 个核心工况 (8 档 x 多模式)
  * 按叶轮划分: 训练 42 / 验证 9 / 测试 9

用法:
  python hvac_study_proto_impeller.py --out impeller_dataset
可选: --doe doe_impeller_lhs60.csv --seed 2026 --df 4 --latent_scale 0.3 --no_clean
"""
import os, json, argparse
from dataclasses import dataclass, asdict
import numpy as np
import pandas as pd

import hvac_generator_proto as G

# ------------------------------------------------------------------ 捐赠试验台基准(固定)
BASELINE = dict(
    D2_mm=160.0, b2_mm=65.0, beta2_deg=158.0, D1_D2=0.80,
    tongue_gap_ratio=0.10, tongue_radius_ratio=0.05, volute_exp_deg=6.0,
    bellmouth_ratio=0.12, blade_count=38, blade_spacing_irreg=0.0,
    Q_target_max_m3h=550.0,
    evap_thk_mm=45.0, evap_area_cm2=500.0, evap_fin_pitch_mm=1.3, evap_fin_thk_mm=0.10,
    heater_thk_mm=32.0, heater_area_cm2=280.0, filter_area_cm2=450.0,
    case_wall_mm=2.4, case_rib_factor=2.0, lining_coverage=0.3, duct_len_m=0.7,
    vent_area_cm2=170.0, foot_area_cm2=150.0, def_area_cm2=120.0,
    grille_vane_thk_mm=1.6, grille_blockage=0.25, motor_mount_fn_Hz=50.0,
    motor_type="BRUSHED_DC", commutator_segments=10, bldc_slots=0, bldc_poles=0, pwm_freq_Hz=0,
    filter_type="particle", case_density=1150.0, motor_cover=1,
)

# ------------------------------------------------------------------ 核心工况集 (~52)
LEVEL_VOLTS = np.linspace(4.0, 13.5, 8)   # 1-8 档
ALL8, EVEN4 = list(range(1, 9)), [2, 4, 6, 8]
COND_GROUPS = [
    ("VENT_REC_COLD_SWEEP", "VENT", "REC", 0.0, ALL8, 0),   # 主工况(优化参考)
    ("VENT_FRE_COLD",       "VENT", "FRE", 0.0, ALL8, 0),
    ("BILEVEL_REC_COLD",    "BILEVEL", "REC", 0.0, EVEN4, 0),
    ("FOOT_REC_COLD",       "FOOT", "REC", 0.0, ALL8, 0),
    ("DEF_REC_COLD",        "DEF", "REC", 0.0, ALL8, 0),
    ("FOOTDEF_REC_COLD",    "FOOT_DEF", "REC", 0.0, EVEN4, 0),
    ("VENT_REC_HOT",        "VENT", "REC", 1.0, ALL8, 0),
    ("FOOT_REC_HOT",        "FOOT", "REC", 1.0, EVEN4, 0),
]


def build_conditions():
    conds, cid = [], 0
    for grp, mode, intake, blend, levels, rep in COND_GROUPS:
        for lv in levels:
            cid += 1
            conds.append(dict(mode=mode, intake=intake, blend=blend, blower_level=int(lv),
                              V_set=float(LEVEL_VOLTS[lv - 1]), cond_id=cid, cond_group=grp, cond_repeat=rep))
    return conds


CONDITIONS = build_conditions()
assert len(CONDITIONS) == 52, len(CONDITIONS)

N_TRAIN, N_VAL, N_TEST = 42, 9, 9


@dataclass
class StudyConfig:
    seed: int = 2026
    latent_scale: float = 0.3
    lab: str = "LabA"
    p_anomaly: float = 0.015


# ------------------------------------------------------------------ 生成器子类
class ImpellerStudy(G.HVACNoiseGenerator):
    def __init__(self, cfg, scfg, doe_csv):
        super().__init__(cfg)
        self.scfg = scfg
        self.doe = pd.read_csv(doe_csv)
        self.lab_names, self.lab_p = [scfg.lab], np.array([1.0])
        self.panel_modes = self._panel_modes(np.random.default_rng(cfg.seed + 99991))

    @staticmethod
    def _panel_modes(rng):
        b = BASELINE
        Dp = 3.0e9 * (b["case_wall_mm"] / 1000) ** 3 / (12 * (1 - 0.35 ** 2)) * b["case_rib_factor"]
        mh = b["case_density"] * b["case_wall_mm"] / 1000
        modes = []
        for _ in range(3):
            a_, b_ = rng.uniform(0.10, 0.30), rng.uniform(0.08, 0.25)
            for m_ in (1, 2, 3):
                for n_ in (1, 2, 3):
                    fmn = np.pi / 2 * (m_ ** 2 / a_ ** 2 + n_ ** 2 / b_ ** 2) * np.sqrt(Dp / mh)
                    if 60 < fmn < 3000:
                        modes.append((fmn, rng.uniform(0.02, 0.06), rng.lognormal(0, 0.5) / (m_ * n_)))
        return modes

    def _hidden(self, d, rng):
        ls = self.scfg.latent_scale
        h = {"design_id": d["design_id"]}
        h["eta_lat"] = rng.normal(0, 0.02 * ls)
        h["K_bb_lat"] = rng.normal(0, 1.5 * ls)
        h["T_lat"] = rng.normal(0, 2.0 * ls)
        h["harm_dec"] = np.array([0, 7, 12, 16, 19, 22]) + rng.normal(0, 2 * ls, 6)
        h["fp_ratio"] = (0.25 + rng.uniform(-0.1, 0.1) * ls) * (0.065 / (d["b2_mm"] / 1000)) ** 0.3
        h["n_slope"] = 2.65 + rng.uniform(-0.25, 0.25) * ls
        h["src_ext"] = rng.uniform(0.04, 0.10)
        h["comm_lat"] = rng.normal(0, 3 * ls)
        h["brush_fc"] = 6500 + rng.uniform(-2500, 2500) * ls
        h["brush_lat"] = rng.normal(0, 2.5 * ls)
        h["em_lat"] = rng.normal(0, 3 * ls)
        h["pwm_lat"] = rng.normal(0, 4 * ls)
        h["motor_R"] = 0.17 * rng.normal(1, 0.03)
        h["V_brush"] = 1.0
        h["T_fric"] = 0.008
        h["eta_motor_bldc"] = 0.80
        h["speed_jit"] = 0.003
        h["casing_kappa"] = 2.5
        h["inlet_split"] = 0.42 + rng.uniform(-0.05, 0.05) * ls
        h["rs_cells"] = int(rng.integers(1, 4))
        h["rs_ratio"] = rng.uniform(0.3, 0.7)
        h["panel_modes"] = self.panel_modes
        h["panel_lat"] = rng.normal(0, 1.0 * ls)
        h["whistle"] = {m: dict(thr=rng.uniform(0.45, 1.05), V_on=rng.uniform(5, 11), f0=rng.uniform(1500, 7000),
                                dV=rng.uniform(2, 4), lat=rng.normal(0, 3)) for m in G.MODES}
        h["disc_d"] = G.rand_coef(rng, 1.2 * ls)
        h["disc_dm"] = {m: G.rand_coef(rng, 0.5 * ls) for m in G.MODES}
        h["disc_x"] = G.rand_coef(rng, 1.0 * ls)
        h["disc_N"] = G.rand_coef(rng, 0.8 * ls)
        return h

    def sample_designs(self):
        rng = self.rng
        names = ["blade_count", "beta2_deg", "D1_D2", "b2_mm", "blade_irreg"]
        n = len(self.doe)
        # 划分: 随机但可复现; 9 test / 9 val / 42 train
        perm = np.random.default_rng(self.cfg.seed + 777).permutation(n)
        split = np.array(["train"] * n, dtype=object)
        split[perm[:N_TEST]] = "test"
        split[perm[N_TEST:N_TEST + N_VAL]] = "val"
        designs, hidden = [], []
        for i, row in self.doe.reset_index(drop=True).iterrows():
            d = {"design_id": str(row["impeller_id"]), **BASELINE}
            d["blade_count"] = int(row["blade_count"])
            d["beta2_deg"] = float(row["beta2_deg"])
            d["D1_D2"] = float(row["D1_D2"])
            d["b2_mm"] = float(row["b2_mm"])
            d["blade_spacing_irreg"] = float(row["blade_irreg"])
            d["split"] = str(split[i])
            # 兼容隐藏变量采样
            d.update(blade_irreg_u=float(row["blade_irreg"]), Z_u=0.0, lining_u=0.0,
                     whistle_suscept=float(rng.uniform(0, 1)))
            designs.append(d)
            hidden.append(self._hidden(d, rng))
        self.cfg.n_designs = n
        return designs, hidden

    def make_unit(self, d, h, uid):
        u = super().make_unit(d, h, uid)
        u["filter_load"] = self.rng.uniform(1.0, 1.05)
        return u

    def conditions_for_unit(self, d):
        return [dict(c) for c in CONDITIONS]


# ------------------------------------------------------------------ 后处理
def postprocess(out):
    D = pd.read_csv(f"{out}/designs.csv")
    R = pd.read_csv(f"{out}/runs.csv")
    T = pd.read_csv(f"{out}/runs_truth_hidden.csv")
    S = np.load(f"{out}/spectra_measured_dB.npy").astype(np.float32)
    f = np.load(f"{out}/freq_Hz.npy")
    R = R.merge(D[["design_id", "split"]], on="design_id", how="left")
    prom = []
    for rid, fb in zip(R.run_id.values, R.BPF_Hz_from_rpm.values):
        s = S[rid].astype(float)
        pk = (f > fb * 0.985) & (f < fb * 1.015)
        bg = ((f > fb * 0.85) & (f < fb * 0.95)) | ((f > fb * 1.05) & (f < fb * 1.15))
        prom.append(float(s[pk].max() - np.median(s[bg])) if pk.any() and bg.any() else np.nan)
    R["BPF_prominence_dB"] = prom
    first = ["run_id", "design_id", "split", "cond_id", "cond_group", "cond_repeat"]
    R = R[first + [c for c in R.columns if c not in first]]
    R.to_csv(f"{out}/runs.csv", index=False)
    M = R.merge(T[["run_id", "anomaly_type", "eta_fan"]], on="run_id")
    main = M[(M.cond_group == "VENT_REC_COLD_SWEEP") & (M.anomaly_type == "none")]
    agg = main.pivot_table(index="design_id", columns="blower_level",
                           values=["OASPL_dBA", "BPF_prominence_dB", "rpm_meas", "Q_meas_m3h", "P_elec_W", "eta_fan"])
    agg.columns = [f"{a}_P{b:02d}" for a, b in agg.columns]
    summ = D[["design_id", "split", "blade_count", "beta2_deg", "D1_D2", "b2_mm", "blade_spacing_irreg"]].merge(
        agg.reset_index(), on="design_id", how="left")
    summ.to_csv(f"{out}/design_summary.csv", index=False)
    sp = {k: D.loc[D.split == k, "design_id"].tolist() for k in ("train", "val", "test")}
    sp_runs = {k: R.loc[R.split == k, "run_id"].tolist() for k in ("train", "val", "test")}
    with open(f"{out}/split.json", "w", encoding="utf-8") as fh:
        json.dump(dict(designs=sp, run_ids=sp_runs), fh, ensure_ascii=False)
    return D, R, summ


README = """# 鼓风机 · 3D打印叶轮数据集

## 结构
- 1 台捐赠试验台 (电机/换热器/壳体/风道固定), 60 个 3D 打印叶轮变体。
- 5 个叶轮设计变量: blade_count, beta2_deg, D1_D2, b2_mm, blade_spacing_irreg。
- 每叶轮 ~52 个核心工况 (8 档电压 x 多模式/进风/混风)。

## 划分 (按叶轮/样件, 同叶轮全部工况同组)
train 42 / val 9 / test 9 —— 见 designs.csv 的 split 列或 split.json。

## 文件
- designs.csv              : 叶轮变量 + 固定基准 + split
- runs.csv                 : 每工况一行 (工况/实测参数/1/3倍频程/OASPL/BPF突出量/qc)
- spectra_measured_dB.npy  : 窄带谱 20-20000 Hz (第 i 行 = run_id i)
- spectra_clean_freefield_dB.npy : 理想自由场谱(仅研究测量链)
- design_summary.csv       : 每叶轮一行 (主工况 8 档扫描的关键指标)
- runs_truth_hidden.csv    : 隐藏真值, 不可作模型输入
- split.json / study_spec.json

## 注意
- 主工况 cond_group = VENT_REC_COLD_SWEEP 作为优化参考。
- qc_flag != ok 建议训练前剔除; 真值见 runs_truth_hidden.csv。
"""


def run(out="impeller_dataset", seed=2026, df=4.0, save_clean=True, latent_scale=0.3,
        doe_csv="data/designs/doe_impeller_lhs60.csv"):
    scfg = StudyConfig(seed=seed, latent_scale=latent_scale)
    cfg = G.GenConfig(n_designs=1, seed=seed, df=df, out_dir=out, save_clean=save_clean,
                      p_second_unit=0.0, p_second_lab=0.0, p_replicate=0.0,
                      p_anomaly=scfg.p_anomaly, p_label_error=0.0)
    gen = ImpellerStudy(cfg, scfg, doe_csv)
    gen.generate()
    D, R, summ = postprocess(out)
    spec = dict(baseline=BASELINE, conditions=[{k: c[k] for k in ("cond_id", "cond_group", "mode", "intake",
                "blend", "blower_level", "V_set")} for c in CONDITIONS],
                level_volts=LEVEL_VOLTS.tolist(), split=dict(train=N_TRAIN, val=N_VAL, test=N_TEST),
                study_config=asdict(scfg))
    with open(f"{out}/study_spec.json", "w", encoding="utf-8") as fh:
        json.dump(spec, fh, ensure_ascii=False, indent=2)
    with open(f"{out}/README.md", "w", encoding="utf-8") as fh:
        fh.write(README)
    cnt = R.groupby("split").agg(impe = ("design_id", "nunique"), runs=("run_id", "count"))
    print(cnt.to_string())
    return D, R, summ


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="impeller_dataset")
    ap.add_argument("--doe", default="data/designs/doe_impeller_lhs60.csv")
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--df", type=float, default=4.0)
    ap.add_argument("--latent_scale", type=float, default=0.3)
    ap.add_argument("--no_clean", action="store_true")
    a = ap.parse_args()
    run(a.out, a.seed, a.df, not a.no_clean, a.latent_scale, a.doe)
