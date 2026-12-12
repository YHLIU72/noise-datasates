#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
配置A 数据集生成器  hvac_study_proto_config_a.py
=====================================================================
设计（自包含，无需外部 CSV）:
  * 基座因子(2): 声学内衬(无/有) x 壳体加强筋(弱/强) -> 4 种基座配置, 同一壳体/电机/叶轮接口
  * 叶轮因子(3): 叶片高度 b2 / 内外径比 D1_D2 / 出口角 beta2 -> 3因子 Box-Behnken 13 个叶轮
  * 交叉: 13 叶轮 x 4 基座 = 52 组合, 另加 2 个中心重复 = 54 个设计
  * 每设计 30 个核心工况
  * 划分: 按基座 (B1,B2=训练 / B3=验证 / B4=测试); 叶轮泛化请用"留一叶轮"交叉验证
  * 电机/换热器/风道等其余参数固定为捐赠台基准

依赖: hvac_generator_proto.py (同目录)
用法: python hvac_study_proto_config_a.py --out configA_dataset
可选: --seed 2026 --df 4 --latent_scale 0.3 --no_clean
"""
import os, json, argparse, itertools
from dataclasses import dataclass, asdict
import numpy as np
import pandas as pd

import hvac_generator_proto as G

# ------------------------------------------------------------------ 捐赠台基准(固定)
BASELINE = dict(
    D2_mm=160.0, b2_mm=65.0, beta2_deg=157.0, D1_D2=0.79,
    tongue_gap_ratio=0.10, tongue_radius_ratio=0.05, volute_exp_deg=6.0,
    bellmouth_ratio=0.12, blade_count=38, blade_spacing_irreg=0.0,
    Q_target_max_m3h=550.0,
    evap_thk_mm=45.0, evap_area_cm2=500.0, evap_fin_pitch_mm=1.3, evap_fin_thk_mm=0.10,
    heater_thk_mm=32.0, heater_area_cm2=280.0, filter_area_cm2=450.0,
    case_wall_mm=2.4, case_rib_factor=2.0, lining_coverage=0.0, duct_len_m=0.1,
    vent_area_cm2=170.0, foot_area_cm2=150.0, def_area_cm2=120.0,
    grille_vane_thk_mm=1.6, grille_blockage=0.25, motor_mount_fn_Hz=50.0,
    motor_type="BRUSHED_DC", commutator_segments=10, bldc_slots=0, bldc_poles=0, pwm_freq_Hz=0,
    filter_type="particle", case_density=1150.0, motor_cover=1,
)

# ------------------------------------------------------------------ 基座配置 (2x2: 蜗舌间隙 x 换热器厚度)
# tongue_gap: 0.08 窄 / 0.13 宽 ; evap_thk: 35 薄 / 60 厚
BASE_CONFIGS = {
    "B1": dict(tongue_gap_ratio=0.08, evap_thk_mm=35.0, split="train", desc="窄蜗舌/薄换热器"),
    "B2": dict(tongue_gap_ratio=0.13, evap_thk_mm=35.0, split="train", desc="宽蜗舌/薄换热器"),
    "B3": dict(tongue_gap_ratio=0.08, evap_thk_mm=60.0, split="val",   desc="窄蜗舌/厚换热器"),
    "B4": dict(tongue_gap_ratio=0.13, evap_thk_mm=60.0, split="test",  desc="宽蜗舌/厚换热器"),
}

# ------------------------------------------------------------------ 叶轮因子 (3因子 Box-Behnken)
IMP_LEVELS = {
    "b2_mm":   (50.0, 65.0, 80.0),   # 叶片高度 / 轴向宽度
    "D1_D2":   (0.76, 0.79, 0.82),   # 内外径比
    "beta2_deg": (150.0, 157.0, 164.0),  # 叶片出口角
}
IMP_FACTORS = list(IMP_LEVELS)

# Box-Behnken 3因子编码: 12 边中点 + 1 中心
BB_CODED = [
    (-1, -1, 0), (1, -1, 0), (-1, 1, 0), (1, 1, 0),
    (-1, 0, -1), (1, 0, -1), (-1, 0, 1), (1, 0, 1),
    (0, -1, -1), (0, 1, -1), (0, -1, 1), (0, 1, 1),
    (0, 0, 0),
]


def build_impellers():
    impellers = []
    for k, coded in enumerate(BB_CODED):
        row = {"impeller_id": f"I{k+1:02d}", "coded": "".join("+" if c == 1 else ("-" if c == -1 else "0") for c in coded)}
        for nm, c in zip(IMP_FACTORS, coded):
            lo, mid, hi = IMP_LEVELS[nm]
            row[nm] = round(mid + c * (hi - mid), 3)
        impellers.append(row)
    return impellers


IMP = build_impellers()


def build_designs():
    """13 叶轮 x 4 基座 = 52, 加 2 中心重复 = 54"""
    designs = []
    for bid, bcfg in BASE_CONFIGS.items():
        for imp in IMP:
            d = dict(design_id=f"{imp['impeller_id']}_{bid}",
                     impeller_id=imp["impeller_id"], base_id=bid,
                     role="center_repeat" if False else "design",
                     split=bcfg["split"])
            for nm in IMP_FACTORS:
                d[nm] = imp[nm]
            d["tongue_gap_ratio"] = bcfg["tongue_gap_ratio"]
            d["evap_thk_mm"] = bcfg["evap_thk_mm"]
            d["base_desc"] = bcfg["desc"]
            designs.append(d)
    # 中心重复 (I13 在 B1 重复 2 次) -> 纯误差
    center = [x for x in IMP if x["coded"] == "000"][0]
    for r in (2, 3):
        d = dict(design_id=f"{center['impeller_id']}_B1_R{r}", impeller_id=center["impeller_id"],
                 base_id="B1", role="center_repeat", split="train")
        for nm in IMP_FACTORS:
            d[nm] = center[nm]
        d["tongue_gap_ratio"] = BASE_CONFIGS["B1"]["tongue_gap_ratio"]
        d["evap_thk_mm"] = BASE_CONFIGS["B1"]["evap_thk_mm"]
        d["base_desc"] = BASE_CONFIGS["B1"]["desc"]
        designs.append(d)
    return designs


DESIGNS = build_designs()
assert len(DESIGNS) == 54, len(DESIGNS)

# ------------------------------------------------------------------ 30 个核心工况
LEVEL_VOLTS = np.linspace(4.0, 13.5, 8)
ALL8, EVEN4, SIX = list(range(1, 9)), [2, 4, 6, 8], [1, 2, 3, 5, 6, 8]
COND_GROUPS = [
    ("VENT_REC_COLD_SWEEP", "VENT", "REC", 0.0, ALL8, 0),   # 主工况(优化参考) 8
    ("VENT_FRE_COLD",       "VENT", "FRE", 0.0, EVEN4, 0),  # 4
    ("FOOT_REC_COLD",       "FOOT", "REC", 0.0, ALL8, 0),   # 8
    ("DEF_REC_COLD",        "DEF", "REC", 0.0, EVEN4, 0),   # 4
    ("VENT_REC_HOT",        "VENT", "REC", 1.0, SIX, 0),    # 6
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
assert len(CONDITIONS) == 30, len(CONDITIONS)


@dataclass
class StudyConfig:
    seed: int = 2026
    latent_scale: float = 0.3
    lab: str = "LabA"
    p_anomaly: float = 0.015


# ------------------------------------------------------------------ 生成器子类
class ConfigAStudy(G.HVACNoiseGenerator):
    def __init__(self, cfg, scfg):
        super().__init__(cfg)
        self.scfg = scfg
        self.lab_names, self.lab_p = [scfg.lab], np.array([1.0])

    @staticmethod
    def _panel_modes(d, rng):
        Dp = 3.0e9 * (d["case_wall_mm"] / 1000) ** 3 / (12 * (1 - 0.35 ** 2)) * d["case_rib_factor"]
        mh = d["case_density"] * d["case_wall_mm"] / 1000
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
        h["panel_modes"] = self._panel_modes(d, rng)   # 依赖基座加强筋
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
        designs, hidden = [], []
        for row in DESIGNS:
            d = {"design_id": row["design_id"], **BASELINE}
            d["impeller_id"] = row["impeller_id"]
            d["base_id"] = row["base_id"]
            d["role"] = row["role"]
            d["split"] = row["split"]
            d["b2_mm"] = float(row["b2_mm"])
            d["D1_D2"] = float(row["D1_D2"])
            d["beta2_deg"] = float(row["beta2_deg"])
            d["tongue_gap_ratio"] = float(row["tongue_gap_ratio"])
            d["evap_thk_mm"] = float(row["evap_thk_mm"])
            d["blade_spacing_irreg"] = 0.0
            # 兼容隐藏变量采样所需字段
            d.update(blade_irreg_u=0.0, Z_u=0.0, lining_u=0.0,
                     whistle_suscept=float(rng.uniform(0, 1)))
            designs.append(d)
            hidden.append(self._hidden(d, rng))
        self.cfg.n_designs = len(designs)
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
    R = R.merge(D[["design_id", "split", "impeller_id", "base_id"]], on="design_id", how="left")
    prom = []
    for rid, fb in zip(R.run_id.values, R.BPF_Hz_from_rpm.values):
        s = S[rid].astype(float)
        pk = (f > fb * 0.985) & (f < fb * 1.015)
        bg = ((f > fb * 0.85) & (f < fb * 0.95)) | ((f > fb * 1.05) & (f < fb * 1.15))
        prom.append(float(s[pk].max() - np.median(s[bg])) if pk.any() and bg.any() else np.nan)
    R["BPF_prominence_dB"] = prom
    first = ["run_id", "design_id", "impeller_id", "base_id", "split", "cond_id", "cond_group", "cond_repeat"]
    R = R[first + [c for c in R.columns if c not in first]]
    R.to_csv(f"{out}/runs.csv", index=False)
    # 每设计一行(主工况 8 档), 不做异常过滤以保证无空缺
    main = R[R.cond_group == "VENT_REC_COLD_SWEEP"]
    agg = main.pivot_table(index="design_id", columns="blower_level",
                           values=["OASPL_dBA", "BPF_prominence_dB", "rpm_meas", "Q_meas_m3h", "P_elec_W"])
    agg.columns = [f"{a}_P{b:02d}" for a, b in agg.columns]
    summ = D[["design_id", "impeller_id", "base_id", "split", "role", "b2_mm", "D1_D2", "beta2_deg",
              "tongue_gap_ratio", "evap_thk_mm"]].merge(agg.reset_index(), on="design_id", how="left")
    summ.to_csv(f"{out}/design_summary.csv", index=False)
    sp = {k: D.loc[D.split == k, "design_id"].tolist() for k in ("train", "val", "test")}
    sp_runs = {k: R.loc[R.split == k, "run_id"].tolist() for k in ("train", "val", "test")}
    with open(f"{out}/split.json", "w", encoding="utf-8") as fh:
        json.dump(dict(designs=sp, run_ids=sp_runs), fh, ensure_ascii=False)
    return D, R, summ


README = """# 配置A 数据集: 3 叶轮因子(Box-Behnken) x 4 基座

## 设计
- 基座因子: tongue_gap_ratio(0.08/0.13) x evap_thk_mm(35/60) -> B1..B4
- 叶轮因子: b2_mm(50/65/80), D1_D2(0.76/0.79/0.82), beta2_deg(150/157/164) -> I01..I13 (Box-Behnken)
- 交叉: 13 叶轮 x 4 基座 = 52, 加 2 中心重复(I13_B1_R2/R3) = 54 设计
- 每设计 30 工况

## 划分
- 按基座: B1,B2=train / B3=val / B4=test (跨基座泛化)
- 叶轮泛化: 建议用"留一叶轮"(leave-one-impeller-out)交叉验证, 见 impeller_id
- 主工况: cond_group = VENT_REC_COLD_SWEEP (8 档) 用于结构优化响应

## 文件
- designs.csv            : 每设计: impeller_id/base_id/role/split + 3叶轮因子 + 2基座因子
- runs.csv               : 每工况一行(含 split/impeller_id/base_id, 1/3倍频程, OASPL, BPF突出量, qc)
- spectra_measured_dB.npy: 窄带谱 20-20000Hz (第 i 行=run_id i), freq_Hz.npy 为频率轴
- design_summary.csv     : 每设计一行(主工况8档)
- runs_truth_hidden.csv  : 隐藏真值, 禁止作模型输入
- split.json / study_spec.json

## 注意
- 结构优化用 3 叶轮因子二次响应面(13 点=Box-Behnken 完整), 跨基座可叠加基座主效应。
- qc_flag!=ok 分析前剔除; 真值见 runs_truth_hidden.csv。
"""


def run(out="configA_dataset", seed=2026, df=4.0, save_clean=True, latent_scale=0.3):
    scfg = StudyConfig(seed=seed, latent_scale=latent_scale)
    cfg = G.GenConfig(n_designs=1, seed=seed, df=df, out_dir=out, save_clean=save_clean,
                      p_second_unit=0.0, p_second_lab=0.0, p_replicate=0.0,
                      p_anomaly=scfg.p_anomaly, p_label_error=0.0)
    ConfigAStudy(cfg, scfg).generate()
    D, R, summ = postprocess(out)
    spec = dict(baseline=BASELINE, base_configs={k: {kk: vv for kk, vv in v.items()} for k, v in BASE_CONFIGS.items()},
                impeller_levels=IMP_LEVELS, n_impellers=len(IMP),
                conditions=[{k: c[k] for k in ("cond_id", "cond_group", "mode", "intake", "blend",
                                               "blower_level", "V_set")} for c in CONDITIONS],
                level_volts=LEVEL_VOLTS.tolist(), study_config=asdict(scfg))
    with open(f"{out}/study_spec.json", "w", encoding="utf-8") as fh:
        json.dump(spec, fh, ensure_ascii=False, indent=2)
    with open(f"{out}/README.md", "w", encoding="utf-8") as fh:
        fh.write(README)
    cnt = R.groupby("split").agg(designs=("design_id", "nunique"), runs=("run_id", "count"))
    print(cnt.to_string())
    return D, R, summ


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="configA_dataset")
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--df", type=float, default=4.0)
    ap.add_argument("--latent_scale", type=float, default=0.3)
    ap.add_argument("--no_clean", action="store_true")
    a = ap.parse_args()
    run(a.out, a.seed, a.df, not a.no_clean, a.latent_scale)
