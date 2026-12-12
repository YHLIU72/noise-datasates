#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
方案 A(定稿): 鼓风机叶轮/蜗壳气动声学优化数据集 — 一步生成  hvac_study_proto_a.py  v2
==========================================================================
依赖同目录下的 hvac_generator_proto.py (物理模型 + 半消声室 + 测量链)。

  * 设计变量 5 个: 蜗舌间隙比 / 蜗舌圆角比 / 叶片出口角 / 内外径比 / 蜗壳扩张角; 其余参数固定为基准值
  * 60 个设计 = 60 个样件 (每设计 1 个样件, 不做重复样件), maximin 优化拉丁超立方一次性铺点
  * 按设计划分: 训练 48 / 验证 6 / 测试 6  (验证/测试点位于参数空间内部且相互分散)
  * 每个样件 100 个工况 (含 4 个重新安装复测工况)
  * 所有设计在同一目标风量下比较 (最高档转速由目标风量自动反算)

用法 (一条命令生成全部):
  python hvac_study_proto_a.py --out studyA_dataset
  可选: --seed 2026  --df 4  --no_clean  --latent_scale 0.3
"""
import os, json, argparse
from dataclasses import dataclass, asdict
import numpy as np
import pandas as pd
from scipy.stats import qmc
from scipy.spatial.distance import pdist, cdist

import hvac_generator_proto as G

# ----------------------------------------------------------------------------- 研究定义
STUDY_PARAMS = {   # 名称: (下限, 上限, 说明)
    "tongue_gap_ratio":    (0.05, 0.16, "蜗舌间隙/D2"),
    "tongue_radius_ratio": (0.02, 0.08, "蜗舌圆角半径/D2"),
    "beta2_deg":           (145.0, 170.0, "叶片出口角(前向)"),
    "D1_D2":               (0.72, 0.86, "叶轮内外径比"),
    "volute_exp_deg":      (4.0, 8.0, "蜗壳扩张角"),
}
N_TRAIN, N_VAL, N_TEST = 48, 6, 6

BASELINE = dict(   # 固定参数(可按项目修改)
    D2_mm=160.0, D1_D2=0.80, b2_mm=65.0, beta2_deg=158.0, tongue_gap_ratio=0.10, tongue_radius_ratio=0.05,
    volute_exp_deg=6.0, bellmouth_ratio=0.12, blade_count=38, blade_spacing_irreg=0.0,
    Q_target_max_m3h=550.0,
    evap_thk_mm=45.0, evap_area_cm2=500.0, evap_fin_pitch_mm=1.3, evap_fin_thk_mm=0.10,
    heater_thk_mm=32.0, heater_area_cm2=280.0, filter_area_cm2=450.0,
    case_wall_mm=2.4, case_rib_factor=2.0, lining_coverage=0.3, duct_len_m=0.7,
    vent_area_cm2=170.0, foot_area_cm2=150.0, def_area_cm2=120.0,
    grille_vane_thk_mm=1.6, grille_blockage=0.25, motor_mount_fn_Hz=50.0,
    motor_type="BRUSHED_DC", commutator_segments=10, bldc_slots=0, bldc_poles=0, pwm_freq_Hz=0,
    filter_type="particle", case_density=1150.0, motor_cover=1,
)

# ----------------------------------------------------------------------------- 100 个工况
LEVEL_VOLTS = np.linspace(4.0, 13.5, 8)       # 1–8 档端电压 (同一调速模块)
SWEEP_VOLTS = np.linspace(4.0, 13.5, 16)      # 主工况 16 点电压扫描
ALL8, EVEN4 = list(range(1, 9)), [2, 4, 6, 8]
COND_GROUPS = [   # (组名, 模式, 进风, 混合风门, 档位列表 或 "sweep", 是否复测)
    ("VENT_REC_COLD_SWEEP", "VENT", "REC", 0.0, "sweep", 0),
    ("VENT_FRE_COLD",       "VENT", "FRE", 0.0, ALL8, 0),
    ("BILEVEL_REC_COLD",    "BILEVEL", "REC", 0.0, ALL8, 0),
    ("FOOT_REC_COLD",       "FOOT", "REC", 0.0, ALL8, 0),
    ("DEF_REC_COLD",        "DEF", "REC", 0.0, ALL8, 0),
    ("FOOTDEF_REC_COLD",    "FOOT_DEF", "REC", 0.0, ALL8, 0),
    ("FOOT_FRE_COLD",       "FOOT", "FRE", 0.0, EVEN4, 0),
    ("DEF_FRE_COLD",        "DEF", "FRE", 0.0, EVEN4, 0),
    ("VENT_REC_MID",        "VENT", "REC", 0.5, ALL8, 0),
    ("VENT_REC_HOT",        "VENT", "REC", 1.0, ALL8, 0),
    ("FOOT_REC_HOT",        "FOOT", "REC", 1.0, ALL8, 0),
    ("DEF_REC_HOT",         "DEF", "REC", 1.0, ALL8, 0),
    ("VENT_REC_COLD_REPEAT", "VENT", "REC", 0.0, EVEN4, 1),   # 拆装后复测 -> 测量重复性
]


def build_conditions():
    conds, cid = [], 0
    for grp, mode, intake, blend, levels, rep in COND_GROUPS:
        pts = [(i + 1, v) for i, v in enumerate(SWEEP_VOLTS)] if levels == "sweep" else \
              [(lv, LEVEL_VOLTS[lv - 1]) for lv in levels]
        for lv, v in pts:
            cid += 1
            conds.append(dict(mode=mode, intake=intake, blend=blend, blower_level=int(lv), V_set=float(v),
                              cond_id=cid, cond_group=grp, cond_repeat=rep))
    return conds


CONDITIONS = build_conditions()
assert len(CONDITIONS) == 100


@dataclass
class StudyConfig:
    seed: int = 2026
    latent_scale: float = 0.3   # 设计级隐变量(未建模工艺差异)强度
    lab: str = "LabA"
    p_anomaly: float = 0.015


# ----------------------------------------------------------------------------- 设计点与划分
def maximin_lhs(n, d, rng, n_cand=400):
    best, best_score = None, -1
    for _ in range(n_cand):
        U = qmc.LatinHypercube(d=d, seed=int(rng.integers(1 << 31))).random(n)
        s = pdist(U).min()
        if s > best_score:
            best, best_score = U, s
    return best


def split_designs(U, rng):
    """验证/测试点: 位于内部(各维 0.1–0.9) + 最远点采样保证分散; 交替分配给 test / val"""
    n = len(U)
    interior = np.where(np.all((U > 0.1) & (U < 0.9), axis=1))[0]
    if len(interior) < N_VAL + N_TEST:   # 兜底: 按离中心距离取最内部的点
        interior = np.argsort(np.linalg.norm(U - 0.5, axis=1))[:max(N_VAL + N_TEST, 20)]
    chosen = [interior[np.argmin(np.linalg.norm(U[interior] - 0.5, axis=1))]]
    while len(chosen) < N_VAL + N_TEST:
        rest = [i for i in interior if i not in chosen]
        dmin = cdist(U[rest], U[chosen]).min(axis=1)
        chosen.append(rest[int(np.argmax(dmin))])
    split = np.array(["train"] * n, dtype=object)
    for k, i in enumerate(chosen):
        split[i] = "test" if k % 2 == 0 else "val"
    return split


# ----------------------------------------------------------------------------- 生成器子类
class StudyAGenerator(G.HVACNoiseGenerator):
    def __init__(self, cfg, scfg):
        super().__init__(cfg)
        self.scfg = scfg
        self.lab_names, self.lab_p = [scfg.lab], np.array([1.0])
        self.panel_modes = self._panel_modes(np.random.default_rng(cfg.seed + 99991))   # 同一壳体
        self.split = None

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
        names = list(STUDY_PARAMS)
        n = N_TRAIN + N_VAL + N_TEST
        U = maximin_lhs(n, len(names), rng)
        self.split = split_designs(U, rng)
        designs, hidden = [], []
        for i in range(n):
            d = {"design_id": f"A{i:03d}", **BASELINE}
            for j, nm in enumerate(names):
                lo, hi, _ = STUDY_PARAMS[nm]
                d[nm] = float(lo + (hi - lo) * U[i, j])
            d["split"] = self.split[i]
            d.update(blade_irreg_u=0.0, Z_u=0.0, lining_u=0.0, whistle_suscept=float(rng.uniform(0, 1)))
            designs.append(d)
            hidden.append(self._hidden(d, rng))
        self.cfg.n_designs = n
        return designs, hidden

    def make_unit(self, d, h, uid):
        u = super().make_unit(d, h, uid)
        u["filter_load"] = self.rng.uniform(1.0, 1.05)   # 每次试验新滤芯
        return u

    def conditions_for_unit(self, d):
        return [dict(c) for c in CONDITIONS]


# ----------------------------------------------------------------------------- 后处理
def postprocess(out):
    D = pd.read_csv(f"{out}/designs.csv")
    R = pd.read_csv(f"{out}/runs.csv")
    T = pd.read_csv(f"{out}/runs_truth_hidden.csv")
    S = np.load(f"{out}/spectra_measured_dB.npy").astype(np.float32)
    f = np.load(f"{out}/freq_Hz.npy")
    R = R.merge(D[["design_id", "split"]], on="design_id", how="left")
    # BPF 线谱突出量: BPF±1.5% 峰值 - 两侧(±5–15%)中位数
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
    # 每个设计一行: 设计变量 + 主工况(吹面/内循环/全冷 16 点扫描)关键指标
    M = R.merge(T[["run_id", "anomaly_type", "eta_fan"]], on="run_id")
    main = M[(M.cond_group == "VENT_REC_COLD_SWEEP") & (M.anomaly_type == "none")]
    agg = main.pivot_table(index="design_id", columns="blower_level",
                           values=["OASPL_dBA", "BPF_prominence_dB", "rpm_meas", "Q_meas_m3h", "P_elec_W", "eta_fan"])
    agg.columns = [f"{a}_P{b:02d}" for a, b in agg.columns]
    summ = D[["design_id", "split"] + list(STUDY_PARAMS)].merge(agg.reset_index(), on="design_id", how="left")
    summ.to_csv(f"{out}/design_summary.csv", index=False)
    # 划分索引
    sp = {k: D.loc[D.split == k, "design_id"].tolist() for k in ("train", "val", "test")}
    sp_runs = {k: R.loc[R.split == k, "run_id"].tolist() for k in ("train", "val", "test")}
    with open(f"{out}/split.json", "w", encoding="utf-8") as fh:
        json.dump(dict(designs=sp, run_ids=sp_runs), fh, ensure_ascii=False)
    return D, R, summ


README = """# 方案 A 数据集 (60 样件 x 100 工况)

## 划分 (按设计/样件, 同一样件的全部工况在同一集合)
train 48 / val 6 / test 6 —— 见 designs.csv / runs.csv 的 `split` 列, 或 split.json。
窄带谱 spectra_measured_dB.npy 第 i 行对应 runs.csv 中 run_id = i。

## 文件
- designs.csv            : 设计参数 (5 个设计变量 + 固定参数) 与 split
- runs.csv               : 每次测量一行: cond_id/cond_group/cond_repeat, 工况, 实测转速/风量/静压/电压/电流/功率,
                           部件压降估算, 环境, OASPL dB/dB(A), 1/3 倍频程 TO_20Hz–TO_20000Hz, BPF_prominence_dB, qc_flag
- spectra_measured_dB.npy: 窄带谱 20–20000 Hz (Hann 能量校正 autopower, dB re 20 µPa/bin), freq_Hz.npy 为频率轴
- spectra_clean_freefield_dB.npy : 理想自由场真值谱(无测量链), 仅供研究
- design_summary.csv     : 每设计一行: 设计变量 + 主工况 16 点扫描的 OASPL(A)/BPF 突出量/转速/风量/电功率/效率
- runs_truth_hidden.csv  : 真值(真实风量/压降/φ/ψ/η、异常类型、各声源 dB(A) 贡献), 不可作为模型输入
- study_A_spec.json      : 设计变量范围、基准值、100 个工况定义

## 注意
- 模型输入请使用实测量 (rpm_meas, Q_meas_m3h, dP_fan_static_meas_Pa, ...) 与设计变量。
- cond_repeat=1 的 4 个工况是拆装后复测, 可用于估计测量重复性; 训练时可保留或剔除。
- qc_flag != "ok" 的样本为疑似异常, 建议训练前剔除 (真值见 runs_truth_hidden.csv 的 anomaly_type)。
"""


def run(out="studyA_dataset", seed=2026, df=4.0, save_clean=True, latent_scale=0.3):
    scfg = StudyConfig(seed=seed, latent_scale=latent_scale)
    cfg = G.GenConfig(n_designs=N_TRAIN + N_VAL + N_TEST, seed=seed, df=df, out_dir=out, save_clean=save_clean,
                      p_second_unit=0.0, p_second_lab=0.0, p_replicate=0.0,
                      p_anomaly=scfg.p_anomaly, p_label_error=0.0)
    StudyAGenerator(cfg, scfg).generate()
    D, R, summ = postprocess(out)
    spec = dict(design_variables=STUDY_PARAMS, baseline=BASELINE, split=dict(train=N_TRAIN, val=N_VAL, test=N_TEST),
                level_volts=LEVEL_VOLTS.tolist(), sweep_volts=SWEEP_VOLTS.tolist(),
                conditions=[{k: c[k] for k in ("cond_id", "cond_group", "mode", "intake", "blend", "blower_level",
                                               "V_set", "cond_repeat")} for c in CONDITIONS],
                study_config=asdict(scfg))
    with open(f"{out}/study_A_spec.json", "w", encoding="utf-8") as fh:
        json.dump(spec, fh, ensure_ascii=False, indent=2)
    with open(f"{out}/README.md", "w", encoding="utf-8") as fh:
        fh.write(README)
    cnt = R.groupby("split").agg(designs=("design_id", "nunique"), runs=("run_id", "count"))
    print(cnt.to_string())
    return D, R, summ


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="studyA_dataset")
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--df", type=float, default=4.0)
    ap.add_argument("--latent_scale", type=float, default=0.3)
    ap.add_argument("--no_clean", action="store_true")
    a = ap.parse_args()
    run(a.out, a.seed, a.df, not a.no_clean, a.latent_scale)
