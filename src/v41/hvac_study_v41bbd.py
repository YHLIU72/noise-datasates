#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
hvac_study_v41bbd.py —— 用 V4.0 物理引擎(hvac_noise_generator_v4) + 受控实验设计生成数据
=====================================================================
引擎: hvac_noise_generator_v41.py；V4.1 BBD 专用改进版
设计(来自 完整方案说明 v3/v4):
  * 叶轮 3 因子 Box-Behnken 13 点: b2(60/65/70), D1_D2(0.76/0.79/0.82), beta2(150/157/164)
  * 基座 3x3: δt/D2(0.04/0.06/0.08) x 换热器厚度(35/47.5/60) -> B1..B9
  * 交叉 13x9 = 117 配置; 每配置 30 工况 (5 组 x 6 档) = 3510 条
  * 划分: train B1,B2,B5,B6,B7,B9 / val B4 / test B3,B8
  * 每配置单样件单次(不设第二样件/第二实验室/复测/异常)

用法: python hvac_study_v41bbd.py --out v4bbd_dataset
"""
import os, json, time, argparse
import numpy as np
import pandas as pd

import hvac_noise_generator_v41 as G4
import copy

# ---------------- 叶轮 BBD ----------------
IMP_LEVELS = {"b2_mm": (60.0, 65.0, 70.0), "D1_D2": (0.76, 0.79, 0.82), "beta2_deg": (150.0, 157.0, 164.0)}
IMP_FACTORS = ["b2_mm", "D1_D2", "beta2_deg"]
BB_CODED = [(-1, -1, 0), (-1, 1, 0), (1, -1, 0), (1, 1, 0),
            (-1, 0, -1), (-1, 0, 1), (1, 0, -1), (1, 0, 1),
            (0, -1, -1), (0, -1, 1), (0, 1, -1), (0, 1, 1), (0, 0, 0)]


def build_impellers():
    imp = []
    for k, coded in enumerate(BB_CODED):
        row = {"impeller_id": f"I{k+1:02d}"}
        for nm, c in zip(IMP_FACTORS, coded):
            lo, mid, hi = IMP_LEVELS[nm]
            row[nm] = round(mid + c * (hi - mid), 3)
        imp.append(row)
    return imp


IMP = build_impellers()

# ---------------- 9 基座 ----------------
BASE_CONFIGS = {
    "B1": dict(tongue_gap_ratio=0.04, evap_thk_mm=35.0, split="train"),
    "B2": dict(tongue_gap_ratio=0.06, evap_thk_mm=35.0, split="train"),
    "B3": dict(tongue_gap_ratio=0.08, evap_thk_mm=35.0, split="test"),
    "B4": dict(tongue_gap_ratio=0.04, evap_thk_mm=47.5, split="val"),
    "B5": dict(tongue_gap_ratio=0.06, evap_thk_mm=47.5, split="train"),
    "B6": dict(tongue_gap_ratio=0.08, evap_thk_mm=47.5, split="train"),
    "B7": dict(tongue_gap_ratio=0.04, evap_thk_mm=60.0, split="train"),
    "B8": dict(tongue_gap_ratio=0.06, evap_thk_mm=60.0, split="test"),
    "B9": dict(tongue_gap_ratio=0.08, evap_thk_mm=60.0, split="train"),
}

# 固定参数(捐赠台, 裸总成: 无长风道/无内衬)
FIXED = dict(
    D2_mm=160.0, tongue_radius_ratio=0.05, volute_exp_deg=6.0, bellmouth_ratio=0.12,
    Q_target_max_m3h=550.0, evap_area_cm2=500.0, evap_fin_pitch_mm=1.3, evap_fin_thk_mm=0.10,
    heater_thk_mm=32.0, heater_area_cm2=280.0, filter_area_cm2=450.0,
    case_wall_mm=2.4, case_rib_factor=2.0, duct_len_m=0.28,
    vent_area_cm2=170.0, foot_area_cm2=150.0, def_area_cm2=120.0,
    outlet_edge_mm=1.6, door_blockage=0.10, blade_thk_mm=1.2, blade_chord_ratio=1.15,
    motor_mount_fn_Hz=50.0, blade_count=38, motor_type="BRUSHED_DC", commutator_segments=10,
    bldc_slots=0, bldc_poles=0, pwm_freq_Hz=0, filter_type="particle", case_density=1150.0, motor_cover=1,
)

# ---------------- 30 工况 ----------------
LEVEL_VOLTS = np.linspace(4.0, 13.5, 8)
GEARS = [1, 2, 4, 5, 7, 8]
COND_GROUPS = [
    ("C1_VENT_REC_COLD", "VENT", "REC", 0.0),
    ("C2_VENT_FRE_COLD", "VENT", "FRE", 0.0),
    ("C3_FOOT_REC_COLD", "FOOT", "REC", 0.0),
    ("C4_DEF_FRE_HOT",   "DEF",  "FRE", 1.0),
    ("C5_VENT_REC_HOT",  "VENT", "REC", 1.0),
]
REF_GROUP = "C1_VENT_REC_COLD"


def build_conditions():
    conds, cid = [], 0
    for grp, mode, intake, blend in COND_GROUPS:
        for lv in GEARS:
            cid += 1
            conds.append(dict(mode=mode, intake=intake, blend=blend, blower_level=int(lv),
                              V_set=float(LEVEL_VOLTS[lv - 1]), cond_id=cid, cond_group=grp))
    return conds


CONDITIONS = build_conditions()
assert len(CONDITIONS) == 30


class V4BBDStudy(G4.HVACNoiseGenerator):
    """继承 v4 引擎, 只替换设计采样/工况/隐藏变量/单件设定."""

    def __init__(self, cfg, tone_trim=0.0):
        super().__init__(cfg)
        self.platform_motor = None
        self.tone_trim = float(tone_trim)   # dB, 整体压低 BPF 纯音(不动宽带总级)

    def _make_hidden(self, d, rng):
        h = {"design_id": d["design_id"]}
        h["eta_lat"] = rng.normal(0, 0.02)
        h["bep"] = rng.uniform(0.43, 0.60)
        h["curve_a"] = rng.uniform(0.12, 0.38)
        h["stall_x"] = rng.uniform(0.22, 0.34)
        h["stall_depth"] = rng.uniform(0.02, 0.08)
        h["case_share"] = rng.uniform(0.05, 0.18)
        h["gap_mm"] = rng.uniform(0.25, 1.8)
        h["motor_eta_nom"] = rng.uniform(0.66, 0.80)
        h["motor_noise_gain"] = rng.normal(0, 5)
        h["flow_noise_gain"] = rng.normal(0, 4)
        h["mount_zeta"] = rng.uniform(0.055, 0.18)
        h["blade_mod_phase"] = rng.uniform(0, 2 * np.pi)
        h["blade_angle"] = 2 * np.pi * np.arange(d["blade_count"]) / d["blade_count"]
        h["blade_angle"] += (1.25 * d["blade_spacing_irreg"] / d["blade_count"]) * np.sin(h["blade_angle"] + h["blade_mod_phase"])
        h["K_bb_lat"] = rng.normal(0, 1.5)
        h["T_lat"] = rng.normal(-self.tone_trim, 2.0)   # 整体压低 BPF 纯音偏置
        h["harm_dec"] = np.r_[0., np.maximum(0., np.array([7, 12, 16, 19, 22]) + rng.normal(0, 2, 5))]
        h["fp_ratio"] = rng.uniform(0.15, 0.35) * (0.065 / (d["b2_mm"] / 1000)) ** 0.3
        h["n_slope"] = rng.uniform(2.4, 2.9)
        h["src_ext"] = rng.uniform(0.04, 0.10)
        h["comm_lat"] = rng.normal(0, 3)
        h["brush_fc"] = rng.uniform(4000, 9000)
        h["brush_lat"] = rng.normal(0, 2.5)
        h["em_lat"] = rng.normal(0, 3)
        h["pwm_lat"] = rng.normal(0, 4)
        h["motor_R"] = rng.uniform(0.10, 0.25)
        h["V_brush"] = rng.uniform(0.8, 1.2)
        h["T_fric"] = rng.uniform(0.004, 0.012)
        h["eta_motor_bldc"] = rng.uniform(0.74, 0.86)
        h["speed_jit"] = rng.uniform(0.0015, 0.006)
        h["casing_kappa"] = rng.uniform(1.5, 4.0)
        h["inlet_split"] = rng.uniform(0.35, 0.5)
        h["rs_cells"] = int(rng.integers(1, 4))
        h["rs_ratio"] = rng.uniform(0.3, 0.7)
        Dp = 3.0e9 * (d["case_wall_mm"] / 1000) ** 3 / (12 * (1 - 0.35 ** 2)) * d["case_rib_factor"]
        mh = d["case_density"] * d["case_wall_mm"] / 1000
        modes = []
        for _ in range(3):
            a, b = rng.uniform(0.10, 0.30), rng.uniform(0.08, 0.25)
            for m_ in (1, 2, 3):
                for n_ in (1, 2, 3):
                    fmn = np.pi / 2 * (m_ ** 2 / a ** 2 + n_ ** 2 / b ** 2) * np.sqrt(Dp / mh)
                    if 60 < fmn < 3000:
                        modes.append((fmn, rng.uniform(0.02, 0.06), rng.lognormal(0, 0.5) / (m_ * n_)))
        h["panel_modes"] = modes
        h["panel_lat"] = rng.normal(0, 2)
        h["whistle"] = {m: dict(thr=rng.uniform(0.45, 1.05), V_on=rng.uniform(5, 11), f0=rng.uniform(1500, 7000),
                                dV=rng.uniform(2, 4), lat=rng.normal(0, 3)) for m in G4.MODES}
        h["disc_d"] = G4.rand_coef(rng, 1.2)
        h["disc_dm"] = {m: G4.rand_coef(rng, 0.5) for m in G4.MODES}
        h["disc_x"] = G4.rand_coef(rng, 1.0)
        h["disc_N"] = G4.rand_coef(rng, 0.8)
        return h

    def sample_designs(self):
        rng = self.rng
        designs, hidden = [], []
        for bid, bcfg in BASE_CONFIGS.items():
            for imp in IMP:
                d = {"design_id": f"{imp['impeller_id']}_{bid}",
                     "impeller_id": imp["impeller_id"], "base_id": bid, "split": bcfg["split"], **FIXED}
                d["b2_mm"] = imp["b2_mm"]
                d["D1_D2"] = imp["D1_D2"]
                d["beta2_deg"] = imp["beta2_deg"]
                d["tongue_gap_ratio"] = bcfg["tongue_gap_ratio"]
                d["evap_thk_mm"] = bcfg["evap_thk_mm"]
                # 派生几何/材料字段 (与 v4 采样一致)
                d["blade_irreg_u"] = 0.0
                d["Z_u"] = 0.0
                d["lining_u"] = 0.0
                d["blade_spacing_irreg"] = 0.0
                d["blade_chord_mm"] = d["blade_chord_ratio"] * d["D2_mm"] * (1 - d["D1_D2"]) / 2
                d["blade_solidity"] = d["blade_count"] * d["blade_chord_mm"] / (np.pi * d["D2_mm"] * (1 + d["D1_D2"]) / 2)
                d["lining_coverage"] = 0.0
                d["whistle_suscept"] = float(rng.uniform(0, 1))
                designs.append(d)
                hidden.append(self._make_hidden(d, rng))
        by_imp, by_base = {}, {}
        global_h = copy.deepcopy(hidden[0])
        imp_keys = ("eta_lat", "bep", "curve_a", "stall_x", "stall_depth",
                    "K_bb_lat", "T_lat", "harm_dec", "fp_ratio", "n_slope",
                    "blade_angle", "blade_mod_phase", "rs_cells", "rs_ratio")
        base_keys = ("case_share", "gap_mm", "flow_noise_gain", "src_ext",
                     "casing_kappa", "inlet_split", "panel_modes", "panel_lat",
                     "whistle", "disc_d", "disc_dm", "disc_x", "disc_N")
        susceptibility = {}
        for d, candidate in zip(designs, hidden):
            by_imp.setdefault(d["impeller_id"], candidate)
            by_base.setdefault(d["base_id"], candidate)
            susceptibility.setdefault(d["base_id"], d["whistle_suscept"])
        for i, d in enumerate(designs):
            h = copy.deepcopy(global_h)
            for key in imp_keys:
                h[key] = copy.deepcopy(by_imp[d["impeller_id"]][key])
            for key in base_keys:
                h[key] = copy.deepcopy(by_base[d["base_id"]][key])
            h["design_id"] = d["design_id"]
            d["whistle_suscept"] = susceptibility[d["base_id"]]
            hidden[i] = h
        self.platform_motor = None
        i0 = next(i for i,d in enumerate(designs) if d["design_id"] == "I13_B5")
        d0, h0 = designs[i0], hidden[i0]
        u0 = self.make_unit(d0, h0, "motor_reference")
        if super().calibrate_motor(d0, h0, u0) is None:
            raise RuntimeError("Center motor matching failed; inspect reference priors")
        keys = ("rpm_top", "motor_Ke_nom", "motor_R20_nom", "motor_I_limit_A",
                "motor_P_limit_W", "motor_Vloss_V")
        self.platform_motor = {k:d0[k] for k in keys}
        self.cfg.n_designs = len(designs)
        return designs, hidden

    def make_unit(self, d, h, uid):
        u = super().make_unit(d, h, uid)
        # Stable component tolerances from component-specific RNG streams.
        ri = np.random.default_rng(np.random.SeedSequence([self.cfg.seed, 101, int(d["impeller_id"][1:])]))
        rb = np.random.default_rng(np.random.SeedSequence([self.cfg.seed, 102, int(d["base_id"][1:])]))
        rg = np.random.default_rng(np.random.SeedSequence([self.cfg.seed, 103]))
        u["imbalance_gmm"] = float(ri.lognormal(np.log(0.4), 0.5))
        u["eta_lat"] = h["eta_lat"] + ri.normal(0, 0.008)
        u["tongue_gap_ratio_act"] = d["tongue_gap_ratio"] + rb.normal(0, 0.15)/d["D2_mm"]
        u["filter_load"] = rg.uniform(1.0, 1.05)
        u["core_factor"] = rb.normal(1.0, 0.04)
        u["door_leak_factor"] = rb.normal(1.0, 0.03)
        u["T_fric"] = h["T_fric"] * rg.lognormal(0, 0.2)
        u["leak_whistle"] = rb.random() < 0.05
        u["leak_f"] = rb.uniform(2500, 9000)
        u["brush_q"] = rg.normal(0, 1.5)
        u["order_haze"] = ri.normal(0, 3, 8)
        # bb_off, tone_off, disc_u remain independent assembly residuals.
        return u

    def calibrate_motor(self, d, h, unit, rho=1.19):
        if self.platform_motor is None:
            raise RuntimeError("platform motor not initialized")
        d.update(self.platform_motor)
        unit.update(Ke=d["motor_Ke_nom"], R=d["motor_R20_nom"],
                    V_brush=d["motor_Vloss_V"], I_limit=d["motor_I_limit_A"],
                    P_limit=d["motor_P_limit_W"], rpm_limit=5500.)
        return unit

    def conditions_for_unit(self, d):
        return [dict(c) for c in CONDITIONS]

    # ---- 稳健版 generate: 把"整批会中断的 raise"改成拒绝该条继续 ----
    def generate(self, verbose=True):
        cfg, rng = self.cfg, self.rng
        os.makedirs(cfg.out_dir, exist_ok=True)
        designs, hidden = self.sample_designs()
        rows, truth, spec_meas, spec_clean = [], [], [], []
        rejected, accepted, units = [], [], []
        run_id = 0
        t0 = time.time()
        sess = 0
        for di, (d, h) in enumerate(zip(designs, hidden)):
            if not (0.28 <= d["b2_mm"] / d["D2_mm"] <= 0.55 and 0.65 <= d["blade_solidity"] <= 2.0
                    and d["blade_count"] * d["blade_thk_mm"] / (np.pi * d["D1_D2"] * d["D2_mm"]) < 0.20):
                rejected.append(dict(design_id=d["design_id"], reason="geometry")); continue
            n_units = 2 if rng.random() < cfg.p_second_unit else 1
            for ui in range(n_units):
                unit = self.make_unit(d, h, f"{d['design_id']}_U{ui+1}")
                unit = self.calibrate_motor(d, h, unit)
                if unit is None:
                    rejected.append(dict(design_id=d["design_id"], reason="motor_target")); continue
                if d["design_id"] not in accepted:
                    accepted.append(d["design_id"])
                units.append(dict(design_id=d["design_id"], **{k: v for k, v in unit.items() if np.isscalar(v)}))
                conds = self.conditions_for_unit(d)
                lab1 = "LabA"
                plan = [(lab1, conds)]
                if rng.random() < cfg.p_second_lab:
                    other = [l for l in self.lab_names if l != lab1]
                    plan.append((str(rng.choice(other)), [c for c in conds if c["mode"] == "VENT" and c["blend"] == 0.0]))
                for lab_name, clist in plan:
                    sess += 1
                    lab = self.labs[lab_name]
                    T_amb = rng.normal(23, 1.5)
                    p_atm = rng.normal(101.3, 0.6)
                    cal_off = rng.normal(0, 0.15)
                    for c0 in clist:
                        n_rep = 2 if rng.random() < cfg.p_replicate else 1
                        for rep in range(n_rep):
                            try:
                                c = dict(c0)
                                Tn = T_amb + rng.normal(0, 0.3)
                                env = dict(T=Tn, p=p_atm * 1000, rho=p_atm * 1000 / (287.05 * (Tn + 273.15)),
                                           c=331.3 * np.sqrt(1 + Tn / 273.15), RH=float(np.clip(rng.normal(45, 10), 20, 80)))
                                if d["motor_type"] == "BRUSHED_DC":
                                    c["V_motor"] = c["V_set"] + rng.normal(0, 0.02)
                                    c["V_supply"] = 13.5
                                else:
                                    c["V_supply"] = 13.5 + rng.normal(0, 0.03)
                                c["dT_winding"] = 25 * (c.get("V_set", 9) / 13) ** 3 * rng.uniform(0.6, 1.3)
                                a, b, comp, groups, split = self.system_coeffs(d, unit, c, env["rho"])
                                op = self.solve_motor(d, unit, c, a, b, env["rho"])
                                if op is None:
                                    rejected.append(dict(design_id=d["design_id"], reason="no_operating_point",
                                                         mode=c["mode"], level=c["blower_level"])); continue
                                op["groups"], op["split"] = groups, split
                                th = np.deg2rad(lab["theta_deg"] + rng.normal(0, 2))
                                r = lab["r"] + rng.normal(0, 0.005)
                                geo = dict(r=r, theta=th, h_src=lab["h_src"] + rng.normal(0, 0.005),
                                           h_mic=lab["h_mic"] + rng.normal(0, 0.005), refl_path=lab["refl_path"],
                                           cal_off=cal_off + rng.normal(0, 0.05), run_coef=G4.rand_coef(rng, 0.25),
                                           mains=rng.random() < lab["mains_prob"], mains_level=rng.uniform(5, 25))
                                geo["paths"] = {"vent": (r, th), "side": (r + 0.15, th + 0.6), "foot": (r + 0.25, th + 0.9),
                                                "def": (r + 0.20, th + 1.0), "inlet": (r + 0.35, th + 1.2), "case": (r + 0.15, 0.0)}
                                T_rec = rng.uniform(*lab["T_rec"])
                                n_avg = int(T_rec / (1.0 / cfg.df) * 2 - 1)
                                geo["dof"] = max(2.0, 1.9 * n_avg)
                                res = self.synth_run(d, h, unit, c, op, env, lab, geo)
                                P = res["P_meas"]
                                if not np.all(np.isfinite(P)) or np.any(P < 0):
                                    raise ValueError("invalid spectrum")
                                if abs(op["dP"] - (a * op["Q"] + b * op["Q"] ** 2)) > max(0.001, 0.001 * op["dP"]):
                                    raise ValueError("pressure residual")
                                oa, oaA, to = self.metrics(P)
                                mode_label = c["mode"]
                                label_err = False
                                dspd = rng.normal(0, 0.008)
                                Q_meas = op["Q"] * (1 + dspd + lab["flow_bias"] + rng.normal(0, 0.012))
                                dP_meas = op["dP"] * (1 + 2 * dspd + lab["dp_bias"] + rng.normal(0, 0.01)) + rng.normal(0, 1.0)
                                rpm_meas = round(op["N"] * (1 + rng.normal(0, 0.001)))
                                I_meas = op["I"] * (1 + rng.normal(0, 0.005)) + rng.normal(0, 0.05)
                                qc = "ok"
                                row = dict(run_id=run_id, design_id=d["design_id"], unit_id=unit["unit_id"], session_id=sess,
                                           lab=lab_name, replicate=rep, mode=mode_label, intake=c["intake"],
                                           blend_door=c["blend"], blower_level=c["blower_level"], motor_type=d["motor_type"],
                                           V_supply_V=round(c["V_supply"], 2), V_motor_meas_V=round(op["V"] + rng.normal(0, 0.01), 3),
                                           rpm_set=c.get("rpm_set", np.nan), I_meas_A=I_meas, P_elec_W=op["P_el"] * (1 + rng.normal(0, 0.006)),
                                           rpm_meas=rpm_meas, Q_meas_m3h=Q_meas * 3600, dP_fan_total_meas_Pa=dP_meas,
                                           BPF_Hz_from_rpm=rpm_meas * d["blade_count"] / 60,
                                           U2_tip_ms=np.pi * d["D2_mm"] / 1000 * rpm_meas / 60,
                                           V_face_evap_ms=op["Q"] / (d["evap_area_cm2"] * 1e-4),
                                           V_outlet_main_ms=res["V_main"], T_amb_C=round(env["T"], 2), RH_pct=round(env["RH"], 1),
                                           p_atm_kPa=round(env["p"] / 1000, 2), mic_r_m=lab["r"], mic_theta_deg=lab["theta_deg"],
                                           record_time_s=round(T_rec, 1), n_averages=n_avg, OASPL_dB=oa, OASPL_dBA=oaA,
                                           qc_flag=qc, data_origin="physics_synthetic", hot_flow_fraction=c["hot_flow_fraction"])
                                for kname, (ka_, kb_) in comp.items():
                                    row[f"dP_{kname}_est_Pa"] = ka_ * op["Q"] + kb_ * op["Q"] ** 2
                                row["dP_system_est_Pa"] = a * op["Q"] + b * op["Q"] ** 2
                                row.update({kk: vv for kk, vv in c.items() if kk.startswith("cond_")})
                                for nm, v in zip(self.to_nom, to):
                                    row[f"TO_{nm}Hz"] = v
                                if rng.random() < 0.02: row["I_meas_A"] = np.nan
                                if rng.random() < 0.03: row["RH_pct"] = np.nan
                                rows.append(row)
                                tr = dict(run_id=run_id, true_mode=c["mode"], label_error=label_err, anomaly_type="none",
                                          Q_true_m3h=op["Q"] * 3600, dP_true_Pa=op["dP"], rpm_true=op["N"], x_flow=op["x"],
                                          phi=op["phi"], psi=op["psi"], eta_fan=op["eta"], torque_Nm=op["T"], P_shaft_W=op["P_shaft"],
                                          P_el_true_W=op["P_el"], I_true_A=op["I"], V_terminal_true_V=op["V"], eta_motor=op["eta_motor_actual"],
                                          W_source_screen_W=res["W_source_screen_W"], current_limited=op["current_limited"],
                                          power_limited=op["power_limited"], tongue_gap_act=unit["tongue_gap_ratio_act"],
                                          imbalance_gmm=unit["imbalance_gmm"], whistle_on=res["whistle_on"], U_mic_jet=res["U_mic"],
                                          **res["comp_dBA"], **res["tone_truth"])
                                if res["clean"] is not None:
                                    oc, ocA, _ = self.metrics(res["clean"])
                                    tr["OASPL_clean_dB"], tr["OASPL_clean_dBA"] = oc, ocA
                                    spec_clean.append(G4.db10(res["clean"][self.out_mask] / G4.P_REF ** 2).astype(cfg.spectrum_dtype))
                                truth.append(tr)
                                spec_meas.append(G4.db10(P[self.out_mask] / G4.P_REF ** 2).astype(cfg.spectrum_dtype))
                                run_id += 1
                            except ValueError as e:
                                rejected.append(dict(design_id=d["design_id"], reason=f"synth:{str(e)[:40]}",
                                                     mode=c0["mode"], level=c0["blower_level"]))
                                continue
            if verbose and (di + 1) % max(1, len(designs) // 12) == 0:
                print(f"  designs {di+1}/{len(designs)}, runs={run_id}, {time.time()-t0:.1f}s", flush=True)
        # ---- 保存 ----
        D = pd.DataFrame(designs).drop(columns=[c for c in G4.PUBLIC_DROP if c in pd.DataFrame(designs).columns])
        D = D[D.design_id.isin(accepted)].reset_index(drop=True)
        pd.DataFrame(rejected, columns=["design_id", "unit_id", "reason", "mode", "blend", "level"]).to_csv(f"{cfg.out_dir}/rejections.csv", index=False)
        pd.DataFrame(units).to_csv(f"{cfg.out_dir}/units_truth.csv", index=False)
        if not rows:
            raise RuntimeError("No accepted runs; inspect rejections.csv")
        H = pd.DataFrame([{k: (v if np.isscalar(v) else json.dumps(np.asarray(v, dtype=object).tolist() if not isinstance(v, dict) else
                               {kk: (vv if np.isscalar(vv) else str(vv)) for kk, vv in v.items()}, default=str))
                           for k, v in h_.items()} for h_ in hidden])
        H["whistle_suscept"] = [d_["whistle_suscept"] for d_ in designs]
        H = H[H.design_id.isin(accepted)]
        R = pd.DataFrame(rows); T = pd.DataFrame(truth); out = cfg.out_dir
        D.to_csv(f"{out}/designs.csv", index=False)
        R.to_csv(f"{out}/runs.csv", index=False)
        T.to_csv(f"{out}/runs_truth_hidden.csv", index=False)
        H.to_csv(f"{out}/designs_hidden_latent.csv", index=False)
        np.save(f"{out}/freq_Hz.npy", self.f_out.astype(np.float32))
        np.save(f"{out}/spectra_measured_dB.npy", np.stack(spec_meas))
        if spec_clean:
            np.save(f"{out}/spectra_clean_freefield_dB.npy", np.stack(spec_clean))
        meta = dict(data_origin="physics_synthetic", model_version="v4.1-reduced-order+bbd",
                    tone_trim_dB=self.tone_trim, platform_motor=self.platform_motor,
                    lab_policy="fixed LabA", latent_policy="shared platform/impeller/base + assembly residual",
                    design="13 BBD impellers x 9 base configs x 30 conditions",
                    n_designs_len=len(designs), n_accepted=len(D), n_runs=len(R), n_rejections=len(rejected),
                    config=G4.asdict(cfg), rejections_reasons=pd.Series([r["reason"] for r in rejected]).value_counts().to_dict() if rejected else {},
                    spectrum_note="Hann autopower Pa^2 per bin, dB re 20uPa; PSD = value - 10lg(df)",
                    labs={k: v["desc"] for k, v in G4.LAB_SPECS.items()})
        with open(f"{out}/metadata.json", "w", encoding="utf-8") as fh:
            json.dump(meta, fh, ensure_ascii=False, indent=2)
        if verbose:
            print(f"done: {len(D)} accepted designs, {len(R)} runs, {time.time()-t0:.1f}s -> {out}")
        return D, R, T


# ---------------- 后处理: BPF 突出量 + 划分合并 + design_summary ----------------
def postprocess(out):
    D = pd.read_csv(f"{out}/designs.csv")
    R = pd.read_csv(f"{out}/runs.csv")
    S = np.load(f"{out}/spectra_measured_dB.npy").astype(np.float32)
    f = np.load(f"{out}/freq_Hz.npy")
    keep = [c for c in ["design_id", "impeller_id", "base_id", "split"] if c in D.columns]
    R = R.merge(D[keep], on="design_id", how="left")
    prom, extra = [], []
    for rid, fb in zip(R.run_id.values, R.BPF_Hz_from_rpm.values):
        s = S[rid].astype(float)
        pk = (f > fb * 0.985) & (f < fb * 1.015)
        bg = ((f > fb * 0.85) & (f < fb * 0.95)) | ((f > fb * 1.05) & (f < fb * 1.15))
        prom.append(float(s[pk].max() - np.median(s[bg])) if pk.any() and bg.any() else np.nan)
        left = (f > fb*0.85) & (f < fb*0.95)
        right = (f > fb*1.05) & (f < fb*1.15)
        half = max(0.015*fb, 2*float(f[1]-f[0]))
        band = np.abs(f-fb) <= half
        result = dict(BPF_peak_dB=np.nan, BPF_background_dB=np.nan,
                      BPF_tone_SPL_dB=np.nan, BPF_tone_detected=False)
        if pk.any():
            result["BPF_peak_dB"] = float(s[pk].max())
        if left.sum() >= 3 and right.sum() >= 3 and band.any():
            p = G4.lin(s)*G4.P_REF**2
            anchors = np.array([np.median(p[left]), np.median(p[right])])
            centers = [np.median(f[left]), np.median(f[right])]
            bg_fit = np.exp(np.interp(f[band], centers, np.log(anchors)))
            pbg = float(bg_fit.sum())
            pt = float(p[band].sum()-pbg)
            result["BPF_background_dB"] = float(G4.db10(pbg/band.sum()/G4.P_REF**2))
            # Heuristic detection gate, not a psychoacoustic criterion.
            if pt >= pbg and pt > 0:
                result["BPF_tone_SPL_dB"] = float(G4.db10(pt/G4.P_REF**2))
                result["BPF_tone_detected"] = True
        extra.append(result)
    R["BPF_prominence_dB"] = prom
    for col, vals in pd.DataFrame(extra).items():
        R[col] = vals.to_numpy()
    first = [c for c in ["run_id", "design_id", "impeller_id", "base_id", "split", "cond_id", "cond_group"] if c in R.columns]
    R = R[first + [c for c in R.columns if c not in first]]
    R.to_csv(f"{out}/runs.csv", index=False)
    main = R[R.cond_group == REF_GROUP]
    if len(main):
        agg = main.pivot_table(index="design_id", columns="blower_level",
                               values=["OASPL_dBA", "BPF_prominence_dB", "rpm_meas", "Q_meas_m3h", "P_elec_W"])
        agg.columns = [f"{a}_P{b:02d}" for a, b in agg.columns]
        base_cols = [c for c in ["design_id", "impeller_id", "base_id", "split", "b2_mm", "D1_D2", "beta2_deg", "tongue_gap_ratio", "evap_thk_mm"] if c in D.columns]
        summ = D[base_cols].merge(agg.reset_index(), on="design_id", how="left")
        summ.to_csv(f"{out}/design_summary.csv", index=False)
    if "split" in D.columns:
        sp = {k: D.loc[D.split == k, "design_id"].tolist() for k in ("train", "val", "test")}
        sp_runs = {k: R.loc[R.split == k, "run_id"].tolist() for k in ("train", "val", "test")} if "split" in R.columns else {}
        with open(f"{out}/split.json", "w", encoding="utf-8") as fh:
            json.dump(dict(designs=sp, run_ids=sp_runs), fh, ensure_ascii=False)
    return D, R


def run(out="v41_dataset", seed=2026, df=4.0, save_clean=True, tone_trim=0.0, kv=0.50, kl=0.35):
    cfg = G4.GenConfig(wake_k_velocity=kv, wake_k_loading=kl, n_designs=117, seed=seed, df=df, out_dir=out, save_clean=save_clean,
                       p_second_unit=0.0, p_second_lab=0.0, p_replicate=0.0, p_anomaly=0.0, p_label_error=0.0)
    gen = V4BBDStudy(cfg, tone_trim=tone_trim)
    gen.generate()
    postprocess(out)
    print("postprocess done ->", out, " tone_trim=", tone_trim)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="v41_dataset")
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--df", type=float, default=4.0)
    ap.add_argument("--tone_trim", type=float, default=0.0, help="dB, 整体压低BPF纯音")
    ap.add_argument("--kv", type=float, default=0.50)
    ap.add_argument("--kl", type=float, default=0.35)
    ap.add_argument("--no_clean", action="store_true")
    a = ap.parse_args()
    run(a.out, a.seed, a.df, not a.no_clean, a.tone_trim, a.kv, a.kl)
