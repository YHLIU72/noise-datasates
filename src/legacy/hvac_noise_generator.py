#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
HVAC 总成(鼓风机模块)噪声合成数据生成器  hvac_noise_generator.py
=====================================================================
物理链路:
  结构参数(LHS 拉丁超立方) + 制造公差(每个样件)
  -> 系统阻力(进风/滤芯/蒸发器/暖风芯/壳体/模式出口, ΔP = aQ + bQ²)
  -> 多翼离心风机无量纲曲线 ψ(φ)(含失速凹陷) + 效率 η(φ)
  -> 电机-风机耦合 (有刷DC: 反电势+电阻+电刷压降+绕组温升;  BLDC: 闭环转速+转矩限制)
  -> 工作点 Q, ΔP, N, I, P
  -> 噪声源声功率谱:
       风机宽带(比声功率 + 偏离BEP修正) / BPF 及谐波(蜗舌间隙, 叶片不等距调制, 转速抖动)
       BPF 附近 haystack / 旋转失速 / 转子阶次 / 电机(换向阶次, 电刷噪声, 电磁阶次, PWM 啸叫)
       不平衡 1x/2x(隔振传递率) / 壳体板件模态辐射 / 芯体流噪声 / 风道湍流 / 格栅偶极子
       边棱啸叫(分级跳频, 间歇性) / 密封泄漏啸叫
  -> 传递路径: 芯体插入损失, 内衬吸声, 风道驻波, 开口端辐射效率 (ka), 指向性, 质量定律隔声
  -> 半消声室声场: 球面扩散, 地面反射(部分相干), 截止频率以下房间模态偏差, 仪表板模拟件早期反射
  -> 测量链: 传声器个体频响, 入射角修正, 风罩, 射流风噪(伪声), 背景噪声, 本底自噪声, 工频干扰,
            抗混叠滤波, Hann 窗 FFT(栅栏效应/泄漏), Welch 平均统计方差(χ²), 校准偏差/漂移,
            测点重复安装误差, 环境温度/气压
  -> 模型形式误差(未建模物理, 平滑随机场) + 少量异常/标签错误(带真值标记)
  -> 输出: 20–20000 Hz 窄带谱、1/3 倍频程(31 带)、OASPL(dB / dB(A))、工况与结构参数
"""
import os, json, math, time, argparse
from dataclasses import dataclass, asdict
import numpy as np
import pandas as pd
from scipy.stats import qmc
from scipy.optimize import brentq
from scipy.special import jv

P_REF = 2e-5
W_REF = 1e-12
MODES = ["VENT", "BILEVEL", "FOOT", "DEF", "FOOT_DEF"]


# ============================ 工具函数 ============================
def db10(x):
    return 10.0 * np.log10(np.maximum(x, 1e-30))


def lin(L):
    return 10.0 ** (np.asarray(L, float) / 10.0)


def a_weight_db(f):
    f2 = np.asarray(f, float) ** 2
    ra = (12194.0**2 * f2**2) / ((f2 + 20.6**2) * np.sqrt((f2 + 107.7**2) * (f2 + 737.9**2)) * (f2 + 12194.0**2))
    return 20 * np.log10(ra) + 2.0


def third_octave_bands():
    n = np.arange(-17, 14)
    fc = 1000.0 * 10 ** (n / 10.0)
    nominal = ["20", "25", "31.5", "40", "50", "63", "80", "100", "125", "160", "200", "250", "315", "400",
               "500", "630", "800", "1000", "1250", "1600", "2000", "2500", "3150", "4000", "5000", "6300",
               "8000", "10000", "12500", "16000", "20000"]
    return fc, fc * 10 ** (-1 / 20), fc * 10 ** (1 / 20), nominal


def shape_bb(f, fp, m, n):
    """每 Hz 宽带谱形: 低频 f^m 上升, 高频 f^-n 下降 (1/3oct 斜率 = 每Hz斜率 + 3 dB/oct)"""
    x = f / fp
    return x**m / (1 + x**2) ** ((m + n) / 2)


def shape_hump(f, fc, sdec):
    """对数正态驼峰(每 Hz), sdec: 以十倍频程为单位的宽度"""
    return np.exp(-0.5 * (np.log10(f / fc) / sdec) ** 2) / f


def to_bins(total_W, shape, df):
    s = shape.sum() * df
    if s <= 0 or total_W <= 0:
        return np.zeros_like(shape)
    return total_W * shape / s * df


_GH_X, _GH_W = np.polynomial.hermite_e.hermegauss(11)
_GH_W = _GH_W / _GH_W.sum()


def _hann2(d):
    d = np.asarray(d, float)
    out = np.ones_like(d)
    a = np.abs(d)
    m1 = np.abs(a - 1.0) < 1e-7
    reg = (a > 1e-7) & ~m1
    x = d[reg]
    out[reg] = (np.sin(np.pi * x) / (np.pi * x * (1 - x * x))) ** 2
    out[m1] = 0.25
    return out


def add_tone(P, f_start, df, f0, power, sigma_hz):
    """把一个(带物理展宽的)单音按 Hann 窗 FFT 的谱泄漏/栅栏效应分配到频点 (能量守恒)."""
    nb = P.shape[0]
    if not np.isfinite(power) or power <= 0 or not np.isfinite(f0):
        return
    k0 = (f0 - f_start) / df
    sb = max(sigma_hz / df, 0.02)
    half = int(6 + 5 * sb)
    c = int(np.floor(k0))
    lo, hi = max(0, c - half), min(nb, c + half + 2)
    if hi <= lo:
        return
    ks = np.arange(lo, hi)
    if sb < 0.7:
        w = np.zeros(hi - lo)
        for x, wt in zip(_GH_X, _GH_W):
            w += wt * _hann2(ks - (k0 + x * sb))
        w /= 1.5  # Hann: Σ|W(δ+k)|² = 1.5 (ENBW), 保证能量守恒
    else:
        s = np.sqrt(sb**2 + 0.5)
        w = np.exp(-0.5 * ((ks - k0) / s) ** 2) / (np.sqrt(2 * np.pi) * s)
    P[lo:hi] += power * w


def field_from_coef(u, coef):
    """平滑随机场 (对数频率上的余弦级数), coef: (n,2) [幅值, 相位]"""
    out = np.zeros_like(u)
    for k, (a, ph) in enumerate(coef):
        out += a * np.cos(np.pi * (k + 1) * u + ph)
    return out


def rand_coef(rng, std, n=7):
    a = rng.normal(0, 1, n) / np.arange(1, n + 1) ** 0.8
    a *= std / np.sqrt(0.5 * np.sum(a**2) + 1e-12)
    return np.c_[a, rng.uniform(0, 2 * np.pi, n)]


# ============================ 试验室 / 测量环境 ============================
LAB_SPECS = {
    "LabA": dict(desc="OEM 半消声室: 截止 63 Hz, 背景约 13 dB(A), 1/2in 自由场传声器, 无风罩, 0.5 m/30deg",
                 prob=0.50, f_cut=63.0, r=0.50, theta_deg=30.0, h_src=0.90, h_mic=1.10, floor_R=0.97,
                 bg_dBA=13.0, windscreen=False, T_rec=(10.0, 30.0), mains_prob=0.03, mic_incidence_deg=30.0,
                 early_refl=0.0, refl_path=0.0, fresh_inlet_ducted=True, flow_bias=0.006, dp_bias=0.010),
    "LabB": dict(desc="供应商半消声室: 截止 100 Hz, 背景约 18 dB(A), 带风罩, 1.0 m/15deg",
                 prob=0.35, f_cut=100.0, r=1.00, theta_deg=15.0, h_src=0.80, h_mic=1.00, floor_R=0.95,
                 bg_dBA=18.0, windscreen=True, T_rec=(8.0, 15.0), mains_prob=0.15, mic_incidence_deg=0.0,
                 early_refl=0.0, refl_path=0.0, fresh_inlet_ducted=False, flow_bias=-0.012, dp_bias=-0.015),
    "LabC": dict(desc="小型半消声室 + 仪表板模拟件: 截止 160 Hz, 背景约 22 dB(A), 带风罩, 0.6 m/20deg, 早期反射",
                 prob=0.15, f_cut=160.0, r=0.60, theta_deg=20.0, h_src=1.00, h_mic=1.15, floor_R=0.90,
                 bg_dBA=22.0, windscreen=True, T_rec=(5.0, 10.0), mains_prob=0.30, mic_incidence_deg=60.0,
                 early_refl=0.35, refl_path=0.45, fresh_inlet_ducted=False, flow_bias=0.020, dp_bias=0.020),
}


def build_lab(name, spec, f, rng):
    lab = dict(spec)
    lab["name"] = name
    u = np.log2(f / 20.0) / np.log2(1000.0)
    # 1) 截止频率以下的房间模态 / 尖劈吸声不足导致的低频偏差 (实验室固定特征)
    dev = np.zeros_like(f)
    for fi in np.exp(rng.uniform(np.log(18), np.log(spec["f_cut"] * 1.6), 16)):
        Qm = rng.uniform(4, 12)
        dev += rng.uniform(1.0, 4.0) * rng.choice([-1, 1]) / (1 + (Qm * (f / fi - fi / f)) ** 2)
    w = 1 / (1 + (f / (spec["f_cut"] * 1.3)) ** 4)
    rip = 0.3 * np.sin(2 * np.pi * f / rng.uniform(150, 400) + rng.uniform(0, 6.28)) * (1 - w) * np.exp(-f / 4000)
    lab["chamber_dev_dB"] = dev * w + rip
    # 2) 传声器个体频响偏差 (Class 1 容差内), 高频更大
    lab["mic_dev_dB"] = field_from_coef(u, rand_coef(rng, 1.0, 9)) * (0.12 + 0.75 * (f / 20000) ** 1.5)
    # 3) 自由场传声器非 0deg 入射的高频滚降
    th = np.deg2rad(spec["mic_incidence_deg"])
    lab["mic_inc_dB"] = -9.0 * (1 - np.cos(th)) * ((f / 9000) ** 2 / (1 + (f / 9000) ** 2))
    # 4) 风罩高频插入损失
    lab["ws_dB"] = (-0.8 * (f / 12000) ** 2 / (1 + (f / 12000) ** 2)) if spec["windscreen"] else np.zeros_like(f)
    # 5) 采集卡抗混叠滤波 (fs = 51.2 kHz)
    lab["daq_dB"] = db10(1 / (1 + (f / 21500) ** 24))
    # 6) 背景噪声 PSD (Pa²/Hz), 按 dB(A) 标定
    bg = 25 * np.exp(-f / 40) + 12 * np.exp(-f / 300) - 8 * np.log10(f / 1000)
    bg += field_from_coef(u, rand_coef(rng, 1.5, 6))
    Lbg = 10 * np.log10(np.sum(lin(bg + a_weight_db(f))))  # 每 Hz 求和
    lab["bg_psd"] = lin(bg + spec["bg_dBA"] - Lbg) * P_REF**2
    # 7) 传声器+前放自噪声 (约 14.5 dB(A))
    sn = -27 + 6 * np.exp(-f / 200) + 3 * (f / 20000)
    Lsn = 10 * np.log10(np.sum(lin(sn + a_weight_db(f))))
    lab["self_psd"] = lin(sn + 14.5 - Lsn) * P_REF**2
    return lab


# ============================ 结构参数空间 ============================
CONT_PARAMS = [
    # 鼓风机(多翼离心风机, 前向叶片)
    ("D2_mm", 140, 185, "叶轮外径"),
    ("D1_D2", 0.72, 0.86, "内外径比"),
    ("b2_mm", 45, 85, "叶片高度(轴向宽度)"),
    ("beta2_deg", 145, 170, "叶片出口安装角(前向)"),
    ("tongue_gap_ratio", 0.05, 0.16, "蜗舌间隙/D2"),
    ("tongue_radius_ratio", 0.02, 0.08, "蜗舌圆角半径/D2"),
    ("volute_exp_deg", 4.0, 8.0, "蜗壳扩张角"),
    ("bellmouth_ratio", 0.0, 0.15, "进口集流器圆角/D1"),
    ("blade_irreg_u", 0.0, 1.0, "(内部) 叶片不等距程度采样变量"),
    ("Z_u", 0.0, 1.0, "(内部) 叶片数采样变量"),
    ("Q_target_max_m3h", 450, 650, "最高档目标风量(吹面/内循环/全冷)"),
    # 换热器 / 滤芯
    ("evap_thk_mm", 35, 65, "蒸发器厚度"),
    ("evap_area_cm2", 330, 650, "蒸发器迎风面积"),
    ("evap_fin_pitch_mm", 1.0, 1.8, "蒸发器翅片间距"),
    ("evap_fin_thk_mm", 0.08, 0.12, "翅片厚度"),
    ("heater_thk_mm", 25, 45, "暖风芯厚度"),
    ("heater_area_cm2", 180, 380, "暖风芯迎风面积"),
    ("filter_area_cm2", 380, 520, "空调滤芯面积"),
    # 壳体 / 风道 / 出口
    ("case_wall_mm", 1.8, 3.0, "壳体壁厚(PP-T20)"),
    ("case_rib_factor", 1.0, 3.0, "加强筋刚度系数"),
    ("lining_u", 0.0, 1.0, "(内部) 吸声内衬覆盖采样变量"),
    ("duct_len_m", 0.3, 1.2, "风道等效长度"),
    ("vent_area_cm2", 120, 220, "吹面出口总面积"),
    ("foot_area_cm2", 100, 200, "吹脚出口总面积"),
    ("def_area_cm2", 80, 160, "除霜出口总面积"),
    ("grille_vane_thk_mm", 1.0, 2.5, "格栅叶片厚度"),
    ("grille_blockage", 0.15, 0.40, "格栅阻塞比"),
    ("motor_mount_fn_Hz", 25, 90, "电机隔振支承固有频率"),
    ("whistle_suscept", 0.0, 1.0, "(隐) 风门/边棱啸叫敏感度"),
]
PUBLIC_DROP = ["blade_irreg_u", "Z_u", "lining_u", "whistle_suscept"]


@dataclass
class GenConfig:
    n_designs: int = 300
    seed: int = 2026
    df: float = 4.0                 # 频率分辨率 Hz
    f_min: float = 20.0
    f_max: float = 20000.0
    # 方案2: 内部计算频率范围 (覆盖 20 Hz 带下限 17.8 Hz 与 20 kHz 带上限 22.4 kHz),
    # 1/3 倍频程用完整频带计算; 输出窄带谱与 OASPL 仍截取 f_min–f_max
    f_calc_min: float = 14.0
    f_calc_max: float = 22500.0
    p_second_unit: float = 0.35     # 同一设计第二个样件(制造公差)
    p_second_lab: float = 0.12      # 同一样件在另一实验室复测(实验室间再现性)
    p_replicate: float = 0.08       # 同实验室重复安装复测
    p_anomaly: float = 0.015        # 测量异常
    p_label_error: float = 0.003    # 模式标签录入错误
    save_clean: bool = True         # 保存"理想自由场真值谱"
    spectrum_dtype: str = "float16"
    out_dir: str = "hvac_noise_dataset"


class HVACNoiseGenerator:
    def __init__(self, cfg: GenConfig):
        self.cfg = cfg
        self.rng = np.random.default_rng(cfg.seed)
        # 内部频率轴: 与输出频点对齐 (输出频点仍为 f_min, f_min+df, ...), 向两端扩展到 f_calc_min / f_calc_max
        n_lo = int(np.ceil((cfg.f_min - cfg.f_calc_min) / cfg.df - 1e-9))
        n_hi = int(np.ceil((cfg.f_calc_max - cfg.f_max) / cfg.df - 1e-9))
        f_start = cfg.f_min - max(n_lo, 0) * cfg.df
        f_stop = cfg.f_max + max(n_hi, 0) * cfg.df
        self.f = np.arange(f_start, f_stop + cfg.df / 2, cfg.df)
        self.out_mask = (self.f >= cfg.f_min - 1e-6) & (self.f <= cfg.f_max + 1e-6)
        self.f_out = self.f[self.out_mask]
        self.nf = len(self.f)
        self.u = np.log2(self.f / 20.0) / np.log2(1000.0)
        self.Aw = a_weight_db(self.f)
        fc, lo, hi, nom = third_octave_bands()
        self.to_nom = nom
        # 1/3 倍频程: 每个频点代表 [f-df/2, f+df/2], 按与频带的重叠比例分配能量
        # (低频带宽度与 df 同量级时避免整点归属误差; 频带完整落在内部频率轴内)
        self.to_idx, self.to_w = [], []
        for l, h in zip(lo, hi):
            ov = np.clip(np.minimum(self.f + cfg.df / 2, h) - np.maximum(self.f - cfg.df / 2, l), 0, None) / cfg.df
            idx = np.where(ov > 0)[0]
            self.to_idx.append(idx)
            self.to_w.append(ov[idx])
        if self.f[0] - cfg.df / 2 > lo[0] + 1e-6 or self.f[-1] + cfg.df / 2 < hi[-1] - 1e-6:
            print("警告: 内部频率范围未完全覆盖 20 Hz / 20 kHz 1/3 倍频程带, 请调整 f_calc_min / f_calc_max")
        self.labs = {k: build_lab(k, v, self.f, self.rng) for k, v in LAB_SPECS.items()}
        self.lab_names = list(LAB_SPECS.keys())
        self.lab_p = np.array([LAB_SPECS[k]["prob"] for k in self.lab_names])

    # ------------------------------------------------------------------ 设计采样
    def sample_designs(self):
        n = self.cfg.n_designs
        rng = self.rng
        U = qmc.LatinHypercube(d=len(CONT_PARAMS), seed=int(rng.integers(1 << 31))).random(n)
        designs, hidden = [], []
        for i in range(n):
            d = {"design_id": f"D{i:04d}"}
            for j, (name, lo, hi, _) in enumerate(CONT_PARAMS):
                d[name] = lo + (hi - lo) * U[i, j]
            d["blade_count"] = int(round(28 + 20 * d["Z_u"]))
            d["blade_spacing_irreg"] = max(0.0, (d["blade_irreg_u"] - 0.6) / 0.4)   # 60% 等距
            d["lining_coverage"] = max(0.0, (d["lining_u"] - 0.3) / 0.7)           # 30% 无内衬
            d["motor_type"] = "BLDC" if rng.random() < 0.45 else "BRUSHED_DC"
            if d["motor_type"] == "BRUSHED_DC":
                d["commutator_segments"] = int(rng.choice([8, 10, 12]))
                d["bldc_slots"], d["bldc_poles"], d["pwm_freq_Hz"] = 0, 0, 0
            else:
                s, p = [(9, 6), (12, 8), (6, 4), (12, 10)][rng.integers(4)]
                d["commutator_segments"], d["bldc_slots"], d["bldc_poles"] = 0, s, p
                d["pwm_freq_Hz"] = int(rng.choice([16000, 18000, 20000, 25000], p=[.15, .2, .45, .2]))
            d["filter_type"] = str(rng.choice(["none", "particle", "carbon"], p=[.1, .5, .4]))
            d["case_density"] = rng.uniform(1050, 1250)
            d["motor_cover"] = int(rng.random() < 0.5)
            # ---- 隐变量: 未直接出现在结构参数中但真实存在的差异(工艺/细节设计/供应商)
            h = {"design_id": d["design_id"]}
            h["eta_lat"] = rng.normal(0, 0.02)
            h["K_bb_lat"] = rng.normal(0, 1.5)
            h["T_lat"] = rng.normal(0, 2.0)
            h["harm_dec"] = np.array([0, 7, 12, 16, 19, 22]) + rng.normal(0, 2, 6)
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
            h["speed_jit"] = rng.uniform(0.0015, 0.006) if d["motor_type"] == "BRUSHED_DC" else rng.uniform(0.0008, 0.003)
            h["casing_kappa"] = rng.uniform(1.5, 4.0)
            h["inlet_split"] = rng.uniform(0.35, 0.5)
            h["rs_cells"] = int(rng.integers(1, 4))
            h["rs_ratio"] = rng.uniform(0.3, 0.7)
            # 壳体板件模态
            Dp = 3.0e9 * (d["case_wall_mm"] / 1000) ** 3 / (12 * (1 - 0.35**2)) * d["case_rib_factor"]
            mh = d["case_density"] * d["case_wall_mm"] / 1000
            modes = []
            for _ in range(3):
                a, b = rng.uniform(0.10, 0.30), rng.uniform(0.08, 0.25)
                for m_ in (1, 2, 3):
                    for n_ in (1, 2, 3):
                        fmn = np.pi / 2 * (m_**2 / a**2 + n_**2 / b**2) * np.sqrt(Dp / mh)
                        if 60 < fmn < 3000:
                            modes.append((fmn, rng.uniform(0.02, 0.06), rng.lognormal(0, 0.5) / (m_ * n_)))
            h["panel_modes"] = modes
            h["panel_lat"] = rng.normal(0, 2)
            # 啸叫(每个模式一组)
            h["whistle"] = {m: dict(thr=rng.uniform(0.45, 1.05), V_on=rng.uniform(5, 11), f0=rng.uniform(1500, 7000),
                                    dV=rng.uniform(2, 4), lat=rng.normal(0, 3)) for m in MODES}
            # 模型形式误差(平滑随机场)
            h["disc_d"] = rand_coef(rng, 1.2)
            h["disc_dm"] = {m: rand_coef(rng, 0.5) for m in MODES}
            h["disc_x"] = rand_coef(rng, 1.0)
            h["disc_N"] = rand_coef(rng, 0.8)
            designs.append(d)
            hidden.append(h)
        return designs, hidden

    # ------------------------------------------------------------------ 气动模型
    @staticmethod
    def fan_coeffs(d, unit):
        D2, b2 = d["D2_mm"] / 1000, d["b2_mm"] / 1000
        s = unit["tongue_gap_ratio_act"]
        psi0 = (0.95 + 0.25 * (d["beta2_deg"] - 145) / 25 - 0.9 * (s - 0.10) - 0.4 * (d["D1_D2"] - 0.79)
                + 0.8 * d["bellmouth_ratio"] - 0.02 * abs(d["volute_exp_deg"] - 6))
        phim = (0.21 * (0.4 / (b2 / D2)) ** 0.35 * (d["D1_D2"] / 0.79) ** 2 * (1 + 1.5 * d["bellmouth_ratio"])
                * (1 + 0.03 * (d["volute_exp_deg"] - 6)))
        eta_max = (0.56 - 4.0 * (s - 0.09) ** 2 - 0.003 * abs(d["beta2_deg"] - 158) + 0.25 * d["bellmouth_ratio"]
                   - 3 * (d["D1_D2"] - 0.80) ** 2 - 0.008 * abs(d["volute_exp_deg"] - 6) + unit["eta_lat"])
        return psi0, phim, float(np.clip(eta_max, 0.30, 0.65))

    @staticmethod
    def psi_fun(x, psi0):
        return psi0 * (1 + 0.3 * x - 1.3 * x**2) - 0.07 * psi0 * np.exp(-((x - 0.3) / 0.08) ** 2)

    @staticmethod
    def outlet_groups(d, mode):
        Av, Af, Ad = d["vent_area_cm2"] * 1e-4, d["foot_area_cm2"] * 1e-4, d["def_area_cm2"] * 1e-4
        L, blk = d["duct_len_m"], d["grille_blockage"]
        zv = (1.0 + 0.6 * L) / (1 - blk) ** 2
        zf = 1.8 + 0.5 * L
        zd = (2.2 + 0.6 * L) / (1 - 0.5 * blk) ** 2
        zs = 2.8 / (1 - blk) ** 2
        return {"VENT": [("vent", Av, zv)],
                "BILEVEL": [("vent", 0.8 * Av, zv * 1.15), ("foot", 0.75 * Af, zf * 1.1)],
                "FOOT": [("foot", Af, zf), ("def", 0.2 * Ad, zd * 1.5)],
                "DEF": [("def", Ad, zd), ("side", 0.22 * Av, zs)],
                "FOOT_DEF": [("foot", 0.8 * Af, zf * 1.1), ("def", 0.8 * Ad, zd * 1.1)]}[mode]

    def system_coeffs(self, d, unit, cond, rho):
        """系统阻力 ΔP = a·Q + b·Q²  (Q: m³/s), 并返回各部件系数"""
        A_in = 1.6 * np.pi * (d["D1_D2"] * d["D2_mm"] / 1000) ** 2 / 4
        if cond["intake"] == "REC":
            zin = 1.0
        else:
            zin = 2.6
        comp = {}
        comp["inlet"] = (0.0, zin * rho / 2 / A_in**2)
        Afil = d["filter_area_cm2"] * 1e-4
        kf = {"none": 0.0, "particle": 1.0, "carbon": 1.55}[d["filter_type"]] * unit["filter_load"]
        comp["filter"] = (kf * 12 / Afil, kf * 6 / Afil**2)
        Ae = d["evap_area_cm2"] * 1e-4
        ke = (d["evap_thk_mm"] / 40) * (1.4 / d["evap_fin_pitch_mm"]) ** 1.3 * unit["core_factor"]
        comp["evap"] = (ke * 14 / Ae, ke * 9 / Ae**2)
        bl = cond["blend"]
        Ah = d["heater_area_cm2"] * 1e-4
        kh = d["heater_thk_mm"] / 35
        Abp = 0.7 * Ae
        comp["heater_blend"] = (bl * kh * 10 * bl / Ah,
                                bl * kh * 8 * bl**2 / Ah**2 + (1 - bl) * 1.2 * rho / 2 * (1 - bl) ** 2 / Abp**2)
        comp["case"] = (0.0, 1.5 * rho / 2 / (0.6 * Ae) ** 2)
        groups = self.outlet_groups(d, cond["mode"])
        Rs = np.array([z * rho / 2 / A**2 for _, A, z in groups])
        Req = 1.0 / np.sum(Rs ** -0.5) ** 2
        comp["outlet"] = (0.0, Req * unit["door_leak_factor"])
        split = (Rs ** -0.5) / np.sum(Rs ** -0.5)
        a = sum(v[0] for v in comp.values())
        b = sum(v[1] for v in comp.values())
        return a, b, comp, groups, split

    def fan_operating_point(self, d, unit, N_rpm, a, b, rho):
        D2, b2 = d["D2_mm"] / 1000, d["b2_mm"] / 1000
        psi0, phim, eta_max = self.fan_coeffs(d, unit)
        U2 = np.pi * D2 * N_rpm / 60
        q = 0.5 * rho * U2**2
        K = phim * np.pi * D2 * b2 * U2
        A2 = b * K**2 + psi0 * q * 1.3
        A1 = a * K - psi0 * q * 0.3
        x = (-A1 + np.sqrt(A1**2 + 4 * A2 * psi0 * q)) / (2 * A2)
        for _ in range(4):  # Newton 细化(含失速凹陷)
            g = self.psi_fun(x, psi0) * q - (a * K * x + b * K**2 * x**2)
            h = 1e-5
            dg = ((self.psi_fun(x + h, psi0) - self.psi_fun(x - h, psi0)) / (2 * h)) * q - (a * K + 2 * b * K**2 * x)
            x = float(np.clip(x - g / dg, 0.02, 0.999))
        Q = x * K
        dP = self.psi_fun(x, psi0) * q
        eta = max(eta_max * (1 - ((x - 0.5) / 0.55) ** 2), 0.06)
        return dict(x=x, Q=Q, dP=dP, eta=eta, U2=U2, phi=x * phim, psi=self.psi_fun(x, psi0), psi0=psi0,
                    phim=phim, eta_max=eta_max)

    def load_torque(self, d, unit, N_rpm, a, b, rho, T_fric):
        op = self.fan_operating_point(d, unit, N_rpm, a, b, rho)
        w = N_rpm * 2 * np.pi / 60
        P = op["Q"] * op["dP"] / op["eta"]
        T = P / w + T_fric + 2e-8 * w**2  # 轴承摩擦 + 风阻
        return T, op

    def solve_motor(self, d, unit, cond, a, b, rho):
        T_fric = unit["T_fric"]
        if d["motor_type"] == "BRUSHED_DC":
            Ke = unit["Ke"]
            V = cond["V_motor"]
            R = unit["R"] * (1 + 0.0039 * cond["dT_winding"])
            Vb = unit["V_brush"]

            def g(N):
                T, _ = self.load_torque(d, unit, N, a, b, rho, T_fric)
                return Ke * N * 2 * np.pi / 60 + R * T / Ke + Vb - V

            if g(150) > 0:
                return None
            N = brentq(g, 150, 9000, xtol=0.05)
            T, op = self.load_torque(d, unit, N, a, b, rho, T_fric)
            I = T / Ke
            return dict(N=N, I=I, P_el=V * I, T=T, V=V, **op)
        else:
            Nset = cond["rpm_set"]
            N = Nset * (1 + self.rng.normal(0, 0.002))
            T, op = self.load_torque(d, unit, N, a, b, rho, T_fric)
            if T > unit["T_max"]:
                N = brentq(lambda n: self.load_torque(d, unit, n, a, b, rho, T_fric)[0] - unit["T_max"], 150, N)
                T, op = self.load_torque(d, unit, N, a, b, rho, T_fric)
            Pm = T * N * 2 * np.pi / 60
            P_el = Pm / unit["eta_motor"]
            return dict(N=N, I=P_el / cond["V_supply"], P_el=P_el, T=T, V=cond["V_supply"], **op)

    # ------------------------------------------------------------------ 样件(制造公差)
    def make_unit(self, d, h, uid):
        rng = self.rng
        D2 = d["D2_mm"]
        u = {"unit_id": uid}
        u["tongue_gap_ratio_act"] = d["tongue_gap_ratio"] + rng.normal(0, 0.15) / D2  # ±0.15 mm
        u["imbalance_gmm"] = float(rng.lognormal(np.log(0.4), 0.5))
        u["eta_lat"] = h["eta_lat"] + rng.normal(0, 0.008)
        u["filter_load"] = rng.uniform(1.0, 1.25)
        u["core_factor"] = rng.normal(1.0, 0.04)
        u["door_leak_factor"] = rng.normal(1.0, 0.03)
        u["R"] = h["motor_R"] * rng.normal(1, 0.05)
        u["V_brush"] = h["V_brush"]
        u["T_fric"] = h["T_fric"] * rng.lognormal(0, 0.2)
        u["bb_off"] = rng.normal(0, 0.5)
        u["tone_off"] = rng.normal(0, 1.0)
        u["order_haze"] = rng.normal(0, 3, 8)
        u["leak_whistle"] = rng.random() < 0.05
        u["leak_f"] = rng.uniform(2500, 9000)
        u["disc_u"] = rand_coef(rng, 0.4)
        u["brush_q"] = rng.normal(0, 1.5)
        return u

    def calibrate_motor(self, d, h, unit, rho=1.19):
        """按 '13 V / 吹面 / 内循环 / 全冷' 达到 rpm_top 反求有刷电机 Ke; BLDC 定转矩上限."""
        cond = dict(mode="VENT", intake="REC", blend=0.0)
        a, b, *_ = self.system_coeffs(d, unit, cond, rho)
        if "rpm_top" not in d:
            Qt = d["Q_target_max_m3h"] / 3600
            gq = lambda n: self.fan_operating_point(d, unit, n, a, b, rho)["Q"] - Qt
            d["rpm_top"] = float(np.clip(brentq(gq, 500, 20000), 2600, 5200)) if gq(500) < 0 < gq(20000) else 4200.0
        T_top, _ = self.load_torque(d, unit, d["rpm_top"], a, b, rho, unit["T_fric"])
        w = d["rpm_top"] * 2 * np.pi / 60
        if d["motor_type"] == "BRUSHED_DC":
            Veff = 13.0 - unit["V_brush"]
            disc = max(Veff**2 - 4 * w * unit["R"] * T_top, 0.05 * Veff**2)
            Ke_nom = (Veff + np.sqrt(disc)) / (2 * w)
            unit["Ke"] = Ke_nom * self.rng.normal(1, 0.03)
            unit["T_max"] = np.inf
            unit["eta_motor"] = np.nan
        else:
            unit["Ke"] = np.nan
            unit["T_max"] = T_top * self.rng.uniform(1.15, 1.4)
            unit["eta_motor"] = h["eta_motor_bldc"]
        return unit

    # ------------------------------------------------------------------ 工况
    def conditions_for_unit(self, d):
        rng = self.rng
        conds = []
        modes = ["VENT"] + [m for m in MODES[1:] if rng.random() < 0.7]
        nlev = int(rng.integers(4, 9))
        if d["motor_type"] == "BRUSHED_DC":
            levels = np.linspace(rng.uniform(3.5, 5.0), 13.0, nlev) + rng.normal(0, 0.1, nlev)
            levels[-1] = 13.0
        else:
            levels = np.linspace(rng.uniform(900, 1300), d["rpm_top"], nlev)
        for m in modes:
            intakes = ["REC", "FRE"] if (m == "VENT" or rng.random() < 0.4) else [str(rng.choice(["REC", "FRE"]))]
            for it in intakes:
                blends = [0.0]
                if rng.random() < 0.30:
                    blends.append(1.0)
                if rng.random() < 0.15:
                    blends.append(0.5)
                for bl in blends:
                    for li, lv in enumerate(levels):
                        c = dict(mode=m, intake=it, blend=bl, blower_level=li + 1)
                        if d["motor_type"] == "BRUSHED_DC":
                            c["V_set"] = float(lv)
                        else:
                            c["rpm_set"] = float(lv)
                        conds.append(c)
        return conds

    # ------------------------------------------------------------------ 声辐射
    def radiate(self, k, r, theta, lab, geo, a_piston=None, src_ext=0.06, floor=True):
        ff = 1.0 / (4 * np.pi * r**2)
        if a_piston is not None:
            ka = k * a_piston
            Qon = np.minimum(1 + 0.8 * ka**2, 25)
            v = ka * np.sin(theta)
            with np.errstate(divide="ignore", invalid="ignore"):
                pat = np.where(v < 1e-6, 1.0, (2 * jv(1, v) / np.maximum(v, 1e-6)) ** 2)
            Qd = Qon * np.maximum(pat, 0.03)
        else:
            Qd = 1.0
        if not floor:
            return ff * Qd
        hs, hm, R = geo["h_src"], geo["h_mic"], lab["floor_R"]
        dh = hm - hs
        dhor = np.sqrt(max(r**2 - dh**2, 1e-4))
        r2 = np.sqrt(dhor**2 + (hm + hs) ** 2)
        gam = np.exp(-0.5 * (k * src_ext) ** 2)
        G = 1 + (r / r2) ** 2 * R**2 + 2 * (r / r2) * R * gam * np.cos(k * (r2 - r))
        if lab["early_refl"] > 0:
            rr = lab["early_refl"]
            G = G * (1 + rr**2 + 2 * rr * np.exp(-0.5 * (k * src_ext * 1.5) ** 2) * np.cos(k * geo["refl_path"]))
        return ff * Qd * G

    # ------------------------------------------------------------------ 单次测量合成
    def synth_run(self, d, h, unit, cond, op, env, lab, geo):
        f, df, u, nf = self.f, self.cfg.df, self.u, self.nf
        rng = self.rng
        rho, c = env["rho"], env["c"]
        k = 2 * np.pi * f / c
        N = op["N"]
        fs = N / 60.0
        Z = d["blade_count"]
        BPF = Z * fs
        x = op["x"]
        Q, dP = op["Q"], op["dP"]
        s_act = unit["tongue_gap_ratio_act"]
        Ae = d["evap_area_cm2"] * 1e-4
        Ve = Q / Ae
        groups, split = op["groups"], op["split"]
        jit = h["speed_jit"]
        rhoc = rho * c

        Pbb = {"out": np.zeros(nf), "in": np.zeros(nf), "case": np.zeros(nf), "direct": np.zeros(nf)}
        Pto = {key: np.zeros(nf) for key in Pbb}

        # ====== 1. 风机宽带 (比声功率法: Lw = K + 10lgQ + 20lgΔP + 修正)
        x_bep = 0.5
        C_off = 8.0 * (x / x_bep - 1) ** 2 * (1.3 if x < x_bep else 1.0)
        C_des = (1.5 * np.log10(0.10 / s_act) + 0.08 * (d["beta2_deg"] - 157) - 20 * d["bellmouth_ratio"]
                 - 3 * np.log2(Z / 38) + (1.0 if cond["intake"] == "FRE" else 0.0))
        Lw_fan = 35.0 + db10(Q) + db10(dP**2) + C_off + C_des + h["K_bb_lat"] + unit["bb_off"] + rng.normal(0, 0.2)
        W_fan = lin(Lw_fan) * W_REF
        fp = h["fp_ratio"] * BPF
        Wf = to_bins(W_fan, shape_bb(f, fp, 0.6, h["n_slope"]), df)
        # BPF 附近 haystack (湍流-蜗舌干涉引起的谱展宽)
        L_hay = Lw_fan - 9 - 10 * np.log10(s_act / 0.10)
        Wf += to_bins(lin(L_hay) * W_REF, shape_hump(f, BPF, 0.05), df)
        Wf += to_bins(lin(L_hay - 6) * W_REF, shape_hump(f, 2 * BPF, 0.04), df)
        # 旋转失速 (小流量)
        if x < 0.38:
            L_rs = Lw_fan - 8 + 40 * (0.38 - x)
            Wf += to_bins(lin(L_rs) * W_REF, shape_hump(f, h["rs_ratio"] * fs * h["rs_cells"], 0.12), df)
        # ====== 2. BPF 及谐波 (蜗舌间隙, 圆角, 叶尖速度; 叶片不等距 -> 边带)
        T_rel = (-13 + 20 * np.log10(0.10 / s_act) + 6 * np.log10(0.04 / d["tongue_radius_ratio"])
                 + 10 * np.log10(op["U2"] / 30) + h["T_lat"] + unit["tone_off"] + rng.normal(0, 0.3)
                 - 2.0 * d["blade_spacing_irreg"])
        Wt = np.zeros(nf)
        irr = d["blade_spacing_irreg"]
        for hh in range(1, 7):
            fh = hh * BPF
            if fh > f[-1] + 50:
                break
            Pw = lin(Lw_fan + T_rel - h["harm_dec"][hh - 1]) * W_REF
            if irr > 0.01:
                beta = 1.6 * irr * hh
                ms = np.arange(-8, 9)
                wts = jv(ms, beta) ** 2
                wts /= wts.sum()
                for m_, wt in zip(ms, wts):
                    if wt > 1e-4:
                        add_tone(Wt, f[0], df, fh + m_ * fs, Pw * wt, (fh + m_ * fs) * jit + 0.3)
            else:
                add_tone(Wt, f[0], df, fh, Pw, fh * jit + 0.3)
        # 转子阶次(叶片制造不一致)
        for kk in range(1, 9):
            add_tone(Wt, f[0], df, kk * fs, lin(Lw_fan - 34 - 1.5 * kk + unit["order_haze"][kk - 1]) * W_REF, kk * fs * jit + 0.2)
        # 风机噪声分配: 进口侧 / 出口侧 / 壳体透射
        sp = h["inlet_split"]
        # 出口路径: 芯体插入损失 + 内衬 + 开口辐射效率 + 驻波
        IL_core = (d["evap_thk_mm"] / 40) * (0.3 + 3.0 * (f / 5000) ** 0.8 / (1 + f / 12000))
        if cond["blend"] > 0:
            IL_core += cond["blend"] * (d["heater_thk_mm"] / 35) * (0.2 + 1.5 * (f / 5000) ** 0.8 / (1 + f / 12000))
        L = d["duct_len_m"]
        IL_lin = d["lining_coverage"] * L * 7.0 * ((f / 2000) ** 1.5 / (1 + (f / 2000) ** 1.5)) / (1 + (f / 8000) ** 2) ** 0.3
        out_tf = np.zeros(nf)
        for (gname, A_g, _), sfr in zip(groups, split):
            nv = {"vent": 4, "foot": 2, "def": 3, "side": 2}[gname]
            a_p = np.sqrt(A_g / nv / np.pi)
            ka = k * a_p
            tau = ka**2 / (0.03 + ka**2)
            r_g, th_g = geo["paths"][gname]
            out_tf += sfr * tau * self.radiate(k, r_g, th_g, lab, geo, a_p, h["src_ext"])
        mrip = 0.7 * np.exp(-d["lining_coverage"] * f / 1500) * np.exp(-f / 3000)
        ripple = 1 + mrip * np.cos(4 * np.pi * f * L / c + h["src_ext"] * 50)
        out_gain = (1 - sp) * lin(-(IL_core + IL_lin)) * ripple
        # 进口路径
        IL_fil = {"none": 0.0, "particle": 0.5, "carbon": 1.5}[d["filter_type"]] * (0.3 + (f / 4000) ** 0.7)
        a_in = np.sqrt(1.6 * np.pi * (d["D1_D2"] * d["D2_mm"] / 1000) ** 2 / 4 / np.pi)
        ka_in = k * a_in
        tau_in = ka_in**2 / (0.03 + ka_in**2)
        in_att = lin(-IL_fil) * tau_in
        if cond["intake"] == "FRE":
            in_att = in_att * lin(-(8.0 if lab["fresh_inlet_ducted"] else 3.0))
        r_in, th_in = geo["paths"]["inlet"]
        in_tf = sp * in_att * self.radiate(k, r_in, th_in, lab, geo, a_in, h["src_ext"])
        # 壳体透射 (质量定律) + 板件模态放大
        mpp = d["case_density"] * d["case_wall_mm"] / 1000
        TL = np.maximum(20 * np.log10(mpp * f) - 47, 3.0)
        modal = np.zeros(nf)
        for fmn, eta_m, wt in h["panel_modes"]:
            modal += wt / (1 + ((f / fmn - fmn / f) / eta_m) ** 2)
        r_c, th_c = geo["paths"]["case"]
        case_tf = h["casing_kappa"] * lin(-TL) * (1 + 3 * modal) * self.radiate(k, r_c, th_c, lab, geo, None, h["src_ext"])
        fan_tf = out_gain * out_tf + in_tf + case_tf
        P_fan_bb = Wf * rhoc * fan_tf
        P_fan_to = Wt * rhoc * fan_tf

        # ====== 3. 电机 (直接辐射, 部分被壳体遮挡)
        Wm_bb, Wm_to = np.zeros(nf), np.zeros(nf)
        I = max(op["I"], 0.3)
        cov = -6.0 if d["motor_cover"] else 0.0
        if d["motor_type"] == "BRUSHED_DC":
            segs = d["commutator_segments"]
            Lc = 42 + 30 * np.log10(N / 3000) + 10 * np.log10(I / 12) + h["comm_lat"] + cov
            for hh, dec in ((1, 0), (2, 6), (3, 11)):
                add_tone(Wm_to, f[0], df, hh * segs * fs, lin(Lc - dec) * W_REF, hh * segs * fs * jit * 1.5 + 0.5)
            Lb = 53 + 25 * np.log10(N / 3000) + 5 * np.log10(I / 12) + h["brush_lat"] + unit["brush_q"] + cov
            Wm_bb += to_bins(lin(Lb) * W_REF, shape_hump(f, h["brush_fc"], 0.22), df)
        else:
            pp = d["bldc_poles"] / 2
            fe = pp * fs
            Lem = 38 + 30 * np.log10(N / 3000) + 10 * np.log10(I / 12) + h["em_lat"] + cov
            add_tone(Wm_to, f[0], df, 2 * fe, lin(Lem - 4) * W_REF, 2 * fe * jit + 0.3)
            add_tone(Wm_to, f[0], df, 6 * fe, lin(Lem) * W_REF, 6 * fe * jit + 0.3)
            lcm = np.lcm(d["bldc_slots"], d["bldc_poles"])
            add_tone(Wm_to, f[0], df, lcm * fs, lin(Lem - 6) * W_REF, lcm * fs * jit + 0.3)
            fpwm = d["pwm_freq_Hz"]
            Lp = 36 + 20 * np.log10(I / 12) + h["pwm_lat"]
            for off, dec in ((0, 0), (2 * fe, 6), (-2 * fe, 6), (fpwm, 10)):
                add_tone(Wm_to, f[0], df, fpwm + off, lin(Lp - dec) * W_REF, 15.0)
        Lbear = 42 + 30 * np.log10(N / 3000) + cov
        Wm_bb += to_bins(lin(Lbear) * W_REF, shape_hump(f, 2000, 0.3), df)
        motor_tf = self.radiate(k, r_c, th_c, lab, geo, None, h["src_ext"])

        # ====== 4. 结构传递: 不平衡 1x/2x + 板件辐射
        r_ = f / d["motor_mount_fn_Hz"]
        zeta = 0.08
        Tm = np.sqrt((1 + (2 * zeta * r_) ** 2) / ((1 - r_**2) ** 2 + (2 * zeta * r_) ** 2))
        sig_rad = 1 / (1 + (400 / f) ** 2)
        Ws_to, Ws_bb = np.zeros(nf), np.zeros(nf)
        w = 2 * np.pi * fs
        Fimb = unit["imbalance_gmm"] * 1e-6 * w**2
        for hh, dec in ((1, 0), (2, 10)):
            fi = hh * fs
            Tmi = np.interp(fi, f, Tm, left=Tm[0])
            sri = 1 / (1 + (400 / fi) ** 2)
            Lw1 = 62 + 20 * np.log10(Fimb / 0.05) + 20 * np.log10(Tmi) + 10 * np.log10(sri) - dec
            add_tone(Ws_to, f[0], df, fi, lin(Lw1) * W_REF, fi * jit + 0.2)
        Lp_ = 44 + 40 * np.log10(N / 3000) + h["panel_lat"]
        Ws_bb += to_bins(lin(Lp_) * W_REF, (0.2 + modal) * sig_rad * Tm**2 / f**0.5, df)

        # ====== 5. 流动噪声: 芯体, 风道湍流, 格栅偶极子, 啸叫
        Wflow_out = np.zeros(nf)
        tfin = d["evap_fin_thk_mm"] / 1000
        pitch = d["evap_fin_pitch_mm"] / 1000
        Vg = Ve * pitch / (pitch - tfin)
        Lev = 33 + 60 * np.log10(max(Ve, 0.05) / 2.5) + 10 * np.log10(Ae / 0.05)
        Wflow_out += to_bins(lin(Lev) * W_REF, shape_hump(f, 0.2 * Vg / tfin, 0.25), df)
        if cond["blend"] > 0:
            Vh = cond["blend"] * Q / (d["heater_area_cm2"] * 1e-4)
            Lhc = 28 + 60 * np.log10(max(Vh, 0.05) / 2.5)
            Wflow_out += to_bins(lin(Lhc) * W_REF, shape_hump(f, 0.2 * Vh / 1e-4, 0.3), df)
        Vc = Q / (0.6 * Ae)
        madd = {"VENT": 0, "BILEVEL": 1, "FOOT": 2, "DEF": 3, "FOOT_DEF": 2.5}[cond["mode"]]
        Ld = 40 + 55 * np.log10(max(Vc, 0.05) / 3) + madd
        Wflow_out += to_bins(lin(Ld) * W_REF, shape_bb(f, 450, 0.8, 2.0), df)
        Wflow_out = Wflow_out * lin(-0.5 * IL_lin)
        P_flow = Wflow_out * rhoc * out_tf * ripple
        # 格栅 / 出口 (直接在出口辐射)
        P_gr = np.zeros(nf)
        V_main = 0.0
        for (gname, A_g, _), sfr in zip(groups, split):
            V_out = Q * sfr / A_g
            V_main = max(V_main, V_out)
            if gname in ("def", "side"):
                Vv, tv = V_out / (1 - 0.5 * d["grille_blockage"]), d["grille_vane_thk_mm"] * 1.5e-3
            else:
                Vv, tv = V_out / (1 - d["grille_blockage"]), d["grille_vane_thk_mm"] * 1e-3
            Lg = 44 + 60 * np.log10(max(Vv, 0.05) / 10) + 10 * np.log10(A_g / 0.01)
            nv = {"vent": 4, "foot": 2, "def": 3, "side": 2}[gname]
            a_p = np.sqrt(A_g / nv / np.pi)
            r_g, th_g = geo["paths"][gname]
            P_gr += to_bins(lin(Lg) * W_REF, shape_bb(f, 0.2 * Vv / tv, 1.5, 3.5), df) * rhoc * \
                self.radiate(k, r_g, th_g, lab, geo, a_p, h["src_ext"])
        # 风门/边棱啸叫 (阈值 + 分级跳频 + 间歇)
        P_wh = np.zeros(nf)
        wh = h["whistle"][cond["mode"]]
        whistle_on = False
        if d["whistle_suscept"] > wh["thr"] and V_main > wh["V_on"]:
            stage = min(1 + int((V_main - wh["V_on"]) // wh["dV"]), 3)
            fw = wh["f0"] * (V_main / wh["V_on"]) * (1 + 0.45 * (stage - 1)) / (1 + 0.3 * (stage - 1))
            duty = rng.uniform(0.3, 1.0) if rng.random() < 0.4 else 1.0
            Lw_w = 34 + 12 * np.tanh((V_main - wh["V_on"]) / 1.5) + wh["lat"] + 10 * np.log10(duty)
            tmp = np.zeros(nf)
            add_tone(tmp, f[0], df, fw, lin(Lw_w) * W_REF, fw * 0.006 + 2)
            r_g, th_g = geo["paths"][groups[0][0]]
            P_wh += tmp * rhoc * self.radiate(k, r_g, th_g, lab, geo, None, h["src_ext"])
            whistle_on = True
        if unit["leak_whistle"] and Q > 0.09:
            tmp = np.zeros(nf)
            add_tone(tmp, f[0], df, unit["leak_f"] * (1 + 0.5 * (Q - 0.09)), lin(30 + 40 * (Q - 0.09) * 10) * W_REF, 20)
            P_wh += tmp * rhoc * motor_tf

        comps = {"fan_broadband": P_fan_bb, "fan_tonal": P_fan_to, "motor": (Wm_bb + Wm_to) * rhoc * motor_tf,
                 "structure_borne": (Ws_bb + Ws_to) * rhoc * motor_tf, "core_duct_flow": P_flow, "grille": P_gr,
                 "whistle": P_wh}
        comp_dBA = {f"LpA_src_{kk}": float(db10(np.sum((vv * lin(self.Aw))[self.out_mask]) / P_REF**2)) for kk, vv in comps.items()}
        P_bb_src = P_fan_bb + Wm_bb * rhoc * motor_tf + Ws_bb * rhoc * motor_tf + P_flow + P_gr
        P_to_src = P_fan_to + Wm_to * rhoc * motor_tf + Ws_to * rhoc * motor_tf + P_wh

        # ====== 6. 模型形式误差 (未建模物理: 结构细节, 局部流动, 装配)
        disc = (field_from_coef(u, h["disc_d"]) + field_from_coef(u, h["disc_dm"][cond["mode"]])
                + field_from_coef(u, unit["disc_u"]) + (x - 0.5) * 2 * field_from_coef(u, h["disc_x"])
                + (N / 3000 - 1) * field_from_coef(u, h["disc_N"]))
        gdisc = lin(disc)
        P_bb_src *= gdisc
        P_to_src *= gdisc

        # "理想真值": 自由场(无地面反射/房间/测量链), 用同一源 -> 便于研究测量链影响
        clean = None
        if self.cfg.save_clean:
            ffix = lambda tf_floor, tf_free: None
            # 近似: 去除地面反射与早期反射的平均增益 -> 用同几何的自由场传递重算主要项比例
            G_floor = self.radiate(k, geo["r"], geo["theta"], lab, geo, None, h["src_ext"]) / \
                self.radiate(k, geo["r"], geo["theta"], lab, geo, None, h["src_ext"], floor=False)
            clean = (P_bb_src + P_to_src) / G_floor

        # ====== 7. 测量链
        meas_tf = lin(lab["chamber_dev_dB"] + lab["mic_dev_dB"] + lab["mic_inc_dB"] + lab["ws_dB"] + lab["daq_dB"]
                      + geo["cal_off"] + field_from_coef(u, geo["run_coef"]))
        P_bb = P_bb_src * meas_tf
        P_to = P_to_src * meas_tf
        # 射流对传声器的风噪 (伪声压, 非声学)
        r_v, th_v = geo["paths"][groups[0][0]]
        d_out = 2 * np.sqrt(groups[0][1] / {"vent": 4, "foot": 2, "def": 3, "side": 2}[groups[0][0]] / np.pi)
        U_mic = V_main * min(1.0, 6 * d_out / r_v) * np.exp(-((np.tan(th_v) / 0.11) ** 2) * 0.69) + 0.05
        Lwind = 24 + 60 * np.log10(U_mic / 1.0) - (18 if lab["windscreen"] else 0)  # dB/Hz @ 低频
        fcw = max(U_mic / 0.013 * 0.15, 5)
        P_wind = lin(Lwind) * P_REF**2 / (1 + (f / fcw) ** 2) ** 1.2 * df
        # 背景噪声 (逐次波动 + 偶发低频)
        bg_var = lin(rng.normal(0, 1.5) + (rng.uniform(3, 10) if rng.random() < 0.05 else 0) / (1 + (f / 150) ** 2))
        P_bgr = (lab["bg_psd"] * bg_var + lab["self_psd"]) * df
        P_mains = np.zeros(nf)
        if geo["mains"]:
            for hh in range(1, 8):
                add_tone(P_mains, f[0], df, 50.0 * hh * (1 + rng.normal(0, 2e-4)),
                         lin(geo["mains_level"] - 5 * (hh - 1) + rng.normal(0, 2)) * P_REF**2, 0.05)
        P_noise_bb = P_bb + P_wind + P_bgr
        # Welch 平均: 宽带分量服从 χ²(ν)/ν (ν≈1.9·K, Hann 50% 重叠)
        ratio_bb = P_noise_bb / (P_noise_bb + P_to + P_mains + 1e-40)
        X = rng.chisquare(geo["dof"], nf) / geo["dof"]
        P_meas = (P_noise_bb + P_to + P_mains) * (1 + (X - 1) * ratio_bb)
        # ====== 8. 异常
        anomaly = "none"
        if rng.random() < self.cfg.p_anomaly:
            anomaly = str(rng.choice(["calib_error", "transient_event", "mic_cable", "bg_building_hvac", "wind_on_mic"]))
            if anomaly == "calib_error":
                P_meas *= lin(rng.choice([-1, 1]) * rng.uniform(1, 3))
            elif anomaly == "transient_event":
                P_meas += to_bins(lin(rng.uniform(45, 60)) * P_REF**2, shape_hump(f, rng.uniform(300, 3000), 0.3), df)
            elif anomaly == "mic_cable":
                P_meas += lin(rng.uniform(5, 20)) * P_REF**2 * df / (1 + (f / 200) ** 2) + lin(rng.uniform(-20, -10)) * P_REF**2 * df
            elif anomaly == "bg_building_hvac":
                P_meas += lin(rng.uniform(25, 40)) * P_REF**2 * df / (1 + (f / 120) ** 4)
            elif anomaly == "wind_on_mic":
                P_meas += P_wind * lin(rng.uniform(15, 30))
        return dict(P_meas=P_meas, clean=clean, BPF=BPF, whistle_on=whistle_on, U_mic=U_mic, V_main=V_main,
                    anomaly=anomaly, comp_dBA=comp_dBA)

    # ------------------------------------------------------------------ 指标
    def metrics(self, P):
        m = self.out_mask                       # OASPL 只统计 f_min–f_max (20–20000 Hz)
        oa = db10(P[m].sum() / P_REF**2)
        oaA = db10(np.sum(P[m] * lin(self.Aw[m])) / P_REF**2)
        to = np.array([db10(np.sum(P[i] * w) / P_REF**2) if len(i) else np.nan
                       for i, w in zip(self.to_idx, self.to_w)])   # 1/3 oct 用完整带宽
        return oa, oaA, to

    # ------------------------------------------------------------------ 主流程
    def generate(self, verbose=True):
        cfg, rng = self.cfg, self.rng
        os.makedirs(cfg.out_dir, exist_ok=True)
        designs, hidden = self.sample_designs()
        rows, truth, spec_meas, spec_clean = [], [], [], []
        run_id = 0
        t0 = time.time()
        sess = 0
        for di, (d, h) in enumerate(zip(designs, hidden)):
            n_units = 2 if rng.random() < cfg.p_second_unit else 1
            for ui in range(n_units):
                unit = self.make_unit(d, h, f"{d['design_id']}_U{ui+1}")
                unit = self.calibrate_motor(d, h, unit)
                conds = self.conditions_for_unit(d)
                lab1 = str(rng.choice(self.lab_names, p=self.lab_p))
                plan = [(lab1, conds)]
                if rng.random() < cfg.p_second_lab:
                    other = [l for l in self.lab_names if l != lab1]
                    lab2 = str(rng.choice(other))
                    sub = [c for c in conds if c["mode"] == "VENT" and c["blend"] == 0.0]
                    plan.append((lab2, sub))
                for lab_name, clist in plan:
                    sess += 1
                    lab = self.labs[lab_name]
                    T_amb = rng.normal(23, 1.5)
                    p_atm = rng.normal(101.3, 0.6)
                    cal_off = rng.normal(0, 0.15)
                    for c0 in clist:
                        n_rep = 2 if rng.random() < cfg.p_replicate else 1
                        for rep in range(n_rep):
                            c = dict(c0)
                            Tn = T_amb + rng.normal(0, 0.3)
                            env = dict(T=Tn, p=p_atm * 1000, rho=p_atm * 1000 / (287.05 * (Tn + 273.15)),
                                       c=331.3 * np.sqrt(1 + Tn / 273.15), RH=float(np.clip(rng.normal(45, 10), 20, 80)))
                            if d["motor_type"] == "BRUSHED_DC":
                                c["V_motor"] = c["V_set"] + rng.normal(0, 0.02)
                                c["V_supply"] = 13.5
                            else:
                                c["V_supply"] = 13.5 + rng.normal(0, 0.03)
                            # 绕组温升 (随电流, 预热时间不同)
                            c["dT_winding"] = 25 * (c.get("V_set", 9) / 13) ** 3 * rng.uniform(0.6, 1.3)
                            a, b, comp, groups, split = self.system_coeffs(d, unit, c, env["rho"])
                            op = self.solve_motor(d, unit, c, a, b, env["rho"])
                            if op is None:
                                continue
                            op["groups"], op["split"] = groups, split
                            # 测量几何(重复安装误差)
                            th = np.deg2rad(lab["theta_deg"] + rng.normal(0, 2))
                            r = lab["r"] + rng.normal(0, 0.005)
                            geo = dict(r=r, theta=th, h_src=lab["h_src"] + rng.normal(0, 0.005),
                                       h_mic=lab["h_mic"] + rng.normal(0, 0.005), refl_path=lab["refl_path"],
                                       cal_off=cal_off + rng.normal(0, 0.05),
                                       run_coef=rand_coef(rng, 0.25),
                                       mains=rng.random() < lab["mains_prob"], mains_level=rng.uniform(5, 25))
                            geo["paths"] = {"vent": (r, th), "side": (r + 0.15, th + 0.6), "foot": (r + 0.25, th + 0.9),
                                            "def": (r + 0.20, th + 1.0), "inlet": (r + 0.35, th + 1.2),
                                            "case": (r + 0.15, 0.0)}
                            T_rec = rng.uniform(*lab["T_rec"])
                            n_avg = int(T_rec / (1.0 / cfg.df) * 2 - 1)
                            geo["dof"] = max(2.0, 1.9 * n_avg)
                            res = self.synth_run(d, h, unit, c, op, env, lab, geo)
                            P = res["P_meas"]
                            oa, oaA, to = self.metrics(P)
                            mode_label = c["mode"]
                            label_err = False
                            if rng.random() < cfg.p_label_error:
                                mode_label = str(rng.choice([m for m in MODES if m != c["mode"]]))
                                label_err = True
                            # 运行参数测量值 (含不确定度; 流量/压力来自单独的风量台架)
                            dspd = rng.normal(0, 0.008)
                            Q_meas = op["Q"] * (1 + dspd + lab["flow_bias"] + rng.normal(0, 0.012))
                            dP_meas = op["dP"] * (1 + 2 * dspd + lab["dp_bias"] + rng.normal(0, 0.01)) + rng.normal(0, 1.0)
                            rpm_meas = round(op["N"] * (1 + rng.normal(0, 0.001)))
                            I_meas = op["I"] * (1 + rng.normal(0, 0.005)) + rng.normal(0, 0.05)
                            qc = "ok"
                            an = res["anomaly"]
                            if an == "calib_error" and rng.random() < 0.5: qc = "suspect_calibration"
                            if an == "transient_event" and rng.random() < 0.6: qc = "suspect_transient"
                            if an in ("mic_cable", "bg_building_hvac") and rng.random() < 0.7: qc = "suspect_low_freq"
                            if an == "wind_on_mic" and rng.random() < 0.5: qc = "suspect_wind"
                            row = dict(run_id=run_id, design_id=d["design_id"], unit_id=unit["unit_id"], session_id=sess,
                                       lab=lab_name, replicate=rep, mode=mode_label, intake=c["intake"],
                                       blend_door=c["blend"], blower_level=c["blower_level"], motor_type=d["motor_type"],
                                       V_supply_V=round(c["V_supply"], 2),
                                       V_motor_meas_V=round(op["V"] + rng.normal(0, 0.01), 3),
                                       rpm_set=c.get("rpm_set", np.nan), I_meas_A=I_meas,
                                       P_elec_W=op["P_el"] * (1 + rng.normal(0, 0.006)),
                                       rpm_meas=rpm_meas, Q_meas_m3h=Q_meas * 3600, dP_fan_static_meas_Pa=dP_meas,
                                       BPF_Hz_from_rpm=rpm_meas * d["blade_count"] / 60,
                                       U2_tip_ms=np.pi * d["D2_mm"] / 1000 * rpm_meas / 60,
                                       V_face_evap_ms=op["Q"] / (d["evap_area_cm2"] * 1e-4),
                                       V_outlet_main_ms=res["V_main"],
                                       T_amb_C=round(env["T"], 2), RH_pct=round(env["RH"], 1),
                                       p_atm_kPa=round(env["p"] / 1000, 2), mic_r_m=lab["r"],
                                       mic_theta_deg=lab["theta_deg"], record_time_s=round(T_rec, 1), n_averages=n_avg,
                                       OASPL_dB=oa, OASPL_dBA=oaA, qc_flag=qc)
                            # 部件压降估算值(1D 模型)
                            for kname, (ka_, kb_) in comp.items():
                                row[f"dP_{kname}_est_Pa"] = ka_ * op["Q"] + kb_ * op["Q"] ** 2
                            row["dP_system_est_Pa"] = a * op["Q"] + b * op["Q"] ** 2
                            row.update({kk: vv for kk, vv in c.items() if kk.startswith("cond_")})  # 工况标识透传
                            for nm, v in zip(self.to_nom, to):
                                row[f"TO_{nm}Hz"] = v
                            # 缺失值(真实记录不完整)
                            if rng.random() < 0.02: row["I_meas_A"] = np.nan
                            if rng.random() < 0.03: row["RH_pct"] = np.nan
                            rows.append(row)
                            tr = dict(run_id=run_id, true_mode=c["mode"], label_error=label_err, anomaly_type=an,
                                      Q_true_m3h=op["Q"] * 3600, dP_true_Pa=op["dP"], rpm_true=op["N"], x_flow=op["x"],
                                      phi=op["phi"], psi=op["psi"], eta_fan=op["eta"], torque_Nm=op["T"],
                                      tongue_gap_act=unit["tongue_gap_ratio_act"], imbalance_gmm=unit["imbalance_gmm"],
                                      whistle_on=res["whistle_on"], U_mic_jet=res["U_mic"], **res["comp_dBA"])
                            if res["clean"] is not None:
                                oc, ocA, _ = self.metrics(res["clean"])
                                tr["OASPL_clean_dB"], tr["OASPL_clean_dBA"] = oc, ocA
                                spec_clean.append(db10(res["clean"][self.out_mask] / P_REF**2).astype(cfg.spectrum_dtype))
                            truth.append(tr)
                            spec_meas.append(db10(P[self.out_mask] / P_REF**2).astype(cfg.spectrum_dtype))
                            run_id += 1
            if verbose and (di + 1) % max(1, cfg.n_designs // 10) == 0:
                print(f"  designs {di+1}/{cfg.n_designs}, runs={run_id}, {time.time()-t0:.1f}s", flush=True)
        # ---------------- 保存
        D = pd.DataFrame(designs).drop(columns=PUBLIC_DROP)
        for d_, h_ in zip(designs, hidden):
            pass
        H = pd.DataFrame([{k: (v if np.isscalar(v) else json.dumps(np.asarray(v, dtype=object).tolist() if not isinstance(v, dict) else
                               {kk: (vv if np.isscalar(vv) else str(vv)) for kk, vv in v.items()}, default=str))
                           for k, v in h_.items()} for h_ in hidden])
        H["whistle_suscept"] = [d_["whistle_suscept"] for d_ in designs]
        R = pd.DataFrame(rows)
        T = pd.DataFrame(truth)
        out = cfg.out_dir
        D.to_csv(f"{out}/designs.csv", index=False)
        R.to_csv(f"{out}/runs.csv", index=False)
        T.to_csv(f"{out}/runs_truth_hidden.csv", index=False)
        H.to_csv(f"{out}/designs_hidden_latent.csv", index=False)
        np.save(f"{out}/freq_Hz.npy", self.f_out.astype(np.float32))
        np.save(f"{out}/spectra_measured_dB.npy", np.stack(spec_meas))
        if spec_clean:
            np.save(f"{out}/spectra_clean_freefield_dB.npy", np.stack(spec_clean))
        meta = dict(config=asdict(cfg), n_runs=len(R), n_designs=len(D),
                    spectrum_note="每个频点为 Hann 窗、能量校正的 autopower(Pa² per bin), dB re 20 µPa; PSD(dB/Hz)= 值 - 10lg(df)",
                    third_octave_note="1/3 倍频程由内部扩展频率范围(f_calc_min–f_calc_max)的窄带能量按频点-频带重叠比例合成, 20 Hz 与 20 kHz 带为完整带宽; 输出窄带谱和 OASPL 为 20–20000 Hz",
                    labs={k: v["desc"] for k, v in LAB_SPECS.items()},
                    param_desc={n_: dsc for n_, _, _, dsc in CONT_PARAMS})
        with open(f"{out}/metadata.json", "w", encoding="utf-8") as fh:
            json.dump(meta, fh, ensure_ascii=False, indent=2)
        if verbose:
            print(f"done: {len(D)} designs, {len(R)} runs, {time.time()-t0:.1f}s -> {out}")
        return D, R, T


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--n_designs", type=int, default=300)
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--df", type=float, default=4.0)
    ap.add_argument("--out", type=str, default="hvac_noise_dataset")
    ap.add_argument("--no_clean", action="store_true")
    ap.add_argument("--f_calc_min", type=float, default=14.0)
    ap.add_argument("--f_calc_max", type=float, default=22500.0)
    a = ap.parse_args()
    cfg = GenConfig(n_designs=a.n_designs, seed=a.seed, df=a.df, out_dir=a.out, save_clean=not a.no_clean,
                    f_calc_min=a.f_calc_min, f_calc_max=a.f_calc_max)
    HVACNoiseGenerator(cfg).generate()
