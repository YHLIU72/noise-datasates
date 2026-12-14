"""Generate the V5.1-S parameter source table (docs/21_v51_parameter_sources.md)."""
from __future__ import annotations

import json
import os
from dataclasses import asdict

from ..aero.meanline import AeroClosures
from ..configs.platform import FIXED, LAB, MOTOR, SOURCES
from ..geometry.factory import PLATFORM
from ..stochastic.frozen_reference import load_frozen

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))))
PRIORS = os.path.join(REPO, "src", "v51", "configs", "prior_registry.json")
OUT = os.path.join(REPO, "docs", "21_v51_parameter_sources.md")


def _fmt(v):
    if v is None:
        return ""
    if isinstance(v, float):
        return f"{v:.6g}"
    return str(v)


def build_markdown() -> str:
    pri = json.load(open(PRIORS, encoding="utf-8"))
    frozen = load_frozen()
    pol = frozen["policies"]["fixed_platform_crossed"]
    lines = []
    lines += [
        "# V5.1-S 参数来源与证据等级表",
        "",
        "本表由 `python -m src.v51.audit.parameter_sources` 生成。",
        "所有随机先验与闭合常数均来自规范建议值或本仓库闭合假设，"
        "**不是厂家图纸公差、不是实测标定值**；除 `reference.py` 附录自检与"
        "内部数值测试外，没有外部实测/CFD/FEA 锚点。",
        "",
        "证据等级定义：",
        "- `assumption`：未标定的敏感性场景先验/闭合假设；",
        "- `closure`：降阶模型闭合常数（非直接求解）；",
        "- `model_form`：模型形式不确定性说明；",
        "- `unavailable`：需要的实测/高保真锚点当前缺失，未执行。",
        "",
        "## 1. 冻结参考源转换系数（A1/M2）",
        "",
        f"- 参考设计：`{pol['reference_design']}`；参考工况 `cond_id={pol['reference_cond_id']}`",
        f"- 参考配置：`{_fmt(pol['reference_condition'])}`",
        f"- `f_calc_hash`：`{pol['f_calc_hash']}`，频率范围 "
        f"{pol['f_calc_min']}–{pol['f_calc_max']} Hz，点数 {pol['n_f_calc']}",
        "- 冻结规则：`c_i0 = W_i0 / I_i0`，参考工况只冻结一次；主库/辅助库/A-B "
        "共享同一冻结文件；禁止按工况或按 A/B 重新缩放总源功率。",
        "",
        "| 机制 | W_ref (W) | raw_integral | A1/M1 转换系数 scales (W/raw) | M2 独立预算效率 eta | 说明 |",
        "|---|---:|---:|---:|---:|---|",
    ]
    notes = {
        "trailing_edge": "A1 参考标度闭合；未标定绝对幅值",
        "leading_edge": "A1 参考标度闭合；连续频域归一化",
        "vortex": "M2 独立可用功率预算 eta*0.5*rho*U_gap^3*A_gap",
        "core": "M2 局部蒸发器压降/流量预算 eta*Q*dp_evap",
        "motor": "M2 电机损耗驱动 eta*P_loss",
    }
    for k in ("trailing_edge", "leading_edge", "vortex", "core", "motor"):
        lines.append(
            f"| {k} | {pol['W_ref'][k]:.6g} | {pol['raw_integrals'][k]:.6g} | "
            f"{pol['scales'][k]:.6g} | "
            f"{('%.6g' % pol['etas'][k]) if k in pol['etas'] else 'n/a (A1 only)'} | "
            f"{notes[k]} |")
    lines += [
        "",
        "`M1` 对所有五个机制使用冻结 `scales`；`M2` 保持 TE/LE 使用 A1，"
        "同时将 vortex/core/motor 改为独立局部预算；`core` 使用蒸发器局部压降"
        "（不是系统总压降），`motor` 使用电气/换向刷/摩擦损耗（不是输入电功率）。",
        "",
        "## 2. 分层随机先验（`prior_registry.json`）",
        "",
        f"registry_version：`{pri.get('registry_version')}`；"
        f"说明：{pri.get('note', '')}",
        "",
        "| prior_id | 层级组 | 单位 | 分布 | 均值/中位数 | sigma | 下限 | 上限 | 证据等级 | 依据 | 随机键 |",
        "|---|---|---|---|---:|---:|---:|---:|---|---|---|",
    ]
    for key, s in pri["priors"].items():
        lines.append(
            f"| {key} | {s.get('group', '')} | {s.get('unit', '')} | "
            f"{s.get('distribution', '')} | {_fmt(s.get('mean'))} | "
            f"{_fmt(s.get('sigma', s.get('sigma_log')))} | {_fmt(s.get('low'))} | "
            f"{_fmt(s.get('high'))} | {s.get('evidence_level', 'assumption')} | "
            f"{s.get('basis', '')} | {s.get('key', '')} |")
    lines += [
        "",
        "层级键控规则：所有随机变量使用 `rng_for(seed, *keys)` / `key_rng`，"
        "不使用 Python 内置 `hash()`；部件按 `(part_design_id, unit_index)` "
        "跨组合共享；装配/会话/运行键互不混淆。`scenario=all_sigma_zero` "
        "将所有先验 sigma 置零作为对照；`sensitivity_rpm` 启用文档假设的 "
        "OU 转速残差（0.15% 标准差，tau=0.3 s），默认严格模式 `rpm_sd_frac=0`。",
        "",
        "## 3. 平台、气动、电机与声源闭合参数",
        "",
        "| 参数组 | 参数 | 数值 | 单位 | 证据等级/来源 |",
        "|---|---|---:|---|---|",
        f"| 平台 | 参考 impeller b2 | {PLATFORM.b_v_m*1e3/1.30:.3f} | mm | 中心设计 I13_B5 nominal |",
        f"| 平台 | 蜗壳宽度 b_v | {PLATFORM.b_v_m*1e3:.3f} | mm | 1.30×65 mm 固定平台假设 |",
        f"| 平台 | 腔体 Lx×Ly×Lz | {PLATFORM.cavity_dims_m[0]:.4f}×{PLATFORM.cavity_dims_m[1]:.4f}×{PLATFORM.cavity_dims_m[2]:.4f} | m | 中心蜗壳外廓推导的平台固定包络 |",
        f"| 平台 | 板 a×b | {PLATFORM.plate_a_m:.4f}×{PLATFORM.plate_b_m:.4f} | m | 平台固定板尺寸 |",
        f"| 平台 | 最小轴向间隙 | {PLATFORM.min_axial_clearance_mm:.1f} | mm | 可制造性假设；70 mm 叶轮间隙 14.5 mm |",
        f"| 平台 | 最大允许 b2 | {PLATFORM.b2_max_allowed_mm:.1f} | mm | 由固定 b_v 与最小间隙导出 |",
        f"| 平台 | 平台哈希 | {PLATFORM.hash} | — | 平台几何冻结标识 |",
    ]
    for k, v in sorted(AeroClosures().__dict__.items()):
        lines.append(f"| 气动闭合 | {k} | {_fmt(v)} | — | 精简平均线闭合，未用 CFD 标定 |")
    for k, v in sorted(MOTOR.__dict__.items()):
        if isinstance(v, (int, float)):
            lines.append(f"| 电机 | {k} | {_fmt(v)} | 见平台 SI 定义 | 名义电机文件（非实测） |")
    for k, v in sorted(SOURCES.__dict__.items()):
        lines.append(f"| 声源闭合 | {k} | {_fmt(v)} | 见实现 | 闭合参数/假设（A1或原始闭合） |")
    lines += [
        "",
        "## 4. 声学传递、结构、CSD 与测量参数",
        "",
        "| 模块 | 参数 | 数值/说明 | 证据等级 |",
        "|---|---|---|---|",
        "| 腔体模态 | 矩形刚壁模态数（≤6 kHz） | 882 个（平台包络） | closure |",
        "| 腔体模态 | modal zeta / zero-mode zeta0 | 0.08 / 0.20 | assumption (damping) |",
        "| 腔体模态 | 模态窗/扩散交叉 f_diff | 5000 Hz 平滑过渡（f_window 固定） | assumption/closure |",
        "| 腔体模态 | 模态截断 mode_c_max_hz | 6000 Hz（制造前收敛检查 6000 vs 8000 <0.1 dB） | closure |",
        "| 声学网络 | 芯体实际面积/厚度 | 使用实际面积、完整厚度与并联暖风/旁通支路 | closure |",
        "| 结构 | 板模态 | 8×8=64 个固定平台模态；非均匀压力投影；Rayleigh 积分 | closure |",
        "| 结构 | 板阻尼 zeta0 | 0.03 × damping_rel | assumption |",
        "| 结构 | 材料 | case_PP_T20（E/rho/nu 见 rayleigh.py） | assumption/closure |",
        "| CSD | Corcos alpha_x, alpha_z | 0.10, 0.70 | assumption |",
        "| CSD | 对流速度 Uc | 0.8·w2 | closure |",
        "| CSD | TE 面片 | nx=8, nz=4（32 面片），3 阶 Gauss 胞平均 | closure |",
        "| CSD | 面片数收敛 | 4×2 / 8×4 / 12×6 积分功率差 <0.1 dB；谱形平均差约 0.4 dB | closure check |",
        "| 单位/辐射 | 远场活塞指向性 | 精确 baffled piston RMS 公式；`power_transfer=|H|²/Re(Z_cav)` | closure |",
        "| 测量 | 采样率/时长/分辨率 | 51200 Hz / 20 s / df=4 Hz | closure (virtual) |",
        "| Welch | 窗/段长/重叠/平均段数 | Hann / 12800 / 50% / 159 段 | closure (virtual) |",
        "| 测量 | 虚拟仪器 | LabA 固定增益、背景 13 dB(A)、自噪声 14.5 dB(A) | virtual instrument assumption |",
        "| 传感器 | 观测误差/量化 | 见 `prior_registry.json` sensor.* 条目；未标定假设 | assumption |",
        "| 运行日志 | 主库/辅助库/A-B 实际命令 | 保存于各目录 `run.log`/`run_config.json` 与 `logs/` | traceability |",
        "| ML 探针 | 频带/阈值 | 20–10 kHz, df=4 Hz, prominence=3 dB, distance=3, width=1 | diagnostic protocol |",
        "",
        "## 5. 外部锚点与未完成项",
        "",
        "- 实测/CFD/FEA 外部锚点：**未获取、未执行**（`M6` 阻塞）。",
        "- 直接求解/插值保真度等级 2/3：本版本未设置，仅保留词表。",
        "- 10 kHz 以上：谱值存在但标记 `unresolved=0`，不作为高保真评分。",
        "- 制造公差/装配/会话先验：均为敏感性假设，不是厂家公差。",
        "- 腔体阻尼、板模态、Corcos 参数、TE/LE 绝对幅值：闭合假设。",
        "- A/B：同族未见设计插值，不是独立平台验证。",
        "",
    ]
    return "\n".join(lines) + "\n"


def main():
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as fh:
        fh.write(build_markdown())
    print("wrote", OUT)


if __name__ == "__main__":
    main()
