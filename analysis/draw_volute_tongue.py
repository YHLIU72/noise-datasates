#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""生成 蜗壳-叶轮-蜗舌间隙 局部截面示意图 (原创矢量图, 可放论文)."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.patches import Circle

mpl.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
mpl.rcParams["axes.unicode_minus"] = False

R2 = 1.00        # 叶轮外半径
rin = 0.66       # 叶片内半径
nblade = 22      # 叶片数(示意)
gap = 0.18       # 蜗舌间隙(示意, 放大以便看清)
growth = 0.135   # 蜗壳螺旋增长率

phi0 = np.deg2rad(108)     # 蜗舌位置角
theta = np.linspace(0, 2*np.pi*0.985, 600)
ang = phi0 + theta
r = (R2 + gap) + growth*theta
xs, ys = r*np.cos(ang), r*np.sin(ang)

fig, ax = plt.subplots(figsize=(7.2, 7.2))

# ---- 蜗壳螺旋壁 ----
ax.plot(xs, ys, color="k", lw=2.4, solid_capstyle="round")

# ---- 叶轮外轮廓 ----
ax.add_patch(Circle((0, 0), R2, fill=False, ls="--", lw=1.0, ec="0.45"))

# ---- 叶片(前向多翼, 示意) ----
for i in range(nblade):
    a0 = 2*np.pi*i/nblade
    tt = np.linspace(0, 1, 24)
    rr = rin + (R2 - rin)*tt
    aa = a0 + 0.42*tt          # 前向弯曲
    ax.plot(rr*np.cos(aa), rr*np.sin(aa), color="0.5", lw=1.0)

# ---- 轮毂 ----
ax.add_patch(Circle((0, 0), 0.13, fc="0.85", ec="0.35", zorder=5))
ax.plot(0, 0, "k.", ms=4)

# ---- 蜗舌尖端(螺旋起点) ----
tongue = np.array([(R2+gap)*np.cos(phi0), (R2+gap)*np.sin(phi0)])
imp_pt = np.array([R2*np.cos(phi0), R2*np.sin(phi0)])
ax.plot(*tongue, "o", color="k", ms=6, zorder=6)

# 间隙双箭头
d = (tongue - imp_pt)
mid = imp_pt + 0.5*d
nrm = np.array([-d[1], d[0]]); nrm = nrm/np.linalg.norm(nrm)
off = nrm*0.06
ax.annotate("", xy=tongue+off, xytext=imp_pt+off,
            arrowprops=dict(arrowstyle="<->", lw=1.6, color="C3"))

# ---- 出口(螺旋末端与蜗舌之间的通道) ----
p_end = np.array([xs[-1], ys[-1]])
# 外壁: 螺旋末端向外延伸
dir_end = p_end/np.linalg.norm(p_end)
ax.plot([p_end[0], p_end[0]+0.55*dir_end[0]], [p_end[1], p_end[1]+0.55*dir_end[1]],
        color="k", lw=2.4, solid_capstyle="round")
# 内壁: 蜗舌向外延伸(略张开)
dir_t = tongue/np.linalg.norm(tongue)
ang_t = np.arctan2(dir_t[1], dir_t[0]) - np.deg2rad(10)
dir_out = np.array([np.cos(ang_t), np.sin(ang_t)])
ax.plot([tongue[0], tongue[0]+0.5*dir_out[0]], [tongue[1], tongue[1]+0.5*dir_out[1]],
        color="k", lw=2.4, solid_capstyle="round")

# ---- 进气箭头(轴向进气, 示意画在中心右侧水平指向轮毂) ----
ax.annotate("", xy=(0.16, 0.0), xytext=(1.05, 0.0),
            arrowprops=dict(arrowstyle="-|>", lw=2.0, color="C0"))
# ---- 出口气流箭头 ----
ex = tongue + dir_out*0.62
ax.annotate("", xy=ex, xytext=tongue+dir_out*0.15,
            arrowprops=dict(arrowstyle="-|>", lw=2.0, color="C0"))

# ---- 旋转方向(叶轮) ----
th = np.linspace(np.deg2rad(150), np.deg2rad(330), 100)
ax.plot(1.18*np.cos(th), 1.18*np.sin(th), color="0.2", lw=1.2)
ax.annotate("", xy=(1.18*np.cos(th[-1]), 1.18*np.sin(th[-1])),
            xytext=(1.18*np.cos(th[-6]), 1.18*np.sin(th[-6])),
            arrowprops=dict(arrowstyle="-|>", lw=1.2, color="0.2"))

# ---- 文本标注 ----
ax.annotate("蜗壳\n(volute)", xy=(xs[150], ys[150]), xytext=(-1.45, 1.05),
            fontsize=12, ha="center", va="center",
            arrowprops=dict(arrowstyle="->", color="0.2"))
ax.annotate("叶轮\n(impeller)", xy=(R2*0.55*np.cos(np.deg2rad(215)), R2*0.55*np.sin(np.deg2rad(215))),
            xytext=(-1.05, -1.15), fontsize=12, ha="center", va="center",
            arrowprops=dict(arrowstyle="->", color="0.2"))
ax.annotate("叶片\n(blades)", xy=(rin+0.16)*np.array([np.cos(np.deg2rad(35)), np.sin(np.deg2rad(35))]),
            xytext=(1.25, -0.55), fontsize=12, ha="center", va="center",
            arrowprops=dict(arrowstyle="->", color="0.2"))
ax.annotate("蜗舌\n(tongue/cutoff)", xy=tongue+off*2.2, xytext=(1.35, 1.35),
            fontsize=12, ha="center", va="center", color="C3",
            arrowprops=dict(arrowstyle="->", color="C3"))
ax.annotate("蜗舌间隙 δ\n(tongue gap)", xy=mid+off*1.6, xytext=(0.55, 1.75),
            fontsize=12, ha="center", va="center", color="C3",
            arrowprops=dict(arrowstyle="->", color="C3", lw=1.4))
ax.annotate("出口\n(outlet)", xy=(p_end+tongue)/2 + 0.15*dir_end, xytext=(-0.55, 2.55),
            fontsize=12, ha="center", va="center",
            arrowprops=dict(arrowstyle="->", color="0.2"))
ax.annotate("进气\n(inlet)", xy=(1.0, 0.0), xytext=(1.55, 0.55),
            fontsize=12, ha="center", va="center", color="C0",
            arrowprops=dict(arrowstyle="->", color="C0"))

ax.set_aspect("equal")
ax.set_xlim(-1.8, 2.0)
ax.set_ylim(-1.7, 2.6)
ax.axis("off")
plt.tight_layout()
out = "geometry_volute_tongue"
plt.savefig(out + ".png", dpi=300, bbox_inches="tight")
plt.savefig(out + ".svg", bbox_inches="tight")
plt.close()
print("saved", out + ".png", "and .svg")
