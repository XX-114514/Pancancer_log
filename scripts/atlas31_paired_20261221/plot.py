"""Plot only the public aggregate estimates from contrast.py."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.font_manager import FontProperties

font = FontProperties(fname="/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc")
fig, (a, b) = plt.subplots(
    1, 2, figsize=(11, 5), gridspec_kw={"width_ratios": [1.3, 1]}
)
fig.subplots_adjust(left=0.255, right=0.96, top=0.76, bottom=0.21, wspace=0.19)
c = "#123C56"
d = "#C25328"


def label(x, y, t, size=11, color=c):
    fig.text(x, y, t, fontproperties=font, fontsize=size, color=color)


label(0.045, 0.90, "注释改变后，哪些细胞的丰度关联发生变化？", 19)
label(
    0.046,
    0.824,
    "Atlas31   /   2026-12-21     •     同一批细胞     •     仅比较 v1.1 和 v1.2，尚未纳入 v13",
    11,
)
names = [
    "ESM1 内皮 × RGS5 周细胞",
    "CAF × ESM1 内皮",
    "CAF × SPP1 巨噬",
    "ESM1 内皮 × SPP1 巨噬",
    "RGS5 周细胞 × SPP1 巨噬",
    "CXCL13 CD4 × Tex",
    "Treg × Tex",
]
old = np.array([0.424, 0.012, 0.106, 0.029, -0.124, 0.171, 0.343])
new = np.array([0.372, 0.146, 0.088, 0.047, -0.120, 0.239, 0.395])
lo = [-0.172, 0.084, -0.073, -0.051, -0.03, -0.012, -0.004]
hi = [0.089, 0.188, 0.032, 0.066, 0.034, 0.135, 0.106]
for ax in [a, b]:
    ax.set_ylim(6.6, -0.6)
    ax.axvline(0, color="#8196a4", lw=0.9)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, labelcolor=c, pad=7)
    for i in range(7):
        if i % 2 == 0:
            ax.axhspan(i - 0.5, i + 0.5, color="#f1f5f8", zorder=-5)
a.set_yticks(range(7), names, fontproperties=font)
b.set_yticks([])
a.set_xlim(-0.18, 0.48)
b.set_xlim(-0.21, 0.215)
a.hlines(range(7), old, new, color="#718492", lw=2)
for v, col, l, m in [(old, c, "v1.1", "o"), (new, d, "v1.2", "D")]:
    a.scatter(v, range(7), color=col, label=l, marker=m, s=34, zorder=4)
a.legend(loc="lower center", bbox_to_anchor=(0.5, 0.98), ncol=2, frameon=False)
b.set_title("相关系数差值及 95% 区间", fontproperties=font, pad=11, color=c)
for i in range(7):
    col = d if lo[i] > 0 else c
    b.hlines(i, lo[i], hi[i], color=col, lw=2)
    b.scatter(new[i] - old[i], i, color=col, s=28)
label(
    0.046,
    0.082,
    "左图为来源内中心化后的患者级 Pearson r，右图为 v1.2 减 v1.1。按来源配对重采样 3,000 次，未校正多重比较。",
    10,
)
label(
    0.046,
    0.032,
    "每对均要求两个亚谱系各至少 20 个细胞。CAF 合并 POSTN 和 COL11A1 标签。细胞名称指簇注释。",
    10,
)
fig.savefig(
    Path(__file__).resolve().parents[2] / "runs/snapshots/20261221_paired.png", dpi=155
)
