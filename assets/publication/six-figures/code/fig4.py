"""Figure 4 - The Tph-like association operates at the scale of regions.

Panels a and b are the published 200 µm field maps, reused as a raster
(assets/publication/six-figures/panels/Fig4_ab_field_maps.png); the legend and
panels d and e are drawn here from the repository's own tables.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
import matplotlib.image as mpimg
from matplotlib.lines import Line2D
import style as S

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = S.data_dir()
OUT = os.environ.get("FIG_OUT", os.path.join(HERE, "out"))
os.makedirs(OUT, exist_ok=True)

axes_df = pd.read_csv(os.path.join(SRC, "axes.csv"))

# colours taken from the published field maps so the legend still matches them
M_TEAL, M_ORANGE, M_PINK = "#22EBBD", "#FFAB36", "#E95D85"
L_TEAL, L_ORANGE, L_RED, L_BLUE = "#00877E", "#DA9028", "#CE543E", "#3264A7"

fig = S.figure(1620)
S.title(fig, "04", "The Tph-like association operates at the scale of regions")
S.scale_ribbon(fig, "region", x=0.718, w=0.260)

# ======================================= panels a, b: the published raster =
maps = mpimg.imread(os.path.join(SRC, "panels", "Fig4_ab_field_maps.png"))
h, w = maps.shape[0], maps.shape[1]
aw = 0.655
ah = aw * (2730 / 1620) * (h / w)
axm = fig.add_axes([0.030, 0.900 - ah, aw, ah])
axm.imshow(maps, aspect="auto", interpolation="antialiased")
axm.set_axis_off()

# ================================================ panel c: the legend only =
fig.text(0.720, 0.880, "c", fontsize=S.T_LETTER, fontweight="bold",
         color=S.INK, ha="left", va="center")
fig.text(0.742, 0.880, "Same 200 µm field", fontsize=S.T_PANEL,
         fontweight="bold", color=S.INK, ha="left", va="center")
items = [("o", M_TEAL, L_TEAL, "Tph-like CD4", "CXCL13$^{+}$ FOXP3$^{-}$"),
         ("s", M_ORANGE, L_ORANGE, "Treg", "FOXP3$^{+}$ CXCL13$^{-}$"),
         ("^", M_PINK, L_RED, "Tex", "LAG3$^{+}$ CD8")]
axleg = fig.add_axes([0.720, 0.560, 0.250, 0.280])
axleg.set_axis_off()
axleg.set_xlim(0, 1); axleg.set_ylim(0, 1)
for i, (mk, fill, txt, name, sub) in enumerate(items):
    y = 0.90 - i * 0.24
    axleg.plot([0.04], [y], marker=mk, markersize=11, color=fill,
               markeredgecolor="#2E4552", markeredgewidth=0.9)
    axleg.text(0.14, y + 0.045, name, fontsize=S.T_TICK, fontweight="bold",
               color=txt, va="center", ha="left")
    axleg.text(0.14, y - 0.055, sub, fontsize=S.T_FOOT - 0.5, color=S.MUTED,
               va="center", ha="left")
axleg.text(0.04, 0.14, "Blue", fontsize=S.T_TICK, fontweight="bold",
           color=L_BLUE, va="center", ha="left")
axleg.text(0.22, 0.14, "positive cells per 10 µm tile, capped at 4",
           fontsize=S.T_FOOT, color=S.TEXT, va="center", ha="left")

# ============================= panel d: the conclusion, at three fixed scales
axd = fig.add_axes([0.150, 0.125, 0.330, 0.245])
S.panel(axd, "d", "Excess CXCL9/10$^{+}$ neighbours",
        extra="11 colorectal patients")
rows = [("Within 30 µm", 5.90, S.IMMUNE),
        ("Minus the distant ring", 3.41, S.IMMUNE_MID),
        ("Matched 200 µm grid", 0.77, S.NEUTRAL_MID)]
y = np.arange(len(rows))[::-1]
axd.barh(y, [r[1] for r in rows], color=[r[2] for r in rows], height=0.56,
         zorder=3)
for yy, (name, v, col) in zip(y, rows):
    S.value_label(axd, v, yy, f"{v:.2f}", col if col != S.NEUTRAL_MID else S.TEXT,
                  dx=8)
axd.annotate("higher around Tph-like cells in all 11 evaluable patients",
             xy=(0.30, 0.10), xycoords="axes fraction",
             fontsize=S.T_FOOT, color=S.IMMUNE, fontweight="bold",
             ha="left", va="center")
axd.set_yticks(y)
axd.set_yticklabels([r[0] for r in rows], fontsize=S.T_TICK)
for t, r in zip(axd.get_yticklabels(), rows):
    if r[2] is S.IMMUNE:
        t.set_color(S.IMMUNE); t.set_fontweight("bold")
axd.set_xlim(0, 7.6)
axd.set_xticks([0, 2, 4, 6])
axd.set_xlabel("Median difference (percentage points)")
axd.set_ylim(-0.7, len(rows) - 0.3)
S.tidy(axd, left=False, bottom=True, grid="x")
axd.tick_params(axis="y", length=0, pad=6)

# ============================================= panel e: the expression axes =
axe = fig.add_axes([0.680, 0.125, 0.260, 0.245])
S.panel(axe, "e", "Candidate axes", extra="700 units · 52 sources")
sel = axes_df.head(4).iloc[::-1].reset_index(drop=True)
for i, r in sel.iterrows():
    crosses = r["low"] <= 0 <= r["high"]
    col = S.NEUTRAL if crosses else S.IMMUNE
    axe.plot([r["low"], r["high"]], [i, i], color=col, lw=1.6, zorder=2,
             solid_capstyle="round")
    axe.scatter([r["r"]], [i], s=72, color=col, zorder=3)
    S.value_label(axe, r["r"], i, f"{r['r']:+.2f}", col, dx=0, dy=13,
                  ha="center", va="bottom", weight="bold")
axe.set_yticks(range(len(sel)))
axe.set_yticklabels([f"{r['ligand']} · {r['receptor']}"
                     for _, r in sel.iterrows()], fontsize=S.T_TICK)
for t, (_, r) in zip(axe.get_yticklabels(), sel.iterrows()):
    if not (r["low"] <= 0 <= r["high"]):
        t.set_color(S.IMMUNE); t.set_fontweight("bold")
axe.axvline(0, color=S.TEXT, lw=0.9, zorder=1)
axe.set_xlim(-0.22, 0.40)
axe.set_xticks([-0.2, -0.1, 0, 0.1, 0.2, 0.3])
axe.set_ylim(-0.7, len(sel) - 0.3)
axe.set_xlabel("Expression correlation")
S.tidy(axe, left=False, bottom=True, grid="x")
axe.tick_params(axis="y", length=0, pad=6)

S.footnote(fig,
           "Fields were selected for joint marker coverage; a and b show the same "
           "field, not independent observations. CD74 is an RNA proxy. Expression "
           "correlations carry source bootstrap intervals.")

fig.savefig(os.path.join(OUT, "Fig4.png"), dpi=S.DPI, facecolor=S.PAPER)
print("wrote Fig4.png")
