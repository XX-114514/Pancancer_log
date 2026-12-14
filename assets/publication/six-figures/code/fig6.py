"""Figure 6 - Distance from endothelium separates three hypoxia profiles."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
import matplotlib.image as mpimg
import style as S

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = S.data_dir()
OUT = os.environ.get("FIG_OUT", os.path.join(HERE, "out"))
os.makedirs(OUT, exist_ok=True)

prof = pd.read_csv(os.path.join(SRC, "profiles.tsv"), sep="\t")
COH = [("TNBC", S.VASCULAR), ("Melanoma", S.VASCULAR_MID), ("ccRCC", S.NEUTRAL)]

fig = S.figure(2100)
S.title(fig, "06", "Distance from endothelium separates three hypoxia profiles")
S.scale_ribbon(fig, "gradient", x=0.718, w=0.260)

# ============================================= panel a - the comparable one =
axa = fig.add_axes([0.072, 0.545, 0.400, 0.330])
S.panel(axa, "a", "Change from 5 µm", extra="within each assay")

ends = {}
for name, col in COH:
    d = prof[prof["cohort"] == name].sort_values("distance_um")
    base = d["score"].iloc[0]
    y = d["score"].values - base
    axa.plot(d["distance_um"], y, color=col, lw=2.6, zorder=3,
             solid_capstyle="round")
    ends[name] = (d["distance_um"].iloc[-1], y[-1], col)
axa.axhline(0, color=S.RULE, lw=1.0, zorder=1)

for name, (x, y, col) in ends.items():
    axa.annotate(f"{name}   {y:+.2f}", xy=(x, y), xytext=(10, 0),
                 textcoords="offset points", ha="left", va="center",
                 fontsize=S.T_TICK, fontweight="bold", color=col,
                 annotation_clip=False)
axa.set_xlim(0, 205)
axa.set_xticks([0, 50, 100, 150, 200])
axa.set_xlabel("Distance to the nearest endothelial cell (µm)")
axa.set_ylabel("Change in malignant hypoxia score\nfrom the 5 µm band")
S.tidy(axa, left=True, bottom=True, grid="y")
axa.annotate("two assays rise over 200 µm;\nthe ccRCC control stays flat",
             xy=(0.03, 0.95), xycoords="axes fraction", ha="left", va="top",
             fontsize=S.T_FOOT, color=S.VASCULAR, fontweight="bold",
             linespacing=1.5)

# ===================================== panel b - absolute, one axis per assay
tops = [0.875, 0.756, 0.637]
for (name, col), y0 in zip(COH, tops):
    ax = fig.add_axes([0.640, y0 - 0.092, 0.300, 0.092])
    d = prof[prof["cohort"] == name].sort_values("distance_um")
    ax.fill_between(d["distance_um"], d["lower"], d["upper"], color=col,
                    alpha=0.20, linewidth=0, zorder=2)
    ax.plot(d["distance_um"], d["score"], color=col, lw=2.2, zorder=3)
    ax.set_xlim(0, 205)
    ax.set_xticks([0, 50, 100, 150, 200])
    lo = min(d["lower"].min(), d["score"].min())
    hi = max(d["upper"].max(), d["score"].max())
    pad = (hi - lo) * 0.22
    ax.set_ylim(lo - pad, hi + pad)
    ax.annotate(name, xy=(0.025, 0.93), xycoords="axes fraction",
                ha="left", va="top", fontsize=S.T_TICK, fontweight="bold",
                color=col)
    S.tidy(ax, left=True, bottom=True)
    if name == "TNBC":
        S.panel(ax, "b", "Absolute profiles", extra="one y axis per assay")
    if name == "ccRCC":
        ax.set_xlabel("Distance to the nearest endothelial cell (µm)")
    else:
        ax.set_xticklabels([])
    if name == "Melanoma":
        ax.set_ylabel("Mean log$_2$(1 + CP10K)")

# ============================== panels c-e: the published 200 µm tile fields
tiles = mpimg.imread(os.path.join(SRC, "panels", "Fig6_cde_tile_fields.png"))
axt = fig.add_axes([0.0, 0.060, 1.0, 0.400])
axt.imshow(tiles, aspect="auto", interpolation="antialiased")
axt.set_axis_off()

S.footnote(fig,
           "Bands are pointwise source bootstrap intervals; each assay keeps its "
           "own y axis. In c\u2013e cyan marks endothelial cells and colour shows "
           "tumour RNA score, not oxygen.")

fig.savefig(os.path.join(OUT, "Fig6.png"), dpi=S.DPI, facecolor=S.PAPER)
print("wrote Fig6.png")
