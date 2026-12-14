"""Figure 1 - One reference for 4.7 million cells across 28 cancer labels.

Panels c-f are the published maps, reused as a raster at 1:1
(assets/publication/six-figures/panels/Fig1_cf_umaps.png) with their panel
letters re-lettered here; a and b are drawn from the source registry.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
import matplotlib.image as mpimg
import matplotlib.colors as mcolors
from matplotlib.path import Path
from matplotlib.patches import PathPatch, Polygon
import style as S

HERE = os.path.dirname(os.path.abspath(__file__))
PUB = os.path.dirname(S.data_dir())
SRC = S.data_dir()
OUT = os.environ.get("FIG_OUT", os.path.join(HERE, "out"))
os.makedirs(OUT, exist_ok=True)

reg = pd.read_csv(os.path.join(PUB, "preprint-v4",
                               "Table_S2_source_registry.tsv"), sep="\t")

# ------------------------------------------------- source -> cancer label --
flows = []
for _, r in reg.iterrows():
    for part in str(r["analysis_main"]).split(";"):
        part = part.strip()
        if not part or ":" not in part:
            continue
        label, n = part.rsplit(":", 1)
        try:
            n = int(n)
        except ValueError:
            continue
        flows.append((r["source"], label.strip(), n))
flows = pd.DataFrame(flows, columns=["source", "label", "cells"])

src_tot = flows.groupby("source")["cells"].sum().sort_values(ascending=False)
lab_tot = flows.groupby("label")["cells"].sum().sort_values(ascending=False)
LABELS = list(lab_tot.index)
# order sources by their largest label so ribbons cross as little as possible
flows["rank"] = flows["label"].map({l: i for i, l in enumerate(LABELS)})
main = flows.sort_values("cells", ascending=False).groupby("source").first()
SOURCES = list(main.sort_values(["rank", "cells"], ascending=[True, False]).index)

hues = np.linspace(0.0, 0.92, len(LABELS), endpoint=False)
LAB_COL = {l: mcolors.hsv_to_rgb((h, 0.38, 0.78))
           for l, h in zip(LABELS, hues)}

GAP = 0.004
TOT = float(flows["cells"].sum())


def stack(order, totals):
    out, y = {}, 0.0
    pad = GAP * max(len(order) - 1, 1)
    scale = (1.0 - pad) / TOT
    for k in order:
        hgt = totals[k] * scale
        out[k] = (y, y + hgt)
        y += hgt + GAP
    return out


spos = stack(SOURCES, src_tot)
lpos = stack(LABELS, lab_tot)

fig = S.figure(2700)
S.title(fig, "01", "One reference for 4.7 million cells across 28 cancer labels")

# ================================================================= panel a =
axa = fig.add_axes([0.052, 0.700, 0.545, 0.225])
axa.set_xlim(0, 1); axa.set_ylim(1.02, -0.02)
axa.set_axis_off()
S.panel(axa, "a", "From 72 sources to 28 cancer labels",
        extra="ribbon width is cells", dy=12)

XL, XR, BW = 0.035, 0.735, 0.022
cur_s = {k: v[0] for k, v in spos.items()}
cur_l = {k: v[0] for k, v in lpos.items()}
for _, f in flows.sort_values("cells", ascending=False).iterrows():
    s, l, n = f["source"], f["label"], f["cells"]
    hgt = n * (1.0 - GAP * max(len(SOURCES) - 1, 1)) / TOT
    hgt2 = n * (1.0 - GAP * max(len(LABELS) - 1, 1)) / TOT
    y0, y1 = cur_s[s], cur_s[s] + hgt
    z0, z1 = cur_l[l], cur_l[l] + hgt2
    cur_s[s] = y1
    cur_l[l] = z1
    x0, x1 = XL + BW, XR
    cx = (x0 + x1) / 2
    verts = [(x0, y0), (cx, y0), (cx, z0), (x1, z0),
             (x1, z1), (cx, z1), (cx, y1), (x0, y1), (x0, y0)]
    codes = [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4,
             Path.LINETO, Path.CURVE4, Path.CURVE4, Path.CURVE4,
             Path.CLOSEPOLY]
    axa.add_patch(PathPatch(Path(verts, codes), facecolor=LAB_COL[l],
                            edgecolor="none", alpha=0.55, zorder=2))
for k, (y0, y1) in spos.items():
    axa.add_patch(Polygon([(XL, y0), (XL + BW, y0), (XL + BW, y1), (XL, y1)],
                          facecolor=S.NEUTRAL, edgecolor="none", zorder=3))
# 28 labels need the whole panel height: space them evenly, in node order
ty = {k: 0.012 + i * (0.976 / (len(LABELS) - 1))
      for i, k in enumerate(LABELS)}
for k, (y0, y1) in lpos.items():
    axa.add_patch(Polygon([(XR, y0), (XR + BW, y0), (XR + BW, y1), (XR, y1)],
                          facecolor=LAB_COL[k], edgecolor="none", zorder=3))
    yc = (y0 + y1) / 2
    axa.plot([XR + BW + 0.004, XR + BW + 0.018, XR + BW + 0.026],
             [yc, ty[k], ty[k]], color=S.RULE, lw=0.7, zorder=3,
             solid_joinstyle="round")
    axa.text(XR + BW + 0.032, ty[k], k.replace("_", " "),
             fontsize=S.T_FOOT - 2.2, color=S.TEXT, va="center", ha="left")

# ================================================================= panel b =
axb = fig.add_axes([0.700, 0.700, 0.250, 0.200])
axb.set_xlim(0, 1); axb.set_ylim(0, 1)
axb.set_axis_off()
S.panel(axb, "b", "Three nested analysis populations", dy=12, x0=-0.02)
tiers = [("4,720,931 cells", "1,258 units · 1,014 patients · 72 sources",
          1.00, S.NEUTRAL),
         ("1,974,309 reference cells",
          "1,196 units · 44 identities · 27 cancers", 0.62, S.IMMUNE_MID),
         ("889,101 T/NK cells",
          "579 units · 50 sources · 22 cancers", 0.34, S.IMMUNE)]
top = 0.96
for i, (head, sub, wfrac, col) in enumerate(tiers):
    h = 0.235
    y1, y0 = top - i * 0.325, top - i * 0.325 - h
    nxt = tiers[i + 1][2] if i + 1 < len(tiers) else wfrac * 0.62
    cx = 0.5
    axb.add_patch(Polygon(
        [(cx - wfrac / 2, y1), (cx + wfrac / 2, y1),
         (cx + nxt / 2, y0), (cx - nxt / 2, y0)],
        facecolor=col, alpha=0.16 if i == 0 else 0.22, edgecolor=col,
        linewidth=1.1, zorder=2))
    axb.text(cx, y1 - 0.075, head, fontsize=S.T_TICK, fontweight="bold",
             color=[S.TEXT, S.IMMUNE, S.IMMUNE][i], ha="center",
             va="center")
    axb.text(cx, y1 - 0.165, sub, fontsize=S.T_FOOT - 1.0, color=S.TEXT,
             ha="center", va="center")
axb.text(0.5, -0.045, "11 external Xenium cohorts  ·  10 stable  ·  "
         "7 cancer types", fontsize=S.T_FOOT - 0.5, color=S.MUTED,
         ha="center", va="top")

# ========================================= panels c-f: the published maps ==
maps = mpimg.imread(os.path.join(SRC, "panels", "Fig1_cf_umaps.png"))
axm = fig.add_axes([0.0, 0.026, 1.0, maps.shape[0] / 2700])
axm.imshow(maps, aspect="auto", interpolation="antialiased")
axm.set_axis_off()
for letter, (x, y) in zip("cdef", [(660, 41), (1355, 41),
                                   (660, 759), (1358, 759)]):
    axm.text(x, y, letter, fontsize=S.T_LETTER, fontweight="bold",
             color=S.INK, ha="left", va="center")

S.footnote(fig,
           "Ribbon width in a is cells contributed by a source to a cancer label. "
           "Identity 9, shown as CD4 Tfh-like in the map legend, is the CXCL13"
           "$^{+}$ Tph-like population named throughout the text.")

fig.savefig(os.path.join(OUT, "Fig1.png"), dpi=S.DPI, facecolor=S.PAPER)
print("wrote Fig1.png")
