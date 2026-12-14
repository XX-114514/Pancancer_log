"""Figure 3 - Tex co-varies with Tph-like and regulatory CD4+ T cells."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import style as S
import cluster as C

SRC = S.data_dir()
OUT = os.environ.get("FIG_OUT",
                     os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                  "out"))
os.makedirs(OUT, exist_ok=True)

NICE = {
    "CD4T_naive_CCR7":      ("Naive CD4", "CCR7"),
    "CD4T_Tm_IL7R":         ("Tm CD4", "IL7R"),
    "CD4T_Treg_FOXP3":      ("Treg", "FOXP3"),
    "CD4T_Tfh-like_CXCL13": ("Tph-like CD4", "CXCL13"),
    "CD4T_prolif_MKI67":    ("Cycling CD4", "MKI67"),
    "CD8T_naive_CCR7":      ("Naive CD8", "CCR7"),
    "CD8T_Tem_GZMK":        ("Tem CD8", "GZMK"),
    "CD8T_Tex_LAG3":        ("Tex", "LAG3"),
    "CD8T_Temra_GZMH":      ("Temra CD8", "GZMH"),
    "CD8T_prolif_MKI67":    ("Cycling CD8", "MKI67"),
    "ILC_NK-CD56dim_FCGR3A":   ("NK CD56dim", "FCGR3A"),
    "ILC_NK-CD56bright_XCL1":  ("NK CD56bright", "XCL1"),
}
TRIO = ["CD8T_Tex_LAG3", "CD4T_Tfh-like_CXCL13", "CD4T_Treg_FOXP3"]

corr = pd.read_csv(os.path.join(SRC, "corr.csv"), index_col=0)
remodel = pd.read_csv(os.path.join(SRC, "remodel.csv"), index_col=0)["F"]

d = 1.0 - corr.values
np.fill_diagonal(d, 0.0)
d = (d + d.T) / 2.0
merges = C.average_linkage(d)
order = C.leaf_order(merges, d.shape[0])
segs, hmax = C.dendrogram_segments(merges, d.shape[0], order)
labels = [corr.index[i] for i in order]
M = corr.values[np.ix_(order, order)]

fig = S.figure(1560)
S.title(fig, "03", "Tex co-varies with Tph-like and regulatory CD4$^{+}$ T cells")

# ================================================================= panel a =
axd = fig.add_axes([0.052, 0.215, 0.030, 0.640])    # dendrogram
axh = fig.add_axes([0.205, 0.215, 0.288, 0.640])    # heatmap
axc = fig.add_axes([0.502, 0.370, 0.0070, 0.320])   # colourbar

for seg in segs:
    axd.plot([p[0] for p in seg], [p[1] for p in seg],
             color=S.NEUTRAL, lw=0.9, solid_joinstyle="miter")
axd.set_xlim(hmax * 1.06, -hmax * 0.02)
axd.set_ylim(len(labels) - 0.5, -0.5)
axd.set_axis_off()

im = axh.imshow(M, cmap=S.DIVERGING, vmin=-0.6, vmax=0.6, aspect="auto")
axh.set_xticks(range(len(labels)))
axh.set_yticks(range(len(labels)))
axh.set_yticklabels([NICE[l][0] for l in labels], fontsize=S.T_TICK)
axh.set_xticklabels([NICE[l][0] for l in labels], rotation=45,
                    ha="right", rotation_mode="anchor", fontsize=S.T_TICK)
for t, l in zip(axh.get_yticklabels(), labels):
    if l in TRIO:
        t.set_color(S.IMMUNE); t.set_fontweight("bold")
for t, l in zip(axh.get_xticklabels(), labels):
    if l in TRIO:
        t.set_color(S.IMMUNE); t.set_fontweight("bold")
for i, l in enumerate(labels):
    axh.text(-0.62, i, NICE[l][1], ha="right", va="center",
             fontsize=S.T_TICK - 1.6,
             color=S.IMMUNE_MID if l in TRIO else S.MUTED)
for sp in axh.spines.values():
    sp.set_visible(False)
axh.tick_params(axis="y", length=0, pad=56)
axh.tick_params(axis="x", length=0, pad=3)
for y in range(len(labels) + 1):
    axh.axhline(y - 0.5, color="white", lw=1.0)
    axh.axvline(y - 0.5, color="white", lw=1.0)

idx = [labels.index(t) for t in TRIO]
lo, hi = min(idx) - 0.5, max(idx) + 0.5
assert max(idx) - min(idx) == 2, "Tex/Tph/Treg are not contiguous in the tree"
axh.add_patch(Rectangle((lo, lo), hi - lo, hi - lo, fill=False,
                        edgecolor=S.IMMUNE, lw=1.8, zorder=5))
axh.annotate("one cluster\nat k = 3–5",
             xy=(hi, (lo + hi) / 2), xytext=(12, 0),
             textcoords="offset points", fontsize=S.T_FOOT,
             color=S.IMMUNE, fontweight="bold", ha="left", va="center",
             linespacing=1.5, annotation_clip=False)

cb = fig.colorbar(im, cax=axc)
cb.outline.set_visible(False)
cb.set_ticks([-0.6, -0.3, 0, 0.3, 0.6])
axc.tick_params(labelsize=S.T_TICK - 0.8, length=0, pad=3)
axc.set_title("Pearson r", fontsize=S.T_FOOT, color=S.MUTED, pad=7)

S.panel(axh, "a", "Co-variation among T and NK states",
        extra="579 units · 50 sources · 22 cancers", x0=-0.53)

# ================================================================= panel b =
axb = fig.add_axes([0.640, 0.690, 0.300, 0.165])
S.panel(axb, "b", "Malignant MHC-II", extra="partial r given Tex")

rows = [("Atlas", "468 units · 45 sources", 0.13029192, 0.03050808),
        ("Colorectal", "49 units · 4 sources", 0.19016068, 0.10580631)]
ypos = [1, 0]
for y, (name, sub, tph, treg) in zip(ypos, rows):
    axb.plot([treg, tph], [y, y], color=S.IMMUNE_PALE, lw=3.2, zorder=1,
             solid_capstyle="round")
    axb.scatter([tph], [y], s=78, color=S.IMMUNE, zorder=3)
    axb.scatter([treg], [y], s=78, facecolor="white", edgecolor=S.IMMUNE,
                linewidth=1.6, zorder=3)
    S.value_label(axb, tph, y, f"{tph:.3f}", S.IMMUNE, dx=9)
    S.value_label(axb, treg, y, f"{treg:.3f}", S.TEXT, dx=0, dy=13,
                  ha="center", va="bottom", weight="normal")
axb.set_yticks(ypos)
axb.set_yticklabels([f"{name}\n{sub}" for name, sub, _, _ in rows],
                    fontsize=S.T_TICK, linespacing=1.5)
axb.set_ylim(-0.65, 1.65)
axb.set_xlim(0, 0.40)
axb.set_xticks([0, 0.1, 0.2, 0.3, 0.4])
axb.axvline(0, color=S.RULE, lw=1.0)
axb.set_xlabel("Partial r given Tex")
S.tidy(axb, left=False, bottom=True, grid="x")
axb.tick_params(axis="y", length=0, pad=8)

axb.scatter([], [], s=78, color=S.IMMUNE, label="Tph-like CD4  (CXCL13)")
axb.scatter([], [], s=78, facecolor="white", edgecolor=S.IMMUNE, linewidth=1.6,
            label="Treg  (FOXP3)")
leg = axb.legend(loc="upper left", bbox_to_anchor=(0.015, -0.40), ncol=2,
                 handletextpad=0.5, columnspacing=2.0, fontsize=S.T_TICK)
for t in leg.get_texts():
    t.set_color(S.INK)

# ================================================================= panel c =
axe = fig.add_axes([0.640, 0.215, 0.300, 0.300])
S.panel(axe, "c", "Remodelling factor",
        extra="T/NK-free fit · 556 units")

load = remodel.reindex(corr.index).sort_values()
cols = [S.IMMUNE if i in TRIO else S.NEUTRAL_MID for i in load.index]
yp = np.arange(len(load))
axe.barh(yp, load.values, color=cols, height=0.66, zorder=3)
axe.set_yticks(yp)
axe.set_yticklabels([NICE[i][0] for i in load.index], fontsize=S.T_TICK - 1.0)
for t, i in zip(axe.get_yticklabels(), load.index):
    if i in TRIO:
        t.set_color(S.IMMUNE); t.set_fontweight("bold")
for y, i in zip(yp, load.index):
    v = load[i]
    if i in TRIO:
        S.value_label(axe, v, y, f"{v:+.3f}", S.IMMUNE, dx=7,
                      size=S.T_TICK - 1.0)
axe.axvline(0, color=S.TEXT, lw=0.9, zorder=4)
axe.set_xlim(-0.38, 0.47)
axe.set_xticks([-0.2, 0, 0.2, 0.4])
axe.set_xlabel("Loading on the remodelling factor")
axe.set_ylim(-0.8, len(load) - 0.2)
S.tidy(axe, left=False, bottom=True, grid="x")
axe.tick_params(axis="y", length=0, pad=6)

S.footnote(fig,
           "Source-centred log-ratios. The two expression comparisons use atlas "
           "labels and different eligible subsets; loadings are read within the "
           "T/NK-free fit only.")

fig.savefig(os.path.join(OUT, "Fig3.png"), dpi=S.DPI, facecolor=S.PAPER)
print("wrote Fig3.png")
