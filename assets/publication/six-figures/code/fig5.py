"""Figure 5 - An endothelial-mural niche recurs in every profiled cancer type."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
import style as S

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = S.data_dir()
OUT = os.environ.get("FIG_OUT", os.path.join(HERE, "out"))
os.makedirs(OUT, exist_ok=True)

adj = pd.read_csv(os.path.join(SRC, "adjacency.tsv"), sep="\t")
mods = pd.read_csv(os.path.join(SRC, "modules.tsv"), sep="\t", index_col=0)
axes_df = pd.read_csv(os.path.join(SRC, "axes.csv"))

PAIRS = [("Endothelial", "Mural"), ("B", "CD4T"), ("CD4T", "DC"),
         ("CD4T", "CD8T"), ("CD8T", "DC"), ("CD4T", "NK_ILC"),
         ("CD8T", "NK_ILC"), ("Mono_Mac", "DC"), ("Plasma", "CD4T")]
key = adj.set_index(["a", "b"])
rows = [(f"{a} · {b}".replace("NK_ILC", "NK/ILC").replace("Mono_Mac", "Mono/Mac"),
         key.loc[(a, b), "med50"], key.loc[(a, b), "med_ring"],
         int(key.loc[(a, b), "n_cancer"]), a == "Endothelial")
        for a, b in PAIRS]
rows.sort(key=lambda r: r[1])

fig = S.figure(1380)
S.title(fig, "05", "An endothelial–mural niche recurs in every profiled cancer type")
S.scale_ribbon(fig, "contact", x=0.718, w=0.260)

# ================================================================= panel a =
axa = fig.add_axes([0.148, 0.560, 0.282, 0.265])
S.panel(axa, "a", "Proximity within 50 µm", extra="seven cancer types")
y = np.arange(len(rows))
cols = [S.VASCULAR if r[4] else S.NEUTRAL_MID for r in rows]
axa.barh(y, [r[1] for r in rows], color=cols, height=0.62, zorder=3)
axa.scatter([r[2] for r in rows], y, marker="|", s=170, linewidth=1.6,
            color=S.TEXT, zorder=4)
for yy, r in zip(y, rows):
    if r[4]:
        S.value_label(axa, r[1], yy, f"{r[1]:.2f}", S.VASCULAR, dx=8)
        axa.annotate("highest of the nine pairs,\nin all 7 cancer types",
                     xy=(r[1], yy), xytext=(52, 2), textcoords="offset points",
                     fontsize=S.T_FOOT, color=S.VASCULAR, fontweight="bold",
                     va="center", ha="left", linespacing=1.5,
                     annotation_clip=False)
axa.set_yticks(y)
axa.set_yticklabels([r[0] for r in rows], fontsize=S.T_TICK)
for t, r in zip(axa.get_yticklabels(), rows):
    if r[4]:
        t.set_color(S.VASCULAR); t.set_fontweight("bold")
axa.set_xlim(0, 0.70)
axa.set_xlabel("Median log$_2$ proximity enrichment")
axa.set_ylim(-0.7, len(rows) - 0.3)
S.tidy(axa, left=False, bottom=True, grid="x")
axa.tick_params(axis="y", length=0, pad=6)

# ================================================================= panel b =
axb = fig.add_axes([0.640, 0.560, 0.300, 0.265])
S.panel(axb, "b", "Endothelial and mural niches", extra="three modules")
sm = ["SM04", "SM09", "SM10"]
endo = mods.loc[sm, "e_Endothelial"].values
mur = mods.loc[sm, "e_Mural"].values
x = np.arange(len(sm))
w = 0.34
axb.bar(x - w / 2, endo, w, color=S.VASCULAR, label="Endothelial", zorder=3)
axb.bar(x + w / 2, mur, w, color=S.VASCULAR_MID, label="Mural", zorder=3)
for xx, v in zip(x - w / 2, endo):
    axb.annotate(f"{v:.2f}", (xx, v), xytext=(0, 4), textcoords="offset points",
                 ha="center", va="bottom", fontsize=S.T_TICK - 1, color=S.TEXT)
for xx, v in zip(x + w / 2, mur):
    axb.annotate(f"{v:.2f}", (xx, v), xytext=(0, 4), textcoords="offset points",
                 ha="center", va="bottom", fontsize=S.T_TICK - 1, color=S.TEXT)
axb.set_xticks(x)
axb.set_xticklabels(sm, fontsize=S.T_TICK)
axb.set_ylabel("Class enrichment (standardised)")
axb.set_ylim(0, max(endo.max(), mur.max()) * 1.22)
S.tidy(axb, left=True, bottom=True, grid="y")
axb.tick_params(axis="x", length=0, pad=6)
leg = axb.legend(loc="upper right", fontsize=S.T_TICK, handlelength=1.1,
                 handletextpad=0.5, ncol=2, columnspacing=1.4)
for t in leg.get_texts():
    t.set_color(S.INK)

# ================================================================= panel c =
axc = fig.add_axes([0.148, 0.185, 0.282, 0.195])
S.panel(axc, "c", "Regional abundance", extra="range of settings")
cr = [("Breast + RCC", 0.443, 0.569, S.VASCULAR),
      ("Melanoma", 0.197, 0.635, S.VASCULAR_MID)]
yp = [1, 0]
for yy, (name, lo, hi, col) in zip(yp, cr):
    axc.plot([lo, hi], [yy, yy], color=col, lw=3.4, solid_capstyle="round",
             zorder=3)
    axc.scatter([lo, hi], [yy, yy], s=70, color=col, zorder=4)
    S.value_label(axc, lo, yy, f"{lo:.3f}", S.TEXT, dx=-9, ha="right",
                  weight="normal")
    S.value_label(axc, hi, yy, f"{hi:.3f}", col, dx=9)
axc.set_yticks(yp)
axc.set_yticklabels([c[0] for c in cr], fontsize=S.T_TICK)
for t in axc.get_yticklabels():
    t.set_color(S.INK)
axc.set_xlim(0, 0.80)
axc.set_ylim(-1.15, 1.6)
axc.set_xlabel("Partial ρ")
S.tidy(axc, left=False, bottom=True, grid="x")
axc.tick_params(axis="y", length=0, pad=6)
axc.annotate("positive in every section and setting tested",
             xy=(0.0, -0.72), xycoords=("axes fraction", "data"),
             fontsize=S.T_FOOT, color=S.VASCULAR, fontweight="bold",
             ha="left", va="center", annotation_clip=False)

# ================================================================= panel d =
axd = fig.add_axes([0.640, 0.185, 0.300, 0.195])
S.panel(axd, "d", "Expression across atlas units",
        extra="bootstrap intervals")
sel = axes_df[axes_df["ligand"].isin(["VEGFA", "ANGPT2"])].reset_index(drop=True)
yp = [1, 0]
for yy, (_, r) in zip(yp, sel.iterrows()):
    axd.plot([r["low"], r["high"]], [yy, yy], color=S.NEUTRAL, lw=1.6,
             zorder=2, solid_capstyle="round")
    axd.scatter([r["r"]], [yy], s=r["units"] / 2.4, color=S.VASCULAR, zorder=3)
    S.value_label(axd, r["r"], yy, f"{r['r']:+.2f}", S.VASCULAR, dx=0, dy=15,
                  ha="center", va="bottom")
axd.set_yticks(yp)
axd.set_yticklabels([f"{r['ligand']} · {r['receptor']}\n"
                     f"{int(r['units'])} units · {int(r['sources'])} sources"
                     for _, r in sel.iterrows()], fontsize=S.T_TICK,
                    linespacing=1.5)
for t in axd.get_yticklabels():
    t.set_color(S.INK)
axd.axvline(0, color=S.TEXT, lw=0.9, zorder=1)
axd.set_xlim(-0.62, 0.38)
axd.set_ylim(-0.6, 1.6)
axd.set_xlabel("Expression correlation")
S.tidy(axd, left=False, bottom=True, grid="x")
axd.tick_params(axis="y", length=0, pad=8)
S.footnote(fig,
           "Regional abundance is distinct from cell contact. "
           "Ticks in a mark the same pair in the 15\u201350 µm annulus; marker size "
           "in d follows eligible units. Expression correlations do not "
           "establish signalling.")

fig.savefig(os.path.join(OUT, "Fig5.png"), dpi=S.DPI, facecolor=S.PAPER)
print("wrote Fig5.png")
