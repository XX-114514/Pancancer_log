"""Figure 2 - Composition and geometry: two independent views."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, PathPatch
from matplotlib.path import Path
import style as S

HERE = os.path.dirname(os.path.abspath(__file__))
PUB = os.path.dirname(S.data_dir())
SRC = S.data_dir()
OUT = os.environ.get("FIG_OUT", os.path.join(HERE, "out"))
os.makedirs(OUT, exist_ok=True)

W = pd.read_csv(os.path.join(SRC, "W.csv"), index_col=0)
enrich = pd.read_csv(os.path.join(SRC, "enrich.csv"), index_col=0)
mods = pd.read_csv(os.path.join(SRC, "modules.tsv"), sep="\t", index_col=0)
edges = pd.read_csv(os.path.join(SRC, "edges.csv"))
key = pd.read_csv(os.path.join(PUB, "preprint-v4",
                               "Table_S3_Figure1_identity_number_key.tsv"),
                  sep="\t").set_index("identity")

LINEAGES = ["B", "Plasma", "CD4T", "CD8T", "ILC", "Myeloid",
            "Endothelial", "Stromal"]
LIN_COL = {"B": "#2285bc", "Plasma": "#6dbeec", "CD4T": "#33b18f",
           "CD8T": "#41925c", "ILC": "#cc79a7", "Myeloid": "#eab02d",
           "Endothelial": "#d86b14", "Stromal": "#9286bb"}
LIN_SHORT = {"B": "B", "Plasma": "Plasma", "CD4T": "CD4 T", "CD8T": "CD8 T",
             "ILC": "NK/ILC", "Myeloid": "Myeloid",
             "Endothelial": "Endothelial", "Stromal": "Stromal"}

CANCER = {
    "Acral_melanoma": "Acral mel.", "Basal_cell_carcinoma": "BCC",
    "Bladder_cancer": "Bladder", "Breast_cancer": "Breast",
    "Cervical_cancer": "Cervical", "Colorectal_cancer": "Colorectal",
    "Cutaneous_melanoma": "Cutaneous mel.", "Diffuse_glioma": "Glioma",
    "Endometrial_cancer": "Endometrial", "Esophageal_cancer": "Esophageal",
    "Gastric_cancer": "Gastric",
    "Head_and_neck_squamous_cell_carcinoma": "HNSCC",
    "Hepatocellular_carcinoma": "HCC",
    "Intrahepatic_cholangiocarcinoma": "iCCA",
    "Mesothelioma": "Mesothelioma", "NSCLC": "NSCLC",
    "Nasopharyngeal_carcinoma": "NPC", "Osteosarcoma": "Osteosarcoma",
    "Ovarian_cancer": "Ovarian",
    "Pancreatic_ductal_adenocarcinoma": "PDAC",
    "Pancreatic_neuroendocrine_tumor": "PanNET",
    "Papillary_thyroid_carcinoma": "PTC", "Prostate_cancer": "Prostate",
    "Renal_cell_carcinoma": "RCC", "Renal_medullary_carcinoma": "RMC",
    "Soft_tissue_sarcoma": "Soft tissue sarc.", "Uveal_melanoma": "Uveal mel.",
}

IMMUNE_IDS = ["CD4T_Tfh-like_CXCL13", "CD4T_Treg_FOXP3", "CD8T_Tex_LAG3"]
VASC_IDS = ["Endo_tip_ESM1", "Str_Pericyte_RGS5"]

# identities ordered by lineage, then by their Figure 1 number
ident = [i for lin in LINEAGES
         for i in key[key["major"] == lin].sort_values("number").index
         if i in W.index]
Wm = (W.loc[ident] * 100).T                      # modules x identities, %
Wm.index = [f"RM{int(c[2:]):02d}" for c in Wm.index]
pos = np.arange(len(ident))
centroid = (Wm.values * pos).sum(1) / np.maximum(Wm.values.sum(1), 1e-9)
Wm = Wm.iloc[np.argsort(centroid)]
MOD_ORDER = list(Wm.index)

fig = S.figure(2150)
S.title(fig, "02", "Composition and geometry: two independent views")

# ================================================================= panel a =
axa = fig.add_axes([0.072, 0.690, 0.868, 0.150])
axl = fig.add_axes([0.072, 0.845, 0.868, 0.014])   # lineage band
im = axa.imshow(Wm.values, cmap=S.SEQ_NEUTRAL, aspect="auto",
                vmin=0, vmax=np.percentile(Wm.values, 99.4))
axa.set_yticks(range(len(Wm)))
axa.set_yticklabels(Wm.index, fontsize=S.T_TICK - 1)
axa.set_xticks(range(len(ident)))
axa.set_xticklabels([int(key.loc[i, "number"]) for i in ident],
                    fontsize=S.T_TICK - 2.2)
for t, i in zip(axa.get_xticklabels(), ident):
    if i in IMMUNE_IDS:
        t.set_color(S.IMMUNE); t.set_fontweight("bold")
    elif i in VASC_IDS:
        t.set_color(S.VASCULAR); t.set_fontweight("bold")
for sp in axa.spines.values():
    sp.set_visible(False)
axa.tick_params(length=0, pad=4)
for i, name in enumerate(ident):
    if name in IMMUNE_IDS or name in VASC_IDS:
        col = S.IMMUNE if name in IMMUNE_IDS else S.VASCULAR
        axa.add_patch(Rectangle((i - 0.5, -0.5), 1, len(Wm), fill=False,
                                edgecolor=col, lw=1.3, zorder=5))

band = np.array([[LINEAGES.index(key.loc[i, "major"])] for i in ident]).T
for i, name in enumerate(ident):
    axl.add_patch(Rectangle((i, 0), 1, 1,
                            color=LIN_COL[key.loc[name, "major"]], lw=0))
axl.set_xlim(0, len(ident)); axl.set_ylim(0, 1)
axl.set_axis_off()
start = 0
for lin in LINEAGES:
    n = sum(1 for i in ident if key.loc[i, "major"] == lin)
    axl.text(start + n / 2, 1.6, LIN_SHORT[lin], ha="center", va="bottom",
             fontsize=S.T_FOOT - 0.6, color=LIN_COL[lin], fontweight="bold")
    start += n

cax = fig.add_axes([0.950, 0.690, 0.007, 0.150])
cb = fig.colorbar(im, cax=cax); cb.outline.set_visible(False)
cax.tick_params(labelsize=S.T_TICK - 1.5, length=0, pad=3)
cax.set_title("%", fontsize=S.T_FOOT, color=S.MUTED, pad=6)
S.panel(axa, "a", "Identity weights in the 15 composition modules",
        extra="share of module loading", dy=34)

# ================================================================= panel b =
axb = fig.add_axes([0.072, 0.445, 0.500, 0.165])
E = enrich.copy()
E.columns = [f"RM{int(c[2:]):02d}" for c in E.columns]
E = (E.loc[:, MOD_ORDER] * 100).T
imb = axb.imshow(E.values, cmap=S.SEQ_NEUTRAL, aspect="auto",
                 vmin=0, vmax=np.percentile(E.values, 99))
axb.set_yticks(range(len(E))); axb.set_yticklabels(E.index,
                                                   fontsize=S.T_TICK - 1)
axb.set_xticks(range(E.shape[1]))
axb.set_xticklabels([CANCER[c] for c in enrich.index], rotation=45,
                    ha="right", rotation_mode="anchor", fontsize=S.T_TICK - 1.6)
for sp in axb.spines.values():
    sp.set_visible(False)
axb.tick_params(length=0, pad=4)
cax2 = fig.add_axes([0.582, 0.445, 0.007, 0.165])
cb2 = fig.colorbar(imb, cax=cax2); cb2.outline.set_visible(False)
cax2.tick_params(labelsize=S.T_TICK - 1.5, length=0, pad=3)
cax2.set_title("%", fontsize=S.T_FOOT, color=S.MUTED, pad=6)
S.panel(axb, "b", "Mean relative activity", extra="27 cancer labels")

# ================================================================= panel c =
axc = fig.add_axes([0.690, 0.445, 0.250, 0.165])
classes = ["B", "Plasma", "CD4T", "CD8T", "NK_ILC", "Mono_Mac", "DC", "Mast",
           "Neutrophil", "Endothelial", "Fibroblast", "Mural", "Parenchyma"]
sm = [f"SM{i:02d}" for i in range(1, 11)]
Z = mods.loc[sm, [f"e_{c}" for c in classes]].values
Z = np.clip(Z, 0, None)
imc = axc.imshow(Z, cmap=S.SEQ_NEUTRAL, aspect="auto", vmin=0,
                 vmax=np.percentile(Z, 99))
axc.set_yticks(range(len(sm))); axc.set_yticklabels(sm, fontsize=S.T_TICK - 1)
axc.set_xticks(range(len(classes)))
axc.set_xticklabels([c.replace("_", "/") for c in classes], rotation=45,
                    ha="right", rotation_mode="anchor", fontsize=S.T_TICK - 1.6)
for t, c in zip(axc.get_xticklabels(), classes):
    if c in ("Endothelial", "Mural"):
        t.set_color(S.VASCULAR); t.set_fontweight("bold")
for i, c in enumerate(classes):
    if c in ("Endothelial", "Mural"):
        axc.add_patch(Rectangle((i - 0.5, -0.5), 1, len(sm), fill=False,
                                edgecolor=S.VASCULAR, lw=1.3, zorder=5))
for sp in axc.spines.values():
    sp.set_visible(False)
axc.tick_params(length=0, pad=4)
cax3 = fig.add_axes([0.950, 0.445, 0.007, 0.165])
cb3 = fig.colorbar(imc, cax=cax3); cb3.outline.set_visible(False)
cax3.tick_params(labelsize=S.T_TICK - 1.5, length=0, pad=3)
cax3.set_title("log$_2$", fontsize=S.T_FOOT, color=S.MUTED, pad=6)
S.panel(axc, "c", "Spatial enrichment",
        extra="10 modules")

# ================================================================= panel d =
axd = fig.add_axes([0.262, 0.045, 0.290, 0.275])
axd.set_aspect("equal"); axd.set_axis_off()
axd.set_xlim(-1.32, 1.32); axd.set_ylim(-1.32, 1.32)
n = len(ident)
ang = {name: np.pi / 2 - 2 * np.pi * i / n for i, name in enumerate(ident)}
xy = {k: (np.cos(a), np.sin(a)) for k, a in ang.items()}

HIGH = {("CD4T_Tfh-like_CXCL13", "CD8T_Tex_LAG3"): S.IMMUNE,
        ("CD4T_Treg_FOXP3", "CD8T_Tex_LAG3"): S.IMMUNE,
        ("Endo_tip_ESM1", "Str_Pericyte_RGS5"): S.VASCULAR}
for _, e in edges.iterrows():
    a, b = e["subCluster1"], e["subCluster2"]
    if a not in xy or b not in xy:
        continue
    col = HIGH.get((a, b)) or HIGH.get((b, a))
    p0, p2 = np.array(xy[a]), np.array(xy[b])
    ctrl = (p0 + p2) * 0.12
    path = Path([p0, ctrl, p2], [Path.MOVETO, Path.CURVE3, Path.CURVE3])
    axd.add_patch(PathPatch(path, fill=False,
                            edgecolor=col or S.NEUTRAL_MID,
                            lw=3.0 if col else 0.9,
                            alpha=1.0 if col else 0.75,
                            zorder=4 if col else 2))
    if col:
        tt = 0.30 if (a, b) == ("CD4T_Tfh-like_CXCL13", "CD8T_Tex_LAG3") else 0.70
        mid = ((1 - tt) ** 2) * p0 + 2 * (1 - tt) * tt * ctrl + (tt ** 2) * p2
        axd.text(mid[0], mid[1], f"r = {e['correlation']:.2f}", color=col,
                 fontsize=S.T_FOOT - 0.5, fontweight="bold",
                 ha="center", va="center", zorder=6,
                 bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="none"))
for name in ident:
    x, y = xy[name]
    big = name in IMMUNE_IDS or name in VASC_IDS
    axd.scatter([x], [y], s=72 if big else 34,
                color=LIN_COL[key.loc[name, "major"]],
                edgecolor="white", linewidth=0.8, zorder=5)
    a = ang[name]
    axd.text(1.11 * np.cos(a), 1.11 * np.sin(a), str(int(key.loc[name, "number"])),
             ha="center", va="center", fontsize=S.T_TICK - 2.4,
             fontweight="bold" if big else "normal",
             color=(S.IMMUNE if name in IMMUNE_IDS else
                    S.VASCULAR if name in VASC_IDS else S.MUTED))
S.panel(axd, "d", "Co-variation among the 44 identities",
        extra=None, x0=-0.10, dy=4)

labels = [("16", "Tex", S.IMMUNE), ("9", "Tph-like CD4", S.IMMUNE),
          ("11", "Treg", S.IMMUNE), ("35", "Tip endothelium", S.VASCULAR),
          ("43", "Pericyte", S.VASCULAR)]
for i, (num, nm, col) in enumerate(labels):
    y = 0.255 - i * 0.030
    fig.text(0.620, y, num, fontsize=S.T_TICK, fontweight="bold", color=col,
             ha="right", va="center")
    fig.text(0.634, y, nm, fontsize=S.T_TICK, color=S.INK, va="center")
fig.text(0.620, 0.295, "the two nominated associations", fontsize=S.T_FOOT,
         color=S.MUTED, ha="left", va="center")

S.footnote(fig,
           "Edges are positive reference correlations (r > 0.20, FDR ≤ 0.05). "
           "Composition modules and spatial modules were fitted separately; "
           "numbers follow Figure 1.")

fig.savefig(os.path.join(OUT, "Fig2.png"), dpi=S.DPI, facecolor=S.PAPER)
print("wrote Fig2.png")
