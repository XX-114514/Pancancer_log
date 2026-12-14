"""Figure 5f-5g: parameterisation dependence and de novo recovery in the frozen release.

Reads three source tables written from the 14 December atlas-only run and emits
figures/param-recovery.pdf at the body width of 500 pt, in the idiom of draw.py.
Usage: python3 draw_param.py [project root]
"""
import csv, json, sys
from pathlib import Path
import matplotlib
matplotlib.use("pdf")
matplotlib.rcParams.update({
    "pdf.fonttype": 42,
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
})
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else ".")
DATA = ROOT / "data"
P = json.load(open(ROOT / "paper_palette.json"))
ink, grey, rule, bg = P["neutral"].values()
teal = P["parent"]["CD8T"]
blue = P["parent"]["B"]
red = P["parent"]["Endothelial"]


def tsv(name):
    return list(csv.DictReader(open(DATA / name), delimiter="\t"))


edges = {r["pair"]: r for r in tsv("atlas_param_edges.tsv")}
cocl = {r["pair"]: float(r["cocluster_freq_k4"]) for r in tsv("atlas_cocluster.tsv")}
designs = tsv("atlas_designs.tsv")

M = [l.split("\t") for l in (DATA / "atlas_corr_matrix.tsv").read_text().splitlines() if l]
nodes = M[0][1:]
corr = {r[0]: {n: float(v) for n, v in zip(nodes, r[1:])} for r in M[1:]}

SHORT = {
    "CD4T_naive_CCR7": "CD4 naive", "CD4T_Tm_IL7R": "CD4 memory",
    "CD4T_Treg_FOXP3": "Treg", "CD4T_Tfh-like_CXCL13": "Tph",
    "CD4T_prolif_MKI67": "CD4 cycling", "CD8T_naive_CCR7": "CD8 naive",
    "CD8T_Tem_GZMK": "CD8 Tem GZMK", "CD8T_Tex_LAG3": "Tex",
    "CD8T_Temra_GZMH": "CD8 Temra", "CD8T_prolif_MKI67": "CD8 cycling",
    "ILC_NK-CD56dim_FCGR3A": "NK CD56dim", "ILC_NK-CD56bright_XCL1": "NK CD56bright",
}
TRIPLET = {"Tex", "Treg", "Tph"}


def average_linkage(labels, dist):
    clusters = {i: [l] for i, l in enumerate(labels)}
    merges, nxt = [], len(labels)
    while len(clusters) > 1:
        best, pair = None, None
        for a in clusters:
            for b in clusters:
                if a >= b:
                    continue
                d = sum(dist[x][y] for x in clusters[a] for y in clusters[b])
                d /= len(clusters[a]) * len(clusters[b])
                if best is None or d < best:
                    best, pair = d, (a, b)
        a, b = pair
        merges.append((a, b, best))
        clusters[nxt] = clusters.pop(a) + clusters.pop(b)
        nxt += 1
    return merges


dist = {a: {b: 1.0 - corr[a][b] for b in nodes} for a in nodes}
merges = average_linkage(nodes, dist)

members = {i: [n] for i, n in enumerate(nodes)}
nxt = len(nodes)
for a, b, h in merges:
    members[nxt] = members[a] + members[b]
    nxt += 1
leaves = members[nxt - 1]
pos = {n: i for i, n in enumerate(leaves)}

W, H = 500 / 72, 430 / 72
fig = plt.figure(figsize=(W, H))


def head(y, ch, t):
    fig.text(0.012, y, ch, size=12, color=teal, weight="bold")
    fig.text(0.050, y, t, size=11, color=ink, weight="bold")
    fig.lines.append(Line2D([0.012, 0.986], [y - 0.014, y - 0.014],
                            transform=fig.transFigure, color=rule, lw=0.6))


# -------------------------------------------------------------------- panel f
head(0.962, "f", "The same units under four compositional parameterisations")

axf = fig.add_axes([0.215, 0.790, 0.495, 0.140])
PIPES = [("compartment_proportion_raw", "compartment fraction", blue, False),
         ("compartment_proportion_source_centred", "compartment fraction, source-centred", blue, True),
         ("CLR_12node_raw", "centred log-ratio", red, False),
         ("CLR_12node_source_centred", "centred log-ratio, source-centred", red, True)]
PAIRS = [("Tex_Tph", "Tex – Tph"), ("Tex_Treg", "Tex – Treg"), ("Treg_Tph", "Treg – Tph")]

for j, (key, lab) in enumerate(PAIRS):
    y = len(PAIRS) - 1 - j
    vals = [float(edges[key][p]) for p, *_ in PIPES]
    axf.plot([min(vals), max(vals)], [y, y], color=bg, lw=3, zorder=1, solid_capstyle="round")
    for (p, _, col, filled), v in zip(PIPES, vals):
        axf.plot(v, y, "o", ms=6.5, mfc=(col if filled else "white"), mec=col, mew=1.3, zorder=3)
axf.axvline(0, color=grey, lw=0.6)
axf.set_xlim(-0.03, 0.56)
axf.set_ylim(-0.55, 2.55)
axf.set_yticks(range(len(PAIRS) - 1, -1, -1))
axf.set_yticklabels([l for _, l in PAIRS], size=9, color=ink)
axf.set_xticks([0, 0.1, 0.2, 0.3, 0.4, 0.5])
axf.tick_params(axis="x", labelsize=8, colors=grey, length=3)
axf.tick_params(axis="y", length=0)
for s in ("top", "right", "left"):
    axf.spines[s].set_visible(False)
axf.spines["bottom"].set_color(rule)
axf.set_xlabel("Pearson r between states, 579 units from 50 sources", size=8.5, color=grey, labelpad=2)

fig.text(0.742, 0.938, "source-centred,", size=8, color=grey)
fig.text(0.742, 0.921, "fraction to log-ratio", size=8, color=grey)
for j, (key, lab) in enumerate(PAIRS):
    lo = float(edges[key]["compartment_proportion_source_centred"])
    hi = float(edges[key]["CLR_12node_source_centred"])
    em = key == "Treg_Tph"
    fig.text(0.742, 0.905 - j * 0.0452, f"{lo:.3f} to {hi:.3f}", size=9,
             color=red if em else ink, weight="bold" if em else "normal", va="center")

for i, (_, lab, col, filled) in enumerate(PIPES):
    x = 0.055 + (i % 2) * 0.470
    y = 0.722 - (i // 2) * 0.026
    fig.lines.append(Line2D([x], [y + 0.004], transform=fig.transFigure, marker="o", ms=6,
                            mfc=(col if filled else "white"), mec=col, mew=1.3, ls=""))
    fig.text(x + 0.018, y, lab, size=8, color=ink)

fig.text(0.012, 0.662,
         "Treg and Tph share the CD4⁺ denominator. Removing it reverses which of the three "
         "pairs is the strongest.", size=8.5, color=grey)

# -------------------------------------------------------------------- panel g
head(0.620, "g", "De novo recovery of the triplet within the frozen release")

axg = fig.add_axes([0.065, 0.300, 0.330, 0.275])
cur = {i: (pos[nodes[i]], 0.0) for i in range(len(nodes))}
nxt = len(nodes)
for a, b, h in merges:
    xa, ya = cur[a]
    xb, yb = cur[b]
    axg.plot([xa, xa, xb, xb], [ya, h, h, yb], color=grey, lw=0.9)
    cur[nxt] = ((xa + xb) / 2, h)
    nxt += 1
top = max(h for _, _, h in merges)
for n in nodes:
    s = SHORT[n]
    axg.text(pos[n], -0.02 * top, s, rotation=90, ha="center", va="top", size=7.4,
             color=teal if s in TRIPLET else grey, weight="bold" if s in TRIPLET else "normal")
axg.set_xlim(-0.7, len(nodes) - 0.3)
axg.set_ylim(0, top * 1.03)
axg.set_xticks([])
axg.tick_params(axis="y", labelsize=7.5, colors=grey, length=3)
for s in ("top", "right", "bottom"):
    axg.spines[s].set_visible(False)
axg.spines["left"].set_color(rule)
axg.set_ylabel("1 − r, average linkage", size=8, color=grey, labelpad=2)

axc = fig.add_axes([0.520, 0.425, 0.150, 0.125])
CC = [("CD8T_Tex_LAG3|CD4T_Tfh-like_CXCL13", "Tex – Tph"),
      ("CD8T_Tex_LAG3|CD4T_Treg_FOXP3", "Tex – Treg"),
      ("CD4T_Treg_FOXP3|CD4T_Tfh-like_CXCL13", "Treg – Tph")]
for j, (k, lab) in enumerate(CC):
    y = len(CC) - 1 - j
    axc.barh(y, cocl[k], height=0.5, color=teal, zorder=2)
    axc.text(cocl[k] - 0.025, y, f"{cocl[k]:.3f}", ha="right", va="center",
             size=7.4, color="white", weight="bold", zorder=3)
axc.set_xlim(0, 1.0)
axc.set_ylim(-0.55, len(CC) - 0.45)
axc.set_yticks(range(len(CC) - 1, -1, -1))
axc.set_yticklabels([l for _, l in CC], size=8, color=ink)
axc.set_xticks([0, 0.5, 1])
axc.tick_params(axis="x", labelsize=7.5, colors=grey, length=3)
axc.tick_params(axis="y", length=0)
for s in ("top", "right", "left"):
    axc.spines[s].set_visible(False)
axc.spines["bottom"].set_color(rule)
fig.text(0.450, 0.575, "Bootstrap co-clustering, k = 4", size=8,
         color=grey, weight="bold")

fig.text(0.700, 0.575, "Triplet together", size=8.5, color=grey, weight="bold")
ROWS = [("main", "all captures (579)"),
        ("sensB_double_threshold", "doubled thresholds (364)"),
        ("sensA_whole_tissue", "whole tissue only (268)")]
axt = fig.add_axes([0.878, 0.432, 0.105, 0.100], frameon=False)
axt.set_xlim(-0.5, 2.5)
axt.set_ylim(-0.6, 2.6)
axt.set_xticks([])
axt.set_yticks([])
for i, k in enumerate(("3", "4", "5")):
    fig.text(0.895 + i * 0.0435, 0.545, "k=" + k, size=7.4, color=grey, ha="center")
for j, (d, lab) in enumerate(ROWS):
    fig.text(0.700, 0.513 - j * 0.0335, lab, size=7.6, color=ink)
    for i, k in enumerate(("3", "4", "5")):
        r = next(x for x in designs if x["design"] == d and x["k"] == k)
        together = r["triplet_same_cluster"] == "True"
        clean = together and r["controls_excluded"] == "True"
        y = 2 - j
        if clean:
            axt.plot(i, y, "o", ms=5.5, mfc=teal, mec=teal, mew=1.1)
        elif together:
            axt.plot(i, y, "o", ms=5.5, mfc="white", mec=teal, mew=1.1)
        else:
            axt.plot(i, y, "x", ms=5.0, color=grey, mew=1.4)

fig.text(0.700, 0.393, "filled, controls outside the cluster;  open,", size=7.4, color=grey)
fig.text(0.700, 0.369, "a control inside;  cross, Tex detached", size=7.4, color=grey)
fig.text(0.700, 0.327, "Where Tex detaches it joins CD8 Tem GZMK", size=7.4, color=grey)
fig.text(0.700, 0.303, "in the whole-tissue design and the cycling", size=7.4, color=grey)
fig.text(0.700, 0.279, "states at k = 5 in the doubled-threshold one.", size=7.4, color=grey)

fig.text(0.012, 0.045,
         "Centred log-ratios over all twelve T/NK identities, centred within source.", size=8.5, color=grey)
fig.text(0.012, 0.022,
         "Admission rule, transform, clustering criterion and thresholds were fixed before any effect was computed.",
         size=8.5, color=grey)

out = ROOT / "figures" / "param-recovery.pdf"
fig.savefig(out, format="pdf")
print("wrote", out)
