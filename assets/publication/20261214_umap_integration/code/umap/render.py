"""Render paper UMAPs + palette sheet from frozen coordinates (no refit, no downsampling)."""
import json
import sys
from math import cos, pi, sin
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.backends.backend_agg import RendererAgg
from matplotlib.transforms import Bbox
import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import paper_palette as P

DATA = Path(sys.argv[1]); OUT = Path(sys.argv[2]); OUT.mkdir(parents=True, exist_ok=True)
MM = 1 / 25.4
DPI = 600
plt.rcParams.update({
    'font.family': 'sans-serif', 'font.sans-serif': P.FONT, 'font.size': 6.5,
    'axes.titlesize': 7.5, 'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none',
    'figure.facecolor': 'white', 'savefig.facecolor': 'white', 'text.color': P.INK})

Z = np.load(DATA / 'umap_inputs_PRIVATE.npz', allow_pickle=False)
lineage_cats = Z['lineage_cats'].tolist(); cancer_cats = Z['cancer_cats'].tolist()
nodes = Z['nodes'].tolist()
XA, XT = Z['xy_atlas'], Z['xy_tme']
LIN, CAN, NODE = Z['lineage'], Z['cancer'], Z['node']
RNG = np.random.default_rng(20261213)
ORD_A = RNG.permutation(len(XA)); ORD_T = RNG.permutation(len(XT))

PARENTS = list(P.PARENT)
NODE_ORDER = [n for p in PARENTS for n in P.IDENTITY if P.identity_parent(n) == p]
assert NODE_ORDER == nodes and len(NODE_ORDER) == 44, "identity numbering must equal the frozen preprint order"
remap = np.array([NODE_ORDER.index(n) for n in nodes], np.int16)       # npz code -> display order
ID = np.where(NODE >= 0, remap[np.clip(NODE, 0, None)], -1)            # 0..43 in display order
PAR = np.where(ID >= 0, np.array([PARENTS.index(P.identity_parent(n)) for n in NODE_ORDER])[np.clip(ID, 0, None)], -1)
CC = P.cancer_colors(); assert set(CC) == set(cancer_cats)


def rgba(hexes):
    return np.array([matplotlib.colors.to_rgba(h) for h in hexes])


def frame(ax, n):
    ax.set_aspect('equal'); ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    kw = dict(xycoords='axes fraction', arrowprops=dict(arrowstyle='-|>,head_width=.12,head_length=.25', lw=.55, color=P.MUTED))
    ax.annotate('', xy=(.14, .02), xytext=(.02, .02), **kw)
    ax.annotate('', xy=(.02, .14), xytext=(.02, .02), **kw)
    ax.text(.15, .02, 'UMAP1', transform=ax.transAxes, fontsize=5, color=P.MUTED, va='center')
    ax.text(.02, .15, 'UMAP2', transform=ax.transAxes, fontsize=5, color=P.MUTED, ha='center', rotation=90)
    ax.text(.99, .01, f'n = {n:,} cells', transform=ax.transAxes, fontsize=5, color=P.MUTED, ha='right', va='bottom')


def scatter(ax, xy, order, colors, s, alpha=1.0, z=1):
    ax.scatter(xy[order, 0], xy[order, 1], c=colors[order], s=s, lw=0, alpha=alpha, rasterized=True, zorder=z)


def anchors(xy, code, k):
    """Label anchor per category: densest, purest 2D bin (robust for split clusters)."""
    lo, hi = xy.min(0), xy.max(0); bins = 60
    ij = np.clip(((xy - lo) / (hi - lo) * bins).astype(int), 0, bins - 1)
    flat = ij[:, 0] * bins + ij[:, 1]
    tot = np.bincount(flat, minlength=bins * bins)
    out = {}
    for c in range(k):
        m = code == c
        if m.sum() == 0:
            continue
        cnt = np.bincount(flat[m], minlength=bins * bins)
        score = cnt * (cnt / np.maximum(tot, 1))
        b = int(score.argmax()); sel = m & (flat == b)
        out[c] = np.median(xy[sel], axis=0)
    return out


def place_labels(ax, pts, texts, colors, fontsize, bold=True, halo=1.6, pad=.6):
    fig = ax.figure; ax.get_xlim()
    r = RendererAgg(*fig.bbox.size, fig.dpi); occupied = []
    offs = [(0, 0)] + [(rad * cos(a * pi / 6), rad * sin(a * pi / 6)) for rad in range(4, 40, 3) for a in range(12)]
    for c, xy in pts.items():
        t = ax.annotate(texts[c], xy, xytext=(0, 0), textcoords='offset points', ha='center', va='center',
                        fontsize=fontsize, fontweight='bold' if bold else 'normal', color=colors[c], zorder=6,
                        path_effects=[pe.withStroke(linewidth=halo, foreground='white')])
        best = None
        for o in offs:
            t.set_position(o)
            bb = t.get_window_extent(r).padded(r.points_to_pixels(pad))
            if not (ax.bbox.contains(*bb.min) and ax.bbox.contains(*bb.max)):
                continue
            area = sum((x.width * x.height) for x in (Bbox.intersection(bb, q) for q in occupied) if x is not None)
            if best is None or area < best[0]:
                best = (area, o, bb)
            if area == 0:
                break
        _, o, bb = best; t.set_position(o); occupied.append(bb)
        if o != (0, 0):
            ax.annotate('', xy, xytext=o, textcoords='offset points',
                        arrowprops=dict(arrowstyle='-', lw=.4, color=P.MUTED, shrinkA=0, shrinkB=0), zorder=5)


def darker(h, t=-.25):
    return P._shade(h, t)


# ---------------- panels ----------------
def panel_atlas_lineage(ax, s):
    order = ['Malignant', 'T_NK', 'B_plasma', 'myeloid', 'endothelial', 'stromal',
             'epithelial_nonmalignant', 'melanocytic_nonmalignant', 'unresolved']
    cols = rgba([P.ATLAS[lineage_cats[i]][1] for i in range(len(lineage_cats))])
    scatter(ax, XA, ORD_A, cols[LIN], s)
    frame(ax, len(XA))
    minor = ['epithelial_nonmalignant', 'melanocytic_nonmalignant', 'unresolved']
    pts = {k: v for k, v in anchors(XA, LIN, len(lineage_cats)).items() if lineage_cats[k] not in minor}
    for j, c in enumerate(minor):
        y = .985 - j * .042
        ax.scatter([.725], [y], s=14, c=[P.ATLAS[c][1]], transform=ax.transAxes, lw=0, clip_on=False)
        ax.text(.745, y, P.ATLAS[c][0], transform=ax.transAxes, fontsize=5.2, va='center', color=P.INK)
    texts = {i: P.ATLAS[c][0] for i, c in enumerate(lineage_cats)}
    tc = {i: darker(P.ATLAS[c][1], -.35 if c != 'Malignant' else -.55) for i, c in enumerate(lineage_cats)}
    place_labels(ax, pts, texts, tc, 6.2)
    return order


def panel_atlas_cancer(ax, s, legend_ax=None):
    cols = rgba([CC[c] for c in cancer_cats])
    scatter(ax, XA, ORD_A, cols[CAN], s)
    frame(ax, len(XA))
    if legend_ax is not None:
        cancer_legend(legend_ax)


def cancer_legend(ax, ncol=2, fs=5.3):
    ax.axis('off')
    counts = np.bincount(CAN, minlength=len(cancer_cats))
    rows = []
    for g, base, members in P.CANCER_GROUPS:
        rows.append(('h', g, base))
        for m in members:
            rows.append(('i', m, CC[m]))
    per = int(np.ceil(len(rows) / ncol))
    # keep groups intact across columns
    cols, cur = [], []
    for r_ in rows:
        if r_[0] == 'h' and len(cur) >= per - 1 and len(cols) < ncol - 1:
            cols.append(cur); cur = []
        cur.append(r_)
    cols.append(cur)
    short = {'Head and neck squamous cell carcinoma': 'HNSCC', 'Pancreatic ductal adenocarcinoma': 'PDAC',
             'Pancreatic neuroendocrine tumor': 'PanNET', 'Intrahepatic cholangiocarcinoma': 'iCCA',
             'Hepatocellular carcinoma': 'HCC', 'Diffuse large B-cell lymphoma': 'DLBCL',
             'Papillary thyroid carcinoma': 'Papillary thyroid ca.', 'Renal cell carcinoma': 'RCC',
             'Renal medullary carcinoma': 'Renal medullary ca.', 'Nasopharyngeal carcinoma': 'Nasopharyngeal ca.',
             'Basal cell carcinoma': 'Basal cell ca.'}
    lh = 1 / max(len(c) for c in cols)
    for j, cl in enumerate(cols):
        x0 = j / ncol
        for i, (kind, name, col) in enumerate(cl):
            y = 1 - (i + .5) * lh
            if kind == 'h':
                ax.text(x0, y, name, fontsize=fs, fontweight='bold', color=col, va='center', transform=ax.transAxes)
            else:
                ax.scatter([x0 + .03], [y], s=12, c=[col], transform=ax.transAxes, lw=0, clip_on=False)
                n = counts[cancer_cats.index(name)]
                ax.text(x0 + .07, y, f'{short.get(name, name)}', fontsize=fs, va='center', transform=ax.transAxes)


def tme_base(ax, s):
    bd = ID < 0
    ax.scatter(XT[bd, 0], XT[bd, 1], c=P.BACKDROP, s=s, lw=0, rasterized=True, zorder=0)


def panel_tme_parent(ax, s):
    tme_base(ax, s)
    lab = ORD_T[ID[ORD_T] >= 0]
    cols = rgba([P.PARENT[p][1] for p in PARENTS])
    ax.scatter(XT[lab, 0], XT[lab, 1], c=cols[PAR[lab]], s=s, lw=0, rasterized=True, zorder=1)
    frame(ax, int((ID >= 0).sum()))
    m = ID >= 0
    pts = anchors(XT[m], PAR[m], len(PARENTS))
    place_labels(ax, pts, {i: P.PARENT[p][0] for i, p in enumerate(PARENTS)},
                 {i: darker(P.PARENT[p][1], -.3) for i, p in enumerate(PARENTS)}, 6.2)


def panel_tme_identity(ax, s, fs=5.2):
    tme_base(ax, s)
    lab = ORD_T[ID[ORD_T] >= 0]
    cols = rgba([P.IDENTITY[n][1] for n in NODE_ORDER])
    ax.scatter(XT[lab, 0], XT[lab, 1], c=cols[ID[lab]], s=s, lw=0, rasterized=True, zorder=1)
    frame(ax, int((ID >= 0).sum()))
    m = ID >= 0
    pts = anchors(XT[m], ID[m], 44)
    place_labels(ax, pts, {i: str(i + 1) for i in range(44)},
                 {i: darker(P.IDENTITY[n][1], -.45) for i, n in enumerate(NODE_ORDER)}, fs, halo=1.4, pad=2.4)


def identity_key(ax, ncol=4, fs=5.3):
    ax.axis('off')
    counts = np.bincount(ID[ID >= 0], minlength=44)
    groups = [(p, [i for i, n in enumerate(NODE_ORDER) if P.identity_parent(n) == p]) for p in PARENTS]
    # pack parent groups into columns
    col_groups = [[] for _ in range(ncol)]; load = [0] * ncol
    target = (44 + len(groups)) / ncol
    c = 0
    for g in groups:
        if load[c] + len(g[1]) + 1 > target + 2 and c < ncol - 1:
            c += 1
        col_groups[c].append(g); load[c] += len(g[1]) + 1
    lh = 1 / max(load)
    for j, cg in enumerate(col_groups):
        x0 = j / ncol; i = 0
        for p, idx in cg:
            y = 1 - (i + .5) * lh
            ax.text(x0, y, P.PARENT[p][0], fontsize=fs, fontweight='bold', color=darker(P.PARENT[p][1], -.2),
                    va='center', transform=ax.transAxes); i += 1
            for k in idx:
                y = 1 - (i + .5) * lh; n = NODE_ORDER[k]
                ax.scatter([x0 + .012], [y], s=16, c=[P.IDENTITY[n][1]], transform=ax.transAxes, lw=0, clip_on=False)
                ax.text(x0 + .028, y, f'{k+1:>2}', fontsize=fs, va='center', fontweight='bold', transform=ax.transAxes,
                        color=P.INK)
                ax.text(x0 + .058, y, P.IDENTITY[n][0], fontsize=fs, va='center', transform=ax.transAxes)
                ax.text(x0 + .225, y, f'{counts[k]/1e3:,.1f}k', fontsize=fs - .6, va='center', ha='right',
                        color=P.MUTED, transform=ax.transAxes)
                i += 1


def letter(fig, x, y, l, title):
    fig.text(x, y, l, fontsize=10, fontweight='bold', va='top')
    fig.text(x + .025, y - .002, title, fontsize=7.2, fontweight='bold', va='top')


def save(fig, name):
    for ext in ('png', 'pdf'):
        fig.savefig(OUT / f'{name}.{ext}', dpi=DPI)
    plt.close(fig)


# ---------------- composite main figure (180 x 210 mm) ----------------
def composite():
    W, H = 180, 214
    fig = plt.figure(figsize=(W * MM, H * MM))
    ax_a = fig.add_axes([.02, .585, .45, .375]); panel_atlas_lineage(ax_a, .035)
    ax_b = fig.add_axes([.49, .585, .33, .375]); panel_atlas_cancer(ax_b, .035)
    ax_bl = fig.add_axes([.835, .59, .16, .36]); cancer_legend(ax_bl, ncol=1, fs=4.6)
    ax_c = fig.add_axes([.02, .205, .45, .34]); panel_tme_parent(ax_c, .05)
    ax_d = fig.add_axes([.50, .205, .48, .34]); panel_tme_identity(ax_d, .05)
    ax_k = fig.add_axes([.03, .005, .95, .185]); identity_key(ax_k, ncol=4, fs=4.9)
    letter(fig, .01, .985, 'a', 'Harmonised atlas · cell compartments')
    letter(fig, .49, .985, 'b', 'Harmonised atlas · cancer type')
    letter(fig, .01, .57, 'c', 'TME reference · lineages')
    letter(fig, .49, .57, 'd', 'TME reference · 44 identities')
    save(fig, 'Figure_UMAP_composite')


def standalone():
    fig = plt.figure(figsize=(100 * MM, 100 * MM)); ax = fig.add_axes([.01, .01, .98, .98])
    panel_atlas_lineage(ax, .06); save(fig, 'UMAP_atlas_compartment')
    fig = plt.figure(figsize=(160 * MM, 100 * MM)); ax = fig.add_axes([.005, .01, .62, .98])
    panel_atlas_cancer(ax, .06); cancer_legend(fig.add_axes([.64, .03, .35, .94]), ncol=2, fs=5.4)
    save(fig, 'UMAP_atlas_cancer')
    fig = plt.figure(figsize=(100 * MM, 100 * MM)); ax = fig.add_axes([.01, .01, .98, .98])
    panel_tme_parent(ax, .08); save(fig, 'UMAP_TME_lineage')
    fig = plt.figure(figsize=(180 * MM, 150 * MM)); ax = fig.add_axes([.005, .30, .99, .69])
    panel_tme_identity(ax, .08, fs=6); identity_key(fig.add_axes([.02, .005, .97, .28]), ncol=4, fs=5.4)
    save(fig, 'UMAP_TME_identity44')


def palette_sheet():
    fig = plt.figure(figsize=(180 * MM, 200 * MM))
    def row(y, title, items, h=.035, fs=4.8, per=12):
        fig.text(.03, y, title, fontsize=7.5, fontweight='bold')
        for i, (lab, col) in enumerate(items):
            r, c = divmod(i, per); x = .03 + c * (.94 / per); yy = y - .012 - h - r * (h + .03)
            fig.patches.append(matplotlib.patches.FancyBboxPatch((x, yy), .94 / per - .008, h,
                boxstyle='round,pad=0,rounding_size=.004', fc=col, ec='none', transform=fig.transFigure))
            fig.text(x, yy - .006, lab, fontsize=fs, va='top')
            fig.text(x, yy - .018, col.upper(), fontsize=fs - .6, va='top', color=P.MUTED, family='monospace')
        rows = int(np.ceil(len(items) / per))
        return y - .012 - rows * (h + .03) - .025
    fig.text(.03, .975, 'PanCancer figure colour system · v1', fontsize=10, fontweight='bold')
    y = .94
    y = row(y, 'Lineages (parent)', [(v[0], v[1]) for v in P.PARENT.values()], per=8)
    y = row(y, 'Atlas compartments', [(v[0].replace(' (non-malignant)', ' (NM)'), v[1]) for v in P.ATLAS.values()], per=9)
    y = row(y, '44 identities (grouped by lineage)', [(f'{i+1} {P.IDENTITY[n][0]}', P.IDENTITY[n][1])
                                                     for i, n in enumerate(NODE_ORDER)], h=.022, per=11, fs=4.3)
    y = row(y, 'Cancer types (organ hue families)', [(c if len(c) < 22 else c[:20] + '…', CC[c])
                                                    for _, _, ms in P.CANCER_GROUPS for c in ms], h=.022, per=10, fs=4.1)
    y = row(y, 'CoVarNet modules', [(f'CM{i+1:02d}', c) for i, c in enumerate(P.MODULES)], h=.02, per=15)
    fig.text(.03, y, 'Continuous scales', fontsize=7.5, fontweight='bold')
    for k, (nm, cs) in enumerate([('Expression', P.EXPRESSION), ('Density / score', P.DENSITY), ('Diverging (z, logFC)', P.DIVERGING)]):
        ax = fig.add_axes([.03 + k * .32, y - .05, .29, .022])
        ax.imshow(np.linspace(0, 1, 256)[None], aspect='auto',
                  cmap=matplotlib.colors.LinearSegmentedColormap.from_list(nm, cs)); ax.axis('off')
        fig.text(.03 + k * .32, y - .058, nm, fontsize=5.5, va='top')
    fig.text(.03, y - .09, f'Neutrals: ink {P.INK} · muted {P.MUTED} · rule {P.RULE} · backdrop (unannotated cells) {P.BACKDROP}',
             fontsize=5.5, color=P.INK)
    fig.text(.03, y - .105, f'Font: Arial (Liberation Sans fallback) · 5–7 pt in figures · panel letters 10 pt bold', fontsize=5.5)
    save(fig, 'Palette_sheet')


if __name__ == '__main__':
    which = sys.argv[3] if len(sys.argv) > 3 else 'all'
    if which in ('all', 'palette'):
        palette_sheet()
    if which in ('all', 'composite'):
        composite()
    if which in ('all', 'standalone'):
        standalone()
    (OUT / 'render_receipt.json').write_text(json.dumps({
        'atlas_cells': int(len(XA)), 'tme_cells': int(len(XT)), 'identity_cells': int((ID >= 0).sum()),
        'refit': False, 'downsampled': False, 'seed': 20261213, 'dpi': DPI}, indent=1))
    print('done', which)
