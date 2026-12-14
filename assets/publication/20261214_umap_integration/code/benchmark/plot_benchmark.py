"""Benchmark figures: full-atlas UMAP per method + scIB summary tables (paper palette)."""
import colorsys
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import paper_palette as P
from common import D, W

OUT = W / 'figures'; OUT.mkdir(exist_ok=True)
MM = 1 / 25.4
plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': P.FONT, 'font.size': 6,
                     'pdf.fonttype': 42, 'svg.fonttype': 'none', 'text.color': P.INK})
METHODS = [('Unintegrated (PCA)', 'pca'), ('ComBat', 'combat'), ('Harmony', 'harmony'),
           ('BBKNN', 'bbknn'), ('scVI', 'scvi')]
m = np.load(D / 'meta.npz')
lin_cats = m['lineage_cats'].tolist(); can_cats = m['cancer_cats'].tolist(); n_src = len(m['source_cats'])
rgba = lambda hs: np.array([matplotlib.colors.to_rgba(h) for h in hs])
LIN = rgba([P.ATLAS[c][1] for c in lin_cats])[m['lineage']]
CC = P.cancer_colors(); CAN = rgba([CC[c] for c in can_cats])[m['cancer']]
# 72 sources: golden-angle hues at alternating lightness, ordered by cancer so neighbours differ.
src_cols = []
for i in range(n_src):
    h = (i * 0.618034) % 1; l = [.42, .58, .70][i % 3]; s = [.65, .55, .45][(i // 3) % 3]
    src_cols.append(colorsys.hls_to_rgb(h, l, s) + (1.0,))
SRC = np.array(src_cols)[m['source']]
ORDER = np.random.default_rng(20261213).permutation(len(LIN))


def repack(xy, gap=3.0, pad=1.5):
    """BBKNN's graph splits into disconnected components; after spectral init failed, UMAP placed them
    arbitrarily far apart along x. Their relative placement carries no meaning, so tile them compactly
    (2 per row). Within-component coordinates are untouched."""
    o = np.argsort(xy[:, 0]); xs = xy[o, 0]
    cut = np.where(np.diff(xs) > gap)[0]
    lab = np.zeros(len(xy), int); lab[o] = np.searchsorted(cut, np.arange(len(xs)), side='left')
    big = [g for g in np.unique(lab) if (lab == g).sum() > 1e-3 * len(xy)]
    cen = np.array([np.median(xy[lab == g, 0]) for g in big])
    lab = np.array(big)[np.abs(cen[None, :] - np.array([np.median(xy[lab == g, 0]) for g in range(lab.max() + 1)])[:, None]).argmin(1)][lab]
    out = xy.copy(); boxes = []
    for g in big:
        p = xy[lab == g]; lo = np.percentile(p, .05, 0); hi = np.percentile(p, 99.95, 0); boxes.append((lo, hi))
    x0 = y0 = 0.0; rowh = 0.0
    for i, (g, (lo, hi)) in enumerate(zip(big, boxes)):
        if i and i % 2 == 0:
            y0 -= rowh + pad; x0 = 0.0; rowh = 0.0
        out[lab == g] += np.array([x0, y0]) - np.array([lo[0], hi[1]])
        x0 += hi[0] - lo[0] + pad; rowh = max(rowh, hi[1] - lo[1])
    # centre a lone last-row component under the first row
    if len(big) % 2 == 1 and len(big) > 1:
        lo, hi = boxes[-1]; row_w = sum(b[1][0] - b[0][0] for b in boxes[:2]) + pad
        out[lab == big[-1], 0] += (row_w - (hi[0] - lo[0])) / 2
    print('repacked', len(big), 'components', flush=True)
    return out


def umap_grid():
    rows = [('Cell compartment', LIN), ('Cancer type', CAN), ('Source (batch)', SRC)]
    fig, axes = plt.subplots(3, 5, figsize=(180 * MM, 112 * MM), gridspec_kw=dict(wspace=.02, hspace=.04))
    for j, (name, key) in enumerate(METHODS):
        xy = np.load(D / f'umap_{key}.npy')
        if key == 'bbknn':
            xy = repack(xy)
        # Robust frame: a few far-flung outliers (BBKNN's random-init UMAP) must not shrink the atlas.
        lo = np.percentile(xy, .1, axis=0); hi = np.percentile(xy, 99.9, axis=0)
        span = (hi - lo).max() * 1.06; mid = (hi + lo) / 2
        for i, (rname, col) in enumerate(rows):
            ax = axes[i, j]
            ax.scatter(xy[ORDER, 0], xy[ORDER, 1], c=col[ORDER], s=.012, lw=0, rasterized=True)
            ax.set_xlim(mid[0] - span / 2, mid[0] + span / 2); ax.set_ylim(mid[1] - span / 2, mid[1] + span / 2)
            ax.set_xticks([]); ax.set_yticks([]); ax.set_aspect('equal')
            for s in ax.spines.values():
                s.set_visible(False)
            if i == 0:
                ax.set_title(name, fontsize=7, fontweight='bold', pad=3)
            if j == 0:
                ax.set_ylabel(rname, fontsize=6.5, color=P.INK)
    from matplotlib.lines import Line2D
    hand = [Line2D([], [], marker='o', ls='', ms=3.2, mew=0, color=P.ATLAS[c][1], label=P.ATLAS[c][0]) for c in lin_cats]
    fig.legend(handles=hand, loc='lower center', bbox_to_anchor=(.5, .035), ncol=len(hand), frameon=False,
               fontsize=5.4, handletextpad=.2, columnspacing=1.0)
    fig.text(.5, .005, f'All {len(LIN):,} cells per panel · 4,000 shared HVG · batch = source · '
             'Harmony coordinates are the stored integration_v2 UMAP · BBKNN graph is disconnected; its components are tiled for display', ha='center', fontsize=5.2, color=P.MUTED)
    for ext in ('png', 'pdf'):
        fig.savefig(OUT / f'Integration_methods_UMAP.{ext}', dpi=600, bbox_inches='tight')
    plt.close(fig)


def score_table(ax, df, metrics, groups, title):
    """scIB-style table: circles for metrics, bars for aggregates."""
    cmap = matplotlib.colors.LinearSegmentedColormap.from_list('d', P.DENSITY)
    methods = df.index.tolist(); nm = len(methods)
    agg = [c for c in ['Batch correction', 'Bio conservation', 'Total'] if c in df.columns]
    cols = metrics + agg
    ax.set_xlim(-3.2, len(cols) - .3); ax.set_ylim(nm - .4, -2.3); ax.axis('off')
    order = df['Total'].sort_values(ascending=False).index if 'Total' in df else methods
    for r, meth in enumerate(order):
        ax.text(-3.1, r, meth, va='center', fontsize=6, fontweight='bold' if r == 0 else 'normal')
        for c, met in enumerate(cols):
            v = df.loc[meth, met]
            if pd.isna(v):
                ax.text(c, r, '–', ha='center', va='center', color=P.MUTED); continue
            v = float(v)
            if met in agg:
                ax.barh(r, .55 * v, left=c - .45, height=.55, color=P.EXPRESSION[4] if met == 'Total' else P.EXPRESSION[3])
                ax.text(c - .45 + .55 * v + .03, r, f'{v:.2f}', va='center', fontsize=4.8)
            else:
                ax.scatter(c, r, s=22 + 110 * max(v, 0), color=cmap(min(max(v, 0), 1)), lw=0)
                ax.text(c, r + .36, f'{v:.2f}', ha='center', va='top', fontsize=4.2, color=P.MUTED)
    for c, met in enumerate(cols):
        ax.text(c, -.7, met.replace(' ', '\n', 1) if len(met) > 10 else met, ha='center', va='bottom', fontsize=5, rotation=0)
    for gname, (a, b) in groups.items():
        ax.plot([a - .4, b + .4], [-1.35, -1.35], color=P.RULE, lw=.8)
        ax.text((a + b) / 2, -1.45, gname, ha='center', va='bottom', fontsize=5.6, fontweight='bold')
    ax.set_title(title, loc='left', fontsize=7, fontweight='bold', pad=2)


def scib_figure():
    S = W / 'scib'
    fig = plt.figure(figsize=(180 * MM, 232 * MM))
    # Four full-width tables stacked; heights proportional to rows (+ header).
    hs = [4 + 2.6, 4 + 2.6, 5 + 2.6, 5 + 2.6]; gap = .02; unit = (1 - .04 - gap * 3) / sum(hs)
    tops = np.cumsum([0] + [h * unit + gap for h in hs])
    box = lambda i: [.02, 1 - .03 - tops[i] - hs[i] * unit, .96, hs[i] * unit]
    for k, level in enumerate(['parent', 'identity']):
        df = pd.read_csv(S / f'scib_{level}_unscaled.tsv', sep='\t', index_col=0)
        df = df.drop(index='Metric Type', errors='ignore').astype(float)
        bio = ['Isolated labels', 'KMeans NMI', 'KMeans ARI', 'Silhouette label', 'cLISI']
        bat = ['BRAS', 'iLISI', 'KBET', 'Graph connectivity', 'PCR comparison']
        bat = [b for b in bat if b in df.columns] or [c for c in df.columns if c in ('Silhouette batch', 'iLISI', 'KBET', 'Graph connectivity', 'PCR comparison')]
        ax = fig.add_axes(box(k))
        score_table(ax, df, bio + bat, {'Bio conservation': (0, len(bio) - 1), 'Batch correction': (len(bio), len(bio) + len(bat) - 1)},
                    f'{"a" if k == 0 else "b"}  scIB · labels = R4 {"8 lineages" if level == "parent" else "44 identities"} (embedding methods; unscaled)')
    g = pd.read_csv(S / 'graph_level_all_methods.tsv', sep='\t')
    for k, level in enumerate(['parent', 'identity']):
        df = g[g.level == level].set_index('method')
        df = df.rename(columns={'Leiden_nmi': 'Leiden NMI', 'Leiden_ari': 'Leiden ARI', 'graph_connectivity': 'Graph connectivity'})
        ax = fig.add_axes(box(2 + k))
        score_table(ax, df, ['cLISI', 'Leiden NMI', 'Leiden ARI', 'iLISI', 'kBET', 'Graph connectivity'],
                    {'Bio conservation': (0, 2), 'Batch correction': (3, 5)},
                    f'{"c" if k == 0 else "d"}  Graph-level, all 5 methods incl. BBKNN (shared k = {int(df.k.iloc[0])}) · {"8 lineages" if level == "parent" else "44 identities"}')
    for ext in ('png', 'pdf'):
        fig.savefig(OUT / f'Integration_scIB_summary.{ext}', dpi=400)
    plt.close(fig)


if __name__ == '__main__':
    what = sys.argv[1] if len(sys.argv) > 1 else 'all'
    if what in ('all', 'umap'):
        umap_grid()
    if what in ('all', 'scib'):
        scib_figure()
    print('plotted', what)
