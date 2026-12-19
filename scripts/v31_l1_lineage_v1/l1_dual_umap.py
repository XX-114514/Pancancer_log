"""Display-only dual UMAP (PCA vs scVI) for L1 labels. Execute from the v3.1 root through run_l1.sh's env:

  integration_env_py_v2/run graph -u l1_dual_umap.py

Coordinates are V2 maps_v1/{PCA,scVI}_large.npy: UMAP of the 132,000 V2 reference cells (reference.npy order,
2,000 per source) on each space's reference graph. Nothing is recomputed; labels come from L1 out/l1_private.tsv.gz.
Contam cells (excluded from main statistics) are not drawn. Writes PNGs + per-panel counts to L1_OUT/figures.
"""
import os, sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l1_rules as R  # noqa: E402

V2 = Path(os.environ['V2_DIR'])
OUT = Path(os.environ['L1_OUT'])
FIG = OUT / 'figures'
# Default categorical slots 1-3: the only set validated for all-pairs (scatter) use; gray context recedes.
BLUE, ORANGE, AQUA, GRAY = '#257de0', '#f47230', '#00b894', '#d4d4d4'
TEXT, TEXT2 = '#191919', '#666666'
COMPARTMENTS = [
    ('T / NK', ['T', 'NK']),
    ('B / Plasma', ['B', 'Plasma']),
    ('Myeloid + Mast', ['Monocyte', 'Macrophage', 'DC', 'pDC', 'Neutrophil', 'Mast']),
    ('Stromal', ['Endothelial', 'Fibroblast', 'Pericyte_SMC', 'Mesothelial']),
    ('Epithelial / Hepatocyte', ['Epithelial', 'Hepatocyte']),
    ('Melanocytic / Glial / NE', ['Melanocytic', 'Glial', 'Neuroendocrine']),
    ('Unknown (review)', ['Unknown']),
]
TISSUE = ['Glial', 'Hepatocyte', 'Neuroendocrine']


def load():
    ref = np.load(V2 / 'reference.npy')
    maps = {k: np.load(V2 / 'maps_v1' / f'{k}_large.npy') for k in ('PCA', 'scVI')}
    for z in maps.values():
        assert z.shape == (len(ref), 2) and np.isfinite(z).all()
    t = pd.read_csv(OUT / 'l1_private.tsv.gz', sep='\t', usecols=['row', 'population', 'label_pca', 'label_scvi', 'l1_label'])
    assert (t.row.values == np.arange(len(t))).all()
    t = t.iloc[ref].reset_index(drop=True)
    keep = (t.population != 'excluded').values
    name = lambda c: R.L[c.values]  # noqa: E731
    return {k: z[keep] for k, z in maps.items()}, pd.DataFrame(dict(
        pca=name(t.label_pca)[keep], scvi=name(t.label_scvi)[keep], l1=name(t.l1_label)[keep])), int((~keep).sum())


def panel(ax, z, layers, title):
    """layers: list of (mask, color, label); drawn after a gray context layer of every cell."""
    ax.scatter(z[:, 0], z[:, 1], s=.15, c=GRAY, lw=0, rasterized=True)
    for m, col, _ in layers:
        ax.scatter(z[m, 0], z[m, 1], s=.6, c=col, lw=0, rasterized=True)
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_title(title, fontsize=8, color=TEXT, pad=3)


def row_labels(axes, maps):
    for ax, k in zip(axes[:, 0], maps):
        ax.set_ylabel(f'{k} UMAP', fontsize=9, color=TEXT)


def main():
    FIG.mkdir(parents=True, exist_ok=True)
    maps, t, dropped = load()
    n = len(t); counts = []
    foot = (f'Display only. V2 reference cells (2,000 per source; n = {n:,} after removing {dropped:,} Contam cells). '
            'Coordinates: V2 maps_v1 UMAP of each space\'s reference graph. Labels: L1 (PCA vote primary); Erythroid and Platelet are not highlighted.')
    # Figure 1: L1 compartments, same labels on both coordinate sets.
    fig, axes = plt.subplots(2, len(COMPARTMENTS), figsize=(14, 4.6), dpi=200)
    for j, (title, lins) in enumerate(COMPARTMENTS):
        m = t.l1.isin(lins).values
        counts.append(dict(figure='lineage', panel=title, category='highlighted', cells=int(m.sum())))
        for i, k in enumerate(maps):
            panel(axes[i, j], maps[k], [(m, BLUE, title)], f'{title}\n{m.sum():,} cells' if i == 0 else '')
    row_labels(axes, maps)
    fig.suptitle('L1 lineage labels on PCA and scVI UMAPs (blue = compartment, gray = all other cells)', fontsize=10, color=TEXT, y=.995)
    fig.text(.01, .005, foot, fontsize=6.5, color=TEXT2)
    fig.tight_layout(rect=(0, .03, 1, .97))
    fig.savefig(FIG / 'l1_dual_umap_lineage.png'); plt.close(fig)
    # Figure 2: where the two votes disagree about accepting the marker call.
    acc_p, acc_s = t.pca != 'Unknown', t.scvi != 'Unknown'
    cols = [('Acceptance disagreement', [((acc_p & ~acc_s).values, ORANGE, 'PCA accepts, scVI rejects (review)'),
                                         ((~acc_p & acc_s).values, BLUE, 'scVI accepts, PCA rejects')])]
    for title, lins in (('NK', ['NK']), ('Glial / Hepatocyte / NE', TISSUE)):
        p, s = t.pca.isin(lins).values, t.scvi.isin(lins).values
        cols.append((title, [((p & s), BLUE, 'both accept'), ((p & ~s), ORANGE, 'PCA only (scVI rejects)'), ((~p & s), AQUA, 'scVI only')]))
    fig, axes = plt.subplots(2, len(cols), figsize=(10.5, 7.4), dpi=200)
    for j, (title, layers) in enumerate(cols):
        sub = '  ·  '.join(f'{lab.split(" (")[0]} {int(m.sum()):,}' for m, _, lab in layers)
        for m, _, lab in layers:
            counts.append(dict(figure='votes', panel=title, category=lab, cells=int(m.sum())))
        for i, k in enumerate(maps):
            panel(axes[i, j], maps[k], layers, f'{title}\n{sub}' if i == 0 else '')
        handles = [plt.Line2D([], [], ls='', marker='o', ms=5, mfc=c, mec='none', label=lab) for _, c, lab in layers]
        axes[1, j].legend(handles=handles, loc='upper center', bbox_to_anchor=(.5, -.02), frameon=False, fontsize=7,
                          labelcolor=TEXT, handletextpad=.3)
    row_labels(axes, maps)
    fig.suptitle('PCA vs scVI vote: where the two disagree about accepting the marker lineage', fontsize=10, color=TEXT, y=.995)
    fig.text(.01, .005, foot, fontsize=6.5, color=TEXT2, wrap=True)
    fig.tight_layout(rect=(0, .03, 1, .97))
    fig.savefig(FIG / 'l1_dual_umap_votes.png'); plt.close(fig)
    pd.DataFrame(counts).to_csv(FIG / 'panel_counts.tsv', sep='\t', index=False)
    print('PASS dual umap', n, 'cells; dropped Contam', dropped)


if __name__ == '__main__':
    main()
