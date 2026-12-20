"""atlas31 L3 display UMAPs (display only; nothing here feeds labels or statistics).

usage: umap_coords.py <GROUP|global>

- GROUP (one of the 10 L3 sub-lineages): UMAP on that group's L3 Harmony embedding (35 dims, the space the L3
  clusters were called in). Fitted on a uniform random subsample of at most N_GROUP cells (true abundance kept).
- global: UMAP on the atlas-wide raw_v2 Harmony embedding (35 dims) for a uniform random subsample of N_GLOBAL
  cells drawn from all cells that carry an L3 label.

Writes coords/<name>.tsv.gz with columns row, umap1, umap2 (row = atlas31 main-table row id). Labels are joined at
render time, so a later renaming of L3 labels needs no refit.
"""
import sys, time
from pathlib import Path
import numpy as np
import pandas as pd
import umap

R = Path('<PANCANCER_DATA4>')
L3 = R / 'atlas31_l3_mainstream_20261220'
RAW = R / 'atlas31_raw_v2_20261218'
OUT = R / 'atlas31_l3_figures_20261220' / 'coords'
GROUPS = ['CD4T', 'CD8T', 'NKILC', 'MonoMac', 'DC', 'Gran', 'B', 'Plasma', 'FibMural', 'EC']
N_GROUP, N_GLOBAL, SEED = 150_000, 500_000, 20261220
PARAMS = dict(n_neighbors=30, min_dist=0.3, spread=1.0, metric='euclidean', init='spectral', random_state=SEED,
              low_memory=True, verbose=True)


def fit(X, name, rows):
    t = time.time()
    xy = umap.UMAP(**PARAMS).fit_transform(np.ascontiguousarray(X, dtype=np.float32))
    assert np.isfinite(xy).all()
    OUT.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({'row': rows, 'umap1': xy[:, 0].round(4), 'umap2': xy[:, 1].round(4)}).to_csv(
        OUT / f'{name}.tsv.gz', sep='\t', index=False)
    print(f'{name}: {len(rows)} cells, {time.time() - t:.0f}s', flush=True)


def main(name):
    rng = np.random.default_rng(SEED)
    if name in GROUPS:
        rows = np.load(L3 / name / 'rows.npy')
        H = np.load(L3 / name / 'Harmony.npy', mmap_mode='r')
        assert H.shape == (len(rows), 35)
        lab = pd.read_pickle(L3 / name / 'l3_cells_private.pkl')
        assert (lab.row.values == rows).all(), 'rows.npy and l3_cells order differ'
        idx = np.sort(rng.choice(len(rows), min(N_GROUP, len(rows)), replace=False))
        fit(H[idx], name, rows[idx])
    elif name == 'global':
        rows = np.concatenate([pd.read_pickle(L3 / g / 'l3_cells_private.pkl').row.values for g in GROUPS])
        assert len(np.unique(rows)) == len(rows)
        rows = np.sort(rng.choice(rows, N_GLOBAL, replace=False))
        hr = np.load(RAW / 'Harmony_rows.npy', mmap_mode='r')
        assert (hr == np.arange(len(hr))).all()
        H = np.load(RAW / 'Harmony.npy', mmap_mode='r')
        fit(H[rows], 'global', rows)
    else:
        sys.exit(f'unknown {name}')


if __name__ == '__main__':
    main(sys.argv[1])
