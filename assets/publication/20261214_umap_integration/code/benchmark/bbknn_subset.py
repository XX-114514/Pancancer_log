"""BBKNN graph on the scIB subset (from the shared full-data PCA), saved as fixed-width kNN arrays incl. self."""
import numpy as np, anndata as ad, pandas as pd, bbknn
from common import *
m = np.load(D / 'meta.npz'); sub = m['subset']
a = ad.AnnData(obs=pd.DataFrame({'source': pd.Categorical.from_codes(m['source'][sub], m['source_cats'])}, index=sub.astype(str)))
a.obsm['X_pca'] = np.load(D / 'X_pca.npy', mmap_mode='r')[sub]
a.obs['source'] = a.obs['source'].cat.remove_unused_categories()
bbknn.bbknn(a, batch_key='source', use_rep='X_pca', neighbors_within_batch=1, n_pcs=50)
Dm = a.obsp['distances'].tocsr(); k = int(np.diff(Dm.indptr).max())
idx = np.zeros((a.n_obs, k + 1), np.int64); dist = np.zeros((a.n_obs, k + 1), np.float32)
for i in range(a.n_obs):
    s, e = Dm.indptr[i], Dm.indptr[i + 1]; o = np.argsort(Dm.data[s:e])
    j = Dm.indices[s:e][o]; d = Dm.data[s:e][o]; n = len(j)
    idx[i, 0] = i; idx[i, 1:n + 1] = j; dist[i, 1:n + 1] = d
    if n < k:  # pad with own farthest neighbour (rare: batch smaller than nwb)
        idx[i, n + 1:] = j[-1]; dist[i, n + 1:] = d[-1]
np.savez(D / 'bbknn_subset_knn.npz', indices=idx, distances=dist)
print('bbknn subset', a.n_obs, 'k', k, 'rows below k', int((np.diff(Dm.indptr) < k).sum()))
