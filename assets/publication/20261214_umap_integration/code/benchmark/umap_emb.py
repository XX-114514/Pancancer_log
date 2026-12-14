"""15-NN graph + UMAP (scanpy defaults) for one embedding, or BBKNN graph + UMAP. Full 4,720,931 cells."""
import sys, time, numpy as np, anndata as ad, pandas as pd, scanpy as sc
from common import *
name = sys.argv[1]; t = time.time(); m = np.load(D / 'meta.npz')
a = ad.AnnData(obs=pd.DataFrame({'source': pd.Categorical.from_codes(m['source'], m['source_cats'])}, index=np.arange(len(m['source'])).astype(str)))
if name == 'bbknn':
    import bbknn
    a.obsm['X_pca'] = np.load(D / 'X_pca.npy')
    bbknn.bbknn(a, batch_key='source', use_rep='X_pca', neighbors_within_batch=1, n_pcs=50)
else:
    a.obsm['X'] = np.load(D / f'X_{name}.npy'); sc.pp.neighbors(a, n_neighbors=15, use_rep='X', random_state=0)
print(name, 'graph', f'{time.time()-t:.0f}s', flush=True)
sc.tl.umap(a, random_state=0)
np.save(D / f'umap_{name}.npy', a.obsm['X_umap'].astype(np.float32)); print(name, 'umap done', f'{time.time()-t:.0f}s')
