"""ComBat (scanpy) on the same HVG log1p X, batch = source, then centred PCA 50 (arpack), no scaling."""
import time, numpy as np, anndata as ad, pandas as pd, scanpy as sc
from scipy import sparse
from common import *
t = time.time(); m = np.load(D / 'meta.npz')
a = ad.AnnData(sparse.load_npz(D / 'X_hvg.npz').toarray(),
               obs=pd.DataFrame({'source': pd.Categorical.from_codes(m['source'], m['source_cats'])}))
sc.pp.combat(a, key='source'); print('combat', f'{time.time()-t:.0f}s', flush=True)
a.X = a.X.astype(np.float32)
sc.tl.pca(a, n_comps=50, svd_solver='arpack', zero_center=True, random_state=0)
np.save(D / 'X_combat.npy', a.obsm['X_pca'].astype(np.float32)); print('done', f'{time.time()-t:.0f}s')
