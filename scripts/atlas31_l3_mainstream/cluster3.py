"""kNN (k=30) + Leiden over a resolution grid for one embedding."""
from base3 import *
import scanpy as sc, anndata as ad
c, name = sys.argv[1], sys.argv[2]; D = cdir(c)
n = len(np.load(D / 'rows.npy'))
v = ad.AnnData(load_emb(D, name, n))
sc.settings.n_jobs = 4
sc.pp.neighbors(v, use_rep='X', n_neighbors=30, random_state=31)
print('neighbors', c, name, flush=True)
lab = np.zeros((n, len(RES)), np.int16)
for k, res in enumerate(RES):
    sc.tl.leiden(v, resolution=res, flavor='igraph', directed=False, n_iterations=2, random_state=31)
    lab[:, k] = v.obs.leiden.astype(int).values
    print('PASS', c, name, res, lab[:, k].max() + 1, flush=True)
np.save(D / f'{name}_leiden.npy', lab)
