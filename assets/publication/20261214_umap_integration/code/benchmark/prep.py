"""Extract identical inputs for every method: HVG log1p X, HVG raw counts, PCA/Harmony, labels, scIB subset."""
import json, time
from concurrent.futures import ProcessPoolExecutor
import numpy as np, pandas as pd, zarr
from scipy import sparse
from common import *
D.mkdir(parents=True, exist_ok=True)
g = zarr.open(str(ZARR), 'r')
hvg = g['var/selected_HVG'][:]; HV = np.flatnonzero(hvg); assert len(HV) == 4000
colmap = np.full(len(hvg), -1, np.int32); colmap[HV] = np.arange(4000)
indptr = g['X/indptr'][:].astype(np.int64); N = len(indptr) - 1; assert N == 4720931
assert np.array_equal(indptr, g['layers/counts/indptr'][:].astype(np.int64))

def block(args):
    layer, lo, hi = args
    z = zarr.open(str(ZARR), 'r')[layer]
    s, e = int(indptr[lo]), int(indptr[hi])
    ix = colmap[z['indices'][s:e]]; dat = z['data'][s:e]
    keep = ix >= 0
    rows = np.repeat(np.arange(hi - lo), np.diff(indptr[lo:hi + 1]))[keep]
    m = sparse.csr_matrix((dat[keep].astype(np.float32), (rows, ix[keep])), shape=(hi - lo, 4000))
    m.sort_indices(); return m

for layer, name in [('X', 'X_hvg'), ('layers/counts', 'counts_hvg')]:
    t = time.time(); edges = list(range(0, N, 50000)) + [N]
    with ProcessPoolExecutor(24) as ex:
        parts = list(ex.map(block, [(layer, a, b) for a, b in zip(edges[:-1], edges[1:])]))
    M = sparse.vstack(parts, format='csr'); assert M.shape == (N, 4000)
    if name == 'counts_hvg':
        assert np.all(M.data == np.round(M.data)) and M.data.min() >= 0
    sparse.save_npz(D / f'{name}.npz', M, compressed=False)
    print(name, M.nnz, f'{time.time()-t:.0f}s', flush=True); del M, parts

np.save(D / 'X_pca.npy', g['obsm/X_pca'][:].astype(np.float32))
np.save(D / 'X_harmony.npy', g['obsm/X_pca_harmony'][:].astype(np.float32))
np.save(D / 'umap_harmony.npy', g['obsm/X_umap'][:].astype(np.float32))

def col(gg, k):
    o = gg['obs'][k]
    if isinstance(o, zarr.hierarchy.Group):
        return pd.Categorical.from_codes(o['codes'][:], o['categories'][:]).astype(str)
    return o[:].astype(str)
idx = pd.Index(g['obs/_index'][:])
source = col(g, 'source'); cancer = col(g, 'analysis_main')
gt = zarr.open(str(TME), 'r'); tidx = pd.Index(gt['obs/_index'][:]); pos = idx.get_indexer(tidx); assert (pos >= 0).all()
lineage = np.full(N, 'Malignant', object); lineage[pos] = col(gt, 'compartment')
emb = np.load(R4NPZ); nodes = emb['nodes'].tolist()
node = np.full(N, -1, np.int16); node[pos[emb['native_rows']]] = emb['node']
mapping = {n: n.split('_')[0].replace('Mye', 'Myeloid').replace('Endo', 'Endothelial').replace('Str', 'Stromal') for n in nodes}
parents = ['B', 'Plasma', 'CD4T', 'CD8T', 'ILC', 'Myeloid', 'Endothelial', 'Stromal']
par_of_node = np.array([parents.index(mapping[n]) for n in nodes])
parent = np.where(node >= 0, par_of_node[np.clip(node, 0, None)], -1).astype(np.int16)
cat = lambda v: (pd.Categorical(v).codes.astype(np.int16), pd.Categorical(v).categories.tolist())
sc_, scat = cat(source); cc_, ccat = cat(cancer); lc_, lcat = cat(lineage)

# scIB subset: labelled TME cells, allocation proportional within source x identity, floor 5.
rng = np.random.default_rng(SEED); lab = np.flatnonzero(node >= 0); target = 150000
df = pd.DataFrame({'i': lab, 's': sc_[lab], 'n': node[lab]})
frac = target / len(lab); pick = []
for _, grp in df.groupby(['s', 'n']):
    k = min(len(grp), max(5, int(round(len(grp) * frac))))
    pick.append(rng.choice(grp.i.to_numpy(), k, replace=False))
sub = np.sort(np.concatenate(pick))
np.savez(D / 'meta.npz', source=sc_, source_cats=np.array(scat), cancer=cc_, cancer_cats=np.array(ccat),
         lineage=lc_, lineage_cats=np.array(lcat), node=node, nodes=np.array(nodes), parent=parent,
         parents=np.array(parents), subset=sub)
info = dict(cells=N, hvg=4000, subset=len(sub), subset_sources=int(len(np.unique(sc_[sub]))),
            subset_identities=int(len(np.unique(node[sub]))), labelled_cells=int(len(lab)))
(D / 'prep_summary.json').write_text(json.dumps(info, indent=1)); print(info)
