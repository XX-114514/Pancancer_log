#!/usr/bin/env python
"""Normalise per source, concatenate on disk, and compute PCA, Harmony and a k-NN graph.

Only the cells x HVG block is ever held in memory. Each source is normalised and
written as its own shard, the shards are joined on disk with an outer gene join,
and the embeddings are written into the store afterwards.

    python integrate_out_of_core.py --shards demo/shards --hvg demo/hvg --out demo/atlas \
        --batch source --umap

Input shards: X = counts to normalise (raw, or ambient-corrected). If
layers['counts'] exists it is kept as the raw counts; otherwise X is copied there.
Output: <out>/atlas.zarr, <out>/norm_shards/, <out>/integrate_log.json.
"""
import argparse
import glob
import json
import os
import resource
import sys
import time
from importlib.metadata import version

import anndata as ad
import harmonypy as hm
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import zarr
from anndata.experimental import concat_on_disk
from anndata.io import read_elem, write_elem

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument('--shards', required=True)
p.add_argument('--hvg', required=True, help='output directory of select_hvg_two_pass.py')
p.add_argument('--out', required=True)
p.add_argument('--batch', default='source', help='obs column(s) for Harmony, comma-separated')
p.add_argument('--theta', default='2', help='Harmony theta, one value per batch column')
p.add_argument('--lamb', default='1', help='Harmony lambda, one value per batch column')
p.add_argument('--max-iter-harmony', type=int, default=20)
p.add_argument('--n-pcs', type=int, default=50)
p.add_argument('--n-neighbors', type=int, default=15)
p.add_argument('--umap', action='store_true')
p.add_argument('--leiden', default='', help='comma-separated resolutions, e.g. 0.5,1.0')
p.add_argument('--target-sum', type=float, default=1e4)
p.add_argument('--max-loaded-elems', type=int, default=200_000_000)
p.add_argument('--code-commit', default='unknown')
p.add_argument('--seed', type=int, default=0)
a = p.parse_args()

t0 = time.time()
peak_gb = lambda: resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 ** 3 if sys.platform == 'darwin' else 1024 ** 2)
files = sorted(glob.glob(os.path.join(a.shards, '*.h5ad')))
sources = [os.path.basename(f)[:-5] for f in files]
sel = pd.Index([g for g in open(f'{a.hvg}/hvg_selected.txt').read().split('\n') if g])
hv = pd.read_csv(f'{a.hvg}/hvg.tsv', sep='\t', index_col=0)
M = pd.read_csv(f'{a.hvg}/measured_in_source.tsv', sep='\t', index_col=0)
assert list(M.columns) == sources, 'shards changed since HVG selection'
zpath = f'{a.out}/atlas.zarr'
if os.path.exists(zpath):
    raise SystemExit(f'{zpath} exists; a new integration is a new versioned store, choose another --out')
os.makedirs(f'{a.out}/norm_shards', exist_ok=True)
batch_cols = a.batch.split(',')

# pass 2: normalise each source, write its shard, keep the HVG block
blocks, obs, per_source = [], [], {}
for f, s in zip(files, sources):
    A = ad.read_h5ad(f)
    A.X = sp.csr_matrix(A.X)
    if 'counts' not in A.layers:
        A.layers['counts'] = A.X.copy()
    per_source[s] = {'n_cells': int(A.n_obs), 'counts_sum': int(A.layers['counts'].sum())}
    A.X = A.X.astype(np.float32)
    sc.pp.normalize_total(A, target_sum=a.target_sum)
    sc.pp.log1p(A)
    A.uns = {}
    idx = A.var_names.get_indexer(sel)
    assert (idx >= 0).all(), f'{s} lacks selected HVGs'
    blocks.append(sp.csr_matrix(A.X[:, idx]))
    obs.append(A.obs[batch_cols].astype(str))
    A.write_h5ad(f'{a.out}/norm_shards/{s}.h5ad')
    del A
B = ad.AnnData(X=sp.vstack(blocks, format='csr'), obs=pd.concat(obs), var=pd.DataFrame(index=sel))
del blocks, obs
print(f'HVG block {B.shape}, nnz {B.X.nnz}, peak {peak_gb():.2f} GB', flush=True)

concat_on_disk([f'{a.out}/norm_shards/{s}.h5ad' for s in sources], zpath, join='outer',
               max_loaded_elems=a.max_loaded_elems)

# centred sparse PCA, no scaling
sc.pp.pca(B, n_comps=a.n_pcs, zero_center=True, svd_solver='arpack', random_state=a.seed)
B.X = sp.csr_matrix((B.n_obs, B.n_vars), dtype=np.float32)      # the graph only needs the embedding

theta = [float(x) for x in a.theta.split(',')]
lamb = [float(x) for x in a.lamb.split(',')]
assert len(theta) == len(lamb) == len(batch_cols), 'give one theta and one lambda per batch column'
ho = hm.run_harmony(data_mat=np.asarray(B.obsm['X_pca'], np.float64), meta_data=B.obs[batch_cols],
                    vars_use=batch_cols, theta=theta if len(theta) > 1 else theta[0],
                    lamb=lamb if len(lamb) > 1 else lamb[0],
                    max_iter_harmony=a.max_iter_harmony, random_state=a.seed)
Z = np.asarray(ho.Z_corr)
# harmonypy versions differ in orientation (PCs x cells or cells x PCs)
if Z.shape != (B.n_obs, a.n_pcs):
    Z = Z.T
assert Z.shape == (B.n_obs, a.n_pcs) and np.isfinite(Z).all()
B.obsm['X_pca_harmony'] = Z.astype(np.float32)

sc.pp.neighbors(B, n_neighbors=a.n_neighbors, use_rep='X_pca_harmony', random_state=a.seed)
if a.umap:
    sc.tl.umap(B, min_dist=0.3, random_state=a.seed)
res = [r for r in a.leiden.split(',') if r]
for r in res:
    sc.tl.leiden(B, resolution=float(r), key_added=f'leiden_r{r}', random_state=a.seed,
                 flavor='igraph', n_iterations=2, directed=False)

# write embeddings into the store, after checking the cell order
g = zarr.open_group(zpath, mode='r+')
store_obs = read_elem(g['obs'])
assert store_obs.index.equals(B.obs_names), 'cell order in the store differs from the embedding'
if 'obsm' not in g:
    g.create_group('obsm')
for k in B.obsm:
    write_elem(g['obsm'], k, np.asarray(B.obsm[k], np.float32))
if res:
    for r in res:
        store_obs[f'leiden_r{r}'] = B.obs[f'leiden_r{r}'].values
    del g['obs']
    write_elem(g, 'obs', store_obs)
var = read_elem(g['var'])
Mv = M.reindex(var.index)
assert Mv.notna().all().all(), 'store genes missing from the measured mask'
var['n_sources_measured'] = Mv.sum(1).astype(int).values
var['measured_in_all_sources'] = Mv.all(1).values
var['highly_variable'] = var.index.isin(sel)
for c in ('highly_variable_rank', 'highly_variable_nbatches', 'technical'):
    var[c] = hv[c].reindex(var.index).values
var['technical'] = var['technical'].fillna(False).astype(bool)
del g['var']
write_elem(g, 'var', var)
if 'varm' not in g:
    g.create_group('varm')
write_elem(g['varm'], 'measured_in_source', Mv.values.astype(bool))
recipe = {
    'schema': 'atlas_integration', 'code_commit': a.code_commit, 'seed': str(a.seed),
    'sources': list(sources), 'measured_in_source_columns': list(sources),
    'X': f'log1p(normalize_total {a.target_sum:g}) of the shard X',
    'hvg': f'seurat_v3 per source on raw counts of common genes; {len(sel)} non-technical selected',
    'pca': f'{a.n_pcs} PCs, centred, ARPACK, no scaling',
    'harmony': f'batch={a.batch}, theta {a.theta}, lambda {a.lamb}, max_iter {a.max_iter_harmony}',
    'graph': f'{a.n_neighbors}-NN on X_pca_harmony' + ('; UMAP min_dist 0.3' if a.umap else ''),
    'versions': json.dumps({k: version(k) for k in ('scanpy', 'anndata', 'zarr', 'harmonypy', 'numpy', 'scipy')}),
}
if 'uns' in g:
    del g['uns']
write_elem(g, 'uns', recipe)
zarr.consolidate_metadata(g.store)

log = dict(recipe, n_cells=int(B.n_obs), n_genes=int(len(var)), n_hvg=int(len(sel)),
           per_source=per_source, wall_seconds=round(time.time() - t0, 1), peak_memory_gb=round(peak_gb(), 2))
with open(f'{a.out}/integrate_log.json', 'w') as h:
    json.dump(log, h, indent=1)
print(f'done: {B.n_obs} cells, {len(var)} genes, {log["wall_seconds"]} s, peak {log["peak_memory_gb"]} GB')
