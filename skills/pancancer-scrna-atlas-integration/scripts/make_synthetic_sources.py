#!/usr/bin/env python
"""Write small synthetic per-source shards for testing the other scripts.

Each source measures a different subset of genes, has its own per-gene batch
effect and depth, and contains the same cell types in different proportions.
Optionally copies a few cells from one source into another so that the
duplicate check has something to find.

    python make_synthetic_sources.py --out demo --n-sources 6
"""
import argparse
import os

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument('--out', required=True, help='output directory; shards go to <out>/shards')
p.add_argument('--n-sources', type=int, default=6)
p.add_argument('--cells', type=int, default=1500, help='mean cells per source')
p.add_argument('--genes', type=int, default=3000)
p.add_argument('--n-types', type=int, default=5)
p.add_argument('--batch-sd', type=float, default=0.5, help='sd of the per-gene log batch effect')
p.add_argument('--inject-duplicates', type=int, default=0, help='copy this many cells from source 1 into source 2')
p.add_argument('--seed', type=int, default=0)
a = p.parse_args()

rng = np.random.default_rng(a.seed)
G, T = a.genes, a.n_types
genes = np.array([f'G{i:05d}' for i in range(G)])
genes[:3] = ['MALAT1', 'MT-CO1', 'RPS12']                 # technical genes that must not become HVGs
n_core = int(G * 0.6)                                      # measured by every source
base = rng.gamma(0.4, 0.5, G)
base[:3] = [30, 20, 15]
block = (G - n_core) // 2 // T                             # marker block per type, inside the core
type_fc = np.ones((T, G))
for t in range(T):
    type_fc[t, 100 + t * block:100 + (t + 1) * block] = rng.uniform(4, 10, block)

os.makedirs(f'{a.out}/shards', exist_ok=True)
kept = []
for s in range(a.n_sources):
    name = f'SRC{s + 1:02d}'
    n = int(a.cells * rng.uniform(0.6, 1.4))
    measured = np.r_[np.arange(n_core), n_core + np.flatnonzero(rng.random(G - n_core) < rng.uniform(0.5, 0.95))]
    lab = rng.choice(T, n, p=rng.dirichlet(np.ones(T) * 3))
    n_samp = int(rng.integers(3, 6))
    samp = rng.integers(0, n_samp, n)
    depth = rng.lognormal(0, 0.3, n) * rng.uniform(0.7, 1.5)
    mu = base[measured] * np.exp(rng.normal(0, a.batch_sd, measured.size))
    lam = type_fc[lab][:, measured] * mu * depth[:, None]
    X = sp.csr_matrix(rng.poisson(lam).astype(np.int32))
    obs = pd.DataFrame({
        'cell_id': [f'{name}|c{i}' for i in range(n)],
        'source': name,
        'sample_id': [f'{name}|S{j}' for j in samp],
        'unit_id': [f'{name}|S{j}' for j in samp],
        'patient_id': [f'{name}|P{j}' for j in samp],
        'technology': '10x_3prime' if s % 2 == 0 else '10x_5prime',
        'true_label': [f'type{t}' for t in lab],
    })
    obs.index = obs['cell_id'].values
    kept.append(ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes[measured])))

if a.inject_duplicates and a.n_sources > 1:
    k = a.inject_duplicates
    src, dst = kept[0], kept[1]
    shared = np.intersect1d(src.var_names, dst.var_names)
    # a true duplicate has the same counts for every gene it expresses, so keep only genes both measure
    dup = sp.csr_matrix((k, dst.n_vars), dtype=np.int32).tolil()
    dup[:, dst.var_names.get_indexer(shared)] = src.X[:k, src.var_names.get_indexer(shared)].toarray()
    only_src = np.setdiff1d(src.var_names, shared)
    Xs = src.X.tolil()
    Xs[:k, src.var_names.get_indexer(only_src)] = 0
    src.X = sp.csr_matrix(Xs, dtype=np.int32)
    obs = dst.obs.iloc[:k].copy()
    obs['cell_id'] = [f'{dst.obs["source"].iloc[0]}|dup{i}' for i in range(k)]
    obs.index = obs['cell_id'].values
    kept[1] = ad.concat([dst, ad.AnnData(X=sp.csr_matrix(dup, dtype=np.int32), obs=obs, var=dst.var)])

for A in kept:
    A.X = sp.csr_matrix(A.X, dtype=np.int32)
    A.X.sort_indices()
    name = A.obs['source'].iloc[0]
    A.write_h5ad(f'{a.out}/shards/{name}.h5ad')
    print(name, A.shape)
