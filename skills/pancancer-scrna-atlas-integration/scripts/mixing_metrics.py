#!/usr/bin/env python
"""Batch-mixing and label-purity metrics from embeddings, reading only obs and obsm.

For each embedding, builds a k-NN graph on a shared subsample and reports the
weighted same-batch neighbour fraction, batch iLISI, label purity and graph
connectivity per label, overall and per compartment. Use it to compare
unintegrated and integrated embeddings, or several methods' embeddings that were
written into the same store.

    python mixing_metrics.py --store demo/atlas/atlas.zarr --reps X_pca,X_pca_harmony \
        --batch source --label true_label --out demo/mixing

Works on .zarr and .h5ad stores. Graph-only methods (BBKNN) need their own graph
and are not covered here.
"""
import argparse
import json
import os

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import zarr
from anndata.io import read_elem
from scipy.sparse.csgraph import connected_components

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument('--store', required=True)
p.add_argument('--reps', required=True, help='comma-separated obsm keys')
p.add_argument('--batch', default='source')
p.add_argument('--label', default=None, help='obs column with labels that do not come from any embedding')
p.add_argument('--ambiguous', default='ambiguous,unknown,nan', help='label values to leave out of purity')
p.add_argument('--group-by', default=None, help='obs column for per-compartment reporting')
p.add_argument('--cluster', default=None, help='obs column; list clusters dominated by one batch')
p.add_argument('--dominance', type=float, default=0.8)
p.add_argument('--min-cluster-size', type=int, default=2000)
p.add_argument('--n-sub', type=int, default=200_000)
p.add_argument('--n-neighbors', type=int, default=15)
p.add_argument('--out', required=True, help='output prefix')
p.add_argument('--seed', type=int, default=0)
a = p.parse_args()

g = zarr.open_group(a.store, mode='r') if os.path.isdir(a.store) else h5py.File(a.store, 'r')
obs = read_elem(g['obs'])
reps = a.reps.split(',')
rng = np.random.default_rng(a.seed)
idx = np.sort(rng.choice(len(obs), min(a.n_sub, len(obs)), replace=False))
obs = obs.iloc[idx]
E = {r: np.asarray(g['obsm'][r][:])[idx] for r in reps}        # embeddings are small; read then subset

batch = obs[a.batch].astype(str).values
f = pd.Series(batch).value_counts(normalize=True)
summary = {'n_cells': int(len(obs)), 'n_batches': int(len(f)), 'k': a.n_neighbors,
           'same_batch_fraction_expected_if_random': float((f ** 2).sum()),
           'ilisi_expected_if_random': float(1 / (f ** 2).sum())}


def onehot(v):
    c = pd.Categorical(v)
    return sp.csr_matrix((np.ones(len(v), np.float32), (np.arange(len(v)), c.codes)), shape=(len(v), len(c.categories))), c


Bh, bcat = onehot(batch)
if a.label:
    lab = obs[a.label].astype(str).values
    ok = ~pd.Series(lab).str.lower().isin(a.ambiguous.split(',')).values
    Lh, lcat = onehot(lab)

rows, per_cell = [], pd.DataFrame(index=obs.index)
for r in reps:
    A = ad.AnnData(X=sp.csr_matrix((len(obs), 1), dtype=np.float32), obs=obs[[a.batch]].copy())
    A.obsm['rep'] = E[r]
    sc.pp.neighbors(A, n_neighbors=a.n_neighbors, use_rep='rep', random_state=a.seed)
    C = sp.csr_matrix(A.obsp['connectivities'])
    w = np.asarray(C.sum(1)).ravel()
    w[w == 0] = 1
    P = sp.diags(1 / w) @ (C @ Bh)                               # weighted share of each batch among neighbours
    same = np.asarray(P.multiply(Bh).sum(1)).ravel()
    ilisi = 1 / np.asarray(P.multiply(P).sum(1)).ravel().clip(1e-12)
    per_cell[f'{r}|same_batch'] = same
    per_cell[f'{r}|ilisi'] = ilisi
    if a.label:
        Q = sp.diags(1 / w) @ (C @ Lh)
        purity = np.asarray(Q.multiply(Lh).sum(1)).ravel()
        per_cell[f'{r}|label_purity'] = purity
        conn = {}
        for j, name in enumerate(lcat.categories):
            m = (lcat.codes == j) & ok
            if m.sum() < 2:
                continue
            _, cc = connected_components(C[m][:, m], directed=False)
            conn[name] = float(np.bincount(cc).max() / m.sum())
    groups = {'all': np.ones(len(obs), bool)}
    if a.group_by:
        groups.update({f'{a.group_by}={v}': (obs[a.group_by].astype(str).values == v)
                       for v in sorted(obs[a.group_by].astype(str).unique())})
    for name, m in groups.items():
        row = {'rep': r, 'group': name, 'n_cells': int(m.sum()),
               'same_batch_fraction': float(same[m].mean()), 'ilisi_median': float(np.median(ilisi[m]))}
        if a.label:
            row['label_purity'] = float(purity[m & ok].mean()) if (m & ok).any() else np.nan
            if name == 'all':
                row['graph_connectivity'] = float(np.mean(list(conn.values()))) if conn else np.nan
        rows.append(row)

T = pd.DataFrame(rows)
T.to_csv(a.out + '.metrics.tsv', sep='\t', index=False)
print(T.to_string(index=False))

if a.cluster:
    full = read_elem(g['obs'])
    ct = pd.crosstab(full[a.cluster].astype(str), full[a.batch].astype(str))
    D = pd.DataFrame({'n_cells': ct.sum(1), 'top_batch': ct.idxmax(1), 'top_batch_share': ct.max(1) / ct.sum(1)})
    D = D[(D['n_cells'] >= a.min_cluster_size) & (D['top_batch_share'] >= a.dominance)]
    D.to_csv(a.out + '.dominated_clusters.tsv', sep='\t', index_label=a.cluster)
    summary['dominated_clusters'] = int(len(D))
    summary['dominated_cluster_cells'] = int(D['n_cells'].sum())

with open(a.out + '.summary.json', 'w') as h:
    json.dump(summary, h, indent=1)
print(json.dumps(summary, indent=1))
