#!/usr/bin/env python
"""Select highly variable genes across many sources without loading them together.

Pass over the shards once. For each source, rank genes with seurat_v3 on raw
counts restricted to the genes measured in every source. Combine the per-source
ranks the way scanpy's batch_key does, drop technical genes, keep the top N.
Also writes the genes x sources measured mask.

    python select_hvg_two_pass.py --shards demo/shards --out demo/hvg --n-hvg 4000

Outputs in <out>/: hvg.tsv (all common genes with ranks and flags),
hvg_selected.txt, measured_in_source.tsv, hvg_log.json.
"""
import argparse
import glob
import json
import os
import re

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from importlib.metadata import version

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument('--shards', required=True)
p.add_argument('--out', required=True)
p.add_argument('--counts-layer', default=None, help='layer holding raw counts; default is X')
p.add_argument('--n-hvg', type=int, default=4000)
p.add_argument('--n-candidates', type=int, default=6500, help='per-source top genes, and size of the candidate list')
p.add_argument('--min-cells', type=int, default=200, help='sources smaller than this are pooled into one HVG batch')
p.add_argument('--technical-regex', default=r'^(MT-|RP[SL][0-9]|HB[ABDEGQMZ][0-9]|ERCC-)|^MALAT1$')
a = p.parse_args()

files = sorted(glob.glob(os.path.join(a.shards, '*.h5ad')))
sources = [os.path.basename(f)[:-5] for f in files]
if not files:
    raise SystemExit(f'no .h5ad files in {a.shards}')
os.makedirs(a.out, exist_ok=True)

# gene lists only (backed mode reads var, not X)
var = {}
for f, s in zip(files, sources):
    B = ad.read_h5ad(f, backed='r')
    var[s] = pd.Index(B.var_names)
    B.file.close()
union = pd.Index(sorted(set().union(*var.values())))
M = pd.DataFrame({s: union.isin(var[s]) for s in sources}, index=union)
M.to_csv(f'{a.out}/measured_in_source.tsv', sep='\t')
common = union[M.all(axis=1).values]
print(f'{len(sources)} sources; union {len(union)} genes; measured in all {len(common)}')
n_top = min(a.n_candidates, len(common))


def counts(f):
    A = ad.read_h5ad(f)
    X = A.layers[a.counts_layer] if a.counts_layer else A.X
    return sp.csr_matrix(X)[:, A.var_names.get_indexer(common)].astype(np.float32)


def rank(X):
    b = ad.AnnData(X=X, var=pd.DataFrame(index=common))
    sc.pp.highly_variable_genes(b, n_top_genes=n_top, flavor='seurat_v3')
    return b.var['highly_variable_rank'].values.astype(float)


ranks, pooled, log = {}, [], {'min_cells': a.min_cells, 'pooled_sources': [], 'loess_failures': []}
for f, s in zip(files, sources):
    X = counts(f)
    if X.shape[0] < a.min_cells:
        pooled.append(X)
        log['pooled_sources'].append(s)
        continue
    try:
        ranks[s] = rank(X)
    except Exception as e:      # singular loess fit in small or low-complexity sources
        pooled.append(X)
        log['pooled_sources'].append(s)
        log['loess_failures'].append({'source': s, 'n_cells': int(X.shape[0]), 'error': str(e)[:200]})
if pooled:
    ranks['pooled_small_sources'] = rank(sp.vstack(pooled, format='csr'))
del pooled

R = pd.DataFrame(ranks, index=common)
with np.errstate(all='ignore'):
    med = np.nanmedian(R.values, axis=1)
hv = pd.DataFrame({'highly_variable_rank': med, 'highly_variable_nbatches': R.notna().sum(1).values}, index=common)
hv['technical'] = hv.index.str.contains(a.technical_regex, case=False, regex=True)
cand = hv.sort_values(['highly_variable_nbatches', 'highly_variable_rank'], ascending=[False, True],
                      kind='mergesort').index[:n_top]
elig = hv.loc[cand]
elig = elig[~elig['technical'] & elig['highly_variable_rank'].notna()].sort_values(
    ['highly_variable_rank', 'highly_variable_nbatches'], ascending=[True, False], kind='mergesort')
sel = elig.index[:a.n_hvg]
hv['candidate'] = hv.index.isin(cand)
hv['highly_variable'] = hv.index.isin(sel)
hv.to_csv(f'{a.out}/hvg.tsv', sep='\t', index_label='gene')
with open(f'{a.out}/hvg_selected.txt', 'w') as h:
    h.write('\n'.join(sel) + '\n')
log.update(n_sources=len(sources), n_union=len(union), n_common=len(common), n_hvg_batches=R.shape[1],
           n_candidates=int(len(cand)), n_technical_among_candidates=int(hv.loc[cand, 'technical'].sum()),
           n_selected=int(len(sel)), n_requested=a.n_hvg, technical_regex=a.technical_regex,
           scanpy=version('scanpy'))
with open(f'{a.out}/hvg_log.json', 'w') as h:
    json.dump(log, h, indent=1)
print(json.dumps(log, indent=1))
if len(sel) < a.n_hvg:
    print(f'WARNING: only {len(sel)} genes selected, {a.n_hvg} requested')
