#!/usr/bin/env python
"""Check per-source raw-count shards against the admission rules and the obs schema.

Reads one shard at a time. Writes an admission table (one row per source, with a
verdict and the reasons) and, optionally, finds cells duplicated across sources
by an order-independent fingerprint of the full count profile.

    python check_sources.py --shards demo/shards --out demo/admission.tsv --duplicates

Expected input: <shards>/<source>.h5ad with raw integer counts in X (or in
layers[<--counts-layer>]) and gene symbols in var_names.
"""
import argparse
import glob
import hashlib
import json
import os

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument('--shards', required=True)
p.add_argument('--out', required=True, help='admission table (TSV)')
p.add_argument('--counts-layer', default=None, help='layer holding raw counts; default is X')
p.add_argument('--required-obs', default='cell_id,source,sample_id,patient_id',
               help='comma-separated obs columns every shard must have')
p.add_argument('--min-genes-measured', type=int, default=15000)
p.add_argument('--min-patients', type=int, default=3)
p.add_argument('--depth-fold', type=float, default=3.0,
               help='source median UMI must be within 1/fold to fold of the cross-source median')
p.add_argument('--duplicates', action='store_true', help='also fingerprint cells and report cross-source duplicates')
p.add_argument('--min-genes-for-fingerprint', type=int, default=200,
               help='ignore cells with fewer detected genes in the duplicate check')
a = p.parse_args()

MASK = np.uint64(0xFFFFFFFFFFFFFFFF)


def gene_key(g):
    """Stable 64-bit key of a gene symbol (the same in every source)."""
    return np.uint64(int.from_bytes(hashlib.blake2b(g.encode(), digest_size=8).digest(), 'little'))


def mix(x):
    """splitmix64 finaliser."""
    x = (x ^ (x >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
    x = (x ^ (x >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
    return x ^ (x >> np.uint64(31))


def fingerprints(X, keys):
    """Sum over a cell's nonzero entries of hash(gene, count), modulo 2**64.

    Unmeasured genes and zeros contribute nothing, so the same cell stored in two
    sources with different gene lists still gets the same value as long as every
    gene it expresses is present in both.
    """
    with np.errstate(over='ignore'):
        h = mix(keys[X.indices] + np.uint64(0x9E3779B97F4A7C15) * X.data.astype(np.uint64))
        out = np.zeros(X.shape[0], np.uint64)
        nz = np.diff(X.indptr) > 0
        out[nz] = np.add.reduceat(h, X.indptr[:-1][nz])
    return out


required = [c for c in a.required_obs.split(',') if c]
files = sorted(glob.glob(os.path.join(a.shards, '*.h5ad')))
if not files:
    raise SystemExit(f'no .h5ad files in {a.shards}')

rows, fp, seen_ids = [], [], {}
for f in files:
    A = ad.read_h5ad(f)
    name = os.path.basename(f)[:-5]
    X = A.layers[a.counts_layer] if a.counts_layer else A.X
    r = {'source': name, 'n_cells': A.n_obs, 'n_genes_measured': A.n_vars, 'problems': []}
    if not sp.issparse(X):
        r['problems'].append('X is dense')
        X = sp.csr_matrix(X)
    X = sp.csr_matrix(X)
    if not np.array_equal(X.data, np.round(X.data)) or (X.data < 0).any():
        r['problems'].append('counts are not non-negative integers')
    if not A.var_names.is_unique:
        r['problems'].append(f'{int(A.var_names.duplicated().sum())} duplicate gene symbols (sum them)')
    missing = [c for c in required if c not in A.obs]
    if missing:
        r['problems'].append('missing obs columns: ' + ','.join(missing))
    if not A.obs_names.is_unique:
        r['problems'].append('obs_names not unique within source')
    clash = [s for s in seen_ids if seen_ids[s] & set(A.obs_names[:1000])]
    if clash:
        r['problems'].append('cell IDs collide with ' + ','.join(clash))
    seen_ids[name] = set(A.obs_names)
    if 'source' in A.obs and A.obs['source'].nunique() != 1:
        r['problems'].append('more than one value in obs.source')
    umi = np.asarray(X.sum(1)).ravel()
    r['median_umi'] = float(np.median(umi))
    r['median_genes'] = float(np.median(np.diff(X.indptr)))
    r['n_patients'] = int(A.obs['patient_id'].nunique()) if 'patient_id' in A.obs else -1
    r['n_samples'] = int(A.obs['sample_id'].nunique()) if 'sample_id' in A.obs else -1
    r['indices_dtype'] = str(X.indices.dtype)
    if A.n_vars < a.min_genes_measured:
        r['problems'].append(f'fewer than {a.min_genes_measured} genes measured')
    if 0 <= r['n_patients'] < a.min_patients:
        r['problems'].append(f'fewer than {a.min_patients} patients')
    if a.duplicates:
        keys = np.array([gene_key(g) for g in A.var_names], np.uint64)
        fp.append(pd.DataFrame({'cell_id': A.obs_names.values, 'source': name,
                                'fingerprint': fingerprints(X, keys),
                                'n_genes': np.diff(X.indptr), 'n_umi': umi.astype(np.int64)}))
    rows.append(r)
    del A, X

T = pd.DataFrame(rows)
ref = float(np.median(T['median_umi']))
T['umi_ratio_to_cross_source_median'] = T['median_umi'] / ref
for i, r in T.iterrows():
    if not (1 / a.depth_fold <= r['umi_ratio_to_cross_source_median'] <= a.depth_fold):
        r['problems'].append(f'median UMI outside 1/{a.depth_fold:g} to {a.depth_fold:g} times the cross-source median')
T['verdict'] = ['pass' if not x else 'review' for x in T['problems']]
T['problems'] = ['; '.join(x) for x in T['problems']]
T.to_csv(a.out, sep='\t', index=False)
summary = {'n_sources': len(T), 'n_pass': int((T['verdict'] == 'pass').sum()),
           'cross_source_median_umi': ref, 'n_cells': int(T['n_cells'].sum())}

if a.duplicates:
    F = pd.concat(fp, ignore_index=True)
    F = F[F['n_genes'] >= a.min_genes_for_fingerprint]
    # the same fingerprint, gene count and UMI total in two different sources
    g = F.groupby(['fingerprint', 'n_genes', 'n_umi'])['source'].transform('nunique')
    D = F[g > 1].sort_values(['fingerprint', 'source'])
    dup_out = os.path.splitext(a.out)[0] + '.cross_source_duplicates.tsv'
    D.to_csv(dup_out, sep='\t', index=False)
    summary['cross_source_duplicate_cells'] = int(len(D))
    summary['cross_source_duplicate_groups'] = int(D['fingerprint'].nunique())
    summary['duplicates_table'] = dup_out

print(T[['source', 'n_cells', 'n_genes_measured', 'median_umi', 'n_patients', 'verdict', 'problems']].to_string(index=False))
print(json.dumps(summary, indent=1))
with open(os.path.splitext(a.out)[0] + '.summary.json', 'w') as h:
    json.dump(summary, h, indent=1)
