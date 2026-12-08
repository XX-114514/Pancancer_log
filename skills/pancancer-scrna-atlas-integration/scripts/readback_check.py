#!/usr/bin/env python
"""Read-back validation of an integrated store. Only reads; run it separately from the step that wrote the store.

Checks unique cell IDs, integer raw counts, agreement of shapes, finite
embeddings, the number of HVGs, the measured mask, and (with --shards) that
per-source cell numbers and raw-count sums equal the input shards. Sparse layers
are read in row blocks, so the store never has to fit in memory.

    python readback_check.py --store demo/atlas/atlas.zarr --shards demo/shards --n-hvg 4000

Exit code 0 if every check passes, 1 otherwise. Writes <store>.readback.json.
"""
import argparse
import glob
import json
import os
import sys

import anndata as ad
import h5py
import numpy as np
import scipy.sparse as sp
import zarr
from anndata.io import read_elem, sparse_dataset

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument('--store', required=True, help='.zarr or .h5ad')
p.add_argument('--shards', default=None, help='input shards to compare cell numbers and count sums against')
p.add_argument('--shard-counts-layer', default=None, help='layer with raw counts in the shards; default: counts if present, else X')
p.add_argument('--counts-layer', default='counts')
p.add_argument('--source-col', default='source')
p.add_argument('--n-hvg', type=int, default=None)
p.add_argument('--block', type=int, default=200_000, help='rows per block when scanning counts')
p.add_argument('--out', default=None)
a = p.parse_args()

g = zarr.open_group(a.store, mode='r') if os.path.isdir(a.store) else h5py.File(a.store, 'r')
obs, var = read_elem(g['obs']), read_elem(g['var'])
n, m = len(obs), len(var)
checks = {}


def check(name, ok, detail=''):
    checks[name] = {'pass': bool(ok), 'detail': str(detail)}
    print(('PASS  ' if ok else 'FAIL  ') + name + (f'  [{detail}]' if detail else ''))


def shape_of(node):
    enc = dict(node.attrs).get('encoding-type', '')
    return tuple(int(x) for x in node.attrs['shape']) if enc in ('csr_matrix', 'csc_matrix') else tuple(node.shape)


check('cell IDs unique', obs.index.is_unique, f'{n} cells')
check('gene names unique', var.index.is_unique, f'{m} genes')
check('X shape', shape_of(g['X']) == (n, m), shape_of(g['X']))
for k in (g['layers'].keys() if 'layers' in g else []):
    check(f'layers[{k}] shape', shape_of(g['layers'][k]) == (n, m), shape_of(g['layers'][k]))
for k in (g['obsm'].keys() if 'obsm' in g else []):
    E = np.asarray(g['obsm'][k][:]) if not dict(g['obsm'][k].attrs).get('encoding-type', '').startswith('cs') else None
    if E is None:
        continue
    check(f'obsm[{k}] rows', E.shape[0] == n, E.shape)
    check(f'obsm[{k}] finite', np.isfinite(E).all())

if a.n_hvg is not None:
    got = int(var['highly_variable'].sum()) if 'highly_variable' in var else -1
    check('HVG number', got == a.n_hvg, f'{got} selected, {a.n_hvg} expected')

uns = read_elem(g['uns']) if 'uns' in g else {}
if 'varm' in g and 'measured_in_source' in g['varm']:
    Ms = np.asarray(g['varm']['measured_in_source'][:])
    cols = list(uns.get('measured_in_source_columns', []))
    check('measured mask shape', Ms.shape[0] == m and Ms.dtype == bool, Ms.shape)
    check('measured mask column order recorded', len(cols) == Ms.shape[1], f'{len(cols)} names for {Ms.shape[1]} columns')
else:
    check('measured mask present', False, 'varm[measured_in_source] missing')

# raw counts: integers, and per-source totals
per_source = {}
if 'layers' in g and a.counts_layer in g['layers']:
    D = sparse_dataset(g['layers'][a.counts_layer])
    src = obs[a.source_col].astype(str).values
    integer, nonneg = True, True
    for s0 in range(0, n, a.block):
        X = sp.csr_matrix(D[s0:min(s0 + a.block, n)])
        integer &= bool(np.array_equal(X.data, np.round(X.data)))
        nonneg &= bool((X.data >= 0).all())
        rs = np.asarray(X.sum(1)).ravel()
        for s in np.unique(src[s0:s0 + a.block]):
            k = src[s0:s0 + a.block] == s
            d = per_source.setdefault(s, {'n_cells': 0, 'counts_sum': 0})
            d['n_cells'] += int(k.sum())
            d['counts_sum'] += int(round(float(rs[k].sum())))
    check('raw counts are integers', integer)
    check('raw counts are non-negative', nonneg)
else:
    check('raw counts layer present', False, f'layers[{a.counts_layer}] missing')

if a.shards and per_source:
    bad = []
    files = sorted(glob.glob(os.path.join(a.shards, '*.h5ad')))
    for f in files:
        s = os.path.basename(f)[:-5]
        A = ad.read_h5ad(f)
        layer = a.shard_counts_layer or ('counts' if 'counts' in A.layers else None)
        X = A.layers[layer] if layer else A.X
        exp = (int(A.n_obs), int(X.sum()))
        got = (per_source.get(s, {}).get('n_cells', 0), per_source.get(s, {}).get('counts_sum', 0))
        if exp != got:
            bad.append(f'{s}: shard {exp}, store {got}')
    check('per-source cell numbers and count sums equal the shards', not bad and len(files) == len(per_source),
          '; '.join(bad[:5]) or f'{len(files)} sources')

res = {'store': a.store, 'n_cells': n, 'n_genes': m, 'all_pass': all(c['pass'] for c in checks.values()),
       'checks': checks, 'per_source': per_source}
out = a.out or a.store.rstrip('/') + '.readback.json'
with open(out, 'w') as h:
    json.dump(res, h, indent=1)
print('ALL PASS' if res['all_pass'] else 'FAILED', '->', out)
sys.exit(0 if res['all_pass'] else 1)
