#!/usr/bin/env python
"""Pseudobulk (sum of log-normalised X, cell count) of R4 endothelial nodes per unit x node from tme_v1.zarr."""
import sys, os, time
import numpy as np, pandas as pd, zarr, scipy.sparse as sp
from multiprocessing import Pool

ZARR, LABELS, OUT, NPROC = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
BLOCK = 50_000

def work(args):
    r0, r1, rows, grp, ng, ngene = args          # rows: local row idx of endothelial cells, grp: their group ids
    if len(rows) == 0:
        return None
    X = zarr.open(ZARR, mode='r')['X']
    ptr = X['indptr'][r0:r1 + 1].astype(np.int64)
    lo, hi = int(ptr[0]), int(ptr[-1])
    M = sp.csr_matrix((X['data'][lo:hi], X['indices'][lo:hi], ptr - lo), shape=(r1 - r0, ngene))[rows]
    G = sp.csr_matrix((np.ones(len(rows), np.float32), (grp, np.arange(len(rows)))), shape=(ng, len(rows)))
    return (G @ M).tocoo()

def main():
    os.makedirs(OUT, exist_ok=True); t0 = time.time()
    g = zarr.open(ZARR, mode='r')
    cell_id = pd.Index(g['obs']['cell_id'][:].astype(str))
    genes = g['var'][g['var'].attrs['_index']][:].astype(str)
    L = pd.read_csv(LABELS, sep='\t', dtype=str, usecols=['cell_id', 'unit_id', 'source', 'cancer', 'class8', 'name', 'is_node'])
    L = L[(L.class8 == 'Endothelial') & (L.is_node == 'True') & L.name.str.startswith('Endo_')]
    pos = cell_id.get_indexer(L.cell_id)
    print('endothelial node cells', len(L), 'matched in zarr', int((pos >= 0).sum()), flush=True)
    L = L[pos >= 0].copy(); L['row'] = pos[pos >= 0]
    L['unit'] = L.unit_id.str.split('::').str[-1]
    key = L.unit + '\t' + L.name
    codes, cats = pd.factorize(key)
    L['grp'] = codes; ng = len(cats)
    L = L.sort_values('row')
    n = len(cell_id); tasks = []
    rr, gg = L.row.values, L.grp.values
    for r0 in range(0, n, BLOCK):
        r1 = min(r0 + BLOCK, n); a, b = np.searchsorted(rr, [r0, r1])
        tasks.append((r0, r1, rr[a:b] - r0, gg[a:b], ng, len(genes)))
    S = np.zeros((ng, len(genes)), dtype=np.float32)
    with Pool(NPROC) as p:
        for i, m in enumerate(p.imap_unordered(work, tasks)):
            if m is not None:
                np.add.at(S, (m.row, m.col), m.data)
            if i % 10 == 0: print('block', i, '/', len(tasks), round(time.time() - t0), 's', flush=True)
    meta = pd.DataFrame({'unit': [c.split('\t')[0] for c in cats], 'node': [c.split('\t')[1] for c in cats]})
    meta['n_cells'] = np.bincount(codes, minlength=ng)
    um = L.drop_duplicates('unit').set_index('unit')
    meta['source'] = um.source.reindex(meta.unit).values; meta['cancer'] = um.cancer.reindex(meta.unit).values
    keep = S.sum(0) > 0
    np.save(os.path.join(OUT, 'endo_sum_logX.npy'), S[:, keep])
    pd.Series(genes[keep]).to_csv(os.path.join(OUT, 'genes.txt'), index=False, header=False)
    meta.to_csv(os.path.join(OUT, 'groups.tsv'), sep='\t', index=False)
    print('PSEUDOBULK_COMPLETE groups', ng, 'genes', int(keep.sum()), round(time.time() - t0), 's', flush=True)

if __name__ == '__main__':
    main()
