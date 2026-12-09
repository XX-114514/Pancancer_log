#!/usr/bin/env python
"""Per-unit pseudobulk from integration_v2: sum of X over malignant cells (all genes) and IFNG over R4 CD8T / CD4T cells.
args: integration_v2.zarr malignancy_v1_dir r4_cell_labels.tsv.gz out_dir nproc"""
import sys, os, glob, time
import numpy as np, pandas as pd, zarr, scipy.sparse as sp
from multiprocessing import Pool
ZARR, MALDIR, LAB, OUT, NPROC = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5]); BLOCK = 50_000
G = {}
def work(r0):
    r1 = min(r0 + BLOCK, G['n']); X = zarr.open(ZARR, mode='r')['X']
    ptr = X['indptr'][r0:r1 + 1].astype(np.int64); lo, hi = int(ptr[0]), int(ptr[-1])
    M = sp.csr_matrix((X['data'][lo:hi], X['indices'][lo:hi], ptr - lo), shape=(r1 - r0, G['ngene']))
    grp = G['grp'][r0:r1]; out = {}
    m = np.flatnonzero(grp == 1)
    if len(m):
        u = G['unit'][r0:r1][m]; S = sp.csr_matrix((np.ones(len(m)), (u, np.arange(len(m)))), shape=(G['nunit'], len(m)))
        out['mal'] = (S @ M[m]).tocoo()
    t = np.flatnonzero(grp >= 2)
    if len(t):
        ifng = np.asarray(M[t][:, G['ifng']].todense()).ravel()
        out['t'] = pd.DataFrame({'u': G['unit'][r0:r1][t], 'g': grp[t], 'ifng': ifng, 'pos': ifng > 0})
    return out
def main():
    os.makedirs(OUT, exist_ok=True); t0 = time.time()
    g = zarr.open(ZARR, mode='r'); obs = g['obs']
    cell_id = pd.Index(obs['cell_id'][:].astype(str)); n = len(cell_id)
    a = obs['unit_id']; units = a['categories'][:].astype(str); ucode = a['codes'][:].astype(np.int64)
    genes = pd.Index(g['var'][g['var'].attrs['_index']][:].astype(str))
    grp = np.zeros(n, np.int8)
    for f in sorted(glob.glob(os.path.join(MALDIR, '*.tsv.gz'))):
        d = pd.read_csv(f, sep='\t', usecols=['cell_id', 'malignancy_call'], dtype=str)
        p = cell_id.get_indexer(d.cell_id[d.malignancy_call == 'malignant']); grp[p[p >= 0]] = 1
    L = pd.read_csv(LAB, sep='\t', usecols=['cell_id', 'class8'], dtype=str)
    for c, k in (('CD8T', 2), ('CD4T', 3)):
        p = cell_id.get_indexer(L.cell_id[L.class8 == c]); p = p[p >= 0]
        grp[p] = np.where(grp[p] == 1, 1, k)
    print('malignant', int((grp == 1).sum()), 'CD8T', int((grp == 2).sum()), 'CD4T', int((grp == 3).sum()), flush=True)
    G.update(n=n, ngene=len(genes), grp=grp, unit=ucode, nunit=len(units), ifng=int(genes.get_loc('IFNG')))
    S = sp.csr_matrix((len(units), len(genes))); T = []
    with Pool(NPROC) as p:
        for i, o in enumerate(p.imap_unordered(work, range(0, n, BLOCK))):
            if 'mal' in o: S = S + o['mal'].tocsr()
            if 't' in o: T.append(o['t'])
            if i % 10 == 0: print('block', i, round(time.time() - t0), 's', flush=True)
    nmal = np.bincount(ucode[grp == 1], minlength=len(units))
    keep = nmal > 0; S = S[keep]; mean = sp.diags(1.0 / nmal[keep]) @ S
    colkeep = np.asarray((S != 0).sum(0)).ravel() > 0
    np.save(os.path.join(OUT, 'malignant_mean_X_PRIVATE.npy'), np.asarray(mean[:, colkeep].todense(), dtype=np.float32))
    pd.Series(genes[colkeep]).to_csv(os.path.join(OUT, 'genes.txt'), index=False, header=False)
    pd.DataFrame({'unit_id': units[keep], 'malignant_cells': nmal[keep]}).to_csv(os.path.join(OUT, 'units.tsv'), sep='\t', index=False)
    T = pd.concat(T); T['unit_id'] = units[T.u.to_numpy()]; T['cls'] = T.g.map({2: 'CD8T', 3: 'CD4T'})
    A = T.groupby(['unit_id', 'cls']).agg(cells=('ifng', 'size'), IFNG_mean=('ifng', 'mean'), IFNG_pos_frac=('pos', 'mean')).unstack('cls')
    A.columns = [f'{b}_{a}' for a, b in A.columns]; A.to_csv(os.path.join(OUT, 'tcell_IFNG_by_unit.tsv'), sep='\t')
    print('PSEUDOBULK_DONE units', int(keep.sum()), 'genes', int(colkeep.sum()), round(time.time() - t0), 's', flush=True)
if __name__ == '__main__': main()
