"""One pass over the original per-unit UMI matrices: cluster x source pseudobulk sums for every
compartment x embedding x resolution, on gene space G (>=95% cell coverage) plus all panel genes.
Only (cluster, source) groups with >=10 cells are stored."""
from base3 import *
import extract3 as E
import time
from multiprocessing import Pool
GP = np.array(sorted(set(E.G) | {g for c in COMPS for g in panel_genes(c)}))
LAB = {}; ROWS = {}
for c in COMPS:
    D = W / c
    ROWS[c] = np.load(D / 'rows.npy')
    LAB[c] = {e: np.load(D / f'{e}_leiden.npy') for e in EMB}
offset = E.offset
def work(i):
    x, genes, lo, hi = E.read_unit(i)
    X, meas = E.to_space(x, genes, GP)
    out = {}
    for c in COMPS:
        r = ROWS[c]; a_, b_ = np.searchsorted(r, [lo, hi])
        if b_ == a_: continue
        loc = r[a_:b_] - lo
        Xc = X[loc]
        res = {}
        for e in EMB:
            for k in range(len(RES)):
                l = LAB[c][e][a_:b_, k].astype(np.int64)
                u, inv = np.unique(l, return_inverse=True)
                ind = sp.csr_matrix((np.ones(len(l), 'f'), (inv, np.arange(len(l)))), shape=(len(u), len(l)))
                res[(e, k)] = (u, np.bincount(inv), (ind @ Xc).astype('f').toarray())
        out[c] = res
    return i, out, meas
if __name__ == '__main__':
    src_of_unit = batch
    nsrc = len(sources)
    acc = {c: {} for c in COMPS}; cnt = {c: {} for c in COMPS}
    for c in COMPS:
        for e in EMB:
            for k in range(len(RES)):
                ncl = int(LAB[c][e][:, k].max()) + 1
                acc[c][(e, k)] = np.zeros((ncl, nsrc, len(GP)), 'f')
                cnt[c][(e, k)] = np.zeros((ncl, nsrc), np.int64)
    meas_cells = np.zeros((nsrc, len(GP))); cells_src = np.zeros(nsrc)
    n = a.singlets.astype(int).values
    t0 = time.time()
    with Pool(12) as pool:
        for j, (i, out, meas) in enumerate(pool.imap_unordered(work, range(len(a)), chunksize=2)):
            s = src_of_unit[i]
            w = offset[i + 1] - offset[i]
            meas_cells[s] += meas * w; cells_src[s] += w
            for c, res in out.items():
                for key, (u, nn, m) in res.items():
                    acc[c][key][u, s] += m; cnt[c][key][u, s] += nn
            if j % 100 == 0: print('units', j, round(time.time() - t0), flush=True)
    measured = meas_cells / np.maximum(cells_src, 1)[:, None]
    for c in COMPS:
        D = W / c
        for e in EMB:
            out = dict(genes=GP, measured=measured.astype('f'))
            for k in range(len(RES)):
                C = cnt[c][(e, k)]; A = acc[c][(e, k)]
                cl, s = np.nonzero(C >= 10)
                out[f'pairs{k}'] = np.c_[cl, s, C[cl, s]]
                out[f'sums{k}'] = A[cl, s]
            np.savez(D / f'pb_{e}.npz', **out)
        print('PASS pseudobulk', c, flush=True)
