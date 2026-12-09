#!/usr/bin/env python
"""Score all 41 Gavish 2023 malignant meta-programmes on the malignant cells of integration_v2 with two methods.

raw     mean of X (log-normalised) over programme genes            -> same as score_malignant_gavish.py of the 2026-12-07 run
gavish  authors' MP_distribution.R / scalop::sigScores defaults, applied per unit (their "sample"):
        counts -> log2(CP100k + 1) [= log2(CPM/10 + 1)]; genes row-centred within the unit's malignant cells;
        genes ranked by mean and cut into 30 equal-count bins; 100 bin-matched control genes per programme gene
        (sampled without replacement); score = mean(programme genes) - mean(control genes);
        a programme with < 50% of its genes available in the unit is not scored (NaN).
        Deviations from the authors' script: the gene universe of a unit is the genes detected in its malignant cells
        (the atlas matrix has ~99k features); units with < MIN_CELLS malignant cells are not scored.
args: integration_v2.zarr malignancy_v1_dir MP_long.tsv out_dir nproc
"""
import sys, os, glob, json, time, re
import numpy as np, pandas as pd, zarr, scipy.sparse as sp
from multiprocessing import Pool
ZARR, MALDIR, MPFILE, OUT, NPROC = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5])
MIN_CELLS, NBIN, NCTRL, SEED = 50, 30, 100, 20261209
mp = pd.read_csv(MPFILE, sep='\t', dtype=str)
NAMES, GENES = [], []
for name, d in mp.groupby('mp', sort=False):
    num = int(re.match(r'MP(\d+)', name).group(1))
    NAMES.append('Mal_MP%02d_' % num + re.sub(r'[^A-Za-z0-9]+', '', re.sub(r'^MP\d+\s*', '', name))); GENES.append(d.gene.tolist())
assert len(NAMES) == 41
G = None

def csr_rows(grp, rows, ncol):
    r0, r1 = int(rows[0]), int(rows[-1]) + 1
    ptr = grp['indptr'][r0:r1 + 1].astype(np.int64); lo, hi = int(ptr[0]), int(ptr[-1])
    m = sp.csr_matrix((grp['data'][lo:hi], grp['indices'][lo:hi], ptr - lo), shape=(r1 - r0, ncol))
    return m[rows - r0]

def work(task):
    ui, rows, gidx_lists, ncol = task
    g = zarr.open(ZARR, mode='r')
    n = len(rows)
    X = csr_rows(g['X'], rows, ncol).astype(np.float64)
    raw = np.column_stack([np.asarray(X[:, gi].mean(1)).ravel() for gi in gidx_lists]).astype(np.float32)
    gav = np.full((n, len(gidx_lists)), np.nan, dtype=np.float32); info = (ui, n, 0, 0)
    if n >= MIN_CELLS:
        C = csr_rows(g['layers']['counts'], rows, ncol).astype(np.float64)
        tot = np.asarray(C.sum(1)).ravel(); tot[tot == 0] = 1.0
        L = sp.diags(1e5 / tot) @ C; L.data = np.log2(L.data + 1.0)
        m = np.asarray(L.mean(0)).ravel()
        uni = np.flatnonzero(m > 0); order = uni[np.argsort(m[uni], kind='stable')]
        binid = np.full(ncol, -1, dtype=np.int32)
        binid[order] = np.minimum((np.arange(len(order)) * NBIN) // len(order), NBIN - 1)
        members = [order[binid[order] == b] for b in range(NBIN)]
        rng = np.random.default_rng(SEED + ui)
        A = np.zeros((ncol, len(gidx_lists))); scored = 0
        for j, gi in enumerate(gidx_lists):
            gi = np.asarray(gi); ok = gi[binid[gi] >= 0]
            if len(ok) < 0.5 * len(gi): continue
            ctrl = np.concatenate([rng.choice(members[binid[x]], size=min(NCTRL, len(members[binid[x]])), replace=False) for x in ok])
            A[ok, j] += 1.0 / len(ok); np.add.at(A[:, j], ctrl, -1.0 / len(ctrl)); scored += 1
        S = (L @ sp.csc_matrix(A)).toarray() - (m @ A)[None, :]
        S[:, np.abs(A).sum(0) == 0] = np.nan
        gav = S.astype(np.float32); info = (ui, n, len(uni), scored)
    return ui, raw, gav, info

def main():
    global G
    os.makedirs(OUT, exist_ok=True); t0 = time.time()
    g = zarr.open(ZARR, mode='r'); obs = g['obs']
    cell_id = pd.Index(obs['cell_id'][:].astype(str)); n = len(cell_id)
    def cat(k):
        a = obs[k]; return np.asarray(pd.Categorical.from_codes(a['codes'][:], a['categories'][:].astype(str)))
    unit, source = cat('unit_id'), cat('source')
    mal = np.zeros(n, dtype=bool)
    for f in sorted(glob.glob(os.path.join(MALDIR, '*.tsv.gz'))):
        d = pd.read_csv(f, sep='\t', usecols=['cell_id', 'malignancy_call'], dtype=str)
        pos = cell_id.get_indexer(d.cell_id[d.malignancy_call == 'malignant']); mal[pos[pos >= 0]] = True
    genes = pd.Index(g['var'][g['var'].attrs['_index']][:].astype(str)); ncol = len(genes)
    gidx = [genes.get_indexer([x for x in gl if x in genes]) for gl in GENES]
    missing = {nm: [x for x in gl if x not in genes] for nm, gl in zip(NAMES, GENES)}
    rows = np.flatnonzero(mal); print('cells', n, 'malignant', len(rows), 'missing genes', {k: v for k, v in missing.items() if v}, flush=True)
    u_codes, u_inv = np.unique(unit[rows], return_inverse=True)
    o = np.argsort(u_inv, kind='stable'); bounds = np.r_[0, np.cumsum(np.bincount(u_inv))]
    tasks = []; span = []
    for ui in range(len(u_codes)):
        r = rows[o[bounds[ui]:bounds[ui + 1]]]; tasks.append((ui, r, gidx, ncol)); span.append((r[-1] - r[0] + 1) / len(r))
    print('units', len(tasks), 'max row-span / malignant cells', round(max(span), 1), 'median', round(float(np.median(span)), 2), flush=True)
    tasks.sort(key=lambda t: -len(t[1]))
    RAW = np.zeros((len(rows), 41), np.float32); GAV = np.full((len(rows), 41), np.nan, np.float32); infos = []
    where = {t[0]: o[bounds[t[0]]:bounds[t[0] + 1]] for t in tasks}
    with Pool(NPROC) as p:
        for i, (ui, raw, gav, info) in enumerate(p.imap_unordered(work, tasks, chunksize=1)):
            RAW[where[ui]] = raw; GAV[where[ui]] = gav; infos.append(info)
            if i % 100 == 0: print('unit', i, '/', len(tasks), round(time.time() - t0), 's', flush=True)
    np.save(os.path.join(OUT, 'raw_scores_PRIVATE.npy'), RAW); np.save(os.path.join(OUT, 'gavish_scores_PRIVATE.npy'), GAV)
    pd.DataFrame({'cell_id': cell_id[rows], 'unit_id': unit[rows], 'source': source[rows]}).to_csv(os.path.join(OUT, 'cells_PRIVATE.tsv.gz'), sep='\t', index=False)
    I = pd.DataFrame(infos, columns=['ui', 'malignant_cells', 'genes_detected', 'programmes_scored']); I.insert(0, 'unit_id', u_codes[I.ui]); I = I.drop(columns='ui')
    I.to_csv(os.path.join(OUT, 'unit_scoring_info.tsv'), sep='\t', index=False)
    summ = dict(malignant=int(len(rows)), units=len(tasks), units_scored_gavish=int((I.programmes_scored > 0).sum()), programmes=NAMES, missing_genes=missing,
                genes_detected_median=float(I.genes_detected[I.genes_detected > 0].median()), programmes_scored_min=int(I.programmes_scored[I.programmes_scored > 0].min()),
                nbin=NBIN, nctrl=NCTRL, min_cells=MIN_CELLS, seed=SEED, seconds=round(time.time() - t0))
    json.dump(summ, open(os.path.join(OUT, 'scoring_summary.json'), 'w'), indent=1); print('SCORING_COMPLETE', json.dumps({k: v for k, v in summ.items() if k not in ('programmes', 'missing_genes')}), flush=True)

if __name__ == '__main__':
    main()
