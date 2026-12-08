#!/usr/bin/env python
"""Step 2 of the communication test plan v2 (frozen 2026-12-08), on typed Xenium sections.
S1: set-transcript fraction in ESM1+ vs ESM1- endothelial cells.  S2: same for T cells whose nearest contrast EC (<= 50 um) is ESM1+ vs ESM1-.
Null: ESM1 labels of ECs shuffled inside 200 um tile x depth half (1000 per section) + expression-matched random gene sets.  No SE / Wald z.
usage: sp_comm.py <rcc|tnbc> <h5ad | input_dir> <typing_dir> <out_dir> <nproc>     env: MIN_N (200), MIN_T (50)"""
import sys, os, glob, zlib, re, json
import numpy as np, pandas as pd, h5py, scipy.sparse as sp
from scipy.spatial import cKDTree
from multiprocessing import Pool

MODE, SRC, TYP, OUT, NPROC = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5])
MIN_N, MIN_T = int(os.environ.get('MIN_N', 200)), int(os.environ.get('MIN_T', 50))
NPERM, TILE, RAD, NRAND, NBIN = 1000, 200.0, 50.0, 1000, 20
os.makedirs(OUT, exist_ok=True)
SETS = {'S1': {'EC_adhesion': ['ICAM1', 'VCAM1', 'SELE', 'SELP'], 'EC_chemokine': ['CXCL9', 'CXCL10', 'CXCL11', 'CCL19', 'CXCL12', 'CX3CL1'],
               'EC_inhibit': ['CD274', 'PDCD1LG2', 'LGALS9', 'NECTIN2', 'PVR', 'FASLG', 'IDO1', 'NT5E', 'ENTPD1'],
               'EC_angio_poscontrol': ['ANGPT2', 'APLN', 'DLL4', 'PDGFB'], 'EC_angio_receptor': ['KDR', 'TEK', 'APLNR', 'NOTCH1', 'NOTCH4'], 'gene:ACKR1': ['ACKR1']},
        'S2': {'T_exhaustion': ['PDCD1', 'HAVCR2', 'TIGIT', 'CTLA4', 'LAG3'], 'T_homing': ['CXCR3', 'CCR7', 'CXCR4', 'SELL', 'ITGAL', 'ITGB2', 'ITGA4', 'SELPLG'],
               'T_cytotoxic': ['GZMB', 'PRF1', 'GZMK', 'IFNG', 'NKG7']}}
for k in SETS:
    for g in dict.fromkeys(sum([v for n, v in SETS[k].items() if not n.startswith('gene:')], [])): SETS[k][f'gene:{g}'] = [g]

if MODE == 'rcc':
    h = h5py.File(SRC, 'r'); GL = pd.Index([g.decode() for g in h['var'][h['var'].attrs['_index']][:]])
    a = h['obs']['section_key']; sec = np.asarray(pd.Categorical.from_codes(a['codes'][:], [c.decode() for c in a['categories'][:]]))
    st = np.r_[0, np.flatnonzero(sec[1:] != sec[:-1]) + 1, len(sec)]; SPAN = {sec[x]: (int(x), int(y)) for x, y in zip(st[:-1], st[1:])}; h.close()
else:
    FILES = {re.search(r'_(P\d+)_cell', f).group(1): f for f in glob.glob(f'{SRC}/*_cell_feature_matrix.h5')}; GL = None
    for f in FILES.values():
        m = h5py.File(f, 'r')['matrix']['features']; nm = np.array([x.decode() for x in m['name'][:]])[np.array([x.decode() for x in m['feature_type'][:]]) == 'Gene Expression']
        GL = pd.Index(nm) if GL is None else GL.intersection(nm)
GL = pd.Index(sorted(set(GL)))

def load(s):
    if MODE == 'rcc':
        a, b = SPAN[s]; h = h5py.File(SRC, 'r'); X = h['X']; ip = X['indptr'][a:b + 1].astype(np.int64); lo, hi = ip[0], ip[-1]
        g = pd.Index([x.decode() for x in h['var'][h['var'].attrs['_index']][:]])
        M = sp.csr_matrix((X['data'][lo:hi].astype(np.float32), X['indices'][lo:hi], ip - lo), shape=(b - a, len(g)))
    else:
        m = h5py.File(FILES[s], 'r')['matrix']; nm = np.array([x.decode() for x in m['features']['name'][:]])
        ge = np.array([x.decode() for x in m['features']['feature_type'][:]]) == 'Gene Expression'
        M = sp.csc_matrix((m['data'][:].astype(np.float32), m['indices'][:], m['indptr'][:]), shape=tuple(m['shape'][:])).tocsr()[ge].T.tocsr(); g = pd.Index(nm[ge])
    return M[:, g.get_indexer(GL)].tocsr()

def one(f):
    z = np.load(f, allow_pickle=True); s = os.path.basename(f)[:-4]; rng = np.random.default_rng(zlib.crc32(('comm' + s).encode()))
    xy, lab, tot = z['xy'].astype(np.float64), z['label'], z['total'].astype(np.float64); esm = z['counts'][:, list(z['genes']).index('ESM1')].astype(np.float64)
    ec = lab == 'Endothelial'; res = {'section': s, 'patient': str(z['patient']), 'out': {}}
    contrasts = {'ESM1_ge3_vs_0': (ec & (esm >= 3), ec & (esm == 0)), 'ESM1_ge2_vs_lt2': (ec & (esm >= 2), ec & (esm < 2))}
    if not any(p.sum() >= MIN_N and n.sum() >= MIN_N for p, n in contrasts.values()): return res
    M = load(s); assert M.shape[0] == len(lab), (s, M.shape, len(lab))
    tsel_all = np.flatnonzero(lab == 'T_NK')
    for cn, (pm, nm_) in contrasts.items():
        if pm.sum() < MIN_N or nm_.sum() < MIN_N: continue
        idx = np.flatnonzero(pm | nm_); y = pm[idx]; p = xy[idx]; d = tot[idx]
        tile = np.floor(p[:, 0] / TILE).astype(np.int64) * 100003 + np.floor(p[:, 1] / TILE).astype(np.int64)
        med = pd.Series(d).groupby(tile).transform('median').values
        _, inv = np.unique(tile * 2 + (d > med), return_inverse=True); o0 = np.argsort(inv, kind='stable'); ys = y[o0]
        P = np.empty((NPERM, len(y)), dtype=np.float32)
        for k in range(NPERM):
            o = np.lexsort((rng.random(len(inv)), inv)); P[k, o] = ys
        def pack(Msub, tsub, lab_obs, Pm):
            return dict(pos=np.asarray(lab_obs @ Msub).ravel(), all=np.asarray(Msub.sum(0)).ravel(), Npos=np.asarray((Msub.T @ Pm.T).T, dtype=np.float32),
                        tpos=float(lab_obs @ tsub), tall=float(tsub.sum()), Tpos=Pm @ tsub.astype(np.float32), n_pos=int(lab_obs.sum()), n_neg=int(len(lab_obs) - lab_obs.sum()))
        yf = y.astype(np.float32)
        res['out'][('S1', cn)] = pack(M[idx], d - esm[idx], yf, P)
        dist, nn = cKDTree(p).query(xy[tsel_all], k=1, distance_upper_bound=RAD); ok = np.isfinite(dist)
        ts, nn = tsel_all[ok], nn[ok]
        if len(ts) and min(y[nn].sum(), (~y[nn]).sum()) >= MIN_T:
            res['out'][('S2', cn)] = pack(M[ts], tot[ts], yf[nn], P[:, nn])
    return res

def lr(pos, al, tpos, tall):
    return np.log((pos + 0.5) / np.maximum(tpos, 1)) - np.log((al - pos + 0.5) / np.maximum(tall - tpos, 1))

if __name__ == '__main__':
    files = sorted(glob.glob(f'{TYP}/*.npz'))
    with Pool(NPROC) as pool: R = pool.map(one, files, chunksize=1)
    rng = np.random.default_rng(20261211); rows, srows = [], []
    for kind in ('S1', 'S2'):
        for cn in ('ESM1_ge3_vs_0', 'ESM1_ge2_vs_lt2'):
            D = [(r['section'], r['patient'], r['out'][(kind, cn)]) for r in R if (kind, cn) in r['out']]
            pats = sorted({p for _, p, _ in D})
            if len(pats) < 2: continue
            tot_g = sum(d['all'] for _, _, d in D); frac = tot_g / sum(d['tall'] for _, _, d in D)
            pool_g = np.flatnonzero((tot_g >= 200) & (GL != 'ESM1'))
            bins = pd.qcut(pd.Series(frac[pool_g]).rank(method='first'), NBIN, labels=False).values
            bin_of = dict(zip(pool_g, bins)); by_bin = {b: pool_g[bins == b] for b in range(NBIN)}
            def cohort(gi):
                """gi: (n_sets, k) gene index matrix -> cohort excess (n_sets,), cohort null (n_sets, NPERM), per-patient excess."""
                ex, nl = {}, {}
                for s, p, d in D:
                    o = lr(d['pos'][gi].sum(1), d['all'][gi].sum(1), d['tpos'], d['tall'])                       # n_sets
                    N = lr(d['Npos'][:, gi].sum(2), d['all'][gi].sum(1)[None], d['Tpos'][:, None], d['tall'])   # NPERM x n_sets
                    ex.setdefault(p, []).append(o - N.mean(0)); nl.setdefault(p, []).append((N - N.mean(0)).T)
                pe = np.vstack([np.median(np.vstack(ex[p]), 0) for p in pats])                                   # patients x n_sets
                pn = np.mean([np.median(np.stack(nl[p]), 0) for p in pats], 0)                                   # n_sets x NPERM
                return pe.mean(0), pn, pe
            for sname, gl in SETS[kind].items():
                gi = [GL.get_loc(g) for g in gl if g in GL and GL.get_loc(g) in bin_of]
                if not gi: rows.append(dict(kind=kind, contrast=cn, set=sname, n_genes=0)); continue
                obs, null, pe = cohort(np.array([gi])); obs, null, pe = obs[0], null[0], pe[:, 0]
                rg = np.array([[rng.choice(by_bin[bin_of[x]]) for x in gi] for _ in range(NRAND)])
                rn = cohort(rg)[0]
                rows.append(dict(kind=kind, contrast=cn, set=sname, n_genes=len(gi), genes_used=';'.join(GL[gi]), n_patients=len(pats), n_sections=len(D),
                                 cohort_excess_logratio=float(obs), fold=float(np.exp(obs)), patients_positive=int((pe > 0).sum()), patients_negative=int((pe < 0).sum()),
                                 patient_median_fold=float(np.exp(np.median(pe))), perm_p=(1 + (np.abs(null) >= abs(obs)).sum()) / (NPERM + 1),
                                 gene_null_mean=float(rn.mean()), gene_null_sd=float(rn.std()),
                                 gene_null_p_two_sided=(1 + (np.abs(rn - rn.mean()) >= abs(obs - rn.mean())).sum()) / (NRAND + 1),
                                 set_transcripts_total=float(tot_g[gi].sum())))
            for s, p, d in D: srows.append(dict(kind=kind, contrast=cn, section=s, patient=p, n_pos=d['n_pos'], n_neg=d['n_neg']))
            print(kind, cn, 'patients', len(pats), 'sections', len(D), flush=True)
    pd.DataFrame(rows).to_csv(f'{OUT}/cohort_stats.tsv', sep='\t', index=False); pd.DataFrame(srows).to_csv(f'{OUT}/section_counts.tsv', sep='\t', index=False)
    json.dump({'SETS': SETS, 'MIN_N': MIN_N, 'MIN_T': MIN_T, 'NPERM': NPERM, 'NRAND': NRAND, 'n_genes_panel': len(GL)}, open(f'{OUT}/params.json', 'w'), indent=1)
    print('SP_COMM_DONE')
