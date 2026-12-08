#!/usr/bin/env python
"""Endothelial MHC-II in-situ test plan v1 (frozen 2026-12-08, H4) on SCP2510 lung MERFISH.
Non-tip ECs near vs far from ESM1+ ECs; set transcript share; stratified label permutation + expression-matched gene sets.
Inference: permutation p and matched gene-set p only.  No SE / Wald z.
usage: mhc2_insitu.py <h5ad> <out_dir>"""
import sys, os, zlib, json
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
from scipy.spatial import cKDTree
from multiprocessing import Pool

SRC, OUT = sys.argv[1], sys.argv[2]; os.makedirs(OUT, exist_ok=True)
NPERM, TILE, MIN_N, NRAND, NBIN, R_T, R_APC = 1000, 200.0, 200, 1000, 10, 50.0, 15.0
TSET = ['CD8 T', 'CD4 T', 'Treg', 'TCF7+ CD4 T', 'TCF7+ CD8 T', 'CXCL13+ CD4 T', 'CXCL13+ CD8 T', 'TCF7+PD1+ CD8 T']
# contrast: (kind, ESM1 threshold for "ESM1+", near radius, far radius)
CONTRASTS = {'nontip_near50_far100_ge2': ('nb', 2, 50.0, 100.0), 'nontip_near50_far100_ge1': ('nb', 1, 50.0, 100.0),
             'nontip_near100_far200_ge2': ('nb', 2, 100.0, 200.0), 'own_ESM1_ge2_vs_0': ('own', 2, None, None)}
SCHEMES = ['S0_tile_x_depth', 'S1_tile_x_Ttertile', 'S2_tile_x_APCadj', 'S3_noAPC_tile_x_Ttertile']
SETS = {'MHCII': ['HLA-DRA', 'HLA-DRB1', 'CD74'], 'IFN_response': ['STAT1', 'IRF1', 'GBP1', 'GBP4', 'CXCL9', 'CXCL10', 'CXCL11', 'IDO1', 'PSMB9', 'TAP1'],
        'MHCI': ['HLA-C', 'HLA-E'], 'EC_angio_poscontrol': ['ANGPT2', 'APLN', 'DLL4', 'PDGFB', 'KDR']}
for g in ['HLA-DRA', 'HLA-DRB1', 'CD74']: SETS[f'gene:{g}'] = [g]

A = ad.read_h5ad(SRC); GL = pd.Index(A.var_names); X = sp.csr_matrix(A.layers['counts']).astype(np.float32)
OBS = A.obs[['donor_id', 'type_lvl1', 'type_lvl2']].astype(str); XY = np.asarray(A.obsm['spatial'], dtype=np.float64); del A
gi = lambda n: GL.get_loc(n)
MISSING = [g for gl in SETS.values() for g in gl if g not in GL]

def strata_perm(st, y, rng):
    _, inv = np.unique(st, return_inverse=True); o0 = np.argsort(inv, kind='stable'); ys = y[o0]
    P = np.empty((NPERM, len(y)), dtype=bool)
    for k in range(NPERM):
        o = np.lexsort((rng.random(len(inv)), inv)); P[k, o] = ys
    g = pd.DataFrame({'s': inv, 'y': y}).groupby('s').y.agg(['sum', 'size']); mixed = (g['sum'] > 0) & (g['sum'] < g['size'])
    return P, float(g['size'][mixed].sum() / len(y))

def one(pt):
    rng = np.random.default_rng(zlib.crc32(('mhc2' + pt).encode())); m = (OBS.donor_id == pt).values
    xy = XY[m]; l1 = OBS.type_lvl1.values[m]; l2 = OBS.type_lvl2.values[m]; M = X[m]; tot = np.asarray(M.sum(1)).ravel().astype(np.float64)
    esm_all = np.asarray(M[:, gi('ESM1')].todense()).ravel()
    ec = (l1 == 'Endothelial') & (l2 != 'Lymphatic'); eidx = np.flatnonzero(ec); p = xy[eidx]; e = esm_all[eidx]
    tc = cKDTree(xy[np.isin(l2, TSET)]).query_ball_point(p, R_T, return_length=True).astype(np.int64)
    apc = cKDTree(xy[(l1 == 'Myeloid') | (l2 == 'B')]).query_ball_point(p, R_APC, return_length=True) > 0
    q = np.quantile(tc, [1 / 3, 2 / 3]); tb = np.digitize(tc, q, right=True).astype(np.int64)
    t200 = np.floor(p[:, 0] / TILE).astype(np.int64) * 100003 + np.floor(p[:, 1] / TILE).astype(np.int64)
    d = tot[eidx]; dh = (d > pd.Series(d).groupby(t200).transform('median').values).astype(np.int64)
    Me = M[eidx]; den = d - e
    qc, expr = [], {}
    cnt = {}
    def ncount(thr, r):
        if (thr, r) not in cnt: cnt[(thr, r)] = cKDTree(p[e >= thr]).query_ball_point(p, r, return_length=True) if (e >= thr).sum() else np.zeros(len(p), int)
        return cnt[(thr, r)]
    for cn, (kind, thr, rn, rf) in CONTRASTS.items():
        if kind == 'nb':
            near = (e == 0) & (ncount(thr, rn) >= 1); far = (e == 0) & (ncount(thr, rf) == 0)
        else:
            near = e >= thr; far = e == 0
        sel0 = near | far
        for sc in SCHEMES:
            sel = sel0 & ~apc if sc.startswith('S3') else sel0
            y = near[sel]; n1, n0 = int(y.sum()), int((~y).sum())
            st = {'S0': t200 * 2 + dh, 'S1': t200 * 3 + tb, 'S2': t200 * 2 + apc.astype(np.int64), 'S3': t200 * 3 + tb}[sc[:2]][sel]
            rec = dict(patient=pt, contrast=cn, scheme=sc, n_near=n1, n_far=n0, included=min(n1, n0) >= MIN_N,
                       meanT50_near=float(tc[sel][y].mean()) if n1 else np.nan, meanT50_far=float(tc[sel][~y].mean()) if n0 else np.nan,
                       APCadj_near=float(apc[sel][y].mean()) if n1 else np.nan, APCadj_far=float(apc[sel][~y].mean()) if n0 else np.nan,
                       median_tx_near=float(np.median(d[sel][y])) if n1 else np.nan, median_tx_far=float(np.median(d[sel][~y])) if n0 else np.nan)
            if rec['included']:
                P, info = strata_perm(st, y, rng); rec['informative_share'] = info
                Ms = Me[sel]; ds = den[sel]; Pf = P.astype(np.float32)
                expr[(cn, sc)] = dict(pos=np.asarray(y.astype(np.float32) @ Ms).ravel(), all=np.asarray(Ms.sum(0)).ravel(), Npos=np.asarray((Ms.T @ Pf.T).T, dtype=np.float32),
                                      tpos=float(ds[y].sum()), tall=float(ds.sum()), Tpos=Pf @ ds.astype(np.float32))
            qc.append(rec)
    base = dict(patient=pt, n_EC=int(len(eidx)), n_ESM1_ge2=int((e >= 2).sum()), n_ESM1_ge1=int((e >= 1).sum()), n_ESM1_0=int((e == 0).sum()),
                APCadj_share=float(apc.mean()), T50_tertile_cuts=[float(v) for v in q])
    return dict(pt=pt, qc=qc, expr=expr, base=base)

def lr(pos, al, tpos, tall): return np.log((pos + 0.5) / np.maximum(tpos, 1)) - np.log((al - pos + 0.5) / np.maximum(tall - tpos, 1))

if __name__ == '__main__':
    pts = sorted(OBS.donor_id.unique())
    with Pool(len(pts)) as pool: R = pool.map(one, pts, chunksize=1)
    pd.DataFrame([x for r in R for x in r['qc']]).to_csv(f'{OUT}/group_counts.tsv', sep='\t', index=False)
    rng = np.random.default_rng(20261208); crows, prow = [], []
    for cn in CONTRASTS:
        for sc in SCHEMES:
            D = [(r['pt'], r['expr'][(cn, sc)]) for r in R if (cn, sc) in r['expr']]
            if len(D) < 2: crows.append(dict(contrast=cn, scheme=sc, set='NA', n_patients=len(D), note='fewer than 2 eligible patients')); continue
            tot_g = sum(d['all'] for _, d in D); frac = tot_g / sum(d['tall'] for _, d in D)
            def cohort(g2):
                ex, nl = [], []
                for _, d in D:
                    o = lr(d['pos'][g2].sum(1), d['all'][g2].sum(1), d['tpos'], d['tall']); N = lr(d['Npos'][:, g2].sum(2), d['all'][g2].sum(1)[None], d['Tpos'][:, None], d['tall'])
                    ex.append(o - N.mean(0)); nl.append((N - N.mean(0)).T)
                ex = np.vstack(ex); return ex.mean(0), np.mean(nl, 0), ex, nl
            for sname, gl in SETS.items():
                g1 = [gi(g) for g in gl if g in GL]
                pool_g = np.array([j for j in range(len(GL)) if GL[j] != 'ESM1' and j not in g1]); bins = pd.qcut(pd.Series(frac[pool_g]).rank(method='first'), NBIN, labels=False).values
                edges_ = [frac[pool_g][bins == b_].max() for b_ in range(NBIN)]; by_bin = {b_: pool_g[bins == b_] for b_ in range(NBIN)}
                bo = [min(int(np.searchsorted(edges_, frac[x])), NBIN - 1) for x in g1]
                obs, null, pe, nl = cohort(np.array([g1])); obs, null, pe = obs[0], null[0], pe[:, 0]
                rg = np.array([[rng.choice(by_bin[b_]) for b_ in bo] for _ in range(NRAND)]); ro = cohort(rg)[0]
                crows.append(dict(contrast=cn, scheme=sc, set=sname, n_genes=len(g1), n_patients=len(D), cohort_excess_logratio=obs, fold=float(np.exp(obs)),
                                  patients_positive=int((pe > 0).sum()), patients_negative=int((pe < 0).sum()), perm_p=(1 + (np.abs(null) >= abs(obs)).sum()) / (NPERM + 1),
                                  gene_null_p=(1 + (np.abs(ro - ro.mean()) >= abs(obs - ro.mean())).sum()) / (NRAND + 1), gene_null_mean_fold=float(np.exp(ro.mean())),
                                  set_transcripts=float(tot_g[g1].sum()), top_gene_share=float(tot_g[g1].max() / max(tot_g[g1].sum(), 1))))
                for k, (p_, d) in enumerate(D):
                    prow.append(dict(contrast=cn, scheme=sc, set=sname, patient=p_, excess_logratio=pe[k], fold=float(np.exp(pe[k])),
                                     perm_p=(1 + (np.abs(nl[k][0]) >= abs(pe[k])).sum()) / (NPERM + 1), set_tx_near=float(d['pos'][g1].sum()), set_tx_all=float(d['all'][g1].sum())))
    pd.DataFrame(crows).to_csv(f'{OUT}/cohort_stats.tsv', sep='\t', index=False)
    pd.DataFrame(prow).to_csv(f'{OUT}/patient_stats.tsv', sep='\t', index=False)
    json.dump(dict(NPERM=NPERM, TILE=TILE, MIN_N=MIN_N, NRAND=NRAND, NBIN=NBIN, R_T=R_T, R_APC=R_APC, TSET=TSET, CONTRASTS=CONTRASTS, SCHEMES=SCHEMES, SETS=SETS,
                   missing_genes=MISSING, patients=[r['base'] for r in R]), open(f'{OUT}/params.json', 'w'), indent=1)
    print('MHC2_DONE', len(R))
