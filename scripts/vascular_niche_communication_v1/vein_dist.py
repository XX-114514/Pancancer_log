#!/usr/bin/env python
"""Venous-distance test plan v1 (frozen 2026-12-08) on SCP2510 lung MERFISH.  T0-T3 neighbourhood tests + E1 expression test.
Inference: label permutation inside spatial strata (1000 per patient) and expression-matched random gene sets.  No SE / Wald z.
usage: vein_dist.py <h5ad> <out_dir>"""
import sys, os, zlib, json
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
from scipy.spatial import cKDTree
from multiprocessing import Pool

SRC, OUT = sys.argv[1], sys.argv[2]; os.makedirs(OUT, exist_ok=True)
NPERM, TILE, RAD, MIN_N, NRAND, NBIN = 1000, 200.0, 50.0, 200, 1000, 10
EDGES = [25.0, 50.0, 100.0, 200.0]; BINNAMES = ['0-25', '25-50', '50-100', '100-200', '>=200']
TSET = ['CD8 T', 'CD4 T', 'Treg', 'TCF7+ CD4 T', 'TCF7+ CD8 T', 'CXCL13+ CD4 T', 'CXCL13+ CD8 T', 'TCF7+PD1+ CD8 T']
CD8SET = ['CD8 T', 'TCF7+ CD8 T', 'CXCL13+ CD8 T', 'TCF7+PD1+ CD8 T']
CONTRASTS = {'ESM1_ge2_vs_0': 2, 'ESM1_ge1_vs_0': 1, 'ESM1_ge3_vs_0': 3}
SETS = {'EC_adhesion': ['ICAM1', 'VCAM1', 'SELE', 'SELP'], 'EC_angio_poscontrol': ['ANGPT2', 'APLN', 'DLL4', 'PDGFB', 'KDR']}
for g in dict.fromkeys(sum(SETS.values(), []) + ['ACKR1']): SETS[f'gene:{g}'] = [g]

A = ad.read_h5ad(SRC); GL = pd.Index(A.var_names); X = sp.csr_matrix(A.layers['counts']).astype(np.float32)
OBS = A.obs[['donor_id', 'type_lvl1', 'type_lvl2']].astype(str); XY = np.asarray(A.obsm['spatial'], dtype=np.float64); del A
gi = lambda n: GL.get_loc(n)

def strata_perm(st, y, rng):
    """NPERM shuffles of boolean y inside strata st -> (NPERM, n) bool, informative share."""
    _, inv = np.unique(st, return_inverse=True); o0 = np.argsort(inv, kind='stable'); ys = y[o0]
    P = np.empty((NPERM, len(y)), dtype=bool)
    for k in range(NPERM):
        o = np.lexsort((rng.random(len(inv)), inv)); P[k, o] = ys
    g = pd.DataFrame({'s': inv, 'y': y}).groupby('s').y.agg(['sum', 'size']); mixed = (g['sum'] > 0) & (g['sum'] < g['size'])
    return P, float(g['size'][mixed].sum() / len(y))

def lograt(V, lbl): return np.log((V[lbl].mean(0) + 1e-3) / (V[~lbl].mean(0) + 1e-3))

def adj(V, lbl, b, nb):
    """directly standardised log ratio over distance bins (weights = positives per bin)."""
    npos = np.bincount(b[lbl], minlength=nb).astype(float); nneg = np.bincount(b[~lbl], minlength=nb).astype(float); ok = (npos > 0) & (nneg > 0)
    out = np.empty(V.shape[1])
    for j in range(V.shape[1]):
        sp_ = np.bincount(b[lbl], V[lbl, j], minlength=nb); sn = np.bincount(b[~lbl], V[~lbl, j], minlength=nb)
        num = sp_[ok].sum(); den = (npos[ok] * sn[ok] / nneg[ok]).sum(); n = npos[ok].sum()
        out[j] = np.log((num / n + 1e-3) / (den / n + 1e-3))
    return out

def pp(obs, N): return (1 + (np.abs(N - N.mean(0)) >= np.abs(obs - N.mean(0))).sum(0)) / (len(N) + 1)

def one(pt):
    rng = np.random.default_rng(zlib.crc32(('vd' + pt).encode())); m = (OBS.donor_id == pt).values
    xy = XY[m]; l1 = OBS.type_lvl1.values[m]; l2 = OBS.type_lvl2.values[m]; M = X[m]; tot = np.asarray(M.sum(1)).ravel().astype(np.float64)
    c = lambda n: np.asarray(M[:, gi(n)].todense()).ravel()
    esm, ackr, selp, sele = c('ESM1'), c('ACKR1'), c('SELP'), c('SELE')
    ec = (l1 == 'Endothelial') & (l2 != 'Lymphatic')
    targets = {'T_cell': np.isin(l2, TSET), 'CD8_T': np.isin(l2, CD8SET), 'B': l2 == 'B', 'All_cells': np.ones(len(l2), bool)}
    veins = {'V_ACKR1': ec & (ackr >= 1), 'V_author': ec & (l2 == 'Venous'), 'V_marker': ec & ((ackr >= 1) | (selp >= 1) | (sele >= 1))}
    tkeys = list(targets); eidx = np.flatnonzero(ec); p = xy[eidx]
    V = np.column_stack([cKDTree(xy[targets[k]]).query_ball_point(p, RAD, return_length=True).astype(np.float64) - (k == 'All_cells') for k in tkeys])
    tile = lambda q, s: np.floor(q[:, 0] / s).astype(np.int64) * 100003 + np.floor(q[:, 1] / s).astype(np.int64)
    t200 = tile(p, TILE); d = tot[eidx]; dh = (d > pd.Series(d).groupby(t200).transform('median').values).astype(np.int64)
    DV = {}
    for vn, vm in veins.items():
        dd, _ = cKDTree(xy[vm]).query(p, k=2); isv = vm[eidx]
        DV[vn] = (np.where(isv, 0.0, dd[:, 0]), np.where(isv, dd[:, 1], dd[:, 0]))          # incl. self, excl. self
    rows, nulls, desc, expr = [], {}, [], {}
    qc = dict(patient=pt, n_cells=int(m.sum()), n_EC=int(ec.sum()), n_T=int(targets['T_cell'].sum()), **{f'n_{k}': int(v.sum()) for k, v in veins.items()},
              **{f'n_ESM1_ge{k}': int((ec & (esm >= k)).sum()) for k in (1, 2, 3)}, n_ESM1_0=int((ec & (esm == 0)).sum()),
              EC_PECAM1_or_VWF=float(((c('PECAM1') + c('VWF'))[ec] > 0).mean()), T_CD3_or_CD2=float(((c('CD3D') + c('CD3E') + c('CD2') + c('TRAC'))[targets['T_cell']] > 0).mean()),
              ESM1ge2_share_in_Venous=float((esm[ec & (l2 == 'Venous')] >= 2).mean()), ESM1ge2_share_in_Arterial=float((esm[ec & (l2 == 'Arterial')] >= 2).mean()))
    def add(test, cn, vn, scheme, names, obs, N, info, npos, nneg, **kw):
        pv = pp(obs, N)
        for j, t in enumerate(names):
            rows.append(dict(patient=pt, test=test, contrast=cn, vein=vn, scheme=scheme, target=t, n_pos=int(npos), n_neg=int(nneg), logratio=obs[j],
                             null_mean=N[:, j].mean(), null_sd=N[:, j].std(), perm_p=pv[j], informative_share=info, **{k: (v[j] if hasattr(v, '__len__') else v) for k, v in kw.items()}))
            nulls[(test, cn, vn, scheme, t)] = (N[:, j] - N[:, j].mean()).astype(np.float32)
    # T2: veins vs other ECs, and descriptive table by distance bin
    for vn, vm in veins.items():
        y = vm[eidx]
        if min(y.sum(), (~y).sum()) >= MIN_N:
            P, info = strata_perm(t200 * 2 + dh, y, rng)
            add('T2_vein_vs_nonvein', 'NA', vn, 'tile_x_depth', tkeys, lograt(V, y), np.vstack([lograt(V, q) for q in P]), info, y.sum(), (~y).sum())
        b = np.digitize(DV[vn][0], EDGES)
        for k in range(5):
            s = b == k
            desc.append(dict(patient=pt, vein=vn, bin=BINNAMES[k], n_EC=int(s.sum()), mean_T_50um=float(V[s, 0].mean()) if s.any() else np.nan,
                             mean_all_50um=float(V[s, 3].mean()) if s.any() else np.nan, ESM1ge2_share=float((esm[eidx][s] >= 2).mean()) if s.any() else np.nan))
    for cn, thr in CONTRASTS.items():
        e = esm[eidx]; sel = (e >= thr) | (e == 0)
        if (e >= thr).sum() < MIN_N or (e == 0).sum() < MIN_N: continue
        y = (e >= thr)[sel]; Vs = V[sel]; ts, dhs, ps = t200[sel], dh[sel], p[sel]
        P, info = strata_perm(ts * 2 + dhs, y, rng)
        add('T0_unadjusted', cn, 'NA', 'tile_x_depth', tkeys, lograt(Vs, y), np.vstack([lograt(Vs, q) for q in P]), info, y.sum(), (~y).sum())
        P1, info1 = strata_perm(ts, y, rng)
        add('T0_unadjusted', cn, 'NA', 'tile_only', tkeys, lograt(Vs, y), np.vstack([lograt(Vs, q) for q in P1]), info1, y.sum(), (~y).sum())
        for vn in veins:
            dvi, dve = DV[vn][0][sel], DV[vn][1][sel]
            f1 = lambda q: np.array([np.log((np.median(dve[q]) + 1) / (np.median(dve[~q]) + 1))])
            add('T1_dist_to_vein', cn, vn, 'tile_x_depth', ['median_dist_excl_self'], f1(y), np.vstack([f1(q) for q in P]), info, y.sum(), (~y).sum(),
                median_pos=float(np.median(dve[y])), median_neg=float(np.median(dve[~y])))
            b = np.digitize(dvi, EDGES); tsz = TILE; st = ts * 5 + b; P3, info3 = strata_perm(st, y, rng)
            if info3 < 0.5:
                tsz = 400.0; st = tile(ps, tsz) * 5 + b; P3, info3 = strata_perm(st, y, rng)
            okb = (np.bincount(b[y], minlength=5) > 0) & (np.bincount(b[~y], minlength=5) > 0); keep = okb[b]
            raw_un = lograt(Vs[keep], y[keep]); cover = float(keep[y].mean())
            add('T3_vein_distance_adjusted', cn, vn, f'tile{int(tsz)}_x_distbin', tkeys, adj(Vs, y, b, 5), np.vstack([adj(Vs, q, b, 5) for q in P3]), info3, y.sum(), (~y).sum(),
                raw_unadjusted_same_cells=raw_un, covered_pos_share=cover)
            add('T3_unadjusted_stat_under_distbin_perm', cn, vn, f'tile{int(tsz)}_x_distbin', tkeys, lograt(Vs, y), np.vstack([lograt(Vs, q) for q in P3]), info3, y.sum(), (~y).sum())
        # E1 expression
        ci = eidx[sel]; nonv = (l2[ci] == 'Arterial') & (ackr[ci] == 0)
        for sub, sm in (('all_EC', np.ones(len(ci), bool)), ('nonvenous_EC', nonv)):
            ys = y[sm]
            if min(ys.sum(), (~ys).sum()) < MIN_N: expr[(cn, sub)] = dict(n_pos=int(ys.sum()), n_neg=int((~ys).sum()), included=False); continue
            Ps, infoE = (P[:, sm], info) if sub == 'all_EC' else strata_perm((ts * 2 + dhs)[sm], ys, rng)
            Ms = M[ci[sm]]; dsub = (tot[ci] - esm[ci])[sm]; Pf = Ps.astype(np.float32)
            expr[(cn, sub)] = dict(included=True, n_pos=int(ys.sum()), n_neg=int((~ys).sum()), info=infoE, pos=np.asarray(ys.astype(np.float32) @ Ms).ravel(), all=np.asarray(Ms.sum(0)).ravel(),
                                   Npos=np.asarray((Ms.T @ Pf.T).T, dtype=np.float32), tpos=float(dsub[ys].sum()), tall=float(dsub.sum()), Tpos=Pf @ dsub.astype(np.float32))
    return dict(pt=pt, rows=rows, nulls=nulls, desc=desc, expr=expr, qc=qc)

def lr(pos, al, tpos, tall): return np.log((pos + 0.5) / np.maximum(tpos, 1)) - np.log((al - pos + 0.5) / np.maximum(tall - tpos, 1))

if __name__ == '__main__':
    pts = sorted(OBS.donor_id.unique())
    with Pool(len(pts)) as pool: R = pool.map(one, pts, chunksize=1)
    pd.DataFrame([r['qc'] for r in R]).to_csv(f'{OUT}/qc_counts.tsv', sep='\t', index=False)
    S = pd.DataFrame([x for r in R for x in r['rows']]); S['excess'] = S.logratio - S.null_mean; S.to_csv(f'{OUT}/patient_stats.tsv', sep='\t', index=False)
    pd.DataFrame([x for r in R for x in r['desc']]).to_csv(f'{OUT}/dist_bin_description.tsv', sep='\t', index=False)
    NUL = {r['pt']: r['nulls'] for r in R}; out = []
    for key, dd in S.groupby(['test', 'contrast', 'vein', 'scheme', 'target']):
        null = np.mean([NUL[p_][key] for p_ in dd.patient], 0); obs = dd.excess.mean()
        rec = dict(zip(['test', 'contrast', 'vein', 'scheme', 'target'], key), n_patients=len(dd), cohort_excess_logratio=obs, fold=float(np.exp(obs)), raw_logratio_mean=float(dd.logratio.mean()),
                   patients_positive=int((dd.excess > 0).sum()), patients_negative=int((dd.excess < 0).sum()), perm_p=(1 + (np.abs(null) >= abs(obs)).sum()) / (NPERM + 1),
                   patient_perm_p_lt05=int((dd.perm_p < 0.05).sum()), informative_share_mean=float(dd.informative_share.mean()))
        for k in ('raw_unadjusted_same_cells', 'covered_pos_share', 'median_pos', 'median_neg'):
            if k in dd and dd[k].notna().any(): rec[k + '_mean'] = float(dd[k].mean())
        out.append(rec)
    pd.DataFrame(out).to_csv(f'{OUT}/cohort_stats.tsv', sep='\t', index=False)
    # E1
    rng = np.random.default_rng(20261208); erows = []
    for cn in CONTRASTS:
        for sub in ('all_EC', 'nonvenous_EC'):
            D = [(r['pt'], r['expr'][(cn, sub)]) for r in R if (cn, sub) in r['expr']]
            for p_, d in D: erows.append(dict(level='patient_n', contrast=cn, subset=sub, patient=p_, n_pos=d['n_pos'], n_neg=d['n_neg'], included=d['included']))
            D = [(p_, d) for p_, d in D if d['included']]
            if len(D) < 2: continue
            tot_g = sum(d['all'] for _, d in D); frac = tot_g / sum(d['tall'] for _, d in D)
            def cohort(g2):
                ex, nl = [], []
                for _, d in D:
                    o = lr(d['pos'][g2].sum(1), d['all'][g2].sum(1), d['tpos'], d['tall']); N = lr(d['Npos'][:, g2].sum(2), d['all'][g2].sum(1)[None], d['Tpos'][:, None], d['tall'])
                    ex.append(o - N.mean(0)); nl.append((N - N.mean(0)).T)
                ex = np.vstack(ex); return ex.mean(0), np.mean(nl, 0), ex
            for sname, gl in SETS.items():
                g1 = [gi(g) for g in gl if g in GL]
                pool_g = np.array([j for j in range(len(GL)) if GL[j] != 'ESM1' and j not in g1]); bins = pd.qcut(pd.Series(frac[pool_g]).rank(method='first'), NBIN, labels=False).values
                edges_ = [frac[pool_g][bins == b_].max() for b_ in range(NBIN)]; by_bin = {b_: pool_g[bins == b_] for b_ in range(NBIN)}
                bo = [min(int(np.searchsorted(edges_, frac[x])), NBIN - 1) for x in g1]
                obs, null, pe = cohort(np.array([g1])); obs, null, pe = obs[0], null[0], pe[:, 0]
                rg = np.array([[rng.choice(by_bin[b_]) for b_ in bo] for _ in range(NRAND)]); ro = cohort(rg)[0]
                erows.append(dict(level='cohort', contrast=cn, subset=sub, set=sname, n_genes=len(g1), n_patients=len(D), cohort_excess_logratio=obs, fold=float(np.exp(obs)),
                                  patients_positive=int((pe > 0).sum()), patients_negative=int((pe < 0).sum()), perm_p=(1 + (np.abs(null) >= abs(obs)).sum()) / (NPERM + 1),
                                  gene_null_p=(1 + (np.abs(ro - ro.mean()) >= abs(obs - ro.mean())).sum()) / (NRAND + 1), gene_null_mean_fold=float(np.exp(ro.mean())),
                                  set_transcripts=float(tot_g[g1].sum()), top_gene_share=float(tot_g[g1].max() / max(tot_g[g1].sum(), 1))))
    pd.DataFrame(erows).to_csv(f'{OUT}/E1_expression.tsv', sep='\t', index=False)
    json.dump(dict(NPERM=NPERM, TILE=TILE, RAD=RAD, MIN_N=MIN_N, NRAND=NRAND, NBIN=NBIN, EDGES=EDGES, TSET=TSET, CD8SET=CD8SET, CONTRASTS=CONTRASTS, SETS=SETS), open(f'{OUT}/params.json', 'w'), indent=1)
    print('VD_DONE', len(R))
