#!/usr/bin/env python
"""Tumour vs adjacent-normal test plan v1 (frozen 2026-12-08) on S-BIAD4387 RCC Xenium 5K.
Tiles (200 um) are called tumour / adjacent normal from CA9 and nephron-marker transcript shares; frozen marker typing is reused.
Inference: exact sign-flip over patients + expression-matched random genes; R6 uses within-section label permutation.  No SE / Wald z.
usage: tvn.py <h5ad> <typing_dir> <out_dir>"""
import sys, os, zlib, json, itertools
import numpy as np, pandas as pd, h5py, scipy.sparse as sp
from scipy.spatial import cKDTree
from multiprocessing import Pool

H5, TYP, OUT = sys.argv[1], sys.argv[2], sys.argv[3]; os.makedirs(OUT, exist_ok=True)
TILE, MIN_TILE_CELLS, RAD, MIN_N, NPERM, NRAND, NBIN = 200.0, 50, 50.0, 200, 1000, 1000, 10
RULES = {'main': (0.002, 0.004, 0.0005), 'strict': (0.003, 0.006, 0.0005)}     # CA9 share >=, nephron share >=, CA9 share < for normal
NEPH = ['UMOD', 'CALB1', 'LRP2', 'CUBN']
SETS = {'EC_adhesion': ['SELE', 'SELP', 'ICAM1', 'VCAM1'], 'EC_angio_poscontrol': ['ANGPT2', 'APLN', 'DLL4', 'PDGFB', 'KDR']}

h = h5py.File(H5, 'r'); genes = pd.Index([g.decode() for g in h['var'][h['var'].attrs['_index']][:]])
def cat(k):
    a = h['obs'][k]; return np.asarray(pd.Categorical.from_codes(a['codes'][:], [c.decode() for c in a['categories'][:]]))
sec, pat, reg = cat('section_key'), cat('patient_key'), cat('region'); indptr = h['X']['indptr'][:].astype(np.int64)
starts = np.r_[0, np.flatnonzero(sec[1:] != sec[:-1]) + 1, len(sec)]; h.close()
G = len(genes); gi = lambda n: genes.get_loc(n); iESM, iFOLR, iCA9 = gi('ESM1'), gi('FOLR2'), gi('CA9'); iNEPH = genes.get_indexer(NEPH); assert (iNEPH >= 0).all()

def strata_perm(st, y, rng):
    _, inv = np.unique(st, return_inverse=True); o0 = np.argsort(inv, kind='stable'); ys = y[o0]
    P = np.empty((NPERM, len(y)), dtype=bool)
    for k in range(NPERM):
        o = np.lexsort((rng.random(len(inv)), inv)); P[k, o] = ys
    g = pd.DataFrame({'s': inv, 'y': y}).groupby('s').y.agg(['sum', 'size']); mixed = (g['sum'] > 0) & (g['sum'] < g['size'])
    return P, float(g['size'][mixed].sum() / len(y))

def one(k):
    a, b = starts[k], starts[k + 1]; s = sec[a]; rng = np.random.default_rng(zlib.crc32(('tvn' + s).encode()))
    hh = h5py.File(H5, 'r'); X = hh['X']; lo, hi = indptr[a], indptr[b]
    M = sp.csr_matrix((X['data'][lo:hi].astype(np.float32), X['indices'][lo:hi], indptr[a:b + 1] - lo), shape=(b - a, G)); xy = hh['obsm']['spatial'][a:b].astype(np.float64); hh.close()
    lab = np.load(f'{TYP}/{s}.npz', allow_pickle=True)['label']; assert len(lab) == b - a
    tot = np.asarray(M.sum(1)).ravel().astype(np.float64); Mc = M.tocsc()
    col = lambda j: np.asarray(Mc[:, j].todense()).ravel().astype(np.float64)
    ca9, esm, folr = col(iCA9), col(iESM), col(iFOLR); neph = np.asarray(Mc[:, iNEPH].sum(1)).ravel().astype(np.float64)
    tile = np.floor(xy[:, 0] / TILE).astype(np.int64) * 100003 + np.floor(xy[:, 1] / TILE).astype(np.int64)
    tu, tinv = np.unique(tile, return_inverse=True); nc = np.bincount(tinv); tt = np.bincount(tinv, tot); fc = np.bincount(tinv, ca9) / np.maximum(tt, 1); fn = np.bincount(tinv, neph) / np.maximum(tt, 1)
    qc = lab != 'low_quality'; ec = lab == 'Endothelial'; my = lab == 'Myeloid'; tc = lab == 'T_NK'
    eidx = np.flatnonzero(ec); p = xy[eidx]
    nT = cKDTree(xy[tc]).query_ball_point(p, RAD, return_length=True).astype(np.float64) if tc.any() else np.zeros(len(p))
    nA = cKDTree(xy[qc]).query_ball_point(p, RAD, return_length=True).astype(np.float64) - 1
    out = dict(section=s, patient=pat[a], region=reg[a], acc={}, counts=[], r6=[])
    for rn, (thc, thn, thc0) in RULES.items():
        okt = nc >= MIN_TILE_CELLS; isT = okt & (fc >= thc) & (fn < fc); isN = okt & (fn >= thn) & (fc < thc0)
        rc = np.where(isT, 1, np.where(isN, 2, 0))[tinv]                       # per cell: 1 tumour, 2 adjacent normal, 0 other
        out['counts'].append(dict(section=s, patient=pat[a], region=reg[a], rule=rn, tiles=int(okt.sum()), tiles_T=int(isT.sum()), tiles_N=int(isN.sum()),
                                  EC_T=int((ec & (rc == 1)).sum()), EC_N=int((ec & (rc == 2)).sum()), My_T=int((my & (rc == 1)).sum()), My_N=int((my & (rc == 2)).sum()),
                                  T_T=int((tc & (rc == 1)).sum()), T_N=int((tc & (rc == 2)).sum()), median_tx_EC_T=float(np.median(tot[ec & (rc == 1)])) if (ec & (rc == 1)).any() else np.nan,
                                  median_tx_EC_N=float(np.median(tot[ec & (rc == 2)])) if (ec & (rc == 2)).any() else np.nan))
        for r in (1, 2):
            e_r = ec & (rc == r); e0 = e_r & (esm == 0); m_r = my & (rc == r); sel = rc[eidx] == r
            out['acc'][(rn, r)] = dict(EC=np.asarray(M[e_r].sum(0)).ravel().astype(np.float64), EC0=np.asarray(M[e0].sum(0)).ravel().astype(np.float64), MY=np.asarray(M[m_r].sum(0)).ravel().astype(np.float64),
                                       nEC=int(e_r.sum()), nEC_ge3=int((e_r & (esm >= 3)).sum()), nEC0=int(e0.sum()), nMY=int(m_r.sum()), nMY_ge2=int((m_r & (folr >= 2)).sum()),
                                       sT=float(nT[sel].sum()), sA=float(nA[sel].sum()))
            if rn == 'main':                                                    # R6: ESM1>=3 vs 0 ECs inside the region
                e = esm[eidx]; c = sel & ((e >= 3) | (e == 0)); y = (e >= 3)[c]; rec = dict(section=s, patient=pat[a], zone='tumour' if r == 1 else 'adjacent_normal', n_pos=int(y.sum()), n_neg=int((~y).sum()))
                if min(rec['n_pos'], rec['n_neg']) >= MIN_N:
                    t2 = tile[eidx][c]; d = tot[eidx][c]; dh = (d > pd.Series(d).groupby(t2).transform('median').values).astype(np.int64); v = nT[c]
                    P, info = strata_perm(t2 * 2 + dh, y, rng); f = lambda q: np.log((v[q].mean() + 1e-3) / (v[~q].mean() + 1e-3)); N = np.array([f(q) for q in P])
                    rec.update(included=True, logratio=float(f(y)), null_mean=float(N.mean()), excess=float(f(y) - N.mean()), informative_share=info, null=(N - N.mean()).astype(np.float32))
                else: rec['included'] = False
                out['r6'].append(rec)
    return out

def signflip(x):
    x = np.asarray(x, float); n = len(x); obs = abs(x.mean())
    S = np.array(list(itertools.product([1, -1], repeat=n))); return float((np.abs((S * x).mean(1)) >= obs - 1e-12).mean())

if __name__ == '__main__':
    with Pool(12) as pool: R = pool.map(one, range(len(starts) - 1), chunksize=1)
    pd.DataFrame([c for r in R for c in r['counts']]).to_csv(f'{OUT}/section_region_counts.tsv', sep='\t', index=False)
    rng = np.random.default_rng(20261208); crows, prow = [], []; missing = [g for gl in SETS.values() for g in gl if g not in genes]
    for rn in RULES:
        for subset in ('all_sections', 'interface_only'):
            A = {}
            for r in R:
                if subset == 'interface_only' and 'interface' not in r['region']: continue
                for z in (1, 2):
                    d = r['acc'][(rn, z)]; t = A.setdefault((r['patient'], z), None)
                    A[(r['patient'], z)] = d if t is None else {k: t[k] + d[k] for k in d}
            pts = sorted({p_ for p_, _ in A})
            for p_ in pts:
                prow.append(dict(rule=rn, subset=subset, patient=p_, **{f'{k}_{"T" if z == 1 else "N"}': A[(p_, z)][k] for z in (1, 2) for k in ('nEC', 'nEC_ge3', 'nEC0', 'nMY', 'nMY_ge2', 'sT', 'sA')}))
            def run(name, kind, key, glist, minkey, den_minus_esm):
                el = [p_ for p_ in pts if min(A[(p_, 1)][minkey], A[(p_, 2)][minkey]) >= MIN_N]
                if len(el) < 2: crows.append(dict(rule=rn, subset=subset, readout=name, n_patients=len(el), note='fewer than 2 eligible patients')); return
                GT = np.vstack([A[(p_, 1)][key] for p_ in el]); GN = np.vstack([A[(p_, 2)][key] for p_ in el])
                DT = GT.sum(1) - (GT[:, iESM] if den_minus_esm else 0); DN = GN.sum(1) - (GN[:, iESM] if den_minus_esm else 0)
                lrs = lambda idx: np.log((GT[:, idx].sum(-1) + 0.5) / DT[:, None]) - np.log((GN[:, idx].sum(-1) + 0.5) / DN[:, None]) if np.ndim(idx) == 2 else None
                g1 = np.array([gi(g) for g in glist if g in genes]); x = lrs(g1[None, :])[:, 0]
                frac = (GT.sum(0) + GN.sum(0)) / (DT.sum() + DN.sum()); pool_g = np.array([j for j in range(G) if j != iESM and j not in set(g1)])
                bins = pd.qcut(pd.Series(frac[pool_g]).rank(method='first'), NBIN, labels=False).values; edges_ = [frac[pool_g][bins == b_].max() for b_ in range(NBIN)]
                by_bin = {b_: pool_g[bins == b_] for b_ in range(NBIN)}; bo = [min(int(np.searchsorted(edges_, frac[j])), NBIN - 1) for j in g1]
                rg = np.array([[rng.choice(by_bin[b_]) for b_ in bo] for _ in range(NRAND)]); ro = lrs(rg).mean(0); obs = x.mean()
                crows.append(dict(rule=rn, subset=subset, readout=name, kind=kind, n_genes=len(g1), n_patients=len(el), mean_logratio=obs, fold=float(np.exp(obs)), median_fold=float(np.exp(np.median(x))),
                                  patients_higher_in_tumour=int((x > 0).sum()), patients_lower_in_tumour=int((x < 0).sum()), signflip_p=signflip(x),
                                  gene_null_p=(1 + (np.abs(ro - ro.mean()) >= abs(obs - ro.mean())).sum()) / (NRAND + 1), gene_null_mean_fold=float(np.exp(ro.mean())),
                                  fold_vs_gene_null=float(np.exp(obs - ro.mean())), set_transcripts=float(GT[:, g1].sum() + GN[:, g1].sum())))
            run('R1_EC_ESM1_share', 'expr', 'EC', ['ESM1'], 'nEC', False)
            for sname, gl in SETS.items():
                run(f'{"R2" if "adh" in sname else "R3"}_{sname}', 'expr', 'EC', gl, 'nEC', True)
                run(f'{"R2" if "adh" in sname else "R3"}_{sname}_ESM1neg_EC_only', 'expr_descriptive', 'EC0', gl, 'nEC0', True)
            for g in SETS['EC_adhesion']: run(f'R2_gene:{g}', 'expr_descriptive', 'EC', [g], 'nEC', True)
            run('R5_Myeloid_FOLR2_share', 'expr', 'MY', ['FOLR2'], 'nMY', False)
            def simple(name, f, minkey):
                el = [p_ for p_ in pts if min(A[(p_, 1)][minkey], A[(p_, 2)][minkey]) >= MIN_N]
                if len(el) < 2: crows.append(dict(rule=rn, subset=subset, readout=name, n_patients=len(el), note='fewer than 2 eligible patients')); return
                x = np.array([np.log(f(A[(p_, 1)]) + 1e-6) - np.log(f(A[(p_, 2)]) + 1e-6) for p_ in el])
                crows.append(dict(rule=rn, subset=subset, readout=name, kind='count', n_patients=len(el), mean_logratio=x.mean(), fold=float(np.exp(x.mean())), median_fold=float(np.exp(np.median(x))),
                                  patients_higher_in_tumour=int((x > 0).sum()), patients_lower_in_tumour=int((x < 0).sum()), signflip_p=signflip(x),
                                  mean_value_tumour=float(np.mean([f(A[(p_, 1)]) for p_ in el])), mean_value_normal=float(np.mean([f(A[(p_, 2)]) for p_ in el]))))
            simple('R4_T_fraction_of_cells_within50um_of_EC', lambda d: d['sT'] / max(d['sA'], 1), 'nEC')
            simple('R4_T_count_within50um_of_EC_descriptive', lambda d: d['sT'] / max(d['nEC'], 1), 'nEC')
            simple('R1_EC_ESM1_ge3_fraction_descriptive', lambda d: d['nEC_ge3'] / max(d['nEC'], 1), 'nEC')
            simple('R5_Myeloid_FOLR2_ge2_fraction_descriptive', lambda d: d['nMY_ge2'] / max(d['nMY'], 1), 'nMY')
    pd.DataFrame(crows).to_csv(f'{OUT}/cohort_stats.tsv', sep='\t', index=False); pd.DataFrame(prow).to_csv(f'{OUT}/patient_region_counts.tsv', sep='\t', index=False)
    # R6
    r6 = [x for r in R for x in r['r6']]; pd.DataFrame([{k: v for k, v in x.items() if k != 'null'} for x in r6]).to_csv(f'{OUT}/R6_section_stats.tsv', sep='\t', index=False); rows6 = []
    for zone in ('adjacent_normal', 'tumour'):
        inc = [x for x in r6 if x['zone'] == zone and x['included']]; pp_ = sorted({x['patient'] for x in inc})
        if not pp_: rows6.append(dict(zone=zone, n_patients=0, n_sections=0, note='no eligible section')); continue
        ex = np.array([np.median([x['excess'] for x in inc if x['patient'] == p_]) for p_ in pp_]); nl = np.mean([np.median([x['null'] for x in inc if x['patient'] == p_], 0) for p_ in pp_], 0); obs = ex.mean()
        rows6.append(dict(zone=zone, n_patients=len(pp_), n_sections=len(inc), cohort_excess_logratio=obs, fold=float(np.exp(obs)), patients_positive=int((ex > 0).sum()), patients_negative=int((ex < 0).sum()),
                          perm_p=(1 + (np.abs(nl) >= abs(obs)).sum()) / (NPERM + 1), raw_logratio_mean=float(np.mean([x['logratio'] for x in inc]))))
    pd.DataFrame(rows6).to_csv(f'{OUT}/R6_cohort.tsv', sep='\t', index=False)
    json.dump(dict(TILE=TILE, MIN_TILE_CELLS=MIN_TILE_CELLS, RAD=RAD, MIN_N=MIN_N, NPERM=NPERM, NRAND=NRAND, NBIN=NBIN, RULES=RULES, NEPH=NEPH, SETS=SETS, missing_genes=missing), open(f'{OUT}/params.json', 'w'), indent=1)
    print('TVN_DONE', len(R))
