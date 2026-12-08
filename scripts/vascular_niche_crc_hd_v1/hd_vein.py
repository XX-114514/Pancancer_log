#!/usr/bin/env python
"""CRC Visium HD: vein-side and ESM1 neighbourhood tests on 8 um bins, plan v1 (frozen 2026-12-08).  Same statistics as vein_side.py.
Also the descriptive tumour vs NAT ESM1-positive share of endothelial bins with a detection-matched gene comparison.
usage: hd_vein.py <typing_dir> <out_dir>"""
import sys, os, glob, zlib, json
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
from multiprocessing import Pool
IN, OUT = sys.argv[1], sys.argv[2]; os.makedirs(OUT, exist_ok=True)
NPERM, RAD, EDGES, MIN_V, MIN_T, MIN_E, BMAX = 1000, 50.0, [25.0, 50.0, 100.0, 200.0], 100, 50, 30, 5
TARGETS = ['T50', 'ALL50', 'T100', 'Tshare50']
def strata_perm(st, y, rng):
    _, inv = np.unique(st, return_inverse=True); o0 = np.argsort(inv, kind='stable'); ys = y[o0]; P = np.empty((NPERM, len(y)), dtype=bool)
    for k in range(NPERM):
        o = np.lexsort((rng.random(len(inv)), inv)); P[k, o] = ys
    g = pd.DataFrame({'s': inv, 'y': y}).groupby('s').y.agg(['sum', 'size']); mixed = (g['sum'] > 0) & (g['sum'] < g['size'])
    return P, float(g['size'][mixed].sum() / len(y))
def stats(P, V):                                  # V = [T50, ALL50, T100]
    Pf = P.astype(np.float64); n = V.shape[0]; npos = Pf.sum(1, keepdims=True); S = Pf @ V; Tt = V.sum(0)[None]
    lr = np.log((S / npos + 1e-3) / ((Tt - S) / (n - npos) + 1e-3))
    sh = np.log((S[:, 0] + 0.5) / (S[:, 1] + 0.5)) - np.log((Tt[0, 0] - S[:, 0] + 0.5) / (Tt[0, 1] - S[:, 1] + 0.5))
    return np.column_stack([lr[:, 0], lr[:, 1], lr[:, 2], sh])
def adj(v, lbl, b, nb=5):
    npos = np.bincount(b[lbl], minlength=nb).astype(float); nneg = np.bincount(b[~lbl], minlength=nb).astype(float); ok = (npos > 0) & (nneg > 0)
    sp_ = np.bincount(b[lbl], v[lbl], minlength=nb); sn = np.bincount(b[~lbl], v[~lbl], minlength=nb); n = npos[ok].sum()
    return np.log((sp_[ok].sum() / n + 1e-3) / ((npos[ok] * sn[ok] / nneg[ok]).sum() / n + 1e-3))
pp = lambda obs, N: float((1 + (np.abs(N - N.mean()) >= abs(obs - N.mean())).sum()) / (len(N) + 1))

def one(f):
    z = np.load(f, allow_pickle=True); unit = os.path.basename(f)[:-4]; rng = np.random.default_rng(zlib.crc32(('hd' + unit).encode()))
    xy = z['xy'].astype(np.float64); G = list(z['genes']); K = z['counts']; tot = z['total'].astype(np.float64); ec = z['ec']; tm = z['t']; bm = z['b']
    eidx = np.flatnonzero(ec); p = xy[eidx]; c = lambda n: K[eidx, G.index(n)]
    cnt = lambda m, r: cKDTree(xy[m]).query_ball_point(p, r, return_length=True).astype(np.float64) - m[eidx]
    V = np.column_stack([cnt(tm, RAD), cnt(np.ones(len(xy), bool), RAD), cnt(tm, 100.0)]); B50 = cnt(bm, RAD)
    tile = lambda s: np.floor(p[:, 0] / s).astype(np.int64) * 100003 + np.floor(p[:, 1] / s).astype(np.int64)
    d = tot[eidx]; T = {s: tile(s) for s in (100.0, 200.0, 400.0)}; ST = {s: T[s] * 2 + (d > pd.Series(d).groupby(T[s]).transform('median').values) for s in (100.0, 200.0)}
    esm = c('ESM1'); veins = {'V_ACKR1': c('ACKR1') >= 1, 'V_selectin': (c('SELP') >= 1) | (c('SELE') >= 1)}; rows, nulls, desc = [], {}, []
    def add(test, vn, scheme, subset, names, obs, N, info, npos, nneg, **kw):
        for j, t in enumerate(names):
            rows.append(dict(unit=unit, test=test, vein=vn, scheme=scheme, subset=subset, target=t, n_pos=int(npos), n_neg=int(nneg), logratio=float(obs[j]), null_mean=float(N[:, j].mean()), perm_p=pp(obs[j], N[:, j]), informative_share=info, **kw))
            nulls[(test, vn, scheme, subset, t)] = (N[:, j] - N[:, j].mean()).astype(np.float32)
    for vn, vm in veins.items():
        for subset, sm in (('all', np.ones(len(p), bool)), ('noLymphAgg', B50 < BMAX)):
            y = vm[sm]
            if min(y.sum(), (~y).sum()) < MIN_V or tm.sum() < MIN_T: continue
            for s in ((200.0, 100.0) if subset == 'all' else (200.0,)):
                P, info = strata_perm(ST[s][sm], y, rng); add('V_vein_vs_other', vn, f'tile{int(s)}_x_depth', subset, TARGETS, stats(y[None], V[sm])[0], stats(P, V[sm]), info, y.sum(), (~y).sum())
    y = esm >= 1
    if min(y.sum(), (~y).sum()) >= MIN_E:
        for s in (200.0, 100.0):
            P, info = strata_perm(ST[s], y, rng); add('H2_ESM1ge1_vs_0', 'NA', f'tile{int(s)}_x_depth', 'all', TARGETS, stats(y[None], V)[0], stats(P, V), info, y.sum(), (~y).sum())
            if s == 200.0: P200, info200 = P, info
        for vn, vm in veins.items():
            dd, _ = cKDTree(p[vm]).query(p, k=2); dvi = np.where(vm, 0.0, dd[:, 0]); dve = np.where(vm, dd[:, 1], dd[:, 0])
            f1 = lambda q: np.log((np.median(dve[q]) + 1) / (np.median(dve[~q]) + 1))
            add('D1_dist_to_vein', vn, 'tile200_x_depth', 'all', ['median_dist_excl_self'], [f1(y)], np.array([[f1(q)] for q in P200]), info200, y.sum(), (~y).sum(), median_pos=float(np.median(dve[y])), median_neg=float(np.median(dve[~y])))
            b = np.digitize(dvi, EDGES); tsz = 200.0; P3, info3 = strata_perm(T[200.0] * 5 + b, y, rng)
            if info3 < 0.5: tsz = 400.0; P3, info3 = strata_perm(T[400.0] * 5 + b, y, rng)
            okb = (np.bincount(b[y], minlength=5) > 0) & (np.bincount(b[~y], minlength=5) > 0); keep = okb[b]; v = V[:, 0]
            add('D2_adjusted', vn, f'tile{int(tsz)}_x_distbin', 'all', ['T50'], [adj(v, y, b)], np.array([[adj(v, q, b)] for q in P3]), info3, y.sum(), (~y).sum())
            lr1 = lambda q: np.log((v[keep][q[keep]].mean() + 1e-3) / (v[keep][~q[keep]].mean() + 1e-3))
            add('D2_raw_same_cells', vn, f'tile{int(tsz)}_x_distbin', 'all', ['T50'], [lr1(y)], np.array([[lr1(q)] for q in P3]), info3, y.sum(), (~y).sum())
    for vn, vm in veins.items():
        cl = {'ESM1ge1_nonvein': (esm >= 1) & ~vm, 'vein_ESM1_0': vm & (esm == 0), 'neither': (esm == 0) & ~vm}
        desc.append(dict(unit=unit, vein=vn, **{f'n_{k}': int(m.sum()) for k, m in cl.items()}, **{f'meanT50_{k}': float(V[m, 0].mean()) for k, m in cl.items()}, **{f'Tshare50_{k}': float(V[m, 0].sum() / max(V[m, 1].sum(), 1)) for k, m in cl.items()},
                         vein_share_in_ESM1ge1=float(vm[esm >= 1].mean()), vein_share_in_ESM1_0=float(vm[esm == 0].mean())))
    return dict(rows=rows, nulls=nulls, desc=desc, unit=unit)

if __name__ == '__main__':
    files = sorted(glob.glob(f'{IN}/*.npz')); Z = {os.path.basename(f)[:-4]: np.load(f, allow_pickle=True) for f in files}
    tum = [f for f in files if str(Z[os.path.basename(f)[:-4]]['state']).startswith('tumour')]
    with Pool(len(tum)) as pool: R = pool.map(one, tum, chunksize=1)
    S = pd.DataFrame([x for r in R for x in r['rows']]); S['excess'] = S.logratio - S.null_mean; S['fold'] = np.exp(S.excess); S.to_csv(f'{OUT}/unit_stats.tsv', sep='\t', index=False)
    pd.DataFrame([x for r in R for x in r['desc']]).to_csv(f'{OUT}/three_class_description.tsv', sep='\t', index=False); NUL = {r['unit']: r['nulls'] for r in R}; out = []
    keys = ['test', 'vein', 'scheme', 'subset', 'target']
    for key, dd in S.groupby(keys):
        null = np.mean([NUL[u][key] for u in dd.unit], 0); obs = dd.excess.mean()
        out.append(dict(zip(keys, key), n_samples=len(dd), fold=float(np.exp(obs)), sample_folds=';'.join(f'{x:.3f}' for x in dd.fold), samples_positive=int((dd.excess > 0).sum()), samples_negative=int((dd.excess < 0).sum()),
                        pooled_perm_p=float((1 + (np.abs(null) >= abs(obs)).sum()) / (NPERM + 1)), sample_perm_p=';'.join(f'{x:.3f}' for x in dd.perm_p), informative_share_mean=float(dd.informative_share.mean()),
                        **{k + '_mean': float(dd[k].mean()) for k in ('median_pos', 'median_neg') if k in dd and dd[k].notna().any()}))
    pd.DataFrame(out).to_csv(f'{OUT}/cohort_stats.tsv', sep='\t', index=False)
    # descriptive: tumour vs NAT share of endothelial bins positive for ESM1, with detection-matched genes
    names = list(Z); G = pd.Index(Z[names[0]]['all_genes']); det = {n: Z[n]['ec_detected'].astype(float) for n in names}; nec = {n: float(Z[n]['ec'].sum()) for n in names}; st = {n: str(Z[n]['state']) for n in names}; pt = {n: str(Z[n]['patient']) for n in names}
    tn = [n for n in names if st[n].startswith('tumour')]; nn = [n for n in names if not st[n].startswith('tumour')]
    lr = lambda a, b: np.log((sum(det[n] for n in a) + 0.5) / sum(nec[n] for n in a)) - np.log((sum(det[n] for n in b) + 0.5) / sum(nec[n] for n in b))
    pooled = sum(det.values()) / sum(nec.values()); bins = pd.qcut(pd.Series(pooled).rank(method='first'), 20, labels=False).values; j0 = G.get_loc('ESM1'); m = (bins == bins[j0]) & (np.arange(len(G)) != j0); rows = []
    p5t = [n for n in tn if pt[n] == 'P5']; p5n = [n for n in nn if pt[n] == 'P5']
    for nm, a, b in (('tumour3_vs_NAT2', tn, nn), ('P5_paired', p5t, p5n)):
        v = lr(a, b); o = v[j0]; nl = v[m]
        rows.append(dict(contrast=nm, ESM1_share_tumour=float(sum(det[n][j0] for n in a) / sum(nec[n] for n in a)), ESM1_share_NAT=float(sum(det[n][j0] for n in b) / sum(nec[n] for n in b)), fold=float(np.exp(o)), n_matched_genes=int(m.sum()),
                         matched_median_fold=float(np.exp(np.median(nl))), matched_q05_fold=float(np.exp(np.quantile(nl, .05))), matched_q95_fold=float(np.exp(np.quantile(nl, .95))), share_matched_ge_ESM1=float((nl >= o).mean()),
                         gene_null_p_two_sided=float((1 + (np.abs(nl - nl.mean()) >= abs(o - nl.mean())).sum()) / (len(nl) + 1))))
    for g in ('ACKR1', 'SELP', 'SELE', 'PLVAP', 'VWF'):
        j = G.get_loc(g); rows.append(dict(contrast=f'gene:{g}_tumour3_vs_NAT2', fold=float(np.exp(lr(tn, nn)[j]))))
    pd.DataFrame(rows).to_csv(f'{OUT}/tumour_vs_NAT_descriptive.tsv', sep='\t', index=False)
    json.dump(dict(NPERM=NPERM, RAD=RAD, EDGES=EDGES, MIN_V=MIN_V, MIN_T=MIN_T, MIN_E=MIN_E, BMAX=BMAX, TARGETS=TARGETS, tumour=tn, nat=nn), open(f'{OUT}/params.json', 'w'), indent=1); print('HD_VEIN_DONE', len(R))
