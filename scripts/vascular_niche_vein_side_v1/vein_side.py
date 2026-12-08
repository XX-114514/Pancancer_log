#!/usr/bin/env python
"""Vein-side neighbourhood tests, plan v1 (frozen 2026-12-08).  Input: per-sample typing npz of the vascular_niche_spatial_v1 run (read-only).
V  = T cells near venous-type vs other endothelium;  D1 = distance of ESM1+ EC to veins;  D2 = ESM1 contrast adjusted for vein distance;  H2 at 200/100 um tiles.
Inference: label permutation inside spatial strata (1000 per unit), patient as unit, sign-flip over patients.  No SE / Wald z.
usage: vein_side.py <spatial_v1_outputs_dir> <out_dir> [n_proc]"""
import sys, os, glob, zlib, json, itertools
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
from multiprocessing import Pool
BASE, OUT = sys.argv[1], sys.argv[2]; NPROC = int(sys.argv[3]) if len(sys.argv) > 3 else 12; os.makedirs(OUT, exist_ok=True)
NPERM, RAD, EDGES, MIN_V, MIN_T, MIN_E, BMAX = 1000, 50.0, [25.0, 50.0, 100.0, 200.0], 100, 50, 30, 5
TARGETS = ['T50', 'CD8_50', 'ALL50', 'T100', 'Tshare50']

def strata_perm(st, y, rng):
    _, inv = np.unique(st, return_inverse=True); o0 = np.argsort(inv, kind='stable'); ys = y[o0]; P = np.empty((NPERM, len(y)), dtype=bool)
    for k in range(NPERM):
        o = np.lexsort((rng.random(len(inv)), inv)); P[k, o] = ys
    g = pd.DataFrame({'s': inv, 'y': y}).groupby('s').y.agg(['sum', 'size']); mixed = (g['sum'] > 0) & (g['sum'] < g['size'])
    return P, float(g['size'][mixed].sum() / len(y))
def stats(P, V):
    """P (k, n) bool labels, V (n, 5) = [T50, CD8_50, ALL50, T100, ALL100] -> (k, 5) log ratios in TARGETS order"""
    Pf = P.astype(np.float64); n = V.shape[0]; npos = Pf.sum(1, keepdims=True); S = Pf @ V; Tt = V.sum(0)[None]
    lr = np.log((S / npos + 1e-3) / ((Tt - S) / (n - npos) + 1e-3))
    sh = np.log((S[:, 0] + 0.5) / (S[:, 2] + 0.5)) - np.log((Tt[0, 0] - S[:, 0] + 0.5) / (Tt[0, 2] - S[:, 2] + 0.5))
    return np.column_stack([lr[:, 0], lr[:, 1], lr[:, 2], lr[:, 3], sh])
def adj(v, lbl, b, nb=5):
    npos = np.bincount(b[lbl], minlength=nb).astype(float); nneg = np.bincount(b[~lbl], minlength=nb).astype(float); ok = (npos > 0) & (nneg > 0)
    sp_ = np.bincount(b[lbl], v[lbl], minlength=nb); sn = np.bincount(b[~lbl], v[~lbl], minlength=nb); n = npos[ok].sum()
    return np.log((sp_[ok].sum() / n + 1e-3) / ((npos[ok] * sn[ok] / nneg[ok]).sum() / n + 1e-3))
pp = lambda obs, N: float((1 + (np.abs(N - N.mean()) >= abs(obs - N.mean())).sum()) / (len(N) + 1))

def one(a):
    ds, f, ackr_ok = a; z = np.load(f, allow_pickle=True); unit = os.path.basename(f)[:-4]; pt = str(z['patient']); region = str(z['region'])
    rng = np.random.default_rng(zlib.crc32(('vs' + ds + unit).encode())); xy = z['xy'].astype(np.float64); lab = z['label']; G = list(z['genes']); K = z['counts']; tot = z['total'].astype(np.float64)
    c = lambda n: K[:, G.index(n)] if n in G else np.zeros(len(lab), K.dtype)
    ec = lab == 'Endothelial'; tm = lab == 'T_NK'; allm = lab != 'low_quality'; eidx = np.flatnonzero(ec); p = xy[eidx]
    qc = dict(dataset=ds, unit=unit, patient=pt, region=region, n_EC=int(ec.sum()), n_T=int(tm.sum()), ACKR1_measured=bool(ackr_ok))
    rows, nulls, desc = [], {}, []
    if ec.sum() < 2 * MIN_E or tm.sum() < 1: return dict(rows=rows, nulls=nulls, desc=desc, qc=qc)
    cnt = lambda m, r: (cKDTree(xy[m]).query_ball_point(p, r, return_length=True).astype(np.float64) if m.any() else np.zeros(len(p)))
    V = np.column_stack([cnt(tm, RAD), cnt(tm & (c('CD8A') >= 1), RAD), cnt(allm, RAD) - 1, cnt(tm, 100.0), cnt(allm, 100.0) - 1]); B50 = cnt(lab == 'B_Plasma', RAD)
    tile = lambda s: np.floor(p[:, 0] / s).astype(np.int64) * 100003 + np.floor(p[:, 1] / s).astype(np.int64)
    d = tot[eidx]; T = {s: tile(s) for s in (100.0, 200.0, 400.0)}; ST = {s: T[s] * 2 + (d > pd.Series(d).groupby(T[s]).transform('median').values) for s in (100.0, 200.0)}
    esm = c('ESM1')[eidx]; veins = {'V_selectin': ((c('SELP') >= 1) | (c('SELE') >= 1))[eidx]}
    if ds == 'TNBC' and ackr_ok: veins['V_ACKR1'] = (c('ACKR1') >= 1)[eidx]
    for k, v in veins.items(): qc[f'n_{k}'] = int(v.sum())
    qc.update(n_ESM1_ge3=int((esm >= 3).sum()), n_ESM1_0=int((esm == 0).sum()))
    def add(test, vn, scheme, subset, names, obs, N, info, npos, nneg, **kw):
        for j, t in enumerate(names):
            rows.append(dict(dataset=ds, unit=unit, patient=pt, test=test, vein=vn, scheme=scheme, subset=subset, target=t, n_pos=int(npos), n_neg=int(nneg), logratio=float(obs[j]), null_mean=float(N[:, j].mean()),
                             null_sd=float(N[:, j].std()), perm_p=pp(obs[j], N[:, j]), informative_share=info, **kw))
            nulls[(ds, test, vn, scheme, subset, t)] = (N[:, j] - N[:, j].mean()).astype(np.float32)
    # V: venous-type vs other endothelium
    for vn, vm in veins.items():
        for subset, sm in (('all', np.ones(len(p), bool)), ('noLymphAgg', B50 < BMAX)):
            y = vm[sm]
            if min(y.sum(), (~y).sum()) < MIN_V or tm.sum() < MIN_T: continue
            for s in ((200.0, 100.0) if subset == 'all' else (200.0,)):
                P, info = strata_perm(ST[s][sm], y, rng); add('V_vein_vs_other', vn, f'tile{int(s)}_x_depth', subset, TARGETS, stats(y[None], V[sm])[0], stats(P, V[sm]), info, y.sum(), (~y).sum())
    # ESM1 contrast
    sel = (esm >= 3) | (esm == 0); y = (esm >= 3)[sel]
    if min(y.sum(), (~y).sum()) >= MIN_E:
        Vs = V[sel]; P200 = None
        for s in (200.0, 100.0):
            P, info = strata_perm(ST[s][sel], y, rng); add('H2_ESM1ge3_vs_0', 'NA', f'tile{int(s)}_x_depth', 'all', TARGETS, stats(y[None], Vs)[0], stats(P, Vs), info, y.sum(), (~y).sum())
            if s == 200.0: P200, info200 = P, info
        for vn, vm in veins.items():
            if vm.sum() < MIN_E: continue
            dd, _ = cKDTree(p[vm]).query(p, k=2); dvi = np.where(vm, 0.0, dd[:, 0])[sel]; dve = np.where(vm, dd[:, 1], dd[:, 0])[sel]
            f1 = lambda q: np.log((np.median(dve[q]) + 1) / (np.median(dve[~q]) + 1))
            add('D1_dist_to_vein', vn, 'tile200_x_depth', 'all', ['median_dist_excl_self'], [f1(y)], np.array([[f1(q)] for q in P200]), info200, y.sum(), (~y).sum(), median_pos=float(np.median(dve[y])), median_neg=float(np.median(dve[~y])))
            b = np.digitize(dvi, EDGES); tsz = 200.0; P3, info3 = strata_perm(T[200.0][sel] * 5 + b, y, rng)
            if info3 < 0.5: tsz = 400.0; P3, info3 = strata_perm(T[400.0][sel] * 5 + b, y, rng)
            okb = (np.bincount(b[y], minlength=5) > 0) & (np.bincount(b[~y], minlength=5) > 0); keep = okb[b]; v = Vs[:, 0]
            add('D2_adjusted', vn, f'tile{int(tsz)}_x_distbin', 'all', ['T50'], [adj(v, y, b)], np.array([[adj(v, q, b)] for q in P3]), info3, y.sum(), (~y).sum(), covered_pos_share=float(keep[y].mean()))
            lr1 = lambda q: np.log((v[keep][q[keep]].mean() + 1e-3) / (v[keep][~q[keep]].mean() + 1e-3))
            add('D2_raw_same_cells', vn, f'tile{int(tsz)}_x_distbin', 'all', ['T50'], [lr1(y)], np.array([[lr1(q)] for q in P3]), info3, y.sum(), (~y).sum())
    for vn, vm in veins.items():
        cl = {'ESM1ge3_nonvein': (esm >= 3) & ~vm, 'vein_ESM1_0': vm & (esm == 0), 'neither': (esm == 0) & ~vm}
        desc.append(dict(dataset=ds, unit=unit, patient=pt, vein=vn, **{f'n_{k}': int(m.sum()) for k, m in cl.items()}, **{f'meanT50_{k}': (float(V[m, 0].mean()) if m.any() else np.nan) for k, m in cl.items()},
                         **{f'Tshare50_{k}': (float(V[m, 0].sum() / max(V[m, 2].sum(), 1)) if m.any() else np.nan) for k, m in cl.items()},
                         vein_share_in_ESM1ge3=float(vm[esm >= 3].mean()) if (esm >= 3).any() else np.nan, vein_share_in_ESM1_0=float(vm[esm == 0].mean()) if (esm == 0).any() else np.nan))
    return dict(rows=rows, nulls=nulls, desc=desc, qc=qc, unit=unit, patient=pt)

def signflip(x, rng):
    x = np.asarray(x, float); n = len(x); obs = abs(x.mean())
    if n <= 20: S = np.array(list(itertools.product([1, -1], repeat=n))); return float((np.abs((S * x).mean(1)) >= obs - 1e-12).mean())
    S = rng.choice([1, -1], size=(20000, n)); return float((1 + (np.abs((S * x).mean(1)) >= obs - 1e-12).sum()) / 20001)

if __name__ == '__main__':
    qct = pd.read_csv(f'{BASE}/tnbc/typing/typing_qc_all.tsv', sep='\t'); ackr = {str(r.section): 'ACKR1' not in str(r.missing).split(';') for r in qct.itertuples()}
    jobs = [('TNBC', f, ackr.get(os.path.basename(f)[:-4], False)) for f in sorted(glob.glob(f'{BASE}/tnbc/typing/*.npz'))] + [('RCC', f, False) for f in sorted(glob.glob(f'{BASE}/typing/*.npz'))] \
         + [('MEL', f, False) for f in sorted(glob.glob(f'{BASE}/melanoma/**/*.npz', recursive=True))]
    with Pool(NPROC) as pool: R = pool.map(one, jobs, chunksize=1)
    pd.DataFrame([r['qc'] for r in R]).to_csv(f'{OUT}/qc_counts.tsv', sep='\t', index=False); pd.DataFrame([x for r in R for x in r['desc']]).to_csv(f'{OUT}/three_class_description.tsv', sep='\t', index=False)
    S = pd.DataFrame([x for r in R for x in r['rows']]); S['excess'] = S.logratio - S.null_mean; S.to_csv(f'{OUT}/unit_stats.tsv', sep='\t', index=False)
    NUL = {(r['qc']['dataset'], r['qc']['unit']): r['nulls'] for r in R}; rng = np.random.default_rng(20261208); out = []; pat = []
    keys = ['dataset', 'test', 'vein', 'scheme', 'subset', 'target']
    for key, dd in S.groupby(keys):
        ex, nl = [], []
        for pt, d2 in dd.groupby('patient'):
            ex.append(d2.excess.mean()); nl.append(np.mean([NUL[(key[0], u)][key] for u in d2.unit], 0)); pat.append(dict(zip(keys, key), patient=pt, n_units=len(d2), excess=ex[-1], raw_logratio=d2.logratio.mean()))
        ex = np.array(ex); null = np.mean(nl, 0); obs = ex.mean()
        rec = dict(zip(keys, key), n_patients=len(ex), n_units=len(dd), cohort_excess_logratio=obs, fold=float(np.exp(obs)), raw_logratio_mean=float(dd.logratio.mean()), patients_positive=int((ex > 0).sum()), patients_negative=int((ex < 0).sum()),
                   perm_p=float((1 + (np.abs(null) >= abs(obs)).sum()) / (NPERM + 1)), signflip_p=signflip(ex, rng) if len(ex) >= 2 else np.nan, units_perm_p_lt05=int((dd.perm_p < 0.05).sum()), informative_share_mean=float(dd.informative_share.mean()))
        for k in ('median_pos', 'median_neg', 'covered_pos_share'):
            if k in dd and dd[k].notna().any(): rec[k + '_mean'] = float(dd[k].mean())
        out.append(rec)
    pd.DataFrame(out).to_csv(f'{OUT}/cohort_stats.tsv', sep='\t', index=False); pd.DataFrame(pat).to_csv(f'{OUT}/patient_stats.tsv', sep='\t', index=False)
    json.dump(dict(NPERM=NPERM, RAD=RAD, EDGES=EDGES, MIN_V=MIN_V, MIN_T=MIN_T, MIN_E=MIN_E, BMAX=BMAX, TARGETS=TARGETS, n_jobs=len(jobs), tnbc_ackr1_measured=int(sum(ackr.values()))), open(f'{OUT}/params.json', 'w'), indent=1)
    print('VEIN_SIDE_DONE', len(R))
