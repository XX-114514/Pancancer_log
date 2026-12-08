#!/usr/bin/env python
"""H1 / H2 on typed Xenium sections: neighbourhood of ESM1+ vs ESM1- endothelial cells.
Thresholds and permutation scheme are frozen in the run README.  usage: sp_h1h2.py <typing_dir> <out_dir> <nproc>"""
import sys, os, glob, zlib
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
from multiprocessing import Pool

TYP, OUT, NPROC = sys.argv[1], sys.argv[2], int(sys.argv[3]); MODE = sys.argv[4] if len(sys.argv) > 4 else 'ec'
NPERM, TILE, MIN_N = 1000, 200.0, int(os.environ.get('MIN_N', 200))   # 200 is the frozen rule
RADII = (50.0, 100.0)
os.makedirs(OUT, exist_ok=True)

def one(f):
    z = np.load(f, allow_pickle=True); s = os.path.basename(f)[:-4]
    rng = np.random.default_rng(zlib.crc32(s.encode()))
    xy, lab, tot = z['xy'].astype(np.float64), z['label'], z['total']; G = list(z['genes']); C = z['counts']
    g = lambda n: C[:, G.index(n)]
    ec = lab == 'Endothelial'; mye = lab == 'Myeloid'; mur = lab == 'Mural'
    targets = {'FOLR2pos_Mac': mye & (g('FOLR2') >= 2), 'FOLR2neg_Mac': mye & (g('FOLR2') == 0), 'RGS5pos_pericyte': mur & (g('RGS5') >= 2),
               'Mural_all': mur, 'T_cell': lab == 'T_NK', 'CD8_T': (lab == 'T_NK') & (g('CD8A') >= 1), 'B_Plasma': lab == 'B_Plasma',
               'Fibroblast': lab == 'Fibroblast', 'Tumour': np.char.startswith(lab.astype(str), 'Tumour'), 'Endothelial_other': ec, 'ESM1pos_EC': ec & (g('ESM1') >= 3), 'ESM1neg_EC': ec & (g('ESM1') == 0), 'All_QC_cells': lab != 'low_quality'}
    trees = {k: cKDTree(xy[m]) for k, m in targets.items() if m.sum() > 0}
    meta = dict(section=s, patient=str(z['patient']), region=str(z['region']), treatment=str(z['treatment']))
    rows, nulls = [], {}
    contrasts = [('ESM1_ge3_vs_0', ec & (g('ESM1') >= 3), ec & (g('ESM1') == 0)), ('ESM1_ge2_vs_lt2', ec & (g('ESM1') >= 2), ec & (g('ESM1') < 2))]
    if MODE == 'mac':   # fallback after H1 was falsified: FOLR2+ vs FOLR2- macrophages as centres
        contrasts = [('FOLR2_ge2_vs_0', mye & (g('FOLR2') >= 2), mye & (g('FOLR2') == 0))]
    for cname, pos_m, neg_m in contrasts:
        if pos_m.sum() < MIN_N or neg_m.sum() < MIN_N:
            rows.append(dict(**meta, contrast=cname, scheme='NA', target='NA', radius=0, n_pos=int(pos_m.sum()), n_neg=int(neg_m.sum()), included=False)); continue
        idx = np.flatnonzero(pos_m | neg_m); p = xy[idx]; y = pos_m[idx]
        cnt = {}
        for k, t in trees.items():
            for r in RADII:
                c = t.query_ball_point(p, r, return_length=True).astype(np.float64)
                if k == 'All_QC_cells' or (k == 'Endothelial_other' and MODE == 'ec'): c -= 1          # drop self
                cnt[(k, r)] = c
        tile = (np.floor(p[:, 0] / TILE).astype(np.int64) * 100003 + np.floor(p[:, 1] / TILE).astype(np.int64))
        d = tot[idx]; med = pd.Series(d).groupby(tile).transform('median').values
        tf = cnt[('Tumour', 100.0)] / np.maximum(cnt[('All_QC_cells', 100.0)], 1) if ('Tumour', 100.0) in cnt else np.zeros(len(idx))
        ter = np.digitize(tf, np.quantile(tf, [1 / 3, 2 / 3]))
        schemes = {'tile_x_depth': tile * 2 + (d > med), 'tile_x_tumourfrac': tile * 3 + ter, 'tile_only': tile}
        keys = list(cnt); V = np.column_stack([cnt[k] for k in keys])               # ECs x readouts
        def stat(lbl):
            a, b = V[lbl].mean(0), V[~lbl].mean(0)
            return np.log((a + 1e-3) / (b + 1e-3)), a, b
        obs, mp, mn = stat(y)
        for sname, st in schemes.items():
            _, inv = np.unique(st, return_inverse=True); o0 = np.argsort(inv, kind='stable'); ys = y[o0]
            N = np.empty((NPERM, len(keys)))
            for k in range(NPERM):
                o = np.lexsort((rng.random(len(inv)), inv)); yp = np.empty_like(y); yp[o] = ys
                N[k] = stat(yp)[0]
            # share of contrast ECs that sit in a stratum containing both labels
            sp_ = pd.DataFrame({'s': inv, 'y': y}).groupby('s').y.agg(['sum', 'size']); mixed = (sp_['sum'] > 0) & (sp_['sum'] < sp_['size'])
            info = float(sp_['size'][mixed].sum() / len(y))
            for j, (tname, r) in enumerate(keys):
                rows.append(dict(**meta, contrast=cname, scheme=sname, target=tname, radius=r, n_pos=int(y.sum()), n_neg=int((~y).sum()), included=True,
                                 mean_pos=mp[j], mean_neg=mn[j], logratio=obs[j], null_mean=N[:, j].mean(), null_sd=N[:, j].std(),
                                 perm_p=(1 + (np.abs(N[:, j] - N[:, j].mean()) >= abs(obs[j] - N[:, j].mean())).sum()) / (NPERM + 1), informative_share=info))
                nulls[(cname, sname, tname, r)] = N[:, j].astype(np.float32)
    return rows, s, nulls

if __name__ == '__main__':
    files = sorted(glob.glob(f'{TYP}/*.npz'))
    with Pool(NPROC) as p: res = p.map(one, files, chunksize=1)
    S = pd.DataFrame([r for rows, _, _ in res for r in rows]); S.to_csv(f'{OUT}/section_stats.tsv', sep='\t', index=False)
    NUL = {s: n for _, s, n in res}
    inc = S[S.included == True]
    out = []
    subsets = {'all_patients': lambda d: d, 'treatment_naive': lambda d: d[d.treatment == 'Treatment-naive'],
               'core_only': lambda d: d[d.region == 'Tumour core'], 'interface_only': lambda d: d[d.region == 'Tumour-normal interface']}
    for (cn, sn, tn, r), d0 in inc.groupby(['contrast', 'scheme', 'target', 'radius']):
        for sub, fn in subsets.items():
            d = fn(d0)
            if d.patient.nunique() < 3: continue
            # excess over the permutation expectation, so that tile-level composition is removed
            d = d.assign(excess=d.logratio - d.null_mean)
            pm = d.groupby('patient').excess.median(); obs = pm.mean()
            null = np.zeros(NPERM)
            for pt, dd in d.groupby('patient'):
                Nm = np.vstack([NUL[s][(cn, sn, tn, r)] - nm for s, nm in zip(dd.section, dd.null_mean)])
                null += np.median(Nm, 0)
            null /= d.patient.nunique()
            out.append(dict(contrast=cn, scheme=sn, target=tn, radius=r, subset=sub, n_patients=int(d.patient.nunique()), n_sections=len(d),
                            cohort_excess_logratio=obs, fold=float(np.exp(obs)), patients_positive=int((pm > 0).sum()), patients_negative=int((pm < 0).sum()),
                            raw_logratio_patient_mean=float(d.groupby('patient').logratio.median().mean()),
                            perm_p=(1 + (np.abs(null) >= abs(obs)).sum()) / (NPERM + 1), null_sd=float(null.std())))
    pd.DataFrame(out).to_csv(f'{OUT}/cohort_stats.tsv', sep='\t', index=False)
    inc.assign(excess=inc.logratio - inc.null_mean).groupby(['contrast', 'scheme', 'target', 'radius', 'patient']).excess.median().reset_index().to_csv(f'{OUT}/patient_stats.tsv', sep='\t', index=False)
    print('H1H2_DONE sections', len(files), 'included', inc.section.nunique())
