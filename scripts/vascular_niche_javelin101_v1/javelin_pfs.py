#!/usr/bin/env python
"""JAVELIN Renal 101: ESM1 readout vs PFS, plan v1 (frozen 2026-12-08).
Statistic: Cox score z at beta=0 per arm; interaction = z(combo) - z(sunitinib).
Inference: within-arm permutation (5000) and matched random genes (1000).  No SE / Wald z / CI is reported.
usage: javelin_pfs.py <extracted_dir> <out_dir>"""
import sys, os, json
import numpy as np, pandas as pd
D, OUT = sys.argv[1], sys.argv[2]; os.makedirs(OUT, exist_ok=True)
NPERM, NRAND = 5000, 1000; rng = np.random.default_rng(20261208)
PANEC = ['PECAM1', 'CDH5', 'VWF', 'CLDN5', 'ERG', 'TIE1', 'EMCN', 'ROBO4']; TIP = ['ESM1', 'ANGPT2', 'APLN', 'DLL4', 'PDGFB']; CD8 = ['CD8A', 'CD8B', 'CD3E', 'CD3D', 'CD2']
ARMS = {'combo': 'Avelumab+Axitinib', 'sunitinib': 'Sunitinib'}

E = pd.read_csv(f'{D}/S13_expression.tsv.gz', sep='\t', index_col=0); E = E[~E.index.duplicated()]
C = pd.read_csv(f'{D}/S11_clinical.tsv', sep='\t', index_col=0, na_values=['NA']); S = pd.read_csv(f'{D}/S16_pathway_scores.tsv', sep='\t', index_col=0)
ids = [i for i in E.columns if i in C.index and pd.notna(C.loc[i, 'PFS_P']) and C.loc[i, 'TRT01P'] in ARMS.values() and i in S.index]
E = E[ids].astype(float); C = C.loc[ids]; S = S.loc[ids]
t = C.PFS_P.values.astype(float); ev = (C.PFS_P_CNSR.values == 0); arm = C.TRT01P.values
sd = E.std(1); E = E[sd > 0]; Z = E.sub(E.mean(1), axis=0).div(E.std(1), axis=0)
missing = [g for g in PANEC + TIP + CD8 if g not in Z.index]
zs = lambda v: (v - v.mean(0)) / v.std(0)
def resid(Y, Xc):                                  # Y (n,k), Xc (n,p) -> standardised residuals
    A = np.column_stack([np.ones(len(Xc)), Xc]); B, *_ = np.linalg.lstsq(A, Y, rcond=None); return zs(Y - A @ B)
panec = Z.loc[[g for g in PANEC if g in Z.index]].mean(0).values[:, None]
angio26 = zs(S['B9991003_rc3_Angiogenesis'].values.astype(float))[:, None]

def score_z(X, tt, ee):
    """Cox score z at beta=0 for each column of X (Breslow ties)."""
    o = np.argsort(-tt, kind='stable'); X = X[o]; tt = tt[o]; ee = ee[o]
    last = np.searchsorted(-tt, -tt, side='right') - 1          # last index with time >= t_i
    cs = np.cumsum(X, 0); cs2 = np.cumsum(X * X, 0); n = (last + 1)[:, None]
    m = cs[last] / n; v = cs2[last] / n - m * m
    return (X[ee] - m[ee]).sum(0) / np.sqrt(v[ee].sum(0))
def cox_beta(x, tt, ee):
    o = np.argsort(-tt, kind='stable'); x = x[o]; tt = tt[o]; ee = ee[o]; last = np.searchsorted(-tt, -tt, side='right') - 1; b = 0.0
    for _ in range(50):
        w = np.exp(b * x); s0 = np.cumsum(w)[last]; s1 = np.cumsum(w * x)[last]; s2 = np.cumsum(w * x * x)[last]
        g = (x[ee] - (s1 / s0)[ee]).sum(); hss = ((s2 / s0) - (s1 / s0) ** 2)[ee].sum(); step = g / hss; b += step
        if abs(step) < 1e-9: break
    return b
def km_median(tt, ee):
    o = np.argsort(tt); tt = tt[o]; ee = ee[o]; s = 1.0; n = len(tt)
    for i in range(n):
        if ee[i]:
            s *= 1 - 1 / (n - i)
            if s <= 0.5: return float(tt[i])
    return float('nan')
M = {a: (arm == v) for a, v in ARMS.items()}
def stats(X):                                        # X (n,k) -> z per arm, delta
    zc = score_z(X[M['combo']], t[M['combo']], ev[M['combo']]); zu = score_z(X[M['sunitinib']], t[M['sunitinib']], ev[M['sunitinib']]); return zc, zu, zc - zu
def perm_cols(x):                                    # within-arm permutation of one exposure -> (n, NPERM)
    P = np.empty((len(x), NPERM))
    for a in M:
        idx = np.flatnonzero(M[a])
        for k in range(NPERM): P[idx, k] = x[rng.permutation(idx)]
    return P
p2 = lambda obs, null: float((1 + (np.abs(null - null.mean()) >= abs(obs - null.mean())).sum()) / (len(null) + 1))

# matched gene pool for ESM1
allZ = Z.values.T                                    # (n, genes)
rc = (allZ * zs(panec)).mean(0); mexp = E.mean(1).values; gi = Z.index.get_loc('ESM1')
dec = pd.qcut(pd.Series(rc).rank(method='first'), 10, labels=False).values; ter = pd.qcut(pd.Series(mexp).rank(method='first'), 3, labels=False).values
excl = set(PANEC + TIP); cand = np.array([j for j in range(len(rc)) if dec[j] == dec[gi] and ter[j] == ter[gi] and Z.index[j] not in excl]); match_rule = 'corr_decile_x_expr_tertile'
if len(cand) < 200: cand = np.array([j for j in range(len(rc)) if dec[j] == dec[gi] and Z.index[j] not in excl]); match_rule = 'corr_decile_only'
pick = rng.choice(cand, size=min(NRAND, len(cand)), replace=False)

readouts = {
    'ESM1_resid_panEC (primary)': (resid(Z.loc[['ESM1']].values.T, panec), lambda G: resid(G, panec)),
    'tipset_resid_panEC': (resid(Z.loc[[g for g in TIP if g in Z.index]].mean(0).values[:, None], panec), None),
    'ESM1_resid_panEC_and_angio26': (resid(Z.loc[['ESM1']].values.T, np.column_stack([panec, angio26])), lambda G: resid(G, np.column_stack([panec, angio26]))),
    'ESM1_z_unadjusted': (zs(Z.loc[['ESM1']].values.T), lambda G: zs(G)),
    'panEC_score': (zs(panec), None),
    'poscontrol_rc3_Angiogenesis_26gene': (angio26, None),
    'poscontrol_MCDERMOTT_ANGIO': (zs(S['MCDERMOTT_ANGIO'].values.astype(float))[:, None], None),
}
rows = []; med = {}
for name, (x, gfun) in readouts.items():
    x = x[:, 0]; zc, zu, dl = [v[0] for v in stats(x[:, None])]; P = perm_cols(x); nzc, nzu, ndl = stats(P)
    bc = cox_beta(x[M['combo']], t[M['combo']], ev[M['combo']]); bu = cox_beta(x[M['sunitinib']], t[M['sunitinib']], ev[M['sunitinib']])
    rec = dict(readout=name, z_combo=zc, z_sunitinib=zu, delta_z=dl, HR_per_SD_combo=float(np.exp(bc)), HR_per_SD_sunitinib=float(np.exp(bu)), logHR_diff_combo_minus_sun=bc - bu,
               perm_p_combo=p2(zc, nzc), perm_p_sunitinib=p2(zu, nzu), perm_p_interaction=p2(dl, ndl), perm_null_sd_delta=float(ndl.std()))
    if gfun is not None:
        gzc, gzu, gdl = stats(gfun(allZ[:, pick]))
        rec.update(gene_null_p_combo=p2(zc, gzc), gene_null_p_sunitinib=p2(zu, gzu), gene_null_p_interaction=p2(dl, gdl), gene_null_mean_delta=float(gdl.mean()), gene_null_sd_delta=float(gdl.std()),
                   gene_null_mean_z_combo=float(gzc.mean()), gene_null_mean_z_sunitinib=float(gzu.mean()), n_null_genes=len(pick))
    hi = x >= np.median(x)
    for a in M:
        for lab, mk in (('high', hi), ('low', ~hi)): rec[f'KM_median_PFS_{a}_{lab}'] = km_median(t[M[a] & mk], ev[M[a] & mk]); rec[f'n_{a}_{lab}'] = int((M[a] & mk).sum())
    rows.append(rec)
pd.DataFrame(rows).to_csv(f'{OUT}/pfs_results.tsv', sep='\t', index=False)

# secondary: ESM1 readout vs CD8 T score (both residualised on pan-EC)
x = readouts['ESM1_resid_panEC (primary)'][0][:, 0]; cd8 = resid(Z.loc[[g for g in CD8 if g in Z.index]].mean(0).values[:, None], panec)[:, 0]
r = float(np.corrcoef(x, cd8)[0, 1]); nr = np.array([np.corrcoef(rng.permutation(x), cd8)[0, 1] for _ in range(NPERM)]); G = resid(allZ[:, pick], panec); gr = (zs(G) * zs(cd8)[:, None]).mean(0)
rr = {a: float(np.corrcoef(x[M[a]], cd8[M[a]])[0, 1]) for a in M}
pd.DataFrame([dict(test='ESM1_resid_vs_CD8T_resid', r=r, r_combo=rr['combo'], r_sunitinib=rr['sunitinib'], perm_p=p2(r, nr), gene_null_p=p2(r, gr), gene_null_mean_r=float(gr.mean()), gene_null_sd_r=float(gr.std()),
                   r_panEC_vs_CD8T_raw=float(np.corrcoef(panec[:, 0], Z.loc[[g for g in CD8 if g in Z.index]].mean(0).values)[0, 1]))]).to_csv(f'{OUT}/tcell_results.tsv', sep='\t', index=False)
json.dump(dict(n=len(ids), n_combo=int(M['combo'].sum()), n_sunitinib=int(M['sunitinib'].sum()), events_combo=int(ev[M['combo']].sum()), events_sunitinib=int(ev[M['sunitinib']].sum()), genes=int(Z.shape[0]),
               missing_genes=missing, match_rule=match_rule, n_candidate_null_genes=int(len(cand)), ESM1_corr_with_panEC=float(rc[gi]), ESM1_corr_decile=int(dec[gi]), ESM1_expr_tertile=int(ter[gi]),
               ESM1_mean_expr=float(mexp[gi]), ESM1_sd_expr=float(E.loc['ESM1'].std()), NPERM=NPERM, NRAND=NRAND, PANEC=PANEC, TIP=TIP, CD8=CD8), open(f'{OUT}/params.json', 'w'), indent=1)
print('JAVELIN_DONE', len(ids))
