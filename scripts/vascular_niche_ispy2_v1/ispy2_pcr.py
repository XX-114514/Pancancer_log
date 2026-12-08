#!/usr/bin/env python
"""I-SPY2 (GSE194040): ESM1 readout vs pCR, plan v1 (frozen 2026-12-08).
Statistic: HR-stratified logistic score (U, V) per arm; interaction D = (bT - bC) / sqrt(1/VT + 1/VC), b = U / V.
Inference: permutation within arm x stratum (5000) and matched random genes (1000).  No SE / Wald z / CI is reported.
usage: ispy2_pcr.py <data_dir> <out_dir> [--synth]"""
import sys, os, json
import numpy as np, pandas as pd
D_, OUT = sys.argv[1], sys.argv[2]; SYNTH = '--synth' in sys.argv; os.makedirs(OUT, exist_ok=True)
NPERM, NRAND = 5000, 1000; rng = np.random.default_rng(20261208)
PANEC = ['PECAM1', 'CDH5', 'VWF', 'CLDN5', 'ERG', 'TIE1', 'EMCN', 'ROBO4']; TIP = ['ESM1', 'ANGPT2', 'APLN', 'DLL4', 'PDGFB']
CD8 = ['CD8A', 'CD8B', 'CD3E', 'CD3D', 'CD2']; IMM = ['CD8A', 'CXCL9', 'CXCL10', 'CXCL13', 'GZMB', 'PDCD1', 'CD274', 'STAT1', 'IDO1']
CTRL, AMG, PEM = 'Paclitaxel', 'Paclitaxel + AMG 386', 'Paclitaxel + Pembrolizumab'

C = pd.read_csv(f'{D_}/extracted/clinical_from_geo.tsv', sep='\t', dtype=str)
C['arm'] = C.arm.replace({'Paclitaxel + AMG-386': AMG}); C = C[C.arm.isin([CTRL, AMG, PEM]) & (C.her2 == '0') & C.pcr.isin(['0', '1']) & C.hr.isin(['0', '1'])].copy()
C['batch'] = C['adjustment method']; C = C.set_index('patient id'); assert not C.index.duplicated().any()

def UV(X, y, s):
    """stratified logistic score for each column of X: returns U, V"""
    U = np.zeros(X.shape[1]); V = np.zeros(X.shape[1])
    for k in np.unique(s):
        m = s == k; p = y[m].mean(); xm = X[m]; U += ((y[m] - p)[:, None] * xm).sum(0); V += p * (1 - p) * ((xm - xm.mean(0)) ** 2).sum(0)
    return U, V
def stats(X, y, s, tr):
    Ut, Vt = UV(X[tr], y[tr], s[tr]); Uc, Vc = UV(X[~tr], y[~tr], s[~tr])
    with np.errstate(divide='ignore', invalid='ignore'):
        return dict(zT=Ut / np.sqrt(Vt), zC=Uc / np.sqrt(Vc), bT=Ut / Vt, bC=Uc / Vc, D=(Ut / Vt - Uc / Vc) / np.sqrt(1 / Vt + 1 / Vc))
def perm_cols(x, g, n=NPERM):
    P = np.empty((len(x), n))
    for k in np.unique(g):
        idx = np.flatnonzero(g == k)
        for j in range(n): P[idx, j] = x[rng.permutation(idx)]
    return P
p2 = lambda obs, null: float((1 + (np.abs(null - null.mean()) >= abs(obs - null.mean())).sum()) / (len(null) + 1))
zs = lambda v: (v - v.mean(0)) / v.std(0)

if SYNTH:
    NS, NP = 500, 500; rows = []
    for comp, tarm, batch, sign in (('A', AMG, 'ComBat Adjust', +1), ('B', PEM, 'Linear Adjustment Factor', -1)):
        c = C[(C.batch == batch) & C.arm.isin([CTRL, tarm])]; tr = (c.arm == tarm).values; hr = c.hr.values; y0 = (c.pcr == '1').values.astype(float); g = (c.arm + '|' + c.hr).values
        base = {k: y0[g == k].mean() for k in np.unique(g)}; a0 = np.array([np.log(base[k] / (1 - base[k])) for k in g])
        for scen, bt, bc in (('null', 0, 0), ('common_0.8', 0.8, 0.8), ('interaction_0.8', 0.8 * sign, 0)):
            hit = 0; ds = []
            for _ in range(NS):
                x = rng.standard_normal(len(c)); eta = a0 + np.where(tr, bt, bc) * x; y = (rng.random(len(c)) < 1 / (1 + np.exp(-eta))).astype(float)
                if min(y[g == k].sum() for k in np.unique(g)) == 0: continue
                d = stats(x[:, None], y, hr, tr)['D'][0]; nd = stats(perm_cols(x, g, NP), y, hr, tr)['D']; hit += p2(d, nd) < 0.05; ds.append(d)
            rows.append(dict(comparison=comp, n_treat=int(tr.sum()), n_control=int((~tr).sum()), scenario=scen, n_sim=len(ds), share_perm_p_lt_005=hit / len(ds), mean_D=float(np.mean(ds))))
    pd.DataFrame(rows).to_csv(f'{OUT}/synthetic_check.tsv', sep='\t', index=False); print(pd.DataFrame(rows).to_string()); sys.exit()

E = pd.read_csv(f'{D_}/GSE194040_ISPY2ResID_AgilentGeneExp_990_FrshFrzn_meanCol_geneLevel_n988.txt.gz', sep='\t', index_col=0); E.columns = E.columns.astype(str)
ids = [i for i in C.index if i in E.columns]; n_unmatched = len(C) - len(ids); C = C.loc[ids]

def within(fun, M, b):                                 # apply fun to rows of each batch
    out = np.empty_like(M, dtype=float)
    for k in np.unique(b): out[b == k] = fun(M[b == k])
    return out
def resid_w(Y, Xc, b):
    def f(sl):
        yy, xx = sl[:, :Y.shape[1]], sl[:, Y.shape[1]:]; A = np.column_stack([np.ones(len(xx)), xx]); B, *_ = np.linalg.lstsq(A, yy, rcond=None); return np.column_stack([zs(yy - A @ B), xx])
    return within(f, np.column_stack([Y, Xc]), b)[:, :Y.shape[1]]

def run(name, tarm, sel, strat_cols, note=''):
    c = C[sel & C.arm.isin([CTRL, tarm])]; e = E[c.index].dropna(); e = e[e.std(1) > 0]; b = c.batch.values
    Z = within(zs, e.values.T, b); gi = {g: j for j, g in enumerate(e.index)}; col = lambda gs: Z[:, [gi[g] for g in gs if g in gi]]
    tr = (c.arm == tarm).values; y = (c.pcr == '1').values.astype(float); s = c[strat_cols].agg('|'.join, axis=1).values; g = (c.arm + '|' + s)
    g = g.values if hasattr(g, 'values') else g
    panec = col(PANEC).mean(1)[:, None]; R = lambda G: resid_w(G, panec, b)
    rc = (within(zs, panec, b) * Z).mean(0); mexp = e.mean(1).values; j0 = gi['ESM1']
    dec = pd.qcut(pd.Series(rc).rank(method='first'), 10, labels=False).values; ter = pd.qcut(pd.Series(mexp).rank(method='first'), 3, labels=False).values
    excl = {gi[x] for x in PANEC + TIP if x in gi}; cand = np.array([j for j in range(len(rc)) if dec[j] == dec[j0] and ter[j] == ter[j0] and j not in excl]); rule = 'corr_decile_x_expr_tertile'
    if len(cand) < 200: cand = np.array([j for j in range(len(rc)) if dec[j] == dec[j0] and j not in excl]); rule = 'corr_decile_only'
    pick = rng.choice(cand, size=min(NRAND, len(cand)), replace=False)
    readouts = {'ESM1_resid_panEC (primary)': (R(col(['ESM1'])), R), 'tipset_resid_panEC': (R(col(TIP).mean(1)[:, None]), None), 'ESM1_z_unadjusted': (within(zs, col(['ESM1']), b), lambda G: within(zs, G, b)),
                'panEC_score': (within(zs, panec, b), None), 'ANGPT2_resid_panEC': (R(col(['ANGPT2'])), R), 'poscontrol_immune_score': (within(zs, col(IMM).mean(1)[:, None], b), None)}
    rows = []
    for rn, (x, gfun) in readouts.items():
        x = x[:, 0]; o = {k: float(v[0]) for k, v in stats(x[:, None], y, s, tr).items()}; nl = stats(perm_cols(x, g), y, s, tr)
        rec = dict(comparison=name, readout=rn, n_treat=int(tr.sum()), n_control=int((~tr).sum()), pcr_treat=int(y[tr].sum()), pcr_control=int(y[~tr].sum()), z_treat=o['zT'], z_control=o['zC'], OR_per_SD_treat=float(np.exp(o['bT'])), OR_per_SD_control=float(np.exp(o['bC'])),
                   D_interaction=o['D'], perm_p_treat=p2(o['zT'], nl['zT']), perm_p_control=p2(o['zC'], nl['zC']), perm_p_interaction=p2(o['D'], nl['D']))
        if gfun is not None:
            gn = stats(gfun(Z[:, pick]), y, s, tr)
            rec.update(gene_null_p_treat=p2(o['zT'], gn['zT']), gene_null_p_control=p2(o['zC'], gn['zC']), gene_null_p_interaction=p2(o['D'], gn['D']), gene_null_mean_D=float(gn['D'].mean()), gene_null_sd_D=float(gn['D'].std()),
                       gene_null_mean_z_treat=float(gn['zT'].mean()), gene_null_mean_z_control=float(gn['zC'].mean()), n_null_genes=len(pick))
        hi = x >= np.median(x)
        for an, am in (('treat', tr), ('control', ~tr)):
            for h in np.unique(c.hr.values):
                for lab, mk in (('high', hi), ('low', ~hi)):
                    m = am & (c.hr.values == h) & mk; rec[f'pcr_{an}_HR{h}_{lab}'] = f'{int(y[m].sum())}/{int(m.sum())}'
        rows.append(rec)
    x = readouts['ESM1_resid_panEC (primary)'][0][:, 0]; cd8 = R(col(CD8).mean(1)[:, None])[:, 0]; r = float(np.corrcoef(x, cd8)[0, 1])
    bg = b; nr = np.array([np.corrcoef(xx, cd8)[0, 1] for xx in perm_cols(x, bg, 2000).T]); gr = (zs(R(Z[:, pick])) * zs(cd8)[:, None]).mean(0)
    trow = dict(comparison=name, n=len(c), r=r, r_treat=float(np.corrcoef(x[tr], cd8[tr])[0, 1]), r_control=float(np.corrcoef(x[~tr], cd8[~tr])[0, 1]), perm_p=p2(r, nr), gene_null_p=p2(r, gr), gene_null_mean_r=float(gr.mean()), gene_null_sd_r=float(gr.std()))
    par = dict(comparison=name, note=note, n=len(c), genes=int(len(e)), strata=strat_cols, batches={k: int(v) for k, v in c.batch.value_counts().items()}, match_rule=rule, n_candidate_null_genes=int(len(cand)), ESM1_corr_with_panEC=float(rc[j0]),
               ESM1_corr_decile=int(dec[j0]), ESM1_expr_tertile=int(ter[j0]), missing_genes=[x for x in PANEC + TIP + CD8 + IMM if x not in gi])
    return rows, trow, par

allp = pd.Series(True, index=C.index); cb = C.batch == 'ComBat Adjust'; lf = C.batch == 'Linear Adjustment Factor'
specs = [('A_AMG386_vs_control_sameBatch (primary)', AMG, cb, ['hr']), ('B_pembro_vs_control_sameBatch (primary)', PEM, lf, ['hr']),
         ('B_pembro_vs_allControls_batchStratified', PEM, allp, ['hr', 'batch']), ('A_platformStratified', AMG, cb, ['hr', 'platform']),
         ('A_HRneg_only', AMG, cb & (C.hr == '0'), ['hr']), ('A_HRpos_only', AMG, cb & (C.hr == '1'), ['hr']), ('B_HRneg_only', PEM, lf & (C.hr == '0'), ['hr']), ('B_HRpos_only', PEM, lf & (C.hr == '1'), ['hr'])]
R_, T_, P_ = [], [], []
for nm, ta, sel, sc in specs:
    r_, t_, p_ = run(nm, ta, sel, sc); R_ += r_; T_.append(t_); P_.append(p_)
pd.DataFrame(R_).to_csv(f'{OUT}/pcr_results.tsv', sep='\t', index=False); pd.DataFrame(T_).to_csv(f'{OUT}/tcell_results.tsv', sep='\t', index=False)
json.dump(dict(n_clinical_in_three_arms=int(len(C) + n_unmatched), n_unmatched_to_matrix=int(n_unmatched), NPERM=NPERM, NRAND=NRAND, PANEC=PANEC, TIP=TIP, CD8=CD8, IMM=IMM, comparisons=P_), open(f'{OUT}/params.json', 'w'), indent=1)
print('ISPY2_DONE', len(C))
