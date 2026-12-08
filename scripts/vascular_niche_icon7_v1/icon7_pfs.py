#!/usr/bin/env python
"""ICON7 (GSE140082): ESM1 readout vs PFS, plan v1 (frozen 2026-12-08).
Statistic: Cox score U and information V at beta=0 per arm; interaction D = (b_bev - b_std) / sqrt(1/V_bev + 1/V_std), b = U / V.
Inference: within-arm(-stratum) permutation (5000) and matched random genes (<=1000).  No SE / Wald z / CI is reported.
usage: icon7_pfs.py <data_dir> <out_dir> [--synth]"""
import sys, os, json
import numpy as np, pandas as pd
D_, OUT = sys.argv[1], sys.argv[2]; SYNTH = '--synth' in sys.argv; os.makedirs(OUT, exist_ok=True)
NPERM, NRAND = 5000, 1000; rng = np.random.default_rng(20261208)
PANEC = ['PECAM1', 'CDH5', 'VWF', 'CLDN5', 'ERG', 'TIE1', 'EMCN', 'ROBO4']; PANEC4 = ['PECAM1', 'CDH5', 'CLDN5', 'TIE1']; TIP = ['ESM1', 'ANGPT2', 'APLN', 'DLL4', 'PDGFB']
CD8 = ['CD8A', 'CD8B', 'CD3E', 'CD3D', 'CD2']; STROMA = ['COL1A1', 'COL5A1', 'FAP', 'POSTN', 'COL11A1', 'THBS2', 'INHBA']

C = pd.read_csv(f'{D_}/extracted/clinical_from_geo.tsv', sep='\t', index_col=0)
C['highrisk'] = ((C.figo_stage == 'IV') | ((C.figo_stage == 'III') & C.debulking_status.isin(['SUB-OPTIMAL', 'Inoperable']))).astype(int)

def cox_UV(X, t, e):
    o = np.argsort(-t, kind='stable'); X = X[o]; t = t[o]; e = e[o]; last = np.searchsorted(-t, -t, side='right') - 1
    n = (last + 1)[:, None]; m = np.cumsum(X, 0)[last] / n; v = np.cumsum(X * X, 0)[last] / n - m * m
    return (X[e] - m[e]).sum(0), v[e].sum(0)
def arm_UV(X, t, e, s):
    U = 0; V = 0
    for k in np.unique(s):
        m = s == k
        if e[m].sum() == 0: continue
        u, v = cox_UV(X[m], t[m], e[m]); U = U + u; V = V + v
    return U, V
def stats(X, t, e, tr, s):
    Ut, Vt = arm_UV(X[tr], t[tr], e[tr], s[tr]); Uc, Vc = arm_UV(X[~tr], t[~tr], e[~tr], s[~tr])
    return dict(zT=Ut / np.sqrt(Vt), zC=Uc / np.sqrt(Vc), bT=Ut / Vt, bC=Uc / Vc, D=(Ut / Vt - Uc / Vc) / np.sqrt(1 / Vt + 1 / Vc), zPool=(Ut + Uc) / np.sqrt(Vt + Vc))
def perm_cols(x, g, n=NPERM):
    P = np.empty((len(x), n))
    for k in np.unique(g):
        idx = np.flatnonzero(g == k)
        for j in range(n): P[idx, j] = x[rng.permutation(idx)]
    return P
p2 = lambda obs, null: float((1 + (np.abs(null - null.mean()) >= abs(obs - null.mean())).sum()) / (len(null) + 1))
zs = lambda v: (v - v.mean(0)) / v.std(0)
def km_median(tt, ee):
    o = np.argsort(tt); tt = tt[o]; ee = ee[o]; s = 1.0; n = len(tt)
    for i in range(n):
        if ee[i]:
            s *= 1 - 1 / (n - i)
            if s <= 0.5: return float(tt[i])
    return float('nan')

if SYNTH:
    NS, NP = 300, 300; tr = (C.treatment == 'bevacizumab').values; t0 = C.final_pfstm.values.astype(float); e0 = C.final_pfsid.values == 1; one = np.zeros(len(C), int); rows = []
    cens = {a: t0[(tr == a) & ~e0] for a in (True, False)}; lam = {}
    for a in (True, False):                               # baseline rate giving the observed event share
        target = e0[tr == a].mean(); lo, hi = 1e-5, 1e-1; cc = rng.choice(cens[a], 20000)
        for _ in range(40):
            mid = np.sqrt(lo * hi); frac = (rng.exponential(1 / mid, 20000) <= cc).mean(); lo, hi = (lo, mid) if frac > target else (mid, hi)
        lam[a] = mid
    for scen, bt, bc in (('null', 0, 0), ('common_0.3', 0.3, 0.3), ('interaction_-0.3', -0.3, 0)):
        hit = 0; ds = []; ef = []
        for _ in range(NS):
            x = rng.standard_normal(len(C)); rate = np.where(tr, lam[True], lam[False]) * np.exp(np.where(tr, bt, bc) * x); T = rng.exponential(1 / rate)
            cc = np.where(tr, rng.choice(cens[True], len(C)), rng.choice(cens[False], len(C))); e = T <= cc; t = np.minimum(T, cc)
            d = stats(x[:, None], t, e, tr, one)['D'][0]; nd = stats(perm_cols(x, tr, NP), t, e, tr, one)['D']; hit += p2(d, nd) < 0.05; ds.append(d); ef.append(e.mean())
        rows.append(dict(scenario=scen, n_bev=int(tr.sum()), n_std=int((~tr).sum()), n_sim=NS, share_perm_p_lt_005=hit / NS, mean_D=float(np.mean(ds)), mean_event_share=float(np.mean(ef)), real_event_share=float(e0.mean())))
    pd.DataFrame(rows).to_csv(f'{OUT}/synthetic_check.tsv', sep='\t', index=False); print(pd.DataFrame(rows).to_string()); sys.exit()

E = pd.read_csv(f'{D_}/extracted/expr_probe.tsv.gz', sep='\t', index_col=0); A = pd.read_csv(f'{D_}/extracted/probe_symbol.tsv', sep='\t', index_col=0)
sym = A.Symbol.reindex(E.index); mu = E.mean(axis=1); ok = sym.notna(); order = mu[ok].sort_values(ascending=False).index; top = sym[order].drop_duplicates(keep='first')
G = E.loc[top.index]; G.index = top.values; esm_alt = [i for i in sym.index[sym == 'ESM1'] if i not in top.index]

def run(name, sel, stratified, endpoint='pfs'):
    c = C[sel]; e_ = G[c.index]; e_ = e_[e_.std(axis=1) > 0]; Z = zs(e_.values.T); gi = {g: j for j, g in enumerate(e_.index)}; col = lambda gs: Z[:, [gi[g] for g in gs if g in gi]]
    tr = (c.treatment == 'bevacizumab').values; t = c[f'final_{endpoint}tm'].values.astype(float); ev = c[f'final_{endpoint}id'].values == 1
    s = c.highrisk.values if stratified else np.zeros(len(c), int); g = np.array([f'{a}|{b}' for a, b in zip(tr, s)])
    panec = col(PANEC).mean(1)[:, None]; panec4 = col(PANEC4).mean(1)[:, None]
    def resid(Y, Xc=panec):
        Am = np.column_stack([np.ones(len(Xc)), Xc]); B, *_ = np.linalg.lstsq(Am, Y, rcond=None); return zs(Y - Am @ B)
    rc = (zs(panec) * Z).mean(0); mexp = e_.mean(axis=1).values; j0 = gi['ESM1']
    dec = pd.qcut(pd.Series(rc).rank(method='first'), 10, labels=False).values; ter = pd.qcut(pd.Series(mexp).rank(method='first'), 3, labels=False).values
    excl = {gi[x] for x in PANEC + TIP if x in gi}; cand = np.array([j for j in range(len(rc)) if dec[j] == dec[j0] and ter[j] == ter[j0] and j not in excl]); rule = 'corr_decile_x_expr_tertile'
    if len(cand) < 200: cand = np.array([j for j in range(len(rc)) if dec[j] == dec[j0] and j not in excl]); rule = 'corr_decile_only'
    pick = rng.choice(cand, size=min(NRAND, len(cand)), replace=False)
    readouts = {'ESM1_resid_panEC (primary)': (resid(col(['ESM1'])), resid), 'tipset_resid_panEC': (resid(col(TIP).mean(1)[:, None]), None), 'ESM1_z_unadjusted': (zs(col(['ESM1'])), zs), 'panEC_score': (zs(panec), None),
                'ESM1_resid_panEC4_detected': (resid(col(['ESM1']), panec4), lambda Y: resid(Y, panec4)), 'poscontrol_stroma_score': (zs(col(STROMA).mean(1)[:, None]), None)}
    for pid in esm_alt: readouts[f'ESM1_altprobe_{pid}_resid_panEC'] = (resid(zs(E.loc[[pid], c.index].values.T)), None)
    rows = []
    for rn, (x, gfun) in readouts.items():
        x = x[:, 0]; o = {k: float(v[0]) for k, v in stats(x[:, None], t, ev, tr, s).items()}; nl = stats(perm_cols(x, g), t, ev, tr, s)
        rec = dict(analysis=name, endpoint=endpoint, readout=rn, n_bev=int(tr.sum()), n_std=int((~tr).sum()), events_bev=int(ev[tr].sum()), events_std=int(ev[~tr].sum()), z_bev=o['zT'], z_std=o['zC'], HR_per_SD_bev=float(np.exp(o['bT'])), HR_per_SD_std=float(np.exp(o['bC'])),
                   D_interaction=o['D'], z_pooled=o['zPool'], perm_p_bev=p2(o['zT'], nl['zT']), perm_p_std=p2(o['zC'], nl['zC']), perm_p_interaction=p2(o['D'], nl['D']), perm_p_pooled=p2(o['zPool'], nl['zPool']))
        if gfun is not None:
            gn = stats(gfun(Z[:, pick]), t, ev, tr, s)
            rec.update(gene_null_p_bev=p2(o['zT'], gn['zT']), gene_null_p_std=p2(o['zC'], gn['zC']), gene_null_p_interaction=p2(o['D'], gn['D']), gene_null_mean_D=float(gn['D'].mean()), gene_null_sd_D=float(gn['D'].std()),
                       gene_null_mean_z_bev=float(gn['zT'].mean()), gene_null_mean_z_std=float(gn['zC'].mean()), n_null_genes=len(pick))
        hi = x >= np.median(x)
        for an, am in (('bev', tr), ('std', ~tr)):
            for lab, mk in (('high', hi), ('low', ~hi)): rec[f'KM_median_days_{an}_{lab}'] = km_median(t[am & mk], ev[am & mk]); rec[f'n_{an}_{lab}'] = int((am & mk).sum())
        rows.append(rec)
    x = readouts['ESM1_resid_panEC (primary)'][0][:, 0]; cd8 = resid(col(CD8).mean(1)[:, None])[:, 0]; r = float(np.corrcoef(x, cd8)[0, 1])
    nr = np.array([np.corrcoef(rng.permutation(x), cd8)[0, 1] for _ in range(NPERM)]); gr = (resid(Z[:, pick]) * zs(cd8)[:, None]).mean(0)
    trow = dict(analysis=name, n=len(c), r=r, r_bev=float(np.corrcoef(x[tr], cd8[tr])[0, 1]), r_std=float(np.corrcoef(x[~tr], cd8[~tr])[0, 1]), perm_p=p2(r, nr), gene_null_p=p2(r, gr), gene_null_mean_r=float(gr.mean()), gene_null_sd_r=float(gr.std()))
    par = dict(analysis=name, endpoint=endpoint, n=len(c), genes=int(len(e_)), stratified_by_highrisk=bool(stratified), match_rule=rule, n_candidate_null_genes=int(len(cand)), ESM1_corr_with_panEC=float(rc[j0]), ESM1_probe=str(top.index[list(top.values).index('ESM1')]),
               ESM1_alt_probes=esm_alt, n_highrisk=int(c.highrisk.sum()), missing_genes=[x for x in PANEC + TIP + CD8 + STROMA if x not in gi])
    return rows, trow, par
allp = pd.Series(True, index=C.index)
specs = [('all380_unstratified (primary)', allp, False, 'pfs'), ('all380_riskStratified', allp, True, 'pfs'), ('manuscript359', C.manuscript_analysis359 == 1, False, 'pfs'), ('highrisk_only', C.highrisk == 1, False, 'pfs'),
         ('serous_only', C['histology.serous'] == 'serous', False, 'pfs'), ('all380_OS', allp, False, 'os')]
R_, T_, P_ = [], [], []
for nm, sel, st, ep in specs:
    r_, t_, p_ = run(nm, sel, st, ep); R_ += r_; T_.append(t_); P_.append(p_)
pd.DataFrame(R_).to_csv(f'{OUT}/pfs_results.tsv', sep='\t', index=False); pd.DataFrame(T_).to_csv(f'{OUT}/tcell_results.tsv', sep='\t', index=False)
json.dump(dict(n=len(C), genes_total=int(len(G)), NPERM=NPERM, NRAND=NRAND, PANEC=PANEC, PANEC4=PANEC4, TIP=TIP, CD8=CD8, STROMA=STROMA, analyses=P_), open(f'{OUT}/params.json', 'w'), indent=1)
print('ICON7_DONE', len(C))
