#!/usr/bin/env python
"""Is the endothelial MHC-II decrease in angiogenic niches explained by T-cell abundance / IFN signalling?
Partial correlation of endothelial MHC-II score with niche exposure after removing covariates
(source means always removed).  Inference = within-source permutation of the residualised exposure
+ expression-matched random gene-set null.  No SE / Wald z."""
import sys
import numpy as np, pandas as pd

pb, r4dir, v2dir, out = sys.argv[1:5]
NPERM, NNULL, NBIN = 5000, 2000, 20
rng = np.random.default_rng(20261209)
MHC2 = ['HLA-DRA', 'HLA-DRB1', 'HLA-DPA1', 'HLA-DPB1', 'HLA-DQA1', 'CD74']
IFN = ['STAT1', 'IRF1', 'GBP1', 'GBP2', 'GBP4', 'GBP5', 'PSMB9', 'TAP1', 'IFI16', 'PARP14']   # IFN-gamma response, no MHC-II genes

S = np.load(f'{pb}/endo_sum_logX.npy'); genes = pd.Index(open(f'{pb}/genes.txt').read().split())
G = pd.read_csv(f'{pb}/groups.tsv', sep='\t', dtype={'unit': str})
F = pd.read_csv(f'{r4dir}/frequency_author_zero.tsv', sep='\t', index_col=0); major = F.pop('majorCluster')
F.columns = [c.replace('unit:', '') for c in F.columns]; X = F.T.astype(float); X.index = X.index.astype(str)
A = pd.read_csv(f'{r4dir}/unit_audit.tsv', sep='\t', dtype={'unit_id': str}).set_index('unit_id').loc[X.index]
T = pd.read_csv(f'{v2dir}/unit_metadata.tsv', sep='\t', index_col=0); T.index = T.index.astype(str)
mm = (X - X.min()) / (X.max() - X.min())
cls = ['B', 'CD4T', 'CD8T', 'Endothelial', 'ILC', 'Myeloid', 'Plasma', 'Stromal']
R = A[[f'R4_{c}' for c in cls]].copy(); R.columns = cls; tme = R.sum(1)
asr = lambda p: np.arcsin(np.sqrt(p.clip(0, 1)))
COV = pd.DataFrame({'T_in_TME': asr(R[['CD4T', 'CD8T']].sum(1) / tme), 'CD8T_in_TME': asr(R['CD8T'] / tme),
                    'lymph_in_TME': asr(R[['B', 'CD4T', 'CD8T', 'ILC', 'Plasma']].sum(1) / tme),
                    'T_vs_endo': asr(R[['CD4T', 'CD8T']].sum(1) / R[['CD4T', 'CD8T', 'Endothelial']].sum(1))})
ok3 = (A[['R4_Stromal', 'R4_Endothelial', 'R4_Myeloid']] >= 20).all(1)
EXPO = {'ESM1_share': mm['Endo_tip_ESM1'].where(A['R4_Endothelial'] >= 20),
        'VASC_triad': mm[['Str_Pericyte_RGS5', 'Endo_tip_ESM1', 'Mye_Mac_FOLR2']].mean(1).where(ok3)}
blood = ['Endo_arterial_GJA5', 'Endo_capillary_CA4', 'Endo_capven_COL15A1', 'Endo_venous_ACKR1', 'Endo_tip_ESM1']
STRATA = {'EC_blood_all': (blood, 20), 'EC_nontip': (blood[:4], 20), **{b: ([b], 10) for b in blood}}
MODELS = {'source_only': [], '+T_in_TME': ['T_in_TME'], '+T_CD8_lymph_TvsEndo': ['T_in_TME', 'CD8T_in_TME', 'lymph_in_TME', 'T_vs_endo'],
          '+EC_IFN': ['EC_IFN'], '+T_all+EC_IFN': ['T_in_TME', 'CD8T_in_TME', 'lymph_in_TME', 'T_vs_endo', 'EC_IFN']}

def resid(v, D):
    """residual of v (n,) or (n,k) on design D (n,p)."""
    b, *_ = np.linalg.lstsq(D, v, rcond=None)
    return v - D @ b

def pear_rows(M, y):
    a = M - M.mean(1, keepdims=True); b = y - y.mean()
    return (a @ b) / np.sqrt((a * a).sum(1) * (b * b).sum())

rows = []
for sname, (nodes, mincells) in STRATA.items():
    g = G[G.node.isin(nodes)]; idx = g.groupby('unit').indices; gi = g.index.values
    units = [u for u in idx if g.n_cells.values[idx[u]].sum() >= mincells and u in T.index and u in X.index]
    E = np.vstack([S[gi[idx[u]]].sum(0) / g.n_cells.values[idx[u]].sum() for u in units])
    src = A.source.reindex(units).values
    Em = E.copy()
    for s in np.unique(src):
        m = src == s; Em[np.ix_(m, E[m].sum(0) == 0)] = np.nan
    mu = np.nanmean(Em, 0); sd = np.nanstd(Em, 0); det = (E > 0).mean(0)
    pool = np.flatnonzero((sd > 0) & (det >= 0.2))
    Z = (Em - mu) / np.where(sd > 0, sd, np.nan)
    bins = pd.qcut(pd.Series(mu[pool]).rank(method='first'), NBIN, labels=False).values
    bin_of = dict(zip(pool, bins)); by_bin = {b: pool[bins == b] for b in range(NBIN)}
    gset = lambda gl: [genes.get_loc(x) for x in gl if x in genes and genes.get_loc(x) in bin_of]
    fill = lambda y: np.where(np.isfinite(y), y, np.nanmean(y))
    y_all = fill(np.nanmean(Z[:, gset(MHC2)], 1)); ifn_all = fill(np.nanmean(Z[:, gset(IFN)], 1))
    cov = COV.reindex(units).copy(); cov['EC_IFN'] = ifn_all
    for ename, ex in EXPO.items():
        e = ex.reindex(units).values; k = np.isfinite(e) & np.isfinite(cov.values).all(1)
        ee, ss, y, c, Zk = e[k], src[k], y_all[k], cov[k], Z[k]
        n = int(k.sum()); ar = np.arange(n); us = np.unique(ss)
        Dsrc = (ss[:, None] == us[None]).astype(float)
        P = np.tile(ar, (NPERM, 1))
        for u in us:
            gidx = ar[ss == u]
            if len(gidx) > 1: P[:, gidx] = gidx[np.argsort(rng.random((NPERM, len(gidx))), axis=1)]
        # random matched sets once per exposure
        gm = gset(MHC2)
        null_sets = [[rng.choice(by_bin[bin_of[x]]) for x in gm] for _ in range(NNULL)]
        Yn = np.column_stack([fill(np.nanmean(Zk[:, rg], 1)) for rg in null_sets])
        for mname, cv in MODELS.items():
            D = np.column_stack([Dsrc] + [c[v].values for v in cv])
            er, yr = resid(ee, D), resid(y, D)
            r = float(np.corrcoef(er, yr)[0, 1])
            null = pear_rows(er[P], yr)
            pperm = (1 + (np.abs(null) >= abs(r)).sum()) / (NPERM + 1)
            rn = pear_rows(resid(Yn, D).T, er)
            loso = []
            for u in us:
                m = ss != u; Dm = D[m][:, D[m].any(0)]
                loso.append(np.corrcoef(resid(ee[m], Dm), resid(y[m], Dm))[0, 1])
            rows.append(dict(stratum=sname, exposure=ename, model=mname, outcome='MHC_II', n_units=n, n_sources=len(us),
                             partial_r=r, perm_p=pperm, loso_min=min(loso), loso_max=max(loso),
                             gene_null_mean_r=float(rn.mean()), gene_null_p_two_sided=(1 + (np.abs(rn - rn.mean()) >= abs(r - rn.mean())).sum()) / (NNULL + 1),
                             gene_null_p_lower=(1 + (rn <= r).sum()) / (NNULL + 1)))
        # context: IFN score vs exposure, MHC-II vs T abundance and vs EC IFN (source-centred, permutation only)
        for lab, a, b in (('EC_IFN~exposure', ee, c['EC_IFN'].values), ('MHC_II~T_in_TME', c['T_in_TME'].values, y),
                          ('MHC_II~EC_IFN', c['EC_IFN'].values, y), ('exposure~T_in_TME', c['T_in_TME'].values, ee)):
            ar_, br_ = resid(a, Dsrc), resid(b, Dsrc); r = float(np.corrcoef(ar_, br_)[0, 1]); null = pear_rows(ar_[P], br_)
            rows.append(dict(stratum=sname, exposure=ename, model='source_only', outcome=lab, n_units=n, n_sources=len(us),
                             partial_r=r, perm_p=(1 + (np.abs(null) >= abs(r)).sum()) / (NPERM + 1)))
    print(sname, len(units), flush=True)
pd.DataFrame(rows).to_csv(f'{out}/endo_MHCII_partial.tsv', sep='\t', index=False)
print('done')
