#!/usr/bin/env python
"""Endothelial anergy test: do endothelial cells in units with a high vascular-niche score
express less leukocyte adhesion / recruitment machinery?  Pre-specified gene sets, tested in
all blood ECs and inside each endothelial node (removes subtype-composition effects).
Inference = within-source permutation p + expression-matched random gene-set null.  No SE / Wald z."""
import sys, json
import numpy as np, pandas as pd

pb, r4dir, v2dir, out = sys.argv[1:5]
NPERM, NNULL, NBIN = 5000, 2000, 20
rng = np.random.default_rng(20261208)

SETS = {
    'ADHESION': ['ICAM1', 'VCAM1', 'SELE', 'SELP'],
    'CHEMOKINE': ['CXCL9', 'CXCL10', 'CXCL11', 'CCL2', 'CX3CL1'],
    'MHC_II': ['HLA-DRA', 'HLA-DRB1', 'HLA-DPA1', 'HLA-DPB1', 'HLA-DQA1', 'CD74'],
    'MHC_I': ['HLA-A', 'HLA-B', 'HLA-C', 'B2M', 'TAP1'],
    'INHIBITORY': ['CD274', 'PDCD1LG2', 'IDO1', 'FASLG', 'LGALS1', 'LGALS9'],
    'ANGIO_poscontrol': ['KDR', 'ANGPT2', 'PGF', 'APLN', 'DLL4', 'INSR', 'COL4A1', 'COL4A2'],
}
SINGLE = ['ICAM1', 'VCAM1', 'SELE', 'SELP']
json.dump(SETS, open(f'{out}/gene_sets.json', 'w'), indent=1)

S = np.load(f'{pb}/endo_sum_logX.npy'); genes = pd.Index(open(f'{pb}/genes.txt').read().split())
G = pd.read_csv(f'{pb}/groups.tsv', sep='\t', dtype={'unit': str})
missing = {k: [g for g in v if g not in genes] for k, v in SETS.items()}
print('missing genes', missing, flush=True)

# exposure
F = pd.read_csv(f'{r4dir}/frequency_author_zero.tsv', sep='\t', index_col=0); major = F.pop('majorCluster')
F.columns = [c.replace('unit:', '') for c in F.columns]; X = F.T.astype(float); X.index = X.index.astype(str)
A = pd.read_csv(f'{r4dir}/unit_audit.tsv', sep='\t', dtype={'unit_id': str}).set_index('unit_id').loc[X.index]
T = pd.read_csv(f'{v2dir}/unit_metadata.tsv', sep='\t', index_col=0); T.index = T.index.astype(str)
mm = (X - X.min()) / (X.max() - X.min())
triad = ['Str_Pericyte_RGS5', 'Endo_tip_ESM1', 'Mye_Mac_FOLR2']
ok3 = (A[['R4_Stromal', 'R4_Endothelial', 'R4_Myeloid']] >= 20).all(1)
EXPO = {'VASC_triad': mm[triad].mean(1).where(ok3),
        'peri_FOLR2_only': mm[['Str_Pericyte_RGS5', 'Mye_Mac_FOLR2']].mean(1).where(ok3),
        'ESM1_share': mm['Endo_tip_ESM1'].where(A['R4_Endothelial'] >= 20)}

blood = ['Endo_arterial_GJA5', 'Endo_capillary_CA4', 'Endo_capven_COL15A1', 'Endo_venous_ACKR1', 'Endo_tip_ESM1']
STRATA = {'EC_blood_all': (blood, 20), 'EC_nontip': ([b for b in blood if b != 'Endo_tip_ESM1'], 20),
          **{b: ([b], 10) for b in blood}}

def pear_rows(Smat, y):
    """Pearson of every row of Smat with y."""
    a = Smat - Smat.mean(1, keepdims=True); b = y - y.mean()
    return (a @ b) / np.sqrt((a * a).sum(1) * (b * b).sum())

def bh(p):
    p = np.asarray(p); o = np.argsort(p); q = np.empty(len(p))
    q[o] = np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    return q.clip(0, 1)

rows = []; paired = None
for design in ('tumor_units', 'all_R4_units'):
    for sname, (nodes, mincells) in STRATA.items():
        g = G[G.node.isin(nodes)]
        idx = g.groupby('unit').indices
        units = [u for u in idx if g.n_cells.values[idx[u]].sum() >= mincells and u in X.index and (design == 'all_R4_units' or u in T.index)]
        if len(units) < 60: continue
        gi = g.index.values
        E = np.vstack([S[gi[idx[u]]].sum(0) / g.n_cells.values[idx[u]].sum() for u in units])   # units x genes mean logX
        src = A.source.reindex(units).values; can = A.cancer.reindex(units).values
        # genes unmeasured in a source -> NaN there
        Em = E.copy()
        for s in np.unique(src):
            m = src == s; z = E[m].sum(0) == 0
            Em[np.ix_(m, z)] = np.nan
        mu = np.nanmean(Em, 0); sd = np.nanstd(Em, 0)
        det = (E > 0).mean(0)
        pool = np.flatnonzero((sd > 0) & (det >= 0.2))
        Z = (Em - mu) / np.where(sd > 0, sd, np.nan)
        bins = pd.qcut(pd.Series(mu[pool]).rank(method='first'), NBIN, labels=False).values
        bin_of = dict(zip(pool, bins)); by_bin = {b: pool[bins == b] for b in range(NBIN)}
        for ename, ex in EXPO.items():
            e = ex.reindex(units).values; k = np.isfinite(e)
            if k.sum() < 60: continue
            ee, ss, cc, Zk = e[k], src[k], can[k], Z[k]
            n = k.sum(); ar = np.arange(n); grp = [ar[ss == u] for u in np.unique(ss)]
            P = np.tile(ar, (NPERM, 1))
            for gidx in grp:
                if len(gidx) > 1:
                    P[:, gidx] = gidx[np.argsort(rng.random((NPERM, len(gidx))), axis=1)]
            eP = ee[P]
            tests = {**SETS, **{f'gene:{x}': [x] for x in SINGLE}}
            for tname, gl in tests.items():
                gidx = [genes.get_loc(x) for x in gl if x in genes and genes.get_loc(x) in bin_of]
                if not gidx: continue
                y = np.nanmean(Zk[:, gidx], 1); v = np.isfinite(y)
                if v.sum() < 60: continue
                yv = np.where(v, y, np.nanmean(y))
                r = float(pear_rows(yv[None], ee)[0])
                null = pear_rows(eP, yv)
                pperm = (1 + (np.abs(null) >= abs(r)).sum()) / (NPERM + 1)
                d = pd.DataFrame({'e': ee, 'y': yv, 's': ss}); dc = d[['e', 'y']] - d.groupby('s')[['e', 'y']].transform('mean')
                rc = float(np.corrcoef(dc.e, dc.y)[0, 1])
                loso = [np.corrcoef(ee[ss != u], yv[ss != u])[0, 1] for u in np.unique(ss)]
                loco = [np.corrcoef(ee[cc != u], yv[cc != u])[0, 1] for u in np.unique(cc)]
                ws = [np.corrcoef(ee[ss == u], yv[ss == u])[0, 1] for u in np.unique(ss) if (ss == u).sum() >= 10]
                ws = [w for w in ws if np.isfinite(w)]
                # expression-matched random gene sets
                rn = np.empty(NNULL)
                for j in range(NNULL):
                    rg = [rng.choice(by_bin[bin_of[x]]) for x in gidx]
                    yn = np.nanmean(Zk[:, rg], 1); yn = np.where(np.isfinite(yn), yn, np.nanmean(yn))
                    rn[j] = pear_rows(yn[None], ee)[0]
                rows.append(dict(design=design, stratum=sname, exposure=ename, test=tname, n_genes=len(gidx), n_units=int(n),
                                 n_sources=len(grp), r=r, perm_p=pperm, r_source_centred=rc,
                                 loso_min=min(loso), loso_max=max(loso), loco_min=min(loco), loco_max=max(loco),
                                 n_sources_ge10=len(ws), same_sign_share=float(np.mean(np.sign(ws) == np.sign(r))) if ws else np.nan,
                                 gene_null_mean_r=float(rn.mean()), gene_null_sd=float(rn.std()),
                                 gene_null_p_two_sided=(1 + (np.abs(rn - rn.mean()) >= abs(r - rn.mean())).sum()) / (NNULL + 1),
                                 gene_null_p_lower=(1 + (rn <= r).sum()) / (NNULL + 1)))
        print(design, sname, len(units), flush=True)

    # within-unit paired contrast tip vs venous for the adhesion genes (descriptive)
    if design == 'tumor_units':
        pr = []
        for u, ii in G.groupby('unit').indices.items():
            gg = G.iloc[ii].set_index('node')
            if u in T.index and all(x in gg.index and gg.n_cells[x] >= 10 for x in ('Endo_tip_ESM1', 'Endo_venous_ACKR1')):
                rec = {'unit': u, 'source': gg.source.iloc[0], 'cancer': gg.cancer.iloc[0]}
                for x in SETS['ADHESION'] + SETS['CHEMOKINE'] + SETS['MHC_II'][:2]:
                    j = genes.get_loc(x)
                    for nd in ('Endo_tip_ESM1', 'Endo_venous_ACKR1', 'Endo_capillary_CA4'):
                        if nd in gg.index and gg.n_cells[nd] >= 10:
                            rec[f'{x}|{nd}'] = S[G.index[ii][list(gg.index).index(nd)], j] / gg.n_cells[nd]
                pr.append(rec)
        paired = pd.DataFrame(pr); paired.to_csv(f'{out}/paired_tip_vs_venous_by_unit.tsv', sep='\t', index=False)

D = pd.DataFrame(rows)
D['perm_bh'] = D.groupby(['design', 'exposure'])['perm_p'].transform(bh)
D.to_csv(f'{out}/endo_geneset_vs_niche.tsv', sep='\t', index=False)
print('done')
