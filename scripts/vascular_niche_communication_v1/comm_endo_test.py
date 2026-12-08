#!/usr/bin/env python
"""Step 1 of the communication test plan v1 (frozen 2026-12-08): endothelial side of
A (recruitment) vs B (inhibition) vs C (angiogenic receptors) in unit x R4 endothelial node pseudobulk.
T1 = paired within-unit contrast between endothelial subtypes; T2 = within-subtype correlation with ESM1 share.
Inference = label permutation + expression-matched random gene sets.  No SE / Wald z.
usage: comm_endo_test.py <pseudobulk_dir> <r4_covarnet_dir> <tumor_units_dir> <out_dir>"""
import sys, json, os
import numpy as np, pandas as pd

pb, r4dir, v2dir, out = sys.argv[1:5]; os.makedirs(out, exist_ok=True)
NPERM, NNULL, NBIN, MINC = 5000, 2000, 20, 10
rng = np.random.default_rng(20261210)
A_CH = ['CXCL9', 'CXCL10', 'CXCL11', 'CCL19', 'CCL21', 'CXCL12', 'CX3CL1']; A_AD = ['ICAM1', 'VCAM1', 'SELE', 'SELP']
B_CP = ['CD274', 'PDCD1LG2', 'LGALS9', 'NECTIN2', 'PVR', 'FASLG']; B_ME = ['IDO1', 'NT5E', 'ENTPD1']
SETS = {'A_all': A_CH + A_AD, 'A_chemokine': A_CH, 'A_adhesion': A_AD, 'B_all': B_CP + B_ME, 'B_checkpoint': B_CP, 'B_metabolic': B_ME,
        'C_EC_receptor': ['KDR', 'FLT1', 'TEK', 'APLNR', 'NOTCH1', 'NOTCH4'], 'C_EC_ligand_poscontrol': ['ANGPT2', 'APLN', 'DLL4', 'PDGFB']}
json.dump(SETS, open(f'{out}/gene_sets.json', 'w'), indent=1)
TESTS = {**SETS, **{f'gene:{g}': [g] for g in dict.fromkeys(sum(SETS.values(), []))}}

S = np.load(f'{pb}/endo_sum_logX.npy'); genes = pd.Index(open(f'{pb}/genes.txt').read().split())
G = pd.read_csv(f'{pb}/groups.tsv', sep='\t', dtype={'unit': str})
T = pd.read_csv(f'{v2dir}/unit_metadata.tsv', sep='\t', index_col=0); T.index = T.index.astype(str)
F = pd.read_csv(f'{r4dir}/frequency_author_zero.tsv', sep='\t', index_col=0); F.pop('majorCluster')
F.columns = [c.replace('unit:', '') for c in F.columns]; X = F.T.astype(float); X.index = X.index.astype(str)
Au = pd.read_csv(f'{r4dir}/unit_audit.tsv', sep='\t', dtype={'unit_id': str}).set_index('unit_id').loc[X.index]
esm1 = ((X - X.min()) / (X.max() - X.min()))['Endo_tip_ESM1'].where(Au['R4_Endothelial'] >= 20)

TIP, VEN, CAP = 'Endo_tip_ESM1', 'Endo_venous_ACKR1', 'Endo_capillary_CA4'
blood = ['Endo_arterial_GJA5', CAP, 'Endo_capven_COL15A1', VEN, TIP]
g = G[G.node.isin(blood) & (G.n_cells >= MINC) & G.unit.isin(T.index)].copy()
E = S[g.index.values] / g.n_cells.values[:, None]; src = g.source.values
Em = E.copy()
for s in np.unique(src):
    m = src == s; Em[np.ix_(m, E[m].sum(0) == 0)] = np.nan
mu, sd = np.nanmean(Em, 0), np.nanstd(Em, 0); det = (E > 0).mean(0)
pool = np.flatnonzero((sd > 0) & (det >= 0.2))
Z = (Em - mu) / np.where(sd > 0, sd, np.nan)
bins = pd.qcut(pd.Series(mu[pool]).rank(method='first'), NBIN, labels=False).values
bin_of = dict(zip(pool, bins)); by_bin = {b: pool[bins == b] for b in range(NBIN)}
gidx_of = lambda gl: [genes.get_loc(x) for x in gl if x in genes and genes.get_loc(x) in bin_of]
print('groups', len(g), 'units', g.unit.nunique(), 'pool genes', len(pool), flush=True)
print('not testable:', {k: [x for x in v if x not in genes or genes.get_loc(x) not in bin_of] for k, v in SETS.items()}, flush=True)
g['pos'] = np.arange(len(g)); W = g.pivot(index='unit', columns='node', values='pos')
usrc = g.drop_duplicates('unit').set_index('unit').source

def node_mat(units, nodes):
    """units x genes mean z over the given nodes (those present)."""
    acc = np.zeros((len(units), Z.shape[1])); cnt = np.zeros_like(acc)
    for nd in nodes:
        p = W.loc[units, nd].values; ok = np.isfinite(p)
        z = Z[p[ok].astype(int)]; v = np.isfinite(z)
        acc[ok] += np.where(v, z, 0); cnt[ok] += v
    return acc / np.where(cnt > 0, cnt, np.nan)

rows = []
CONTR = {'tip_minus_venous': ([TIP], [VEN]), 'tip_minus_capillary': ([TIP], [CAP]), 'tip_minus_other4': ([TIP], [b for b in blood if b != TIP]),
         'venous_minus_capillary': ([VEN], [CAP])}
for cname, (na, nb) in CONTR.items():
    need = na + (nb if len(nb) == 1 else [])
    units = W.index[W[need].notna().all(axis=1) & W[nb].notna().any(axis=1)]
    D = node_mat(units, na) - node_mat(units, nb)               # units x genes paired difference
    ss = usrc.reindex(units).values
    flips = rng.choice([-1.0, 1.0], size=(NPERM, len(units)))
    for tname, gl in TESTS.items():
        gi = gidx_of(gl)
        if not gi: continue
        d = np.nanmean(D[:, gi], 1); v = np.isfinite(d)
        if v.sum() < 30: continue
        dv = d[v]; obs = dv.mean()
        null = (flips[:, v] * dv).mean(1)
        rn = np.empty(NNULL)
        for j in range(NNULL):
            rg = [rng.choice(by_bin[bin_of[x]]) for x in gi]
            rn[j] = np.nanmean(np.nanmean(D[:, rg], 1)[v])
        sv = ss[v]; us = np.unique(sv)
        loso = [dv[sv != u].mean() for u in us]
        sm = pd.Series(dv).groupby(sv).mean(); big = pd.Series(dv).groupby(sv).size() >= 5
        rows.append(dict(test_type='T1_paired', contrast=cname, set=tname, n_genes=len(gi), n_units=int(v.sum()), n_sources=len(us),
                         mean_diff_z=float(obs), share_units_negative=float((dv < 0).mean()), source_balanced_mean=float(sm.mean()),
                         sources_ge5_negative=int((sm[big] < 0).sum()), sources_ge5=int(big.sum()),
                         perm_p=(1 + (np.abs(null) >= abs(obs)).sum()) / (NPERM + 1), loso_min=min(loso), loso_max=max(loso),
                         gene_null_mean=float(rn.mean()), gene_null_sd=float(rn.std()),
                         gene_null_p_two_sided=(1 + (np.abs(rn - rn.mean()) >= abs(obs - rn.mean())).sum()) / (NNULL + 1)))
    print(cname, len(units), flush=True)

def pear_rows(M, y):
    a = M - M.mean(1, keepdims=True); b = y - y.mean()
    return (a @ b) / np.sqrt((a * a).sum(1) * (b * b).sum())

for nd in blood:
    units = W.index[W[nd].notna() & esm1.reindex(W.index).notna().values]
    Zk = Z[W.loc[units, nd].values.astype(int)]; ee = esm1.reindex(units).values; ss = usrc.reindex(units).values
    n = len(units); ar = np.arange(n); P = np.tile(ar, (NPERM, 1))
    for u in np.unique(ss):
        ii = ar[ss == u]
        if len(ii) > 1: P[:, ii] = ii[np.argsort(rng.random((NPERM, len(ii))), axis=1)]
    eP = ee[P]; fill = lambda y: np.where(np.isfinite(y), y, np.nanmean(y))
    for tname, gl in SETS.items():
        gi = gidx_of(gl)
        if not gi: continue
        y = fill(np.nanmean(Zk[:, gi], 1)); r = float(np.corrcoef(ee, y)[0, 1]); null = pear_rows(eP, y)
        rn = np.array([np.corrcoef(ee, fill(np.nanmean(Zk[:, [rng.choice(by_bin[bin_of[x]]) for x in gi]], 1)))[0, 1] for _ in range(NNULL)])
        loso = [np.corrcoef(ee[ss != u], y[ss != u])[0, 1] for u in np.unique(ss)]
        rows.append(dict(test_type='T2_within_subtype', contrast=nd, set=tname, n_genes=len(gi), n_units=n, n_sources=len(np.unique(ss)), r_ESM1_share=r,
                         perm_p=(1 + (np.abs(null) >= abs(r)).sum()) / (NPERM + 1), loso_min=min(loso), loso_max=max(loso), gene_null_mean=float(rn.mean()),
                         gene_null_sd=float(rn.std()), gene_null_p_two_sided=(1 + (np.abs(rn - rn.mean()) >= abs(r - rn.mean())).sum()) / (NNULL + 1)))
    print('T2', nd, n, flush=True)
pd.DataFrame(rows).to_csv(f'{out}/comm_step1_endothelial.tsv', sep='\t', index=False)
print('COMM_STEP1_DONE')
