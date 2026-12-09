#!/usr/bin/env python
"""Pre-registered test (methods/t4-ifn-mhc2-tex-adjustment-prereg-20261209.md):
malignant MP17 Interferon/MHC-II (I) vs CD8 Tex / CD4 Tfh-like beyond T-cell abundance and malignant IFN-gamma tone.
Partial r after removing source means and covariates; within-source permutation of the residualised exposure;
expression-matched random gene-set null for programme-score exposures. No model SE is used.
args: pseudobulk_dir first_version_tumor_units_dir r4_unit_audit.tsv MP_long.tsv out_dir"""
import sys, os, json
import numpy as np, pandas as pd
PB, TU, AUD, MPF, OUT = sys.argv[1:6]; os.makedirs(OUT, exist_ok=True)
NPERM, NGENE, NBIN, MINPAR = 10000, 2000, 20, 20
rng = np.random.default_rng(20261209)
asr = lambda p: np.arcsin(np.sqrt(np.clip(p, 0, 1)))

F = pd.read_csv(f'{TU}/frequency.tsv', sep='\t', index_col=0); major = F.pop('majorCluster'); F.columns = F.columns.str.replace('^unit:', '', regex=True)
meta = pd.read_csv(f'{TU}/unit_metadata.tsv', sep='\t', dtype=str, index_col=0)
units = list(F.columns); meta = meta.loc[units]; src = meta.source.to_numpy()
A = pd.read_csv(AUD, sep='\t', dtype={'unit_id': str}).set_index('unit_id').loc[units]
cls = sorted(set(major[major != 'Malignant'])); Rc = A[[f'R4_{c}' for c in cls]].copy(); Rc.columns = cls
tme = Rc.sum(1); lymph = [c for c in cls if c in ('B', 'CD4T', 'CD8T', 'ILC', 'Plasma')]
nmal = meta.malignant_cells.astype(float)

mp = pd.read_csv(MPF, sep='\t', dtype=str); MP = {k: d.gene.tolist() for k, d in mp.groupby('mp')}
mp17 = [v for k, v in MP.items() if k.startswith('MP17 ')][0]; mp18 = [v for k, v in MP.items() if k.startswith('MP18 ')][0]
MHC2 = [g for g in mp17 if g.startswith('HLA-D') or g == 'CD74']; ISG = [g for g in mp17 if g not in MHC2]
IFNG_SET = ['IRF1', 'GBP4', 'GBP5', 'IFI16', 'SOCS1', 'IDO1', 'CXCL9', 'CXCL11', 'APOL1', 'APOL6', 'IL15RA', 'BATF2']
if os.environ.get('IFNG_SET'): IFNG_SET = os.environ['IFNG_SET'].split(',')   # sensitivity runs only (not pre-registered)
assert not set(IFNG_SET) & (set(mp17) | set(mp18))

E = np.load(f'{PB}/malignant_mean_X_PRIVATE.npy'); genes = pd.Index(pd.read_csv(f'{PB}/genes.txt', header=None)[0].astype(str))
pu = pd.read_csv(f'{PB}/units.tsv', sep='\t', dtype={'unit_id': str}); E = pd.DataFrame(E, index=pu.unit_id, columns=genes).reindex(units)
assert not E.isna().any().any(), 'unit without malignant pseudobulk'
TI = pd.read_csv(f'{PB}/tcell_IFNG_by_unit.tsv', sep='\t', dtype={'unit_id': str}).set_index('unit_id').reindex(units)
def gscore(gs):
    g = [x for x in gs if x in genes]; return E[g].mean(1).to_numpy(), len(g), len(gs)
info = {'mp17_genes_present': gscore(mp17)[1:], 'mhc2_part': MHC2, 'isg_part_n': len(ISG), 'ifng_set_present': gscore(IFNG_SET)[1:]}

expo = {'E1_MP17_state_fraction': F.loc['Mal_MP17_InterferonMHCIII'].to_numpy(float),
        'E2_MP17_score': gscore(mp17)[0], 'E2a_MP17_MHCII_part': gscore(MHC2)[0], 'E2b_MP17_ISG_part': gscore(ISG)[0]}
gene_sets = {'E2_MP17_score': mp17, 'E2a_MP17_MHCII_part': MHC2, 'E2b_MP17_ISG_part': ISG}
outc = {'Tex_share_of_CD8T': ('CD8T_Tex_LAG3', 'CD8T'), 'Tfh_share_of_CD4T': ('CD4T_Tfh-like_CXCL13', 'CD4T')}
C = pd.DataFrame({'T_in_TME': asr(Rc[['CD4T', 'CD8T']].sum(1) / tme), 'CD8T_in_TME': asr(Rc['CD8T'] / tme), 'lymph_in_TME': asr(Rc[lymph].sum(1) / tme),
                  'mal_IFNG_tone': gscore(IFNG_SET)[0], 'CD8T_IFNG': TI['CD8T_IFNG_mean'].to_numpy(), 'purity': (nmal / (nmal + tme)).to_numpy(),
                  'log_malignant_cells': np.log10(nmal.to_numpy())}, index=units)
MODELS = {'M0': [], 'M1_Tabundance': ['T_in_TME', 'CD8T_in_TME', 'lymph_in_TME'], 'M2_malIFN': ['mal_IFNG_tone'],
          'M3_Tabundance+malIFN': ['T_in_TME', 'CD8T_in_TME', 'lymph_in_TME', 'mal_IFNG_tone'],
          'M4_M3+CD8T_IFNG': ['T_in_TME', 'CD8T_in_TME', 'lymph_in_TME', 'mal_IFNG_tone', 'CD8T_IFNG'],
          'M5_M3+purity': ['T_in_TME', 'CD8T_in_TME', 'lymph_in_TME', 'mal_IFNG_tone', 'purity', 'log_malignant_cells']}

def design(mask, covs):
    s = src[mask]; D = pd.get_dummies(pd.Series(s)).to_numpy(float)
    if covs: D = np.column_stack([D, C.loc[np.array(units)[mask], covs].to_numpy(float)])
    return D
def resid(D, Y):
    b, *_ = np.linalg.lstsq(D, Y, rcond=None); return Y - D @ b
def perms(mask):
    s = src[mask]; idx = [np.flatnonzero(s == g) for g in np.unique(s)]; P = np.empty((NPERM, mask.sum()), np.int64)
    for b in range(NPERM):
        p = np.arange(mask.sum())
        for g in idx: p[g] = g[rng.permutation(len(g))]
        P[b] = p
    return P
def pr(x, y):
    x = x - x.mean(); y = y - y.mean(); return float(x @ y / np.sqrt((x @ x) * (y @ y)))

# matched random gene sets (bins on mean expression over all tumour units; MP17, MP18, IFN-gamma set excluded from sampling)
gm = E.mean(0); pool = gm[(gm > 0) & ~gm.index.isin(set(mp17) | set(mp18) | set(IFNG_SET))]
edges = np.quantile(pool, np.linspace(0, 1, NBIN + 1)); pbin = np.clip(np.searchsorted(edges, pool, side='right') - 1, 0, NBIN - 1)
bins = {b: pool.index[pbin == b].to_numpy() for b in range(NBIN)}
def null_scores(gs):
    g = [x for x in gs if x in genes]; gb = np.clip(np.searchsorted(edges, gm[g], side='right') - 1, 0, NBIN - 1)
    Z = np.empty((len(units), NGENE))
    for k in range(NGENE):
        pick = np.concatenate([rng.choice(bins[b], size=(gb == b).sum(), replace=False) for b in np.unique(gb)])
        Z[:, k] = E[pick].mean(1).to_numpy()
    return Z
NULL = {k: null_scores(v) for k, v in gene_sets.items()}

rows, PC = [], {}
for on, (node, par) in outc.items():
    y_all = asr(F.loc[node].to_numpy(float))
    mask = Rc[par].to_numpy() >= MINPAR
    P = PC.setdefault(on, perms(mask))
    for en, x_all in expo.items():
        r0 = None
        for mn, covs in MODELS.items():
            m = mask & C[covs].notna().all(1).to_numpy() if covs else mask
            if m.sum() != mask.sum(): Pm = perms(m)
            else: Pm = P
            D = design(m, covs); rx = resid(D, x_all[m]); ry = resid(D, y_all[m]); r = pr(rx, ry)
            rp = ((rx[Pm] - rx.mean()) @ (ry - ry.mean())) / np.sqrt(((rx - rx.mean()) ** 2).sum() * ((ry - ry.mean()) ** 2).sum())
            row = dict(outcome=on, exposure=en, model=mn, units=int(m.sum()), sources=int(len(np.unique(src[m]))), partial_r=r,
                       p_perm_two_sided=float((1 + (np.abs(rp) >= abs(r)).sum()) / (NPERM + 1)), p_perm_greater=float((1 + (rp >= r).sum()) / (NPERM + 1)))
            if r0 is None: r0 = r
            row['ratio_to_M0'] = r / r0 if r0 else np.nan
            if en in NULL:
                Zr = resid(D, NULL[en][m]); Zr = Zr - Zr.mean(0); yc = ry - ry.mean()
                rn = (Zr.T @ yc) / np.sqrt((Zr ** 2).sum(0) * (yc @ yc))
                row.update(p_gene_greater=float((1 + (rn >= r).sum()) / (NGENE + 1)), gene_null_median=float(np.median(rn)), gene_null_q95=float(np.quantile(rn, .95)))
            rows.append(row)
R = pd.DataFrame(rows); R.round(5).to_csv(os.path.join(OUT, 'adjusted_partial_r.tsv'), sep='\t', index=False)

# context: source-centred correlations among exposure, outcomes and covariates (permutation p)
ctx = []; mask = Rc['CD8T'].to_numpy() >= MINPAR; P = PC['Tex_share_of_CD8T']; D = design(mask, [])
V = {'E1_MP17_state_fraction': expo['E1_MP17_state_fraction'], 'E2a_MP17_MHCII_part': expo['E2a_MP17_MHCII_part'], 'E2b_MP17_ISG_part': expo['E2b_MP17_ISG_part'],
     'Tex_share_of_CD8T': asr(F.loc['CD8T_Tex_LAG3'].to_numpy(float)), **{c: C[c].to_numpy(float) for c in C.columns}}
names = list(V)
for i, a in enumerate(names):
    for b in names[i + 1:]:
        ok = mask & np.isfinite(V[a]) & np.isfinite(V[b])
        if ok.sum() != mask.sum(): continue
        ra, rb = resid(D, V[a][mask]), resid(D, V[b][mask]); r = pr(ra, rb)
        rp = ((ra[P] - ra.mean()) @ (rb - rb.mean())) / np.sqrt(((ra - ra.mean()) ** 2).sum() * ((rb - rb.mean()) ** 2).sum())
        ctx.append(dict(a=a, b=b, r_source_centred=r, p_perm_two_sided=float((1 + (np.abs(rp) >= abs(r)).sum()) / (NPERM + 1))))
pd.DataFrame(ctx).round(5).to_csv(os.path.join(OUT, 'context_correlations.tsv'), sep='\t', index=False)

PCACHE = {}
def pperm(m, rx, ry, r):
    k = m.tobytes()
    if k not in PCACHE: PCACHE[k] = perms(m)
    P = PCACHE[k]; rp = ((rx[P] - rx.mean()) @ (ry - ry.mean())) / np.sqrt(((rx - rx.mean()) ** 2).sum() * ((ry - ry.mean()) ** 2).sum())
    return float((1 + (np.abs(rp) >= abs(r)).sum()) / (NPERM + 1))
# specificity under M3 with E1 (not pre-registered as a test; within-source permutation p shown, no multiplicity correction): Tex among all TME nodes; MP17 among all malignant states
covs = MODELS['M3_Tabundance+malIFN']; spec = []
for node in major.index[major != 'Malignant']:
    par = major[node]; m = Rc[par].to_numpy() >= MINPAR; D = design(m, covs)
    rx, ry = resid(D, expo['E1_MP17_state_fraction'][m]), resid(D, asr(F.loc[node].to_numpy(float))[m]); r = pr(rx, ry)
    spec.append(dict(tme_node=node, units=int(m.sum()), partial_r=r, p_perm_two_sided=pperm(m, rx, ry, r)))
S1 = pd.DataFrame(spec).sort_values('partial_r', ascending=False); S1['rank'] = np.arange(1, len(S1) + 1); S1.round(5).to_csv(os.path.join(OUT, 'specificity_MP17_vs_all_TME_nodes.tsv'), sep='\t', index=False)
spec = []
for on, (node, par) in outc.items():
    m = Rc[par].to_numpy() >= MINPAR; D = design(m, covs); ry = resid(D, asr(F.loc[node].to_numpy(float))[m])
    for st in major.index[major == 'Malignant']:
        rx = resid(D, F.loc[st].to_numpy(float)[m]); r = pr(rx, ry)
        spec.append(dict(outcome=on, malignant_state=st, partial_r=r, p_perm_two_sided=pperm(m, rx, ry, r)))
S2 = pd.DataFrame(spec); S2['rank'] = S2.groupby('outcome').partial_r.rank(ascending=False).astype(int); S2.sort_values(['outcome', 'rank']).round(5).to_csv(os.path.join(OUT, 'specificity_all_malignant_states_vs_outcome.tsv'), sep='\t', index=False)

def get(o, e, m): return R[(R.outcome == o) & (R.exposure == e) & (R.model == m)].iloc[0]
dec = {}
for o in outc:
    a, b = get(o, 'E1_MP17_state_fraction', 'M3_Tabundance+malIFN'), get(o, 'E2_MP17_score', 'M3_Tabundance+malIFN')
    dec[o] = dict(survives_M3=bool(a.partial_r > 0 and a.p_perm_two_sided < .05 and b.partial_r > 0 and b.p_perm_two_sided < .05 and b.p_gene_greater < .05),
                  E1_r_M0=float(get(o, 'E1_MP17_state_fraction', 'M0').partial_r), E1_r_M3=float(a.partial_r), E1_p_M3=float(a.p_perm_two_sided),
                  E2_r_M0=float(get(o, 'E2_MP17_score', 'M0').partial_r), E2_r_M3=float(b.partial_r), E2_p_M3=float(b.p_perm_two_sided), E2_pgene_M3=float(b.p_gene_greater),
                  MHCII_part_M3=dict(r=float(get(o, 'E2a_MP17_MHCII_part', 'M3_Tabundance+malIFN').partial_r), p=float(get(o, 'E2a_MP17_MHCII_part', 'M3_Tabundance+malIFN').p_perm_two_sided), p_gene=float(get(o, 'E2a_MP17_MHCII_part', 'M3_Tabundance+malIFN').p_gene_greater)),
                  ISG_part_M3=dict(r=float(get(o, 'E2b_MP17_ISG_part', 'M3_Tabundance+malIFN').partial_r), p=float(get(o, 'E2b_MP17_ISG_part', 'M3_Tabundance+malIFN').p_perm_two_sided), p_gene=float(get(o, 'E2b_MP17_ISG_part', 'M3_Tabundance+malIFN').p_gene_greater)),
                  rank_of_outcome_node_among_44=int(S1.loc[S1.tme_node == outc[o][0], 'rank'].iloc[0]),
                  rank_of_MP17_among_25=int(S2[(S2.outcome == o) & (S2.malignant_state == 'Mal_MP17_InterferonMHCIII')]['rank'].iloc[0]))
info.update(decision=dec, permutations=NPERM, gene_sets=NGENE)
json.dump(info, open(os.path.join(OUT, 'summary.json'), 'w'), indent=1, default=str)
print(json.dumps(info, indent=1, default=str))
print(R.round(3).to_string(index=False)); print(S1.head(10).round(3).to_string(index=False)); print(S2.sort_values(['outcome', 'rank']).groupby('outcome').head(6).round(3).to_string(index=False))
