"""Phase 1 tests under PREREG_axes_v1.md. Only permutation p and gene-null p are produced; no model SE / Wald statistics.
Usage: python 02_test.py <phase1_inputs> <outdir> <discovery|holdout> [comma-separated test ids for holdout]
"""
import sys, os, json
import numpy as np, pandas as pd
from scipy.stats import norm, rankdata, spearmanr

IN, OUT, COHORT = sys.argv[1:4]
ONLY = set(sys.argv[4].split(',')) if len(sys.argv) > 4 and sys.argv[4] else None
os.makedirs(OUT, exist_ok=True)
NPERM, NGENE, MINSTR, SEED = 10000, 1000, 5, 20261207
rng = np.random.default_rng(SEED)
U = pd.read_csv(f'{IN}/units_PRIVATE.tsv', sep='\t')
Z = np.load(f'{IN}/pseudobulk_PRIVATE.npz')
genes = pd.read_csv(f'{IN}/genes.txt', header=None)[0].astype(str).values
gi = {}
for k, x in enumerate(genes): gi.setdefault(x, k)
sel = (U.cohort == COHORT).values
U = U[sel].reset_index(drop=True)
G = {k: Z[k][sel] for k in ['Treg', 'Tex', 'CD8', 'CD8nonTex', 'Mye']}
MREG_NULL = Z['mreg_null'][sel]
strat = U.stratum.values

PROG = {
 'A1': ['CISH', 'SOCS2', 'SOCS1', 'PIM1', 'BCL2', 'MYC', 'LTA', 'CCND2', 'NFIL3', 'BCL2L1'],
 'A2': ['SMAD7', 'SKIL', 'SKI', 'PMEPA1', 'LDLRAD4', 'TGIF1', 'KLF10', 'JUNB', 'ITGAE', 'SERPINE1', 'BHLHE40'],
 'A3': ['SOCS3', 'BCL3', 'STAT3', 'CEBPD', 'PRDM1', 'MAF', 'BATF', 'PIM2'],
 'A5': ['NR4A1', 'NR4A2', 'NR4A3', 'CREM', 'PDE4B', 'PDE4D', 'FOSB', 'RGS2', 'DUSP1'],
 'C1': ['STAT1', 'IRF1', 'GBP1', 'GBP2', 'GBP4', 'GBP5', 'PSMB9', 'TAP1', 'APOL6', 'PARP14'],
 'C2': ['NFKBIA', 'TNFAIP3', 'NFKB1', 'NFKB2', 'RELB', 'BIRC3', 'TRAF1', 'NFKBIE', 'ICAM1', 'TNIP1'],
}
AXGENES = {'IL2', 'IL2RA', 'IL2RB', 'IL2RG', 'TGFB1', 'TGFBR1', 'TGFBR2', 'IL10', 'IL10RA', 'IL10RB', 'EBI3', 'IL12A', 'IL12RB2',
           'IL6ST', 'ENTPD1', 'NT5E', 'ADORA2A', 'LGALS9', 'HAVCR2', 'CTLA4', 'CD80', 'CD86', 'CD28', 'CXCL9', 'CXCL10', 'CXCR3',
           'CCL17', 'CCL22', 'CCR4', 'CCL1', 'CCL18', 'CCR8', 'IFNG', 'IFNGR1', 'IFNGR2', 'TNF', 'TNFRSF1B', 'CXCL13', 'CXCR5',
           'LAMP3', 'CCR7'}
EXCL = AXGENES | {g for v in PROG.values() for g in v}

def expr(group, gs, how='mean'):
    M = G[group][:, [gi[g] for g in gs]]
    return M.min(1) if how == 'min' else M.mean(1)

def nscore(x, s):
    """within-stratum normal scores, centred; strata with < MINSTR finite units become NaN"""
    out = np.full(len(x), np.nan)
    for k in np.unique(s):
        m = (s == k) & np.isfinite(x)
        if m.sum() >= MINSTR:
            z = norm.ppf((rankdata(x[m]) - 0.5) / m.sum()); out[m] = z - z.mean()
    return out

def common(*xs):
    """restrict to units finite in all variables and strata that keep >= MINSTR units; return normal scores"""
    m = np.all([np.isfinite(x) for x in xs], axis=0)
    for k in np.unique(strat):
        if (m & (strat == k)).sum() < MINSTR: m &= strat != k
    return m, [nscore(np.where(m, x, np.nan), strat)[m] for x in xs]

def corr(a, b):
    return float(a @ b / np.sqrt((a @ a) * (b @ b))) if a.std() > 0 and b.std() > 0 else np.nan

def perm_within(x, s, n):
    P = np.tile(x, (n, 1))
    for k in np.unique(s):
        idx = np.where(s == k)[0]; P[:, idx] = rng.permuted(P[:, idx], axis=1)
    return P

def pcorr_vec(a, b, C):
    """partial corr of a,b given each row of C (all centred)"""
    na, nb = np.sqrt(a @ a), np.sqrt(b @ b); nc = np.sqrt((C * C).sum(1))
    rab = a @ b / (na * nb); rac = C @ a / (nc * na); rbc = C @ b / (nc * nb)
    return (rab - rac * rbc) / np.sqrt((1 - rac ** 2) * (1 - rbc ** 2))

def matched_sets(group, gs, n):
    """n random gene sets, each gene matched to the original by expression bin in that group"""
    mu = np.nanmean(G[group], 0); ok = np.isfinite(mu) & (mu > 0)
    ex = np.array([g in EXCL for g in genes])
    q = np.quantile(mu[ok], np.linspace(0, 1, 21)); b = np.clip(np.searchsorted(q, mu, side='right') - 1, 0, 19)
    cols = []
    for g in gs:
        pool = np.where(ok & ~ex & (b == b[gi[g]]))[0]
        cols.append(rng.choice(pool, n))
    return np.column_stack(cols)

def null_scores(group, gs, n=NGENE, how='mean'):
    S = matched_sets(group, gs, n); M = G[group]
    return np.stack([(M[:, s].min(1) if how == 'min' else M[:, s].mean(1)) for s in S])  # n x units

def present(group, gs, need=1):
    mu = np.nanmean(G[group], 0)
    return [g for g in gs if g in gi and np.isfinite(mu[gi[g]]) and mu[gi[g]] > 0]

rows = []
def record(family, tid, axis, desc, sign, x_raw, y_raw, null_x=None, null_y=None, activity=None, null_act=None):
    """E1/E2: one-sided test of sign*corr(x,y). E3: attenuation of Treg/CD4~Tex/CD8 by activity."""
    if ONLY is not None and tid not in ONLY: return
    r = dict(family=family, test=tid, axis=axis, description=desc, expected_sign=sign)
    if family == 'E3':
        m, (a, b, c) = common(U.Treg_CD4.values, U.Tex_CD8.values, activity)
        r.update(n_units=int(m.sum()), n_strata=int(len(np.unique(strat[m]))))
        if m.sum() < 2 * MINSTR: r['status'] = 'not_estimable'; rows.append(r); return
        r0 = corr(a, b); r1 = float(pcorr_vec(a, b, c[None])[0]); obs = r0 - r1
        pd_ = r0 - pcorr_vec(a, b, perm_within(c, strat[m], NPERM))
        r.update(r0=r0, r1=r1, stat=obs, p_perm=(1 + (pd_ >= obs).sum()) / (NPERM + 1), status='estimable')
        if null_act is not None:
            gd = []
            for na_ in null_act:
                if np.isfinite(na_[m]).all():
                    cn = nscore(na_[m], strat[m])
                    if np.isfinite(cn).all() and cn.std() > 0: gd.append(r0 - pcorr_vec(a, b, cn[None])[0])
            gd = np.array(gd); r.update(n_gene_null=len(gd), p_gene=(1 + (gd >= obs).sum()) / (len(gd) + 1) if len(gd) else np.nan,
                                        gene_null_median=float(np.median(gd)) if len(gd) else np.nan)
    else:
        m, (x, y) = common(x_raw, y_raw)
        r.update(n_units=int(m.sum()), n_strata=int(len(np.unique(strat[m]))))
        if m.sum() < 2 * MINSTR: r['status'] = 'not_estimable'; rows.append(r); return
        obs = corr(x, y); ps = perm_within(x, strat[m], NPERM) @ y / np.sqrt((x @ x) * (y @ y))
        r.update(stat=obs, p_perm=(1 + (sign * ps >= sign * obs).sum()) / (NPERM + 1), status='estimable')
        gd = []
        for which, nul in (('x', null_x), ('y', null_y)):
            if nul is None: continue
            for nv in nul:
                if np.isfinite(nv[m]).all():
                    v = nscore(nv[m], strat[m])
                    if np.isfinite(v).all() and v.std() > 0: gd.append(corr(v, y) if which == 'x' else corr(x, v))
        gd = np.array(gd)
        r.update(n_gene_null=len(gd), p_gene=(1 + (sign * gd >= sign * obs).sum()) / (len(gd) + 1) if len(gd) else np.nan,
                 gene_null_median=float(np.median(gd)) if len(gd) else np.nan)
    rows.append(r)

# ---------- baseline coupling (replication check of the preprint estimate in the rebuilt reference) ----------
base = []
for k in list(np.unique(strat)) + ['pooled']:
    if k == 'pooled':
        m, (a, b) = common(U.Treg_CD4.values, U.Tex_CD8.values); r = corr(a, b)
        ps = perm_within(a, strat[m], NPERM) @ b / np.sqrt((a @ a) * (b @ b))
        base.append(dict(stratum=f'pooled_{COHORT}', n=int(m.sum()), r=r, p_perm_one_sided=(1 + (ps >= r).sum()) / (NPERM + 1)))
    else:
        m = strat == k
        base.append(dict(stratum=k, n=int(m.sum()), r=spearmanr(U.Treg_CD4[m], U.Tex_CD8[m])[0] if m.sum() >= MINSTR else np.nan))
pd.DataFrame(base).to_csv(f'{OUT}/baseline_coupling_{COHORT}.tsv', sep='\t', index=False)

# ---------- E1 receiver response ----------
E1 = [('A1', 'Treg', ['IL2RA'], 'mean', 'Tex', -1, 'Treg IL2RA -> Tex STAT5 targets'),
      ('A2', 'Treg', ['TGFB1'], 'mean', 'Tex', 1, 'Treg TGFB1 -> Tex TGF-b response'),
      ('A3', 'Treg', ['IL10'], 'mean', 'Tex', 1, 'Treg IL10 -> Tex STAT3 response'),
      ('A5', 'Treg', ['ENTPD1', 'NT5E'], 'mean', 'Tex', 1, 'Treg CD39/CD73 -> Tex cAMP response'),
      ('C1', 'Tex', ['IFNG'], 'mean', 'Treg', 1, 'Tex IFNG -> Treg IFN-g response'),
      ('C2', 'Tex', ['TNF'], 'mean', 'Treg', 1, 'Tex TNF -> Treg NF-kB response')]
used = {}
for ax, sg, lig, how, rg, sign, desc in E1:
    pg = present(rg, PROG[ax]); used[ax] = pg
    record('E1', f'E1_{ax}', ax, desc, sign, expr(sg, lig, how), expr(rg, pg), null_y=null_scores(rg, pg))
    record('E3', f'E3_{ax}', ax, f'attenuation by {rg} response programme ({desc})', 1, None, None,
           activity=expr(rg, pg), null_act=null_scores(rg, pg))

# ---------- E2 myeloid axes ----------
def mye(tid, ax, lig, y, sign, desc, yname):
    record('E2', tid, ax, desc, sign, expr('Mye', lig), y, null_x=null_scores('Mye', lig))
mye('E2_B1', 'B1', ['CD80', 'CD86'], expr('Treg', ['CTLA4']), -1, 'myeloid CD80/CD86 vs Treg CTLA4', 'CTLA4')
mye('E2_B2a', 'B2', ['CXCL9', 'CXCL10'], U.Treg_CD4.values, 1, 'myeloid CXCL9/10 vs Treg/CD4', 'Treg')
mye('E2_B2b', 'B2', ['CXCL9', 'CXCL10'], U.Tex_CD8.values, 1, 'myeloid CXCL9/10 vs Tex/CD8', 'Tex')
mye('E2_B3', 'B3', ['CCL17', 'CCL22'], U.Treg_CD4.values, 1, 'myeloid CCL17/22 vs Treg/CD4', 'Treg')
mye('E2_B4', 'B4', ['CCL1', 'CCL18'], U.Treg_CD4.values, 1, 'myeloid CCL1/18 vs Treg/CD4', 'Treg')
record('E2', 'E2_B5a', 'B5', 'mregDC fraction vs Treg/CD4', 1, U.mregDC_frac.values, U.Treg_CD4.values, null_x=MREG_NULL.T)
record('E2', 'E2_B5b', 'B5', 'mregDC fraction vs Tex/CD8', 1, U.mregDC_frac.values, U.Tex_CD8.values, null_x=MREG_NULL.T)
for ax, lig in [('B1', ['CD80', 'CD86']), ('B2', ['CXCL9', 'CXCL10']), ('B3', ['CCL17', 'CCL22']), ('B4', ['CCL1', 'CCL18'])]:
    record('E3', f'E3_{ax}', ax, f'attenuation by myeloid {"/".join(lig)}', 1, None, None, activity=expr('Mye', lig), null_act=null_scores('Mye', lig))
record('E3', 'E3_B5', 'B5', 'attenuation by mregDC fraction', 1, None, None, activity=U.mregDC_frac.values, null_act=MREG_NULL.T)

R = pd.DataFrame(rows)
def bh(p):
    p = np.asarray(p, float); q = np.full(len(p), np.nan); ok = np.isfinite(p)
    if ok.sum():
        o = np.argsort(p[ok]); v = p[ok][o] * ok.sum() / np.arange(1, ok.sum() + 1)
        v = np.minimum.accumulate(v[::-1])[::-1]; t = np.empty(ok.sum()); t[o] = np.minimum(v, 1); q[ok] = t
    return q
if len(R):
    for c in ['p_perm', 'p_gene']:
        if c in R: R['q_' + c[2:]] = R.groupby('family')[c].transform(bh)
    dirok = np.where(R.family == 'E3', R.stat > 0, np.sign(R.stat) == R.expected_sign)
    R['supported'] = (R.q_perm < 0.05) & (R.q_gene < 0.05) & dirok
R.to_csv(f'{OUT}/results_{COHORT}.tsv', sep='\t', index=False)

# ---------- descriptive only: A4, A6, C3 ----------
D = []
for ax, grp, gs in [('A4', 'Treg', ['EBI3', 'IL12A']), ('A4', 'Tex', ['IL12RB2', 'IL6ST']), ('A6', 'Treg', ['LGALS9']), ('A6', 'Tex', ['HAVCR2']),
                    ('A6', 'Mye', ['LGALS9']), ('C3', 'Tex', ['CXCL13']), ('C3', 'Treg', ['CXCR5']), ('A1', 'Treg', ['IL2RA']), ('A1', 'Tex', ['IL2']),
                    ('A2', 'Treg', ['TGFB1']), ('A3', 'Treg', ['IL10']), ('A5', 'Treg', ['ENTPD1', 'NT5E']), ('A5', 'Tex', ['ADORA2A']),
                    ('B1', 'Treg', ['CTLA4']), ('B1', 'Mye', ['CD80', 'CD86']), ('B2', 'Mye', ['CXCL9', 'CXCL10']), ('B3', 'Mye', ['CCL17', 'CCL22']),
                    ('B4', 'Mye', ['CCL1', 'CCL18']), ('C1', 'Tex', ['IFNG']), ('C2', 'Tex', ['TNF']), ('C2', 'Treg', ['TNFRSF1B'])]:
    for g in gs:
        v = G[grp][:, gi[g]]; f = np.isfinite(v)
        D.append(dict(axis=ax, group=grp, gene=g, units=int(f.sum()), median_log1p_CP10K=float(np.median(v[f])) if f.any() else np.nan,
                      frac_units_detected=float((v[f] > 0).mean()) if f.any() else np.nan))
pd.DataFrame(D).to_csv(f'{OUT}/axis_gene_expression_{COHORT}.tsv', sep='\t', index=False)
json.dump({'cohort': COHORT, 'units': int(len(U)), 'programme_genes_used': used, 'nperm': NPERM, 'ngene': NGENE, 'seed': SEED,
           'only': sorted(ONLY) if ONLY else None}, open(f'{OUT}/test_receipt_{COHORT}.json', 'w'), indent=1)
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30)
print(pd.DataFrame(base).to_string())
cols = [c for c in ['test', 'description', 'n_units', 'n_strata', 'expected_sign', 'r0', 'r1', 'stat', 'gene_null_median', 'p_perm', 'p_gene', 'q_perm', 'q_gene', 'supported', 'status'] if c in R]
print(R[cols].to_string())
