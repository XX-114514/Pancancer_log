"""Within-patient, within-site paired pseudobulk tests on validation splits for the v2 chosen clusters
(first-pass paired.py logic: raw counts aggregated per patient x site x cluster, measured-gene depth, log2 CPM,
each cluster vs its two nearest clusters in the branch PCA; Wilcoxon over patients, BH FDR)."""
from common_v2 import *
from scipy import sparse as sp
from scipy.stats import wilcoxon
from statsmodels.stats.multitest import multipletests
co = cohort()
M = sp.load_npz(C / 'screen/marker_counts.npz'); names = np.load(C / 'screen/marker_names.npy'); av = np.load(C / 'screen/marker_availability.npy')
site = pd.read_csv(L / 'tissue_join_private.tsv.gz', sep='\t', usecols=['row', 'sampling_site'])
co['site'] = site.sampling_site.values[co.row]
ch = pd.read_csv('choice_v2.tsv', sep='\t').set_index('branch')
out = []
for k in BR:
    t = np.load(f'transfer_{k}.npz'); ix = t['ix']; y = np.where(t['share'] >= .6, t['cluster'], -1)
    b = C / k
    zr = np.load(b / ('PCA%d.npy' % min(3000, len(pd.read_csv(b / 'rank.tsv', sep='\t')))))
    c = t['y_ref']
    cen = np.vstack([zr[c == j].mean(0) for j in range(c.max() + 1)])
    dist = ((cen[:, None] - cen[None]) ** 2).sum(-1); np.fill_diagonal(dist, np.inf)
    comps = sorted({tuple(sorted((i, j))) for i in range(len(cen)) for j in np.argsort(dist[i])[:min(2, len(cen) - 1)]})
    genes = sum(PANELS[k].values(), []) + sum(PANELS['States'].values(), [])
    sub = co.iloc[ix].copy(); sub['cluster'] = y
    sub = sub[sub.split.isin(['source', 'patient']) & sub.patient_id.notna() & sub.site.notna() & sub.oncotree_code.notna() & (sub.cluster >= 0)]
    cols = ['source', 'patient_id', 'oncotree_code', 'site', 'cluster']
    codes, keys = pd.factorize(pd.MultiIndex.from_frame(sub[cols].astype(str)))
    T = pd.DataFrame(keys.tolist(), columns=cols); T['cluster'] = T.cluster.astype(int)
    B = sp.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))), shape=(len(keys), len(codes)))
    q = np.flatnonzero(np.isin(names, genes))
    cnt = (B @ M[sub.index][:, q]).toarray(); den = np.zeros_like(cnt); nn = np.zeros_like(cnt)
    for j in range(0, len(sub), 20000):
        a = slice(j, j + 20000); ok = av[sub.unit.values[a]][:, q]
        den += B[:, a] @ (sub.umi.values[a, None] * ok); nn += B[:, a] @ ok.astype(float)
    ex = np.log2(cnt * 1e6 / np.maximum(1, den) + 1); ex[nn < 10] = np.nan
    for g, h in comps:
        P = T[T.cluster == g].reset_index().merge(T[T.cluster == h].reset_index(), on=cols[:-1])
        if len(P) < 5: continue
        Dd = pd.DataFrame(ex[P.index_x] - ex[P.index_y], columns=names[q]); Dd['patient'] = P.patient_id; Dd['source'] = P.source
        Y = Dd.groupby(['source', 'patient']).median()
        for gene in Y:
            v = Y[gene].dropna()
            if len(v) < 5: continue
            s = v.groupby(level=0).median()
            pv = wilcoxon(v, method='approx').pvalue if (v != 0).any() else 1.
            out.append([k, g, h, gene, len(v), len(s), float(v.median()), float((np.sign(v) == np.sign(v.median())).mean()), (s > 0).mean(), pv])
    print(k, len(out), flush=True)
o = pd.DataFrame(out, columns='branch cluster neighbor gene patients sources median_log2fc direction_consistency positive_sources p'.split())
o['FDR'] = multipletests(o.p, method='fdr_bh')[1]
o['marker'] = (o.FDR < .05) & (o.median_log2fc.abs() >= 1) & (o.sources >= 3) & ((o.positive_sources >= .75) | (o.positive_sources <= .25))
o.to_csv('paired_v2.tsv', sep='\t', index=False)
print(o.groupby('branch').agg(tests=('p', 'size'), markers=('marker', 'sum')))
print('PASS paired_v2')
