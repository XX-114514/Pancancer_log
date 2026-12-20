"""CD8 states step 4 (cd8_rules.json 'validation'): held-out paired pseudobulk, expected-direction check of each named
cluster's own panel, source hold-out re-clustering in frozen PCA with the cluster count matched, program score
summaries by label, and the TNK-parent cells newly assigned."""
import sys; sys.path.insert(0, '..')
from common_v2 import *
import scipy.sparse as sp, random, igraph as ig
from scipy.stats import wilcoxon
from statsmodels.stats.multitest import multipletests
from sklearn.neighbors import NearestNeighbors
from sklearn.metrics import adjusted_rand_score as ari
rules = json.load(open('cd8_rules.json')); IDP = rules['identity_panels']
co = cohort(); units = co.unit.values
site = pd.read_csv(L / 'tissue_join_private.tsv.gz', sep='\t', usecols=['row', 'sampling_site'])
co['site'] = site.sampling_site.values[co.row]
z = np.load('cd8_counts.npz'); X = sp.csr_matrix((z['data'], z['indices'], z['indptr']), shape=tuple(z['shape']))
R = z['rows']; GN = np.array(z['genes']); UA = z['unit_avail']
o = pd.read_pickle('hierarchy_v2_private.pkl')
ev = pd.read_csv('cd8_clusters.tsv', sep='\t'); ev = ev[ev.chosen]
t = np.load('transfer_CD8.npz'); ix = t['ix']; y = np.where(t['share'] >= .6, t['cluster'], -1); yref = t['y_ref']
# 1. held-out paired tests, each cluster vs its two nearest clusters (branch PCA centroids), as paired_v2.py
b = C / 'CD8'; zr = np.load(b / ('PCA%d.npy' % min(3000, len(pd.read_csv(b / 'rank.tsv', sep='\t')))))
cen = np.vstack([zr[yref == j].mean(0) for j in range(yref.max() + 1)])
dist = ((cen[:, None] - cen[None]) ** 2).sum(-1); np.fill_diagonal(dist, np.inf)
comps = sorted({tuple(sorted((i, j))) for i in range(len(cen)) for j in np.argsort(dist[i])[:2]})
sub = co.iloc[ix].copy(); sub['cluster'] = y
sub = sub[sub.split.isin(['source', 'patient']) & sub.patient_id.notna() & sub.site.notna() & (sub.cluster >= 0)]
cols = ['source', 'patient_id', 'oncotree_code', 'site', 'cluster']
codes, keys = pd.factorize(pd.MultiIndex.from_frame(sub[cols].astype(str)))
T = pd.DataFrame(keys.tolist(), columns=cols); T['cluster'] = T.cluster.astype(int)
B = sp.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))), shape=(len(keys), len(codes)))
p = np.searchsorted(R, sub.index.values); ok = UA[sub.unit.values].astype(float)
cnt = (B @ X[p]).toarray(); den = B @ (sub.umi.values[:, None] * ok); nn = B @ ok
ex = np.log2(cnt * 1e6 / np.maximum(1, den) + 1); ex[nn < 10] = np.nan
out = []
for g_, h_ in comps:
    for a_, b_ in ((g_, h_), (h_, g_)):
        P = T[T.cluster == a_].reset_index().merge(T[T.cluster == b_].reset_index(), on=cols[:-1])
        if len(P) < 5: continue
        Dd = pd.DataFrame(ex[P.index_x] - ex[P.index_y], columns=GN); Dd['patient'] = P.patient_id; Dd['source'] = P.source
        Y = Dd.groupby(['source', 'patient']).median()
        for gene in GN:
            v = Y[gene].dropna()
            if len(v) < 5: continue
            s = v.groupby(level=0).median()
            pv = wilcoxon(v, method='approx').pvalue if (v != 0).any() else 1.
            out.append([a_, b_, gene, len(v), len(s), float(v.median()), (s > 0).mean(), pv])
Pt = pd.DataFrame(out, columns='cluster neighbor gene patients sources median_log2fc positive_sources p'.split())
Pt['FDR'] = multipletests(Pt.p, method='fdr_bh')[1]
Pt['marker'] = (Pt.FDR < .05) & (Pt.median_log2fc.abs() >= 1) & (Pt.sources >= 3) & ((Pt.positive_sources >= .75) | (Pt.positive_sources <= .25))
Pt.to_csv('cd8_paired_heldout.tsv', sep='\t', index=False)
# 2. expected direction: own-panel genes up versus neighbours
nm = ev.set_index('cluster').name
rows = []
for c, g in Pt.groupby('cluster'):
    name = nm.get(c, 'unresolved'); pn = IDP.get(name.replace('CD8.', ''), [])
    gg = g[g.gene.isin(pn)]
    rows.append([c, name, ev.set_index('cluster').tier.get(c), len(pn), gg.gene.nunique(),
                 gg[gg.marker & (gg.median_log2fc > 0)].gene.nunique(), gg[gg.marker & (gg.median_log2fc < 0)].gene.nunique()])
E = pd.DataFrame(rows, columns=['cluster', 'name', 'tier', 'panel_genes', 'tested', 'up_vs_any_neighbour', 'down_vs_any_neighbour'])
E.to_csv('cd8_expected_direction.tsv', sep='\t', index=False); print(E.to_string(index=False))
# 3. source hold-out re-clustering, frozen PCA, resolution matched to cluster count
def leiden(x, k, r, seed):
    j = NearestNeighbors(n_neighbors=k).fit(x).kneighbors(return_distance=False)
    m = len(x); rr = np.repeat(np.arange(m), k)
    a = sp.csr_matrix((np.ones(len(rr)), (rr, j.ravel())), shape=(m, m)); e = sp.triu(a + a.T, 1).tocoo()
    g = ig.Graph(m, edges=np.column_stack((e.row, e.col)).tolist()); ig.set_random_number_generator(random.Random(seed))
    return np.array(g.community_leiden(objective_function='modularity', weights=e.data.tolist(), resolution=r, n_iterations=2).membership)
ch = pd.read_csv('cd8_choice.tsv', sep='\t').iloc[0]
av = np.load(C / 'availability.npy'); smp = np.load(b / 'sample.npy'); xs = sp.load_npz(b / 'sample.npz')
nf = min(3000, len(pd.read_csv(b / 'rank.tsv', sep='\t'))); m_ = dict(np.load(b / f'model{nf}.npz')); h = m_['h']
hold = co.split.values[smp] == 'source'; pos = smp[hold]; xh = xs[hold][:, h]
full = av[units[pos]][:, h].all(1); pos, xh = pos[full], xh[full]
e = np.log1p(xh.toarray().astype('f') * (1e4 / co.umi.values[pos])[:, None]); zz = ((e - m_['mu']) / m_['sd'] - m_['center']) @ m_['V'].T
lab = t['cluster'][np.searchsorted(ix, pos)]; keep = lab >= 0; zz, lab = zz[keep], lab[keep]
names = nm.reindex(lab).values
target = int(ch.clusters)
best = min((abs(leiden(zz, int(ch.k), rr, 31).max() + 1 - target), rr) for rr in [.2, .4, .6, .8, 1., 1.5, 2., 3.])[1]
H = []
for seed in (1, 2, 3):
    yy = leiden(zz, int(ch.k), best, seed)
    c = pd.crosstab(names, yy); J = (c.values / (c.values.sum(1)[:, None] + c.values.sum(0)[None] - c.values)).max(1)
    H.append(dict(seed=seed, resolution=best, clusters=yy.max() + 1, cells=len(yy), ARI_cluster=ari(lab, yy), ARI_name=ari(names, yy), **dict(zip(c.index, np.round(J, 3)))))
H = pd.DataFrame(H); H.to_csv('cd8_sourcehold.tsv', sep='\t', index=False); print(H.to_string(index=False))
# 4. state program summaries by final label (TNK route, high/medium) and newly assigned parent cells
tn = o[o.route.astype(str) == 'TNK']
stc = [c for c in o.columns if c.startswith('TNKstate.')]
Sm = tn[tn.fine_tier.isin(['high', 'medium'])].groupby('fine_label')[stc].median().round(3)
Sm.to_csv('cd8_state_medians_by_label.tsv', sep='\t'); print(Sm.to_string())
mig = pd.crosstab(tn.CD8v2e_tier.fillna('not_CD8').astype(str) + '|' + tn.CD8v2e_reason.fillna('').astype(str),
                  tn.CD8_label.fillna('not_CD8').astype(str) + '|' + tn.CD8_tier.fillna('').astype(str))
mig.to_csv('cd8_migration_v2e_to_v2f.tsv', sep='\t')
print('PASS cd8_validate')
