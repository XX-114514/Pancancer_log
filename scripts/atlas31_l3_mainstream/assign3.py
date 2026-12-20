"""L3 step 1: sub-lineage group per main non-QC cell (ADR-0006). Myeloid, B/Plasma and Stroma groups follow L2 labels.
TNK: L2 TNK Harmony res-3.0 clusters assigned by lineage-gene detection (tnk_res3_lineage.tsv, judgement recorded
below); cells of mixed clusters by expression (CD8A/CD8B only -> CD8T, CD4/CD40LG only -> CD4T, no TCR >= 2 and KLRF1
or TRDC/TRGC1 -> NKILC), the rest by 15-NN majority of assigned cells in the L2 TNK Harmony space."""
from base3 import *
from sklearn.neighbors import NearestNeighbors
H = W.parent / 'atlas31_hierarchy_v2_20261220'
co = pd.read_pickle(W.parent / 'atlas31_hierarchy_20261220/screen/cohort.pkl')
lab = co.l2_label.astype(str).values; qc = pd.Series(lab).str.startswith('QC_').values
grp = np.full(len(co), '', object)
def m(regex): return pd.Series(lab).str.match(regex).values & ~qc
grp[m(r'^(Mac_|MonoMac_|Mono_)')] = 'MonoMac'; grp[m(r'^(DC_|cDC1_|pDC$)')] = 'DC'; grp[m(r'^(Mast|Neutrophil)$')] = 'Gran'
grp[m(r'^B_')] = 'B'; grp[m(r'^Plasma$')] = 'Plasma'
grp[m(r'^(CAF_|Fib_|Pericyte|SMC$)')] = 'FibMural'; grp[m(r'^EC_')] = 'EC'
CL = {'CD4T': [1, 2, 6, 15, 18, 19, 25, 26, 31, 32, 35, 46],
      'CD8T': [3, 7, 8, 9, 10, 11, 16, 20, 21, 22, 23, 33, 36, 38, 44, 49],
      'NKILC': [29, 40, 43, 45]}            # all other res-3.0 clusters are mixed and split per cell
Lt = L2 / 'TNK'; rows = np.load(Lt / 'rows.npy'); y = np.load(Lt / 'Harmony_leiden.npy')[:, 7]; Z = np.load(Lt / 'Harmony.npy')
pos = pd.Index(co.row.values).get_indexer(rows); assert (pos >= 0).all()
M = sp.load_npz(Lt / 'counts_markers.npz').tocsc(); mg = list(np.load(Lt / 'marker_genes.npy'))
z = np.load(H / 'cd8_states/cd8_counts.npz'); X = sp.csr_matrix((z['data'], z['indices'], z['indptr']), shape=tuple(z['shape'])).tocsc()
g8 = list(z['genes']); p8 = pd.Index(z['rows']).get_indexer(pos); assert (p8 >= 0).all()
def d2(genes): return np.asarray((M[:, [mg.index(g) for g in genes]] > 0).sum(1)).ravel()
def d8(genes): return np.asarray((X[:, [g8.index(g) for g in genes]] > 0).sum(1)).ravel()[p8]
cd8 = d2(['CD8A', 'CD8B']) > 0; cd4 = (d2(['CD4']) + d8(['CD40LG'])) > 0
tcr2 = d8(['CD3D', 'CD3E', 'TRAC', 'TRBC1']) >= 2; nk = (d2(['KLRF1']) + d2(['TRDC', 'TRGC1'])) > 0
g = np.full(len(rows), '', object)
for k, v in CL.items(): g[np.isin(y, v)] = k
mixed = g == ''
g[mixed & cd8 & ~cd4] = 'CD8T'; g[mixed & cd4 & ~cd8] = 'CD4T'; g[mixed & ~cd8 & ~cd4 & ~tcr2 & nk] = 'NKILC'
rest = np.flatnonzero(g == ''); seed = np.flatnonzero(g != '')
rng = np.random.default_rng(31); s = rng.choice(seed, min(len(seed), 400000), replace=False)
nn = NearestNeighbors(n_neighbors=15).fit(Z[s]).kneighbors(Z[rest], return_distance=False)
votes = g[s][nn]
g[rest] = [pd.Series(v).value_counts().index[0] for v in votes]
how = np.where(~mixed, 'cluster', np.where(np.isin(np.arange(len(rows)), rest), 'knn', 'expression'))
tq = ~qc[pos]
grp[pos[tq]] = g[tq]
out = pd.DataFrame({'row': co.row.values, 'route': co.route.astype(str).values, 'l2_label': lab, 'group': grp})
out['tnk_assignment'] = ''; out.loc[pos, 'tnk_assignment'] = how
out.to_csv(W / 'groups_private.tsv.gz', sep='\t', index=False)
print(pd.crosstab(out.route, out.group))
print(pd.crosstab(out.group[pos], how)); print(pd.crosstab(out.l2_label[pos][tq], out.group[pos][tq]).to_string())
print('PASS assign3')
