"""Source hold-out reproducibility (plan 3, 'another source hold-out'): held-out-source discovery cells are projected
through the frozen branch PCA, re-clustered independently with the chosen k and resolution (3 seeds), and compared
with their kNN-transferred labels. Units missing any model gene are skipped and counted."""
from common_v2 import *
import scipy.sparse as sp, random, igraph as ig
from sklearn.neighbors import NearestNeighbors
from sklearn.metrics import adjusted_rand_score as ari
co = cohort(); av = np.load(C / 'availability.npy')
ch = pd.read_csv('choice_v2.tsv', sep='\t')
ev = pd.read_csv('clusters_v2.tsv', sep='\t'); ev = ev[ev.chosen]
def leiden(x, k, r, seed):
    j = NearestNeighbors(n_neighbors=k).fit(x).kneighbors(return_distance=False)
    nn = len(x); rows = np.repeat(np.arange(nn), k)
    a = sp.csr_matrix((np.ones(len(rows)), (rows, j.ravel())), shape=(nn, nn))
    e = sp.triu(a + a.T, 1).tocoo()
    g = ig.Graph(nn, edges=np.column_stack((e.row, e.col)).tolist())
    ig.set_random_number_generator(random.Random(seed))
    return np.array(g.community_leiden(objective_function='modularity', weights=e.data.tolist(), resolution=r, n_iterations=2).membership)
summ, per = [], []
for r in ch.itertuples():
    k = r.branch; b = C / k
    smp = np.load(b / 'sample.npy'); x = sp.load_npz(b / 'sample.npz')
    hold = co.split.values[smp] == 'source'
    nf = min(3000, len(pd.read_csv(b / 'rank.tsv', sep='\t')))
    m = dict(np.load(b / f'model{nf}.npz')); h = m['h']
    pos = smp[hold]; xs = x[hold][:, h]
    full = av[co.unit.values[pos]][:, h].all(1)
    pos, xs = pos[full], xs[full]
    e = np.log1p(xs.toarray().astype('f') * (1e4 / co.umi.values[pos])[:, None])
    z = ((e - m['mu']) / m['sd'] - m['center']) @ m['V'].T
    t = np.load(f'transfer_{k}.npz')
    lab = t['cluster'][np.searchsorted(t['ix'], pos)]
    keep = lab >= 0
    z, lab = z[keep], lab[keep]
    srcs = np.asarray(co.source.astype(str).values)[pos[keep]]
    names = ev[ev.branch == k].set_index('cluster').name
    aris, J = [], []
    for seed in (1, 2, 3):
        y = leiden(z, int(r.k), float(r.resolution), seed)
        aris.append(ari(lab, y))
        c = pd.crosstab(lab, y).values
        J.append((c / (c.sum(1)[:, None] + c.sum(0)[None] - c)).max(1))
    J = np.mean(J, 0); cl = np.unique(lab)
    for c_, j in zip(cl, J):
        per.append([k, c_, names.get(c_, 'NA'), int((lab == c_).sum()), len(np.unique(srcs[lab == c_])), j])
    summ.append([k, len(hold.nonzero()[0]), int((~full).sum()), len(lab), len(np.unique(srcs)), np.mean(aris), np.median(J), np.mean(J >= .6)])
    print(summ[-1], flush=True)
pd.DataFrame(summ, columns=['branch', 'heldout_sample', 'skipped_incomplete_units', 'compared', 'sources', 'ARI', 'median_J', 'frac_J_ge_0.6']).to_csv('sourcehold_summary.tsv', sep='\t', index=False)
pd.DataFrame(per, columns=['branch', 'cluster', 'name', 'cells', 'sources', 'J']).to_csv('sourcehold_clusters.tsv', sep='\t', index=False)
print('PASS sourcehold')
