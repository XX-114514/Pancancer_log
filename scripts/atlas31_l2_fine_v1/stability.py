"""Resolution diagnostics for one embedding on a source-stratified subsample (<=120k cells):
(1) subsampling stability (Hennig 2007 clusterboot; cf. chooseR, Patterson-Cross 2021): 20 x 80%
    re-runs of kNN+Leiden, per-cluster max Jaccard; (2) clustree SC3 stability index across the grid
    (Zappia & Oshlack 2018); (3) agreement of subsample clusters with full-data clusters (ARI)."""
from base2 import *
import scanpy as sc, anndata as ad
from sklearn.metrics import adjusted_rand_score as ari
c, name = sys.argv[1], sys.argv[2]; D = cdir(c)
obs = pd.read_pickle(D / 'obs.pkl'); n = len(obs)
ix = subsample(obs, cap=3000, total=120000, seed=7)
Z = load_emb(D, name, n)[ix]
full = np.load(D / f'{name}_leiden.npy')[ix]
def leiden_all(z):
    v = ad.AnnData(z)
    sc.pp.neighbors(v, use_rep='X', n_neighbors=30, random_state=31)
    out = []
    for r in RES:
        sc.tl.leiden(v, resolution=r, flavor='igraph', directed=False, n_iterations=2, random_state=31)
        out.append(v.obs.leiden.astype(int).values)
    return np.array(out).T
ref = leiden_all(Z)
rng = np.random.default_rng(11)
B = 20
jac = {k: [] for k in range(len(RES))}; aris = {k: [] for k in range(len(RES))}
for b in range(B):
    s = np.sort(rng.choice(len(ix), int(.8 * len(ix)), replace=False))
    L = leiden_all(Z[s])
    for k in range(len(RES)):
        a_, b_ = ref[s, k], L[:, k]
        ct = pd.crosstab(a_, b_).values.astype(float)
        inter = ct; union = ct.sum(1)[:, None] + ct.sum(0)[None, :] - ct
        jac[k].append((inter / union).max(1))
        aris[k].append(ari(a_, b_))
    print('boot', b, flush=True)
rows = []; per = []
for k, r in enumerate(RES):
    J = np.vstack(jac[k]).mean(0)
    sizes = np.bincount(ref[:, k])
    for cl, (j, sz) in enumerate(zip(J, sizes)):
        per.append((r, cl, sz, j))
    # SC3 stability (Kiselev 2017) for each cluster across all resolutions in the grid
    rows.append(dict(res=r, n_clusters_sub=len(J), n_clusters_full=len(np.unique(np.load(D / f'{name}_leiden.npy')[:, k])),
                     median_jaccard=np.median(J), frac_ge_0_6=np.mean(J >= .6), frac_ge_0_75=np.mean(J >= .75),
                     weighted_jaccard=np.average(J, weights=sizes), mean_boot_ari=np.mean(aris[k]),
                     ari_sub_vs_full=ari(ref[:, k], full[:, k])))
def sc3_stability(labs):
    out = []
    K = labs.shape[1]
    for k in range(K):
        st = []
        for cl in np.unique(labs[:, k]):
            m = labs[:, k] == cl; s_ = 0.0
            for kk in range(K):
                if kk == k: continue
                ov = np.unique(labs[m, kk])
                s_ += sum((((labs[:, kk] == o2) & m).sum() / max(((labs[:, kk] == o2)).sum(), m.sum())) / len(ov) ** 2 for o2 in ov)
            st.append(s_ / (K - 1))
        out.append(np.mean(st))
    return out
summ = pd.DataFrame(rows)
summ['sc3_stability'] = sc3_stability(ref)
summ.insert(0, 'embedding', name)
summ.to_csv(D / f'stability_{name}.tsv', sep='\t', index=False)
pd.DataFrame(per, columns=['res', 'cluster', 'cells', 'mean_jaccard']).to_csv(D / f'stability_{name}_clusters.tsv', sep='\t', index=False)
print(summ.round(3).to_string()); print('PASS stability', c, name)
