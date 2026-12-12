"""Second-level clustering of mixed / low-specificity T/NK parent clusters (CD4 and CD8 not separated at the first level):
each parent is re-clustered on the same T/NK scVI latent (Leiden on <= --sub cells of the parent, others by 15-NN vote) and
the same review table as step 42 is written per subcluster. Labels are still set by hand.
usage: 43_tnk_subcluster.py IN_H5AD LATENT_DIR CLUSTER_DIR OUT_DIR --parents 2,14,23 [--key leiden_r3] [--res 1.0] [--sub 150000]"""
import sys, os, json, argparse, time
from pathlib import Path
p = argparse.ArgumentParser(); p.add_argument("inp"); p.add_argument("lat"); p.add_argument("cl"); p.add_argument("out"); p.add_argument("--parents", required=True)
p.add_argument("--key", default="leiden_r3"); p.add_argument("--res", type=float, default=1.0); p.add_argument("--sub", type=int, default=150000)
p.add_argument("--threads", type=int, default=24); p.add_argument("--seed", type=int, default=20261212)
a = p.parse_args()
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"): os.environ[v] = str(a.threads)
import numpy as np, pandas as pd, anndata as ad, scanpy as sc, pynndescent, scipy.sparse as sp
out = Path(a.out); out.mkdir(parents=True, exist_ok=True); t0 = time.time(); rng = np.random.default_rng(a.seed)
say = lambda *m: print(*m, round(time.time() - t0), "s", flush=True)
Z = np.load(Path(a.lat) / "X_scVI_tnk.npy"); order = pd.read_csv(Path(a.lat) / "cell_order_private.txt.gz", header=None)[0].astype(str).to_numpy()
Cl = pd.read_csv(Path(a.cl) / "cell_tnk_clusters_private.tsv.gz", sep="\t", index_col=0, usecols=lambda c: c in ("Unnamed: 0", a.key, "r4_node") or c == "")
Cl = Cl.reindex(order); assert Cl[a.key].notna().all()
B = ad.read_h5ad(a.inp, backed="r"); pos = B.obs_names.get_indexer(order)
obs = B.obs.iloc[pos][["source", "scope", "Immune_All_Low", "author_fine", "n_genes", "total_counts"]].copy(); obs["r4_node"] = Cl["r4_node"].to_numpy() if "r4_node" in Cl else "NA"
mk = B.var.index[B.var.marker.to_numpy()]; msym = B.var.loc[mk, "gene_symbol"].astype(str).to_numpy(); mcol = B.var_names.get_indexer(mk)
M = sp.vstack([sp.csr_matrix(B.X[s:min(B.n_obs, s + 500000)])[:, mcol] for s in range(0, B.n_obs, 500000)], format="csr")[pos]; D = (M > 0).astype(np.float32).tocsr(); say("markers")
rows, cells = [], []
for par in [int(x) for x in a.parents.split(",")]:
    ix = np.flatnonzero(Cl[a.key].to_numpy() == par); sub = np.sort(ix if len(ix) <= a.sub else rng.choice(ix, a.sub, replace=False))
    S = ad.AnnData(obs=pd.DataFrame(index=obs.index[sub])); S.obsm["X"] = Z[sub]
    sc.pp.neighbors(S, n_neighbors=15, use_rep="X", random_state=a.seed); sc.tl.leiden(S, resolution=a.res, key_added="s", flavor="igraph", n_iterations=2, directed=False, random_state=a.seed)
    lab = S.obs.s.astype(int).to_numpy(); nn = pynndescent.NNDescent(Z[sub], n_neighbors=30, random_state=a.seed, n_jobs=a.threads); nn.prepare()
    nb = nn.query(Z[ix], k=15)[0]; votes = np.zeros((len(ix), lab.max() + 1), np.int16)
    for j in range(15): np.add.at(votes, (np.arange(len(ix)), lab[nb[:, j]]), 1)
    sl = votes.argmax(1); say("parent", par, len(ix), "cells ->", lab.max() + 1, "subclusters")
    cells.append(pd.DataFrame({"parent": par, "sub": sl, "sub_vote": (votes.max(1) / 15).astype(np.float32)}, index=obs.index[ix]))
    for k in range(lab.max() + 1):
        m = ix[sl == k]
        if len(m) == 0: continue
        f = pd.Series(np.asarray(D[m].mean(0)).ravel(), index=msym); g = lambda *gs: float(f[[x for x in gs if x in f.index]].mean())
        top = lambda col: "; ".join(f"{i} {v:.2f}" for i, v in obs[col].iloc[m].astype(str).value_counts(normalize=True).head(3).items())
        r = dict(parent=par, sub=k, cells=len(m), CD3=g("CD3D", "CD3E", "CD3G"), CD8=g("CD8A", "CD8B"), CD4_CD40LG=g("CD4", "CD40LG"), TRDC_TRGC=g("TRDC", "TRGC1", "TRGC2"),
                 nonTNK_max=max(g("MS4A1", "CD79A"), g("LYZ", "CD68", "CD14", "S100A8"), g("EPCAM", "KRT18"), g("COL1A1"), g("PECAM1"), g("TPSAB1"), g("JCHAIN")),
                 median_genes=float(obs.n_genes.iloc[m].median()), celltypist_low_top3=top("Immune_All_Low"), r4_top3=top("r4_node"), source_top3=top("source"), author_fine_top3=top("author_fine"))
        r.update({"d_" + x: round(float(f[x]), 3) for x in msym}); rows.append(r)
R = pd.DataFrame(rows); R.round(3).to_csv(out / "subcluster_review.tsv", sep="\t", index=False)
pd.concat(cells).to_csv(out / "cell_subclusters_private.tsv.gz", sep="\t")
json.dump(dict(parents=a.parents, key=a.key, res=a.res, sub=a.sub, subclusters=int(len(R)), seconds=int(time.time() - t0)), open(out / "receipt.json", "w"), indent=1)
say("DONE")
