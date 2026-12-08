"""Overview embedding following the atlas-integration skill defaults, plus cross-source kNN broad-lineage transfer.
normalize_total(1e4) + log1p -> centred sparse PCA (50, ARPACK, no scaling) -> Harmony (batch = source, theta 2, lambda 1).
Label transfer: for every cell, vote among its nearest labelled reference cells from OTHER sources only, so the agreement
with a source's own author labels is a leave-source-out estimate.
usage: 04_harmony_overview.py IN_H5AD OUT_DIR [--n-pcs 50] [--ref-cap 5000] [--k 15] [--umap-cells 300000] [--threads 32]"""
import sys, json, argparse, time, resource
from pathlib import Path
p = argparse.ArgumentParser(); p.add_argument("inp"); p.add_argument("out"); p.add_argument("--n-pcs", type=int, default=50)
p.add_argument("--ref-cap", type=int, default=5000); p.add_argument("--k", type=int, default=15); p.add_argument("--umap-cells", type=int, default=300000)
p.add_argument("--threads", type=int, default=32); p.add_argument("--seed", type=int, default=20261209); p.add_argument("--max-iter-harmony", type=int, default=20)
a = p.parse_args()
import os
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMBA_NUM_THREADS"): os.environ[v] = str(a.threads)
import numpy as np, pandas as pd, anndata as ad, scanpy as sc, harmonypy as hm, pynndescent
out = Path(a.out); out.mkdir(parents=True, exist_ok=True); t0 = time.time(); UNL = "Unlabelled"; rng = np.random.default_rng(a.seed)
tick = lambda m: print(m, round(time.time() - t0), "s", "peakGB", round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024**2, 1), flush=True)
A = ad.read_h5ad(a.inp); A = A[np.asarray(A.X.sum(1)).ravel() > 0].copy(); A.X = A.X.astype(np.float32); tick(f"read {A.shape}")
sc.pp.normalize_total(A, target_sum=1e4); sc.pp.log1p(A)
sc.pp.pca(A, n_comps=a.n_pcs, zero_center=True, svd_solver="arpack", random_state=a.seed); tick("pca")
np.save(out/"X_pca.npy", A.obsm["X_pca"].astype(np.float32))
ho = hm.run_harmony(data_mat=np.asarray(A.obsm["X_pca"], np.float64), meta_data=A.obs[["source"]], vars_use=["source"], theta=2.0, lamb=1.0,
                    max_iter_harmony=a.max_iter_harmony, random_state=a.seed)
Z = np.asarray(ho.Z_corr); Z = Z.T if Z.shape[0] != A.n_obs else Z
A.obsm["X_pca_harmony"] = Z.astype(np.float32); np.save(out/"X_pca_harmony.npy", A.obsm["X_pca_harmony"]); tick("harmony")
obs = A.obs; src = obs.source.astype(str).to_numpy(); lab = obs.broad_lineage.astype(str).to_numpy(); n = A.n_obs
def transfer(rep):
    X = A.obsm[rep]
    g = pd.DataFrame({"i": np.arange(n), "s": src, "l": lab}); g = g[g.l != UNL]
    ref = np.sort(np.concatenate([d.i.to_numpy() if len(d) <= a.ref_cap else rng.choice(d.i.to_numpy(), a.ref_cap, replace=False) for _, d in g.groupby(["s","l"])]))
    idx = pynndescent.NNDescent(X[ref], n_neighbors=30, metric="euclidean", random_state=a.seed, n_jobs=a.threads); idx.prepare()
    cats = np.array(sorted(set(lab[ref]))); code = pd.Categorical(lab[ref], categories=cats).codes; rs = src[ref]
    pred = np.empty(n, dtype=object); frac = np.zeros(n, np.float32); nused = np.zeros(n, np.int16)
    for s0 in range(0, n, 500000):
        q = slice(s0, min(n, s0 + 500000)); nb, _ = idx.query(X[q], k=60)
        other = rs[nb] != src[q][:, None]
        rank = np.cumsum(other, 1); use = other & (rank <= a.k)          # first k neighbours from other sources
        votes = np.zeros((nb.shape[0], len(cats)), np.int16)
        for c in range(len(cats)): votes[:, c] = (use & (code[nb] == c)).sum(1)
        tot = votes.sum(1); best = votes.argmax(1)
        pred[q] = np.where(tot > 0, cats[best], "no_cross_source_neighbour"); frac[q] = np.where(tot > 0, votes.max(1) / np.maximum(tot, 1), 0); nused[q] = tot
    return pred, frac, nused, len(ref)
res = {}
for rep in ("X_pca", "X_pca_harmony"):
    pr, fr, nu, nref = transfer(rep); res[rep] = (pr, fr, nu); tick(f"transfer {rep} ref {nref}")
obs["knn_lineage"], obs["knn_vote_fraction"], obs["knn_neighbours_used"] = res["X_pca_harmony"]
obs["knn_lineage_unintegrated"] = res["X_pca"][0]
rows = []
for rep, colname in (("X_pca", "knn_lineage_unintegrated"), ("X_pca_harmony", "knn_lineage")):
    for s, d in obs[obs.broad_lineage.astype(str) != UNL].groupby("source", observed=True):
        rec = (d[colname].astype(str) == d.broad_lineage.astype(str)).groupby(d.broad_lineage.astype(str)).mean()
        rows.append(dict(rep=rep, source=s, labelled_cells=len(d), labels=len(rec), accuracy=round(float((d[colname].astype(str) == d.broad_lineage.astype(str)).mean()), 4),
                         balanced_accuracy=round(float(rec.mean()), 4), worst_label=rec.idxmin(), worst_recall=round(float(rec.min()), 4)))
E = pd.DataFrame(rows); E.to_csv(out/"leave_source_out_lineage_agreement.tsv", sep="\t", index=False); print(E.to_string(), flush=True)
pd.crosstab(obs.broad_lineage.astype(str), obs.knn_lineage.astype(str)).to_csv(out/"lineage_confusion_harmony.tsv", sep="\t")
pd.crosstab(obs.source.astype(str), obs.knn_lineage.astype(str)).to_csv(out/"predicted_lineage_by_source.tsv", sep="\t")
# mixing on a subsample: same-source neighbour fraction and label purity among 30 neighbours
ix = np.sort(rng.choice(n, min(n, 200000), replace=False)); mix = []
for rep in ("X_pca", "X_pca_harmony"):
    X = A.obsm[rep][ix]; nb = pynndescent.NNDescent(X, n_neighbors=31, random_state=a.seed, n_jobs=a.threads).neighbor_graph[0][:, 1:]
    same = (src[ix][nb] == src[ix][:, None]).mean(1); l = obs.knn_lineage.astype(str).to_numpy()[ix]; pur = (l[nb] == l[:, None]).mean(1)
    d = pd.DataFrame({"same": same, "pur": pur, "source": src[ix], "lineage": l})
    mix.append(dict(rep=rep, scope="all", same_source_neighbour_fraction=round(float(same.mean()), 4), lineage_purity=round(float(pur.mean()), 4)))
    for k, v in d.groupby("lineage"): mix.append(dict(rep=rep, scope="lineage:" + k, same_source_neighbour_fraction=round(float(v.same.mean()), 4), lineage_purity=round(float(v.pur.mean()), 4)))
    for k, v in d.groupby("source"): mix.append(dict(rep=rep, scope="source:" + k, same_source_neighbour_fraction=round(float(v.same.mean()), 4), lineage_purity=round(float(v.pur.mean()), 4)))
M = pd.DataFrame(mix); M.to_csv(out/"mixing_metrics.tsv", sep="\t", index=False); print(M[M.scope == "all"].to_string(), flush=True); tick("mixing")
iu = np.sort(rng.choice(n, min(n, a.umap_cells), replace=False)); U = ad.AnnData(obs=obs.iloc[iu][["source","broad_lineage","knn_lineage"]].copy()); U.obsm["X_pca_harmony"] = A.obsm["X_pca_harmony"][iu]
sc.pp.neighbors(U, n_neighbors=15, use_rep="X_pca_harmony", random_state=a.seed); sc.tl.umap(U, min_dist=0.3, random_state=a.seed)
pd.DataFrame(U.obsm["X_umap"], index=U.obs_names, columns=["umap1","umap2"]).join(U.obs).to_csv(out/"umap_subsample_private.tsv.gz", sep="\t"); tick("umap")
obs[["source","shard","library_key","broad_lineage","knn_lineage","knn_vote_fraction","knn_neighbours_used","knn_lineage_unintegrated"]].to_csv(out/"cell_predictions_private.tsv.gz", sep="\t")
pd.Series(A.obs_names).to_csv(out/"cell_order_private.txt.gz", index=False, header=False)
json.dump(dict(cells=int(n), genes=int(A.n_vars), sources=int(obs.source.nunique()), recipe="normalize_total 1e4, log1p, centred sparse PCA 50 (ARPACK, unscaled), Harmony batch=source theta 2 lambda 1",
               harmonypy=hm.__version__, scanpy=sc.__version__, low_vote_fraction_lt_0p6=round(float((obs.knn_vote_fraction < 0.6).mean()), 4),
               no_cross_source_neighbour=int((obs.knn_lineage == "no_cross_source_neighbour").sum()), seconds=round(time.time() - t0),
               peak_gb=round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024**2, 1)), open(out/"receipt.json", "w"), indent=1)
print(open(out/"receipt.json").read())
