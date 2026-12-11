"""Leiden clustering on the label-free scVI latent + marker-based broad-lineage call per cluster (manual-review tables).
Clustering is run on a stratified subsample and every cell takes the majority cluster of its 15 nearest subsample cells.
usage: 31_cluster_marker_annotate.py IN_H5AD LATENT_DIR OUT_DIR [--sub 600000] [--res 1.0,2.0] [--threads 32]"""
import sys, os, json, argparse, time
from pathlib import Path
p = argparse.ArgumentParser(); p.add_argument("inp"); p.add_argument("lat"); p.add_argument("out"); p.add_argument("--sub", type=int, default=600000)
p.add_argument("--res", default="1.0,2.0"); p.add_argument("--threads", type=int, default=32); p.add_argument("--seed", type=int, default=20261211)
a = p.parse_args()
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"): os.environ[v] = str(a.threads)
import numpy as np, pandas as pd, anndata as ad, scanpy as sc, pynndescent, scipy.sparse as sp
out = Path(a.out); out.mkdir(parents=True, exist_ok=True); t0 = time.time(); rng = np.random.default_rng(a.seed)
say = lambda *m: print(*m, round(time.time() - t0), "s", flush=True)
Z = np.load(Path(a.lat) / "X_scVI_all.npy"); order = pd.read_csv(Path(a.lat) / "cell_order_private.txt.gz", header=None)[0].astype(str).to_numpy()
B = ad.read_h5ad(a.inp, backed="r"); pos = B.obs_names.get_indexer(order); assert (pos >= 0).all()
obs = B.obs.iloc[pos][["source", "scope", "tissue_class", "capture_scope", "broad_lineage", "author_major", "total_counts"]].copy()
mk = B.var.index[B.var.marker.to_numpy()]; msym = B.var.loc[mk, "gene_symbol"].astype(str).to_numpy(); mcol = B.var_names.get_indexer(mk)
M = []
for s in range(0, B.n_obs, 500000):
    x = B.X[s:min(B.n_obs, s + 500000)]; M.append(sp.csr_matrix(x)[:, mcol])
M = sp.vstack(M, format="csr")[pos]; say("markers", M.shape)
tot = obs.total_counts.astype(float).to_numpy(); L = M.multiply(1e4 / np.maximum(tot, 1)[:, None]).tocsr(); L.data = np.log1p(L.data); D = (M > 0).astype(np.float32).tocsr()
# stratified subsample: every source x scope contributes in proportion, with a floor so small groups are represented
g = obs.groupby(["source", "scope"], observed=True).indices; n = len(obs); share = a.sub / n
sub = np.sort(np.concatenate([ix if len(ix) * share < 2000 and len(ix) <= 2000 else rng.choice(ix, max(2000, int(len(ix) * share)), replace=False) for ix in g.values()]))
S = ad.AnnData(obs=obs.iloc[sub][["source", "scope"]].copy()); S.obsm["X_scVI"] = Z[sub]
sc.pp.neighbors(S, n_neighbors=15, use_rep="X_scVI", random_state=a.seed); say("neighbors", S.n_obs)
idx = pynndescent.NNDescent(Z[sub], n_neighbors=30, random_state=a.seed, n_jobs=a.threads); idx.prepare(); say("index")
nb = np.empty((n, 15), np.int64)
for s in range(0, n, 500000):
    nb[s:s + 500000] = idx.query(Z[s:min(n, s + 500000)], k=15)[0]
say("query all")
res = {}
for r in [float(x) for x in a.res.split(",")]:
    key = f"leiden_r{r:g}"; sc.tl.leiden(S, resolution=r, key_added=key, flavor="igraph", n_iterations=2, directed=False, random_state=a.seed)
    lab = S.obs[key].astype(int).to_numpy(); k = lab.max() + 1
    votes = np.zeros((n, k), np.int16)
    for j in range(15): np.add.at(votes, (np.arange(n), lab[nb[:, j]]), 1)
    obs[key] = votes.argmax(1); obs[key + "_vote"] = (votes.max(1) / 15).astype(np.float32); res[key] = k; say(key, k, "clusters")
# marker-based broad call per cluster (finest resolution)
key = list(res)[-1]; cl = obs[key].to_numpy(); K = res[key]
onehot = sp.csr_matrix((np.ones(n, np.float32), (cl, np.arange(n))), shape=(K, n)); size = np.asarray(onehot.sum(1)).ravel()
F = pd.DataFrame((onehot @ D).toarray() / size[:, None], columns=msym); E = pd.DataFrame((onehot @ L).toarray() / size[:, None], columns=msym)
f = lambda *gs: F[[x for x in gs if x in F.columns]].mean(1)
T = f("CD3D", "CD3E"); MS = f("MS4A1")
score = pd.DataFrame({
    "T": T,
    "NK": f("KLRD1", "NCAM1", "FCGR3A", "NKG7") * (1 - T),
    "B": f("MS4A1", "CD79A", "CD19"),
    "Plasma": f("JCHAIN", "MZB1") * (1 - MS),
    "Myeloid": pd.concat([f("LYZ", "CD68", "CD14", "C1QA"), f("S100A8", "FCGR3B", "CSF3R"), f("CLEC9A", "CD1C", "LAMP3"), f("LILRA4")], axis=1).max(1),
    "Mast": f("TPSAB1", "KIT"),
    "Epithelial_malignant": f("EPCAM", "KRT8", "KRT18", "KRT19"),
    "Fibroblast": f("COL1A1", "DCN"),
    "Pericyte_SMC": f("ACTA2") * (1 - f("DCN")) * (1 - f("PTPRC")),
    "Endothelial": f("PECAM1", "VWF") * (1 - f("PTPRC")),
})
top = score.idxmax(1); srt = np.sort(score.to_numpy(), 1); margin = srt[:, -1] - srt[:, -2]
call = np.where((srt[:, -1] < 0.3) | (margin < 0.1), "ambiguous", top)
second = score.apply(lambda r: r.sort_values().index[-2], axis=1)
C = pd.DataFrame({"cluster": np.arange(K), "cells": size.astype(int), "marker_call": call, "top": top, "top_score": srt[:, -1].round(3), "second": second, "margin": margin.round(3),
                  "two_lineages_ge_0p4": (srt[:, -2] >= 0.4)})
comp = pd.crosstab(obs[key], obs.broad_lineage.astype(str), normalize="index").round(3); C["author_majority"] = comp.idxmax(1).to_numpy(); C["author_majority_frac"] = comp.max(1).to_numpy()
src = pd.crosstab(obs[key], obs.source.astype(str), normalize="index"); C["top_source"] = src.idxmax(1).to_numpy(); C["top_source_frac"] = src.max(1).round(3).to_numpy()
C["mean_vote"] = obs.groupby(key)[key + "_vote"].mean().round(3).to_numpy()
C.to_csv(out / f"cluster_calls_{key}.tsv", sep="\t", index=False); F.round(3).assign(cluster=np.arange(K)).to_csv(out / f"cluster_marker_detection_{key}.tsv", sep="\t", index=False)
E.round(3).assign(cluster=np.arange(K)).to_csv(out / f"cluster_marker_meanlog_{key}.tsv", sep="\t", index=False); score.round(3).assign(cluster=np.arange(K)).to_csv(out / f"cluster_lineage_scores_{key}.tsv", sep="\t", index=False)
comp.to_csv(out / f"cluster_author_composition_{key}.tsv", sep="\t"); pd.crosstab(obs[key], obs.scope.astype(str)).to_csv(out / f"cluster_scope_{key}.tsv", sep="\t")
obs["marker_call"] = call[cl]; print(C.to_string(), flush=True)
pd.crosstab(obs.broad_lineage.astype(str), obs.marker_call).to_csv(out / "author_vs_marker_call.tsv", sep="\t")
obs.drop(columns=["total_counts"]).to_csv(out / "cell_clusters_private.tsv.gz", sep="\t")
sc.tl.umap(S, min_dist=0.3, random_state=a.seed)
pd.DataFrame(S.obsm["X_umap"], index=obs.index[sub], columns=["umap1", "umap2"]).assign(cluster=obs[key].to_numpy()[sub]).to_csv(out / "umap_subsample_private.tsv.gz", sep="\t")
json.dump(dict(cells=int(n), subsample=int(len(sub)), resolutions=res, finest=key, ambiguous_clusters=int((call == "ambiguous").sum()), seconds=int(round(float(time.time() - t0)))), open(out / "receipt.json", "w"), indent=1)
say("done")
