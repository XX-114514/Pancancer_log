"""T/NK clustering on the subset scVI latent + review tables for manual fine annotation
(plan: docs/ICI_ATLAS_V2_TNK_FINE_ANNOTATION_PLAN_20261212.md). Leiden on a stratified subsample; every cell takes the majority
cluster of its 15 nearest subsample cells. Per cluster: marker detection / mean log, reference-label composition (CellTypist
Immune_All_Low, R4 nodes if given), author fine labels, source / scope / tissue mix, and a mechanised suggestion from the
plan's rule table (a suggestion only; final labels are set by hand). Stability: ARI across Leiden seeds and across subsamples.
usage: 42_tnk_cluster_review.py IN_H5AD LATENT_DIR OUT_DIR [--r4 R4_CALL_DIR] [--sub 500000] [--res 1.0,2.0,3.0] [--threads 32]"""
import sys, os, json, argparse, time
from pathlib import Path
p = argparse.ArgumentParser(); p.add_argument("inp"); p.add_argument("lat"); p.add_argument("out"); p.add_argument("--r4", default="")
p.add_argument("--sub", type=int, default=500000); p.add_argument("--res", default="1.0,2.0,3.0"); p.add_argument("--threads", type=int, default=32)
p.add_argument("--seed", type=int, default=20261212); p.add_argument("--no-stability", action="store_true")
a = p.parse_args()
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"): os.environ[v] = str(a.threads)
import numpy as np, pandas as pd, anndata as ad, scanpy as sc, pynndescent, scipy.sparse as sp
from sklearn.metrics import adjusted_rand_score as ARI
out = Path(a.out); out.mkdir(parents=True, exist_ok=True); t0 = time.time()
say = lambda *m: print(*m, round(time.time() - t0), "s", flush=True)
Z = np.load(Path(a.lat) / "X_scVI_tnk.npy"); order = pd.read_csv(Path(a.lat) / "cell_order_private.txt.gz", header=None)[0].astype(str).to_numpy()
B = ad.read_h5ad(a.inp, backed="r"); pos = B.obs_names.get_indexer(order); assert (pos >= 0).all()
obs = B.obs.iloc[pos][["source", "scope", "tissue_class", "final_broad", "broad_cluster", "Immune_All_Low", "author_fine", "n_genes", "total_counts", "pointer", "cell_uid"]].copy()
mk = B.var.index[B.var.marker.to_numpy()]; msym = B.var.loc[mk, "gene_symbol"].astype(str).to_numpy(); mcol = B.var_names.get_indexer(mk)
M = [sp.csr_matrix(B.X[s:min(B.n_obs, s + 500000)])[:, mcol] for s in range(0, B.n_obs, 500000)]
M = sp.vstack(M, format="csr")[pos]; say("markers", M.shape)
tot = obs.total_counts.astype(float).to_numpy(); L = M.multiply(1e4 / np.maximum(tot, 1)[:, None]).tocsr(); L.data = np.log1p(L.data); D = (M > 0).astype(np.float32).tocsr()
if a.r4:
    R = pd.concat([pd.read_csv(f, sep="\t", index_col=0).assign(ptr=f.name.split("_celltypist_private")[0]) for f in sorted(Path(a.r4).glob("*_celltypist_private.tsv.gz"))])
    R.index = R.ptr.str.replace("__", "::", n=1) + "::" + R.index.astype(str); col = [c for c in R.columns if not c.endswith("_prob") and c != "ptr"][0]
    obs["r4_node"] = R[col].reindex(obs.index).fillna("NA").to_numpy(); obs["r4_prob"] = R[col + "_prob"].reindex(obs.index).to_numpy(); say("R4 calls joined", float(obs.r4_node.ne("NA").mean()))
n = len(obs)

def subsample(seed):
    rng = np.random.default_rng(seed); g = obs.groupby(["source", "scope"], observed=True).indices; share = a.sub / n
    return np.sort(np.concatenate([ix if len(ix) <= 2000 else rng.choice(ix, max(2000, int(len(ix) * share)), replace=False) for ix in g.values()]))
def cluster(sub, seed, resolutions):
    S = ad.AnnData(obs=pd.DataFrame(index=obs.index[sub])); S.obsm["X"] = Z[sub]
    sc.pp.neighbors(S, n_neighbors=15, use_rep="X", random_state=seed)
    idx = pynndescent.NNDescent(Z[sub], n_neighbors=30, random_state=seed, n_jobs=a.threads); idx.prepare()
    nb = np.empty((n, 15), np.int64)
    for s in range(0, n, 500000): nb[s:s + 500000] = idx.query(Z[s:min(n, s + 500000)], k=15)[0]
    lab_all, vote = {}, {}
    for r in resolutions:
        key = f"leiden_r{r:g}"; sc.tl.leiden(S, resolution=r, key_added=key, flavor="igraph", n_iterations=2, directed=False, random_state=seed)
        lab = S.obs[key].astype(int).to_numpy(); votes = np.zeros((n, lab.max() + 1), np.int16)
        for j in range(15): np.add.at(votes, (np.arange(n), lab[nb[:, j]]), 1)
        lab_all[key] = votes.argmax(1); vote[key] = (votes.max(1) / 15).astype(np.float32); say(key, lab.max() + 1, "clusters, seed", seed)
    return S, lab_all, vote

res = [float(x) for x in a.res.split(",")]
sub = subsample(a.seed); S, labs, votes = cluster(sub, a.seed, res)
for k in labs: obs[k] = labs[k]; obs[k + "_vote"] = votes[k]

# ---- review tables per resolution
SETS = {  # label: (required, excluded) -- the plan's rule table, mechanised
 "CD8": {"CD8_Tn": (["CCR7", "SELL", "LEF1", "TCF7"], ["GZMK", "GZMB", "PDCD1"]), "CD8_Tem_GZMK": (["GZMK"], ["HAVCR2", "ENTPD1", "CCR7"]),
         "CD8_Temra": (["GZMH", "FGFBP2", "CX3CR1"], ["PDCD1", "HAVCR2"]), "CD8_Trm": (["ZNF683", "ITGAE", "CXCR6"], ["HAVCR2", "ENTPD1", "LAYN"]),
         "CD8_Tpex": (["PDCD1", "TCF7"], ["HAVCR2", "ENTPD1"]), "CD8_Tex": (["HAVCR2", "LAG3", "PDCD1", "ENTPD1"], ["TCF7"]),
         "CD8_ISG": (["ISG15", "IFIT1", "MX1", "IFI6"], []), "CD8_MAIT": (["SLC4A10", "ZBTB16", "KLRB1"], []),
         "CD8_NK-like": (["KIR2DL1", "KIR3DL1", "KLRC2", "TYROBP"], []), "CD8_prolif": (["MKI67", "TOP2A"], [])},
 "CD4": {"CD4_Tn": (["CCR7", "SELL", "LEF1", "TCF7"], ["ANXA1", "GZMK"]), "CD4_Tcm/Tm": (["IL7R", "ANXA1", "GPR183"], ["FOXP3"]),
         "CD4_Th17": (["RORC", "IL23R", "CCR6"], []), "CD4_Tfh": (["CXCR5", "BCL6"], ["IFNG", "HAVCR2"]), "CD4_Tph/Th1-CXCL13": (["CXCL13", "PDCD1"], ["FOXP3"]),
         "CD4_Treg": (["FOXP3", "IL2RA"], []), "CD4_CTL": (["GZMH", "GNLY", "CX3CR1"], ["FOXP3"]), "CD4_ISG": (["ISG15", "IFIT1", "MX1", "IFI6"], []),
         "CD4_prolif": (["MKI67", "TOP2A"], [])},
 "NK": {"NK_CD56bright": (["NCAM1", "XCL1"], ["FCGR3A"]), "NK_CD56dim": (["FCGR3A", "FGFBP2"], []), "ILC": (["KIT", "IL1R1", "IL7R"], ["NKG7"]),
        "NK_prolif": (["MKI67", "TOP2A"], [])},
}
def tables(key):
    cl = obs[key].to_numpy(); K = cl.max() + 1
    oh = sp.csr_matrix((np.ones(n, np.float32), (cl, np.arange(n))), shape=(K, n)); size = np.asarray(oh.sum(1)).ravel()
    F = pd.DataFrame((oh @ D).toarray() / size[:, None], columns=msym); E = pd.DataFrame((oh @ L).toarray() / size[:, None], columns=msym)
    f = lambda *gs: F[[x for x in gs if x in F.columns]].mean(1)
    zF = (F - F.median()) / (F.std() + 1e-3)
    zs = lambda gs: zF[[x for x in gs if x in zF.columns]].mean(1).to_numpy() if any(x in zF.columns for x in gs) else np.zeros(K)
    cd3, cd8, cd4, gd = f("CD3D", "CD3E", "CD3G"), f("CD8A", "CD8B"), f("CD4", "CD40LG"), f("TRDC", "TRGC1", "TRGC2")
    comp = np.where(cd3 < 0.3, "NK", np.where((gd >= 0.4) & (f("CD8B") < 0.2), "gdT", np.where(cd8 >= cd4, "CD8", "CD4")))
    SC = {c: pd.DataFrame({lab: zs(req) - (zs(ex) if ex else 0) for lab, (req, ex) in d.items()}) for c, d in SETS.items()}
    sug, sc1, sec, sc2 = [], [], [], []
    for i in range(K):
        if comp[i] == "gdT": sug.append("gdT"); sc1.append(np.nan); sec.append(""); sc2.append(np.nan); continue
        s = SC[comp[i]].iloc[i].sort_values()
        sug.append(s.index[-1]); sc1.append(round(float(s.iloc[-1]), 2)); sec.append(s.index[-2]); sc2.append(round(float(s.iloc[-2]), 2))
    nonT = pd.concat([f("MS4A1", "CD79A"), f("LYZ", "CD68", "CD14", "S100A8"), f("EPCAM", "KRT18"), f("COL1A1"), f("PECAM1"), f("TPSAB1"), f("JCHAIN")], axis=1).max(1)
    T = pd.DataFrame({"cluster": np.arange(K), "cells": size.astype(int), "compartment": comp, "suggested": sug, "suggested_z": sc1, "second": sec, "second_z": sc2,
                      "CD3": cd3.round(3), "CD8": cd8.round(3), "CD4_CD40LG": cd4.round(3), "TRDC_TRGC": gd.round(3), "nonTNK_max": nonT.round(3),
                      "flag_doublet_or_contam": nonT >= 0.3})
    T["median_genes"] = obs.groupby(key).n_genes.median().reindex(range(K)).to_numpy()
    T["mean_vote"] = obs.groupby(key)[key + "_vote"].mean().round(3).reindex(range(K)).to_numpy()
    def topk(col, k=3):
        ct = pd.crosstab(obs[key], obs[col].astype(str), normalize="index")
        return ct.apply(lambda r: "; ".join(f"{i} {v:.2f}" for i, v in r.sort_values(ascending=False).head(k).items()), axis=1).reindex(range(K)).to_numpy()
    T["celltypist_low_top3"] = topk("Immune_All_Low")
    if "r4_node" in obs: T["r4_top3"] = topk("r4_node")
    T["author_fine_top3"] = topk("author_fine"); T["source_top3"] = topk("source"); T["scope_mix"] = topk("scope"); T["tissue_mix"] = topk("tissue_class")
    T["n_sources_ge_1pct"] = (pd.crosstab(obs[key], obs.source, normalize="index") >= 0.01).sum(1).reindex(range(K)).to_numpy()
    T.to_csv(out / f"cluster_review_{key}.tsv", sep="\t", index=False)
    F.round(3).assign(cluster=np.arange(K)).to_csv(out / f"cluster_marker_detection_{key}.tsv", sep="\t", index=False)
    E.round(3).assign(cluster=np.arange(K)).to_csv(out / f"cluster_marker_meanlog_{key}.tsv", sep="\t", index=False)
    pd.crosstab(obs[key], obs.source).to_csv(out / f"cluster_by_source_{key}.tsv", sep="\t")
    return T
for k in labs: T = tables(k); say("tables", k)
print(T.drop(columns=["author_fine_top3", "source_top3", "tissue_mix"]).to_string(), flush=True)
cols = ["source", "scope", "final_broad", "broad_cluster"] + [c for c in obs.columns if c.startswith("leiden_r")] + (["r4_node", "r4_prob"] if "r4_node" in obs else [])
obs[cols].to_csv(out / "cell_tnk_clusters_private.tsv.gz", sep="\t")
sc.tl.umap(S, min_dist=0.3, random_state=a.seed)
pd.DataFrame(S.obsm["X_umap"], index=S.obs_names, columns=["umap1", "umap2"]).to_csv(out / "umap_subsample_private.tsv.gz", sep="\t")
stab = {}
if not a.no_stability:
    mid = f"leiden_r{res[len(res) // 2]:g}"; r = res[len(res) // 2]
    S2 = S.copy(); sc.tl.leiden(S2, resolution=r, key_added="alt", flavor="igraph", n_iterations=2, directed=False, random_state=a.seed + 1)
    stab["ari_leiden_seed_same_subsample_" + mid] = round(float(ARI(obs[mid].to_numpy()[sub], S2.obs.alt.astype(int).to_numpy())), 4); del S2
    sub2 = subsample(a.seed + 7); _, l2, _ = cluster(sub2, a.seed + 7, [r])
    ev = np.random.default_rng(a.seed).choice(n, min(n, 1000000), replace=False)
    stab["ari_new_subsample_all_cells_" + mid] = round(float(ARI(obs[mid].to_numpy()[ev], l2[mid][ev])), 4)
    say("stability", stab)
json.dump(dict(cells=int(n), subsample=int(len(sub)), clusters={k: int(obs[k].max() + 1) for k in labs}, stability=stab, r4=bool(a.r4),
               seconds=int(time.time() - t0)), open(out / "receipt.json", "w"), indent=1)
say("DONE")
