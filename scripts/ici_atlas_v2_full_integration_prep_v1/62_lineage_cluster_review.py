"""Clustering on a lineage latent embedding + manual review tables + seed/subsample ARI
(plan: docs/ICI_ATLAS_V2_FULL_LINEAGE_FINE_ANNOTATION_PLAN_20261216.md).

If total cells <= --sub, Leiden runs on ALL cells without subsampling (vote = 1.0). Otherwise, stratified subsampling
by source x scope + 15-NN majority transfer is used. Works identically on scVI or Harmony embeddings via --latent-file.

usage: 62_lineage_cluster_review.py --lineage NAME IN_H5AD LATENT_DIR OUT_DIR
       [--spec lineage_specs.json] [--latent-file X_scVI_myeloid.npy] [--r4 R4_CALL_DIR]
       [--sub 250000] [--res 0.8,1.5,2.5] [--threads 32] [--no-stability]"""
import os, json, argparse, time
from pathlib import Path

p = argparse.ArgumentParser()
p.add_argument("--lineage", required=True)
p.add_argument("inp"); p.add_argument("lat"); p.add_argument("out")
p.add_argument("--spec", default=str(Path(__file__).with_name("lineage_specs.json")))
p.add_argument("--latent-file", default="", help="Filename inside LATENT_DIR; defaults to X_scVI_<lineage>.npy")
p.add_argument("--r4", default="")
p.add_argument("--sub", type=int, default=0, help="Override max cells for direct graph build (0 = from spec)")
p.add_argument("--res", default="", help="Comma-separated resolutions (empty = from spec)")
p.add_argument("--threads", type=int, default=32)
p.add_argument("--seed", type=int, default=20261216)
p.add_argument("--no-stability", action="store_true")
a = p.parse_args()

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[v] = str(a.threads)
import numpy as np, pandas as pd, anndata as ad, scanpy as sc, pynndescent, scipy.sparse as sp
from sklearn.metrics import adjusted_rand_score as ARI

specs = json.loads(Path(a.spec).read_text())
assert a.lineage in specs, f"Unknown lineage {a.lineage}"
spec = specs[a.lineage]
sub_cap = a.sub if a.sub > 0 else int(spec.get("default_sub", 250000))
res_str = a.res if a.res else str(spec.get("default_res", "0.8,1.5,2.5"))
lat_name = a.latent_file if a.latent_file else f"X_scVI_{a.lineage}.npy"

out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
t0 = time.time()
say = lambda *m: print(f"[{a.lineage}]", *m, round(time.time() - t0), "s", flush=True)

Z = np.load(Path(a.lat) / lat_name)
order = pd.read_csv(Path(a.lat) / "cell_order_private.txt.gz", header=None)[0].astype(str).to_numpy()
B = ad.read_h5ad(a.inp, backed="r")
pos = B.obs_names.get_indexer(order)
assert (pos >= 0).all(), "cell_order_private does not match IN_H5AD"
obs_cols = [c for c in ["source", "scope", "tissue_class", "final_broad", "broad_cluster",
                        "Immune_All_Low", "author_fine", "n_genes", "total_counts", "pointer", "cell_uid"] if c in B.obs.columns]
obs = B.obs.iloc[pos][obs_cols].copy()
mk = B.var.index[B.var.marker.to_numpy()]
msym = B.var.loc[mk, "gene_symbol"].astype(str).to_numpy()
mcol = B.var_names.get_indexer(mk)
M = sp.vstack([sp.csr_matrix(B.X[s:min(B.n_obs, s + 500000)])[:, mcol] for s in range(0, B.n_obs, 500000)], format="csr")[pos]
say("markers", M.shape)
tot = obs.total_counts.astype(float).to_numpy()
L = M.multiply(1e4 / np.maximum(tot, 1)[:, None]).tocsr()
L.data = np.log1p(L.data)
D = (M > 0).astype(np.float32).tocsr()

if a.r4:
    files = sorted(Path(a.r4).glob("*_celltypist_private.tsv.gz"))
    if files:
        R = pd.concat([pd.read_csv(f, sep="\t", index_col=0).assign(ptr=f.name.split("_celltypist_private")[0]) for f in files])
        R.index = R.ptr.str.replace("__", "::", n=1) + "::" + R.index.astype(str)
        col = [c for c in R.columns if not c.endswith("_prob") and c != "ptr"][0]
        obs["r4_node"] = R[col].reindex(obs.index).fillna("NA").to_numpy()
        obs["r4_prob"] = R[col + "_prob"].reindex(obs.index).to_numpy()
        say("R4 calls joined", round(float(obs.r4_node.ne("NA").mean()), 4))

n = len(obs)
use_subsample = n > sub_cap

def subsample(seed):
    if not use_subsample:
        return np.arange(n, dtype=np.int64)
    rng = np.random.default_rng(seed)
    g = obs.groupby(["source", "scope"], observed=True).indices
    share = sub_cap / n
    return np.sort(np.concatenate([
        ix if len(ix) <= 2000 else rng.choice(ix, min(len(ix), max(2000, int(len(ix) * share))), replace=False)
        for ix in g.values()
    ]))

def cluster(sub, seed, resolutions):
    S = ad.AnnData(obs=pd.DataFrame(index=obs.index[sub]))
    S.obsm["X"] = Z[sub]
    k_nn = min(15, max(2, len(sub) - 1))
    sc.pp.neighbors(S, n_neighbors=k_nn, use_rep="X", random_state=seed)
    nb = None
    if use_subsample:
        idx = pynndescent.NNDescent(Z[sub], n_neighbors=min(30, len(sub) - 1), random_state=seed, n_jobs=a.threads)
        idx.prepare()
        nb = np.empty((n, k_nn), np.int64)
        for s in range(0, n, 500000):
            nb[s:s + 500000] = idx.query(Z[s:min(n, s + 500000)], k=k_nn)[0]
    lab_all, lab_raw, vote = {}, {}, {}
    for r in resolutions:
        key = f"leiden_r{r:g}"
        sc.tl.leiden(S, resolution=r, key_added=key, flavor="igraph", n_iterations=2, directed=False, random_state=seed)
        lab = S.obs[key].astype(int).to_numpy()
        lab_raw[key] = lab
        if not use_subsample:
            lab_all[key] = lab
            vote[key] = np.ones(n, dtype=np.float32)
        else:
            votes = np.zeros((n, lab.max() + 1), np.int16)
            for j in range(k_nn):
                np.add.at(votes, (np.arange(n), lab[nb[:, j]]), 1)
            lab_all[key] = votes.argmax(1)
            vote[key] = (votes.max(1) / k_nn).astype(np.float32)
        say(key, int(lab.max() + 1), "clusters, seed", seed)
    return S, lab_all, lab_raw, vote

res = [float(x) for x in res_str.split(",")]
sub = subsample(a.seed)
S, labs, labs_raw, votes = cluster(sub, a.seed, res)
for k in labs:
    obs[k] = labs[k]
    obs[k + "_vote"] = votes[k]

RULES = spec["rule_sets"]
CONTAM = spec.get("contam_groups", {})
KEY_SUM = spec.get("key_summary_markers", {})

def tables(key):
    cl = obs[key].to_numpy()
    K = int(cl.max() + 1)
    oh = sp.csr_matrix((np.ones(n, np.float32), (cl, np.arange(n))), shape=(K, n))
    size = np.asarray(oh.sum(1)).ravel()
    F = pd.DataFrame((oh @ D).toarray() / np.maximum(size[:, None], 1), columns=msym)
    E = pd.DataFrame((oh @ L).toarray() / np.maximum(size[:, None], 1), columns=msym)
    f = lambda gs: F[[x for x in gs if x in F.columns]].mean(1) if any(x in F.columns for x in gs) else pd.Series(0.0, index=F.index)
    zF = (F - F.median()) / (F.std() + 1e-3)
    zs = lambda gs: zF[[x for x in gs if x in zF.columns]].mean(1).to_numpy() if any(x in zF.columns for x in gs) else np.zeros(K)

    SC = pd.DataFrame({
        lab: zs(cfg.get("required", [])) - (zs(cfg.get("excluded", [])) if cfg.get("excluded") else 0.0)
        for lab, cfg in RULES.items()
    })
    sug, sc1, sec, sc2 = [], [], [], []
    for i in range(K):
        s = SC.iloc[i].sort_values()
        sug.append(s.index[-1]); sc1.append(round(float(s.iloc[-1]), 2))
        sec.append(s.index[-2] if len(s) > 1 else ""); sc2.append(round(float(s.iloc[-2]), 2) if len(s) > 1 else np.nan)

    contam_df = pd.DataFrame({g: f(gs) for g, gs in CONTAM.items()}) if CONTAM else pd.DataFrame(index=F.index)
    non_lin_max = contam_df.max(1) if len(contam_df.columns) else pd.Series(0.0, index=F.index)
    non_lin_who = contam_df.idxmax(1) if len(contam_df.columns) else pd.Series("", index=F.index)

    T = pd.DataFrame({
        "cluster": np.arange(K), "cells": size.astype(int),
        "suggested": sug, "suggested_z": sc1, "second": sec, "second_z": sc2,
        "non_lineage_max": non_lin_max.round(3), "non_lineage_top": non_lin_who,
        "flag_doublet_or_contam": non_lin_max >= 0.30,
    })
    for col_name, gs in KEY_SUM.items():
        T[col_name] = f(gs).round(3)
    T["median_genes"] = obs.groupby(key).n_genes.median().reindex(range(K)).to_numpy()
    T["mean_vote"] = obs.groupby(key)[key + "_vote"].mean().round(3).reindex(range(K)).to_numpy()

    def topk(col, k=3):
        if col not in obs.columns:
            return np.full(K, "")
        ct = pd.crosstab(obs[key], obs[col].astype(str), normalize="index")
        return ct.apply(lambda r: "; ".join(f"{i} {v:.2f}" for i, v in r.sort_values(ascending=False).head(k).items()), axis=1).reindex(range(K)).to_numpy()

    T["celltypist_low_top3"] = topk("Immune_All_Low")
    if "r4_node" in obs:
        T["r4_top3"] = topk("r4_node")
    T["author_fine_top3"] = topk("author_fine")
    T["source_top3"] = topk("source")
    T["scope_mix"] = topk("scope")
    T["tissue_mix"] = topk("tissue_class")
    T["n_sources_ge_1pct"] = (pd.crosstab(obs[key], obs.source, normalize="index") >= 0.01).sum(1).reindex(range(K)).to_numpy()

    T.to_csv(out / f"cluster_review_{key}.tsv", sep="\t", index=False)
    F.round(3).assign(cluster=np.arange(K)).to_csv(out / f"cluster_marker_detection_{key}.tsv", sep="\t", index=False)
    E.round(3).assign(cluster=np.arange(K)).to_csv(out / f"cluster_marker_meanlog_{key}.tsv", sep="\t", index=False)
    pd.crosstab(obs[key], obs.source).to_csv(out / f"cluster_by_source_{key}.tsv", sep="\t")
    return T

T_last = None
for k in labs:
    T_last = tables(k)
    say("tables", k)
if T_last is not None:
    hide = [c for c in ("author_fine_top3", "source_top3", "tissue_mix") if c in T_last.columns]
    print(T_last.drop(columns=hide).to_string(), flush=True)

cols = ["source", "scope", "final_broad", "broad_cluster"] + [c for c in obs.columns if c.startswith("leiden_r")] + (["r4_node", "r4_prob"] if "r4_node" in obs else [])
obs[cols].to_csv(out / f"cell_{a.lineage}_clusters_private.tsv.gz", sep="\t")
sc.tl.umap(S, min_dist=0.3, random_state=a.seed)
pd.DataFrame(S.obsm["X_umap"], index=S.obs_names, columns=["umap1", "umap2"]).to_csv(out / "umap_subsample_private.tsv.gz", sep="\t")

stab = {}
if not a.no_stability:
    mid_r = res[len(res) // 2]
    mid = f"leiden_r{mid_r:g}"
    S2 = S.copy()
    sc.tl.leiden(S2, resolution=mid_r, key_added="alt", flavor="igraph", n_iterations=2, directed=False, random_state=a.seed + 1)
    raw1 = labs_raw[mid]
    raw2 = S2.obs.alt.astype(int).to_numpy()
    post_on_sub = obs[mid].to_numpy()[sub]
    # Codex P0-2 fix: separate raw Leiden seed stability from KNN-vote smoothing
    stab["ari_raw_leiden_seed_" + mid] = round(float(ARI(raw1, raw2)), 4)
    stab["subsample_prevote_vs_postvote_agree_" + mid] = round(float((raw1 == post_on_sub).mean()), 4)
    stab["subsample_prevote_vs_postvote_ari_" + mid] = round(float(ARI(raw1, post_on_sub)), 4)
    stab["n_clusters_raw_" + mid] = int(len(np.unique(raw1)))
    stab["n_clusters_postvote_nonempty_" + mid] = int(len(np.unique(obs[mid].to_numpy())))
    del S2
    if use_subsample:
        sub2 = subsample(a.seed + 7)
        _, l2, _, _ = cluster(sub2, a.seed + 7, [mid_r])
        ev = np.random.default_rng(a.seed).choice(n, min(n, 1000000), replace=False)
        stab["ari_indep_subsample_postvote_" + mid] = round(float(ARI(obs[mid].to_numpy()[ev], l2[mid][ev])), 4)
    say("stability", stab)

json.dump(dict(
    lineage=a.lineage, latent_file=lat_name, cells=int(n), subsample=int(len(sub)),
    used_subsample=bool(use_subsample),
    clusters={k: int(obs[k].max() + 1) for k in labs},
    stability=stab, r4=bool("r4_node" in obs), seconds=int(time.time() - t0)
), open(out / "receipt.json", "w"), indent=1)
say("DONE")
