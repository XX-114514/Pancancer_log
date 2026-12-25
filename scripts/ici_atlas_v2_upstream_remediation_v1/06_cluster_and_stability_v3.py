"""Stage A5: Label-free scVI Leiden clustering + marker broad calls + Codex-grade ARI stability decomposition.

Fixes:
  - P0-2 / Codex ARI mixing: Explicitly separates (1) raw Leiden seed1 vs seed2 ARI on the identical subsample,
    (2) pre-vote vs post-15-NN-vote agreement & ARI on the subsample, and (3) two independent stratified
    subsamples' post-vote ARI across ALL cells.
  - Pericyte_SMC preservation: Uses RGS5 + ACTA2 * (1 - DCN) * (1 - PTPRC) so vascular pericytes are not
    silently absorbed into myCAFs.
  - Fixes JSON serialization (explicit int() casting, no hand-written receipts).
"""
import argparse
import json
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.metrics import adjusted_rand_score


def compute_stability_metrics(
    raw_seed1: np.ndarray,
    raw_seed2: np.ndarray,
    post_vote_sub1_on_sub1: np.ndarray,
    post_vote_sub1_all: np.ndarray,
    post_vote_sub2_all: np.ndarray,
) -> dict:
    """Decompose clustering stability into non-confounded components (Codex P0-2)."""
    ari_raw = float(adjusted_rand_score(raw_seed1, raw_seed2))
    prevote_postvote_agree = float((raw_seed1 == post_vote_sub1_on_sub1).mean())
    prevote_postvote_ari = float(adjusted_rand_score(raw_seed1, post_vote_sub1_on_sub1))
    ari_indep_postvote = float(adjusted_rand_score(post_vote_sub1_all, post_vote_sub2_all))
    return dict(
        n_clusters_raw_seed1=int(len(np.unique(raw_seed1))),
        n_clusters_raw_seed2=int(len(np.unique(raw_seed2))),
        n_clusters_postvote_run1=int(len(np.unique(post_vote_sub1_all))),
        n_clusters_postvote_run2=int(len(np.unique(post_vote_sub2_all))),
        ari_raw_leiden_seed1_vs_seed2=round(ari_raw, 4),
        subsample_prevote_vs_postvote_agree=round(prevote_postvote_agree, 4),
        subsample_prevote_vs_postvote_ari=round(prevote_postvote_ari, 4),
        ari_independent_subsample_postvote_all=round(ari_indep_postvote, 4),
    )


def score_broad_markers(F: pd.DataFrame) -> tuple[pd.DataFrame, np.ndarray, pd.Series, pd.Series, np.ndarray]:
    """Compute broad lineage detection scores per cluster with RGS5+ACTA2 Pericyte_SMC discrimination."""
    def f(*gs: str) -> pd.Series:
        cols = [g for g in gs if g in F.columns]
        if not cols:
            return pd.Series(0.0, index=F.index)
        return F[cols].mean(axis=1)

    T = f("CD3D", "CD3E")
    MS = f("MS4A1")
    score = pd.DataFrame(
        {
            "T": T,
            "NK": f("KLRD1", "NCAM1", "FCGR3A", "NKG7") * (1.0 - T),
            "B": f("MS4A1", "CD79A", "CD19"),
            "Plasma": f("JCHAIN", "MZB1") * (1.0 - MS),
            "Myeloid": pd.concat(
                [
                    f("LYZ", "CD68", "CD14", "C1QA"),
                    f("S100A8", "FCGR3B", "CSF3R"),
                    f("CLEC9A", "CD1C", "LAMP3"),
                    f("LILRA4"),
                ],
                axis=1,
            ).max(axis=1),
            "Mast": f("TPSAB1", "KIT"),
            "Epithelial_malignant": f("EPCAM", "KRT8", "KRT18", "KRT19"),
            "Fibroblast": f("COL1A1", "DCN"),
            "Pericyte_SMC": f("RGS5", "ACTA2") * (1.0 - f("DCN")) * (1.0 - f("PTPRC")),
            "Endothelial": f("PECAM1", "VWF") * (1.0 - f("PTPRC")),
        }
    )
    top = score.idxmax(axis=1)
    srt = np.sort(score.to_numpy(), axis=1)
    margin = srt[:, -1] - srt[:, -2]
    call = np.where((srt[:, -1] < 0.30) | (margin < 0.10), "ambiguous", top)
    second = score.apply(lambda r: r.sort_values().index[-2], axis=1)
    return score, call, top, second, margin


def stratified_subsample(obs: pd.DataFrame, target_n: int, rng: np.random.Generator, floor: int = 2000) -> np.ndarray:
    g = obs.groupby(["source", "scope"], observed=True).indices
    n = len(obs)
    share = target_n / max(n, 1)
    parts = []
    for ix in g.values():
        k = max(floor, int(len(ix) * share))
        if len(ix) <= k:
            parts.append(ix)
        else:
            parts.append(rng.choice(ix, k, replace=False))
    return np.sort(np.concatenate(parts))


def knn_vote_all(Z: np.ndarray, sub: np.ndarray, lab_sub: np.ndarray, nb: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    n = len(Z)
    k = int(lab_sub.max()) + 1
    votes = np.zeros((n, k), dtype=np.int16)
    for j in range(nb.shape[1]):
        np.add.at(votes, (np.arange(n), lab_sub[nb[:, j]]), 1)
    return votes.argmax(axis=1).astype(np.int32), (votes.max(axis=1) / nb.shape[1]).astype(np.float32)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("in_h5ad")
    ap.add_argument("latent_dir")
    ap.add_argument("out_dir")
    ap.add_argument("--sub", type=int, default=600000)
    ap.add_argument("--res", default="1.0,2.0")
    ap.add_argument("--threads", type=int, default=32)
    ap.add_argument("--seed1", type=int, default=20261217)
    ap.add_argument("--seed2", type=int, default=20261218)
    args = ap.parse_args()

    for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
        os.environ[v] = str(args.threads)

    import anndata as ad
    import pynndescent
    import scanpy as sc

    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    say = lambda *m: print("[A5]", *m, f"({round(time.time() - t0)}s)", flush=True)

    Z = np.load(Path(args.latent_dir) / "X_scVI_all.npy")
    order = pd.read_csv(Path(args.latent_dir) / "cell_order_private.txt.gz", header=None)[0].astype(str).to_numpy()
    B = ad.read_h5ad(args.in_h5ad, backed="r")
    pos = B.obs_names.get_indexer(order)
    assert (pos >= 0).all() and len(order) == len(Z)

    obs = B.obs.iloc[pos][["source", "scope", "tissue_class", "capture_scope", "broad_lineage", "author_major", "total_counts"]].copy()
    mk = B.var.index[B.var["marker"].to_numpy()]
    msym = B.var.loc[mk, "gene_symbol"].astype(str).to_numpy()
    mcol = B.var_names.get_indexer(mk)

    M_parts = []
    for s in range(0, B.n_obs, 500000):
        x = B.X[s : min(B.n_obs, s + 500000)]
        M_parts.append(sp.csr_matrix(x)[:, mcol])
    M = sp.vstack(M_parts, format="csr")[pos]
    say("loaded marker counts", M.shape)

    tot = obs["total_counts"].astype(float).to_numpy()
    L = M.multiply(1e4 / np.maximum(tot, 1.0)[:, None]).tocsr()
    L.data = np.log1p(L.data)
    D = (M > 0).astype(np.float32).tocsr()

    # Subsample 1 (primary) + Subsample 2 (independent stability verification)
    n = len(obs)
    sub1 = stratified_subsample(obs, args.sub, np.random.default_rng(args.seed1))
    sub2 = stratified_subsample(obs, args.sub, np.random.default_rng(args.seed2))

    S1 = ad.AnnData(obs=obs.iloc[sub1][["source", "scope"]].copy())
    S1.obsm["X_scVI"] = Z[sub1]
    sc.pp.neighbors(S1, n_neighbors=15, use_rep="X_scVI", random_state=args.seed1)
    say("S1 neighbors", S1.n_obs)

    idx1 = pynndescent.NNDescent(Z[sub1], n_neighbors=30, random_state=args.seed1, n_jobs=args.threads)
    idx1.prepare()
    nb1 = np.empty((n, 15), dtype=np.int64)
    for s in range(0, n, 500000):
        nb1[s : s + 500000] = idx1.query(Z[s : min(n, s + 500000)], k=15)[0]
    say("S1 15-NN query all")

    S2 = ad.AnnData(obs=obs.iloc[sub2][["source", "scope"]].copy())
    S2.obsm["X_scVI"] = Z[sub2]
    sc.pp.neighbors(S2, n_neighbors=15, use_rep="X_scVI", random_state=args.seed2)
    idx2 = pynndescent.NNDescent(Z[sub2], n_neighbors=30, random_state=args.seed2, n_jobs=args.threads)
    idx2.prepare()
    nb2 = np.empty((n, 15), dtype=np.int64)
    for s in range(0, n, 500000):
        nb2[s : s + 500000] = idx2.query(Z[s : min(n, s + 500000)], k=15)[0]
    say("S2 independent neighbors & query all")

    res_counts = {}
    stability_rows = []
    for r in [float(x) for x in args.res.split(",")]:
        key = f"leiden_r{r:g}"
        sc.tl.leiden(S1, resolution=r, key_added=key + "_s1", flavor="igraph", n_iterations=2, directed=False, random_state=args.seed1)
        sc.tl.leiden(S1, resolution=r, key_added=key + "_s2", flavor="igraph", n_iterations=2, directed=False, random_state=args.seed2)
        sc.tl.leiden(S2, resolution=r, key_added=key + "_sub2", flavor="igraph", n_iterations=2, directed=False, random_state=args.seed2)

        raw_s1 = S1.obs[key + "_s1"].astype(int).to_numpy()
        raw_s2 = S1.obs[key + "_s2"].astype(int).to_numpy()
        raw_sub2 = S2.obs[key + "_sub2"].astype(int).to_numpy()

        post_all_1, vote_1 = knn_vote_all(Z, sub1, raw_s1, nb1)
        post_all_2, _ = knn_vote_all(Z, sub2, raw_sub2, nb2)

        obs[key] = post_all_1
        obs[key + "_vote"] = vote_1
        res_counts[key] = int(raw_s1.max()) + 1

        st = compute_stability_metrics(raw_s1, raw_s2, post_all_1[sub1], post_all_1, post_all_2)
        st["resolution"] = key
        stability_rows.append(st)
        say(key, st)

    ST = pd.DataFrame(stability_rows)
    ST.to_csv(out / "clustering_stability_v3.tsv", sep="\t", index=False)

    # Marker-based broad calls on finest resolution (only over populated clusters, asserting consistency)
    key = list(res_counts)[-1]
    cl = obs[key].to_numpy()
    K = res_counts[key]
    onehot = sp.csr_matrix((np.ones(n, dtype=np.float32), (cl, np.arange(n))), shape=(K, n))
    size = np.asarray(onehot.sum(axis=1)).ravel()
    nonzero_cl = size > 0
    denom = np.maximum(size, 1.0)[:, None]
    F = pd.DataFrame((onehot @ D).toarray() / denom, columns=msym)
    E = pd.DataFrame((onehot @ L).toarray() / denom, columns=msym)

    score, call, top, second, margin = score_broad_markers(F)
    call = np.where(nonzero_cl, call, "empty_after_vote")
    srt = np.sort(score.to_numpy(), axis=1)

    C = pd.DataFrame(
        {
            "cluster": np.arange(K, dtype=int),
            "cells": size.astype(int),
            "marker_call": call,
            "top": top.to_numpy(),
            "top_score": srt[:, -1].round(3),
            "second": second.to_numpy(),
            "margin": margin.round(3),
            "two_lineages_ge_0p4": (srt[:, -2] >= 0.40),
        }
    )
    comp = pd.crosstab(obs[key], obs["broad_lineage"].astype(str), normalize="index").reindex(range(K), fill_value=0.0).round(3)
    C["author_majority"] = comp.idxmax(axis=1).to_numpy()
    C["author_majority_frac"] = comp.max(axis=1).to_numpy()
    src_ct = pd.crosstab(obs[key], obs["source"].astype(str), normalize="index").reindex(range(K), fill_value=0.0)
    C["top_source"] = src_ct.idxmax(axis=1).to_numpy()
    C["top_source_frac"] = src_ct.max(axis=1).round(3).to_numpy()
    C["mean_vote"] = obs.groupby(key)[key + "_vote"].mean().reindex(range(K), fill_value=0.0).round(3).to_numpy()

    C.to_csv(out / f"cluster_calls_{key}.tsv", sep="\t", index=False)
    F.round(3).assign(cluster=np.arange(K, dtype=int)).to_csv(out / f"cluster_marker_detection_{key}.tsv", sep="\t", index=False)
    E.round(3).assign(cluster=np.arange(K, dtype=int)).to_csv(out / f"cluster_marker_meanlog_{key}.tsv", sep="\t", index=False)
    score.round(3).assign(cluster=np.arange(K, dtype=int)).to_csv(out / f"cluster_lineage_scores_{key}.tsv", sep="\t", index=False)
    comp.to_csv(out / f"cluster_author_composition_{key}.tsv", sep="\t")
    pd.crosstab(obs[key], obs["scope"].astype(str)).reindex(range(K), fill_value=0).to_csv(out / f"cluster_scope_{key}.tsv", sep="\t")

    obs["marker_call"] = call[cl]
    pd.crosstab(obs["broad_lineage"].astype(str), obs["marker_call"]).to_csv(out / "author_vs_marker_call.tsv", sep="\t")
    obs.drop(columns=["total_counts"]).to_csv(out / "cell_clusters_private.tsv.gz", sep="\t")

    sc.tl.umap(S1, min_dist=0.3, random_state=args.seed1)
    pd.DataFrame(S1.obsm["X_umap"], index=obs.index[sub1], columns=["umap1", "umap2"]).assign(cluster=obs[key].to_numpy()[sub1]).to_csv(
        out / "umap_subsample_private.tsv.gz", sep="\t"
    )

    receipt = dict(
        cells=int(n),
        subsample=int(len(sub1)),
        resolutions={k: int(v) for k, v in res_counts.items()},
        finest=key,
        populated_clusters_finest=int(nonzero_cl.sum()),
        empty_after_vote_finest=int((~nonzero_cl).sum()),
        ambiguous_clusters=int((call == "ambiguous").sum()),
        stability=stability_rows,
        seconds=int(round(time.time() - t0)),
    )
    (out / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(C.to_string(index=False), flush=True)
    say("DONE", json.dumps(receipt))


if __name__ == "__main__":
    main()
