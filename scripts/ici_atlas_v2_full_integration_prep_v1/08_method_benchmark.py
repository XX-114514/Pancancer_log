"""scIB-style comparison of integration methods on a stratified subsample (Shi 2025 benchmarked on their own data before choosing).
stage embed (scanpy env): unintegrated PCA, Harmony batch=source, Harmony batch=library on the subsample
stage score (scvi env):   adds the scVI / scANVI latents of step 07 and runs scib-metrics (batch = source, label = author-derived broad lineage)
Caveat written into the output: scANVI saw the backbone labels during training, so its bio-conservation score is optimistic.
usage: 08_method_benchmark.py embed IN_H5AD OUT_DIR [--cap 1500] [--scopes backbone] [--threads 16]
       08_method_benchmark.py score MAP_DIR OUT_DIR"""
import sys, json, argparse, time, os
from pathlib import Path
p = argparse.ArgumentParser(); p.add_argument("stage"); p.add_argument("inp"); p.add_argument("out"); p.add_argument("--cap", type=int, default=1500)
p.add_argument("--scopes", default="backbone"); p.add_argument("--threads", type=int, default=16); p.add_argument("--seed", type=int, default=20261209)
a = p.parse_args(); out = Path(a.out); out.mkdir(parents=True, exist_ok=True); t0 = time.time()
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"): os.environ[v] = str(a.threads)
import numpy as np, pandas as pd, anndata as ad
if a.stage == "embed":
    import scanpy as sc, harmonypy as hm
    rng = np.random.default_rng(a.seed); B = ad.read_h5ad(a.inp, backed="r"); o = B.obs
    o = o[o.scope.isin(a.scopes.split(",")) & (o.broad_lineage.astype(str) != "Unlabelled")]
    pick = np.concatenate([d.index.to_numpy() if len(d) <= a.cap else rng.choice(d.index.to_numpy(), a.cap, replace=False) for _, d in o.groupby(["source", "broad_lineage"], observed=True)])
    pos = np.sort(B.obs_names.get_indexer(pick)); A = B[pos].to_memory(); A = A[:, A.var.hvg.to_numpy()].copy(); A.X = A.X.astype(np.float32)
    print("subsample", A.shape, A.obs.source.nunique(), "sources", flush=True)
    sc.pp.normalize_total(A, target_sum=1e4); sc.pp.log1p(A); sc.pp.pca(A, n_comps=50, zero_center=True, svd_solver="arpack", random_state=a.seed)
    lk = A.obs.library_key.astype(str); n = lk.map(lk.value_counts()).to_numpy(); A.obs["batch"] = np.where(n >= 30, lk, A.obs.source.astype(str) + "::small")
    emb = {"Unintegrated_PCA": A.obsm["X_pca"]}
    for name, key in (("Harmony_source", "source"), ("Harmony_library", "batch")):
        ho = hm.run_harmony(np.asarray(A.obsm["X_pca"], np.float64), A.obs[[key]].astype(str), [key], theta=2.0, lamb=1.0, max_iter_harmony=20, random_state=a.seed)
        Z = np.asarray(ho.Z_corr); emb[name] = (Z.T if Z.shape[0] != A.n_obs else Z).astype(np.float32); print(name, round(time.time() - t0), "s", flush=True)
    np.savez(out/"embeddings.npz", **emb); A.obs[["source", "library_key", "broad_lineage", "scope"]].astype(str).to_csv(out/"cells_private.tsv.gz", sep="\t")
else:
    from scib_metrics.benchmark import Benchmarker
    obs = pd.read_csv(out/"cells_private.tsv.gz", sep="\t", index_col=0, dtype=str); E = np.load(out/"embeddings.npz")
    A = ad.AnnData(np.zeros((len(obs), 1), np.float32), obs=obs); keys = []
    for k in E.files: A.obsm[k] = E[k]; keys.append(k)
    mp = Path(a.inp); order = pd.read_csv(mp/"cell_predictions_private.tsv.gz", sep="\t", usecols=[0]).iloc[:, 0].astype(str); idx = pd.Index(order).get_indexer(obs.index)
    if (idx >= 0).all():
        A.obsm["scANVI_backbone_map"] = np.load(mp/"X_scANVI.npy", mmap_mode="r")[idx]; keys.append("scANVI_backbone_map")
        Zs = np.load(mp/"X_scVI_backbone.npy", mmap_mode="r")
        if idx.max() < len(Zs): A.obsm["scVI_backbone"] = Zs[idx]; keys.append("scVI_backbone")
    else: print("step-07 latents do not cover the subsample; scoring PCA / Harmony only", flush=True)
    A.obsm["X_pca"] = A.obsm["Unintegrated_PCA"]
    bm = Benchmarker(A, batch_key="source", label_key="broad_lineage", embedding_obsm_keys=keys, pre_integrated_embedding_obsm_key="X_pca", n_jobs=a.threads)
    bm.benchmark(); R = bm.get_results(min_max_scale=False); R.to_csv(out/"scib_metrics.tsv", sep="\t"); print(R.to_string())
    json.dump(dict(cells=int(A.n_obs), sources=int(obs.source.nunique()), methods=keys, batch="source", label="author-derived broad lineage",
                   caveat="scANVI saw backbone labels in training; BBKNN, Scanorama and Seurat rPCA not run (not installed / graph-only output)", seconds=round(time.time() - t0)),
              open(out/"receipt.json", "w"), indent=1)
