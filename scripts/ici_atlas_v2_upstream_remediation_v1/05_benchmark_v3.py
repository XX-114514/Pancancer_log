"""Stage A4b: scIB-metrics benchmark comparing Unintegrated_PCA, Harmony_source, Harmony_library,
and converged label-free scVI_backbone_v3 on a stratified backbone subsample.

stage embed (scanpy env): builds stratified backbone subsample + PCA + Harmony embeddings
stage score (scvi env):   joins X_scVI_backbone.npy and scores all embeddings with scib-metrics
"""
import argparse
import json
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["embed", "score"])
    ap.add_argument("inp")
    ap.add_argument("out_dir")
    ap.add_argument("--cap", type=int, default=1500)
    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument("--seed", type=int, default=20261217)
    args = ap.parse_args()

    for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
        os.environ[v] = str(args.threads)

    import anndata as ad

    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    if args.stage == "embed":
        import harmonypy as hm
        import scanpy as sc

        rng = np.random.default_rng(args.seed)
        B = ad.read_h5ad(args.inp, backed="r")
        o = B.obs
        o = o[(o["scope"] == "backbone") & (o["broad_lineage"].astype(str) != "Unlabelled")]
        pick = np.concatenate(
            [
                d.index.to_numpy() if len(d) <= args.cap else rng.choice(d.index.to_numpy(), args.cap, replace=False)
                for _, d in o.groupby(["source", "broad_lineage"], observed=True)
            ]
        )
        pos = np.sort(B.obs_names.get_indexer(pick))
        A = B[pos].to_memory()
        A = A[:, A.var["hvg"].to_numpy()].copy()
        A.X = A.X.astype(np.float32)
        print(f"[A4b-embed] subsample={A.shape}, sources={A.obs['source'].nunique()}", flush=True)

        sc.pp.normalize_total(A, target_sum=1e4)
        sc.pp.log1p(A)
        sc.pp.pca(A, n_comps=50, zero_center=True, svd_solver="arpack", random_state=args.seed)

        lk = A.obs["library_key"].astype(str)
        n_lib = lk.map(lk.value_counts()).to_numpy()
        A.obs["batch"] = np.where(n_lib >= 30, lk, A.obs["source"].astype(str) + "::small")

        emb = {"Unintegrated_PCA": A.obsm["X_pca"].astype(np.float32)}
        for name, key in (("Harmony_source", "source"), ("Harmony_library", "batch")):
            ho = hm.run_harmony(
                np.asarray(A.obsm["X_pca"], np.float64),
                A.obs[[key]].astype(str),
                [key],
                theta=2.0,
                lamb=1.0,
                max_iter_harmony=20,
                random_state=args.seed,
            )
            Z = np.asarray(ho.Z_corr)
            emb[name] = (Z.T if Z.shape[0] != A.n_obs else Z).astype(np.float32)
            print(f"[A4b-embed] {name} done ({round(time.time() - t0)}s)", flush=True)

        np.savez(out / "embeddings.npz", **emb)
        A.obs[["source", "library_key", "broad_lineage", "scope"]].astype(str).to_csv(out / "cells_private.tsv.gz", sep="\t")
        print(f"[A4b-embed] DONE ({round(time.time() - t0)}s)", flush=True)
    else:
        from scib_metrics.benchmark import Benchmarker

        obs = pd.read_csv(out / "cells_private.tsv.gz", sep="\t", index_col=0, dtype=str)
        E = np.load(out / "embeddings.npz")
        A = ad.AnnData(np.zeros((len(obs), 1), np.float32), obs=obs)
        keys = []
        for k in E.files:
            A.obsm[k] = E[k]
            keys.append(k)

        scvi_dir = Path(args.inp)
        order = pd.read_csv(scvi_dir / "backbone_cell_order_private.txt.gz", header=None)[0].astype(str)
        idx = pd.Index(order).get_indexer(obs.index)
        assert (idx >= 0).all(), f"Missing {(idx < 0).sum()} subsample cells from scVI backbone order"
        A.obsm["scVI_backbone_v3"] = np.load(scvi_dir / "X_scVI_backbone.npy", mmap_mode="r")[idx]
        keys.append("scVI_backbone_v3")
        A.obsm["X_pca"] = A.obsm["Unintegrated_PCA"]

        bm = Benchmarker(
            A,
            batch_key="source",
            label_key="broad_lineage",
            embedding_obsm_keys=keys,
            pre_integrated_embedding_obsm_key="X_pca",
            n_jobs=args.threads,
        )
        bm.benchmark()
        R = bm.get_results(min_max_scale=False)
        R.to_csv(out / "scib_metrics_v3.tsv", sep="\t")
        print(R.to_string(), flush=True)

        receipt = dict(
            cells=int(A.n_obs),
            sources=int(obs["source"].nunique()),
            methods=keys,
            batch="source",
            label="author-derived broad lineage (evaluation only; scVI_backbone_v3 is strictly label-free)",
            seconds=round(time.time() - t0, 1),
        )
        (out / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
        print("[A4b-score] DONE", flush=True)


if __name__ == "__main__":
    main()
