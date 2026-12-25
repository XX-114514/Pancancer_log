#!/usr/bin/env python3
"""P1-1: Re-evaluate scIB integration benchmark on ICI Atlas v2 using UPDATED broad labels
(Option-A v3_broad_rebuilt & Stage-6 clean rescued L1_broad and L2_compartment, excluding qc_flag
and residual doublets), compared directly against legacy author broad_lineage.

Runs in `scvi` conda environment (`scib-metrics`).

Usage:
  73_p1_1_scib_updated_broad.py RUN_DIR OUT_DIR [--threads 16]
"""
import argparse, json, os, time
from pathlib import Path

p = argparse.ArgumentParser()
p.add_argument("run_dir")
p.add_argument("out_dir")
p.add_argument("--threads", type=int, default=16)
a = p.parse_args()

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[v] = str(a.threads)

import anndata as ad
import numpy as np
import pandas as pd
from scib_metrics.benchmark import Benchmarker


def main():
    os.umask(0o077)
    t0 = time.time()
    say = lambda *m: print(f"[{time.time()-t0:6.1f}s]", *m, flush=True)

    run = Path(a.run_dir)
    out = Path(a.out_dir) / "p1_1_scib_benchmark"
    out.mkdir(parents=True, exist_ok=True)

    bm_dir = run / "benchmark_v3"
    obs = pd.read_csv(bm_dir / "cells_private.tsv.gz", sep="\t", index_col=0, dtype=str)
    E = np.load(bm_dir / "embeddings.npz")
    say("Loaded benchmark_v3 subsample:", len(obs), "embeddings:", E.files)

    # Load scVI_backbone_v3 latent in exact backbone cell order
    bb_ord = pd.read_csv(run / "scvi_v3" / "backbone_cell_order_private.txt.gz", header=None)[0].astype(str)
    idx_bb = pd.Index(bb_ord).get_indexer(obs.index)
    assert (idx_bb >= 0).all(), f"Missing {(idx_bb < 0).sum()} benchmark cells in scvi_v3 backbone order!"
    Z_scvi = np.load(run / "scvi_v3" / "X_scVI_backbone.npy", mmap_mode="r")[idx_bb].astype(np.float32)

    # Join updated broad labels (Option-A v3_broad_rebuilt) + Stage-6 fine labels + v1_residual_doublet
    v3_b = pd.read_csv(
        run / "v3_broad_rebuilt" / "consensus_final" / "cell_broad_consensus_private.tsv.gz",
        sep="\t", index_col=0, usecols=lambda c: c in ("", "Unnamed: 0", "final_broad")
    )
    s6 = pd.read_csv(
        run / "stage6_fine" / "merged_atlas_v1" / "cell_atlas_fine_private.tsv.gz",
        sep="\t", index_col=0,
        usecols=lambda c: c in ("", "Unnamed: 0", "L1_broad", "L2_compartment", "L3_state", "stability_tier")
    )
    sc_dbl = pd.read_csv(
        run / "cell_scope_v3_private.tsv.gz", sep="\t", dtype={"cell_uid": str},
        keep_default_na=False, na_values=[""],
        usecols=["cell_uid", "source", "shard", "v1_residual_doublet"]
    )
    sc_dbl.index = (sc_dbl["source"] + "::" + sc_dbl["shard"] + "::" + sc_dbl["cell_uid"]).to_numpy()

    obs["final_broad_v3"] = v3_b["final_broad"].reindex(obs.index).fillna("NA").astype(str)
    obs["L1_stage6"] = s6["L1_broad"].reindex(obs.index).fillna("NA").astype(str)
    obs["L2_stage6"] = s6["L2_compartment"].reindex(obs.index).fillna("NA").astype(str)
    obs["stability_tier"] = s6["stability_tier"].reindex(obs.index).fillna("NA").astype(str)
    obs["is_v1_dbl"] = sc_dbl["v1_residual_doublet"].reindex(obs.index).fillna("").astype(str).str.lower().isin({"true", "1", "1.0"})

    # Library batch key (same pooling >=30 rule as benchmark embed)
    lk = obs["library_key"].astype(str)
    vc = lk.value_counts()
    obs["batch_lib"] = np.where(lk.map(vc) >= 30, lk, obs["source"].astype(str) + "::small")

    emb_map = {k: E[k].astype(np.float32) for k in E.files}
    emb_map["scVI_backbone_v3"] = Z_scvi
    keys = ["Unintegrated_PCA", "Harmony_source", "Harmony_library", "scVI_backbone_v3"]

    # Load legacy baseline for exact side-by-side table
    old_res = pd.read_csv(bm_dir / "scib_metrics_v3.tsv", sep="\t", index_col=0)
    old_clean = old_res.loc[keys].copy()
    old_clean.insert(0, "benchmark_setting", "0_legacy_author_broad_batch_source")
    old_clean.insert(1, "n_cells", len(obs))
    old_clean.insert(2, "n_labels", int(obs["broad_lineage"].nunique()))

    results_all = [old_clean.reset_index().rename(columns={"index": "Embedding"})]

    # Run updated benchmarks:
    # (1) Clean Stage-6 L1_broad (rescued NK/Plasma/etc., excluding qc_flag + v1_residual_doublet), batch=source
    # (2) Clean Stage-6 L2_compartment (19 fine compartments, excluding qc_flag + v1_residual_doublet), batch=source
    # (3) Clean Stage-6 L1_broad, batch=library
    clean_mask = (~obs["stability_tier"].eq("qc_flag")) & (~obs["is_v1_dbl"]) & (~obs["L1_stage6"].isin(["NA", "ambiguous", "unresolved"]))
    # Also ensure every L2 label has >= 20 cells for stable silhouette/NMI
    l2_vc = obs.loc[clean_mask, "L2_stage6"].value_counts()
    keep_l2 = set(l2_vc[l2_vc >= 20].index)
    l2_mask = clean_mask & obs["L2_stage6"].isin(keep_l2)

    configs = [
        ("1_stage6_L1_clean_batch_source", clean_mask, "source", "L1_stage6"),
        ("2_stage6_L2_clean_batch_source", l2_mask, "source", "L2_stage6"),
        ("3_stage6_L1_clean_batch_library", clean_mask, "batch_lib", "L1_stage6"),
    ]

    summary_meta = {
        "n_total_subsample": int(len(obs)),
        "n_clean_stage6": int(clean_mask.sum()),
        "n_qc_flag_removed": int((~clean_mask).sum()),
        "frac_qc_flag_removed": round(float((~clean_mask).mean()), 4),
        "agreement_legacy_vs_v3": round(float((obs["broad_lineage"] == obs["final_broad_v3"]).mean()), 4),
        "agreement_legacy_vs_stage6_L1_clean": round(float((obs.loc[clean_mask, "broad_lineage"] == obs.loc[clean_mask, "L1_stage6"]).mean()), 4),
        "runs": {},
    }

    for name, mask, bkey, lkey in configs:
        t_c = time.time()
        sub_obs = obs.loc[mask].copy()
        A = ad.AnnData(np.zeros((len(sub_obs), 1), dtype=np.float32), obs=sub_obs)
        for k in keys:
            A.obsm[k] = emb_map[k][mask.to_numpy()]
        A.obsm["X_pca"] = A.obsm["Unintegrated_PCA"]
        say(f"Running Benchmarker [{name}]: n={len(sub_obs)}, batch={bkey} ({sub_obs[bkey].nunique()}), label={lkey} ({sub_obs[lkey].nunique()})")
        bm = Benchmarker(
            A,
            batch_key=bkey,
            label_key=lkey,
            embedding_obsm_keys=keys,
            pre_integrated_embedding_obsm_key="X_pca",
            n_jobs=a.threads,
        )
        bm.benchmark()
        R = bm.get_results(min_max_scale=False)
        R.to_csv(out / f"scib_{name}.tsv", sep="\t")
        R_num = R.loc[keys].copy()
        R_num.insert(0, "benchmark_setting", name)
        R_num.insert(1, "n_cells", int(len(sub_obs)))
        R_num.insert(2, "n_labels", int(sub_obs[lkey].nunique()))
        results_all.append(R_num.reset_index().rename(columns={"index": "Embedding"}))
        summary_meta["runs"][name] = dict(
            n_cells=int(len(sub_obs)),
            batch_key=bkey,
            n_batches=int(sub_obs[bkey].nunique()),
            label_key=lkey,
            n_labels=int(sub_obs[lkey].nunique()),
            seconds=round(time.time() - t_c, 1),
        )
        say(f"Finished [{name}] in {time.time()-t_c:.1f}s")
        print(R.loc[keys, ["Batch correction", "Bio conservation", "Total"]].to_string(), flush=True)

    comb = pd.concat(results_all, ignore_index=True)
    comb.to_csv(out / "scib_updated_comparison_all.tsv", sep="\t", index=False)
    summary_meta["total_seconds"] = round(time.time() - t0, 1)
    (out / "receipt.json").write_text(json.dumps(summary_meta, indent=2))
    say("P1-1 UPDATED scIB BENCHMARK ALL DONE.")


if __name__ == "__main__":
    main()
