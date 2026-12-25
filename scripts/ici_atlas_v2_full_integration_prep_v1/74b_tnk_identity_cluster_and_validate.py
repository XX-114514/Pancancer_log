#!/usr/bin/env python3
"""P1-3 (Step B): Cluster the G-35-purified T/NK Identity scVI + Harmony manifolds, compute
UNBIASED stability metrics (fixing Codex P0-2: separate raw-Leiden seed ARI, kNN smoothing
consistency, independent subsample post-vote ARI, and cross-embedding Harmony recall),
export cluster review tables with G-36 absolute marker positivity + CD4/CD8 single-positive
purity + CellTypist + R4 + G-18 source bias, and (in `finalize`) apply curated `identity_node`
labels decoupled from 10 orthogonal continuous functional state programs + transient state flags.

Usage:
  74b_tnk_identity_cluster_and_validate.py cluster  RUN_DIR ID_DIR
  74b_tnk_identity_cluster_and_validate.py finalize RUN_DIR ID_DIR LABELS_TSV
"""
import argparse, json, os, time
from pathlib import Path

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[v] = "8"

import anndata as ad
import numpy as np
import pandas as pd
import pynndescent
import scipy.sparse as sp
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score


def stratified_subsample(sources: np.ndarray, n_target: int, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    uniq, counts = np.unique(sources, return_counts=True)
    # Proportional with floor so rare sources are represented
    n_tot = len(sources)
    if n_tot <= n_target:
        return np.arange(n_tot, dtype=np.int64)
    picks = []
    min_per = min(3000, n_target // max(len(uniq), 1))
    rem_target = n_target
    alloc = {}
    for s, c in zip(uniq, counts):
        alloc[s] = min(int(c), min_per)
    used = sum(alloc.values())
    left = max(0, n_target - used)
    extra_pool = {s: max(0, int(c) - alloc[s]) for s, c in zip(uniq, counts)}
    tot_extra = sum(extra_pool.values())
    for s, cap in extra_pool.items():
        if tot_extra > 0 and cap > 0:
            alloc[s] += int(round(left * (cap / tot_extra)))
    for s in uniq:
        idx = np.flatnonzero(sources == s)
        take = min(len(idx), alloc[s])
        if take > 0:
            picks.append(rng.choice(idx, take, replace=False))
    return np.sort(np.concatenate(picks))


def run_leiden_on_latent(Z_sub: np.ndarray, resolutions=(1.0, 2.0), seed: int = 20261223, k: int = 15):
    import scanpy as sc
    A = ad.AnnData(np.zeros((len(Z_sub), 1), dtype=np.float32))
    A.obsm["X_emb"] = Z_sub.astype(np.float32)
    sc.pp.neighbors(A, use_rep="X_emb", n_neighbors=k, random_state=seed)
    out = {}
    for r in resolutions:
        key = f"leiden_r{r}"
        sc.tl.leiden(A, resolution=r, key_added=key, random_state=seed, flavor="igraph", n_iterations=2)
        out[key] = A.obs[key].astype(str).to_numpy()
    return out


def build_knn_index_and_query(Z_ref: np.ndarray, Z_all: np.ndarray, k: int = 15, seed: int = 20261223, chunk: int = 500000) -> np.ndarray:
    idx = pynndescent.NNDescent(Z_ref, n_neighbors=min(30, len(Z_ref) - 1), random_state=seed, n_jobs=8)
    idx.prepare()
    n = len(Z_all)
    nb = np.empty((n, k), dtype=np.int32)
    for s in range(0, n, chunk):
        e = min(n, s + chunk)
        nb[s:e] = idx.query(Z_all[s:e], k=k)[0]
    return nb


def vote_from_nbrs(nb: np.ndarray, labels_ref: np.ndarray) -> np.ndarray:
    uniq, inv = np.unique(labels_ref, return_inverse=True)
    n_cls = len(uniq)
    n, k = nb.shape
    votes = np.zeros((n, n_cls), dtype=np.int16)
    rows = np.arange(n)
    for j in range(k):
        np.add.at(votes, (rows, inv[nb[:, j]]), 1)
    return uniq[votes.argmax(axis=1)]


def do_cluster(run: Path, id_dir: Path, n_sub: int = 300000):
    t0 = time.time()
    say = lambda *m: print(f"[74b-cl {time.time()-t0:6.1f}s]", *m, flush=True)
    cdir = id_dir / "clusters"
    cdir.mkdir(parents=True, exist_ok=True)

    A = ad.read_h5ad(id_dir / "counts_tnk_identity.h5ad", backed="r")
    cell_ord = pd.read_csv(id_dir / "scvi_identity" / "cell_order_private.txt.gz", header=None)[0].astype(str)
    Z_scvi = np.load(id_dir / "scvi_identity" / "X_scVI_tnk_identity.npy").astype(np.float32)
    assert len(cell_ord) == len(Z_scvi), (len(cell_ord), len(Z_scvi))

    h_ord = pd.read_csv(id_dir / "harmony_identity" / "cell_order_private.txt.gz", header=None)[0].astype(str)
    Z_harm = np.load(id_dir / "harmony_identity" / "X_harmony_tnk_identity.npy").astype(np.float32)
    assert (cell_ord.to_numpy() == h_ord.to_numpy()).all(), "scVI and Harmony cell orders differ!"

    obs = A.obs.loc[cell_ord].copy()
    sources = obs["source"].astype(str).to_numpy()
    say(f"Loaded latents: scVI={Z_scvi.shape}, Harmony={Z_harm.shape}, sources={len(np.unique(sources))}")

    # 1. Primary stratified subsample S1 -> Leiden r=1.0, 2.0 (seed1) + seed2 for UNBIASED raw-Leiden ARI
    s1 = stratified_subsample(sources, n_sub, seed=20261223)
    res_s1 = run_leiden_on_latent(Z_scvi[s1], resolutions=(1.0, 2.0), seed=20261223, k=15)
    res_s1_seed2 = run_leiden_on_latent(Z_scvi[s1], resolutions=(2.0,), seed=20261224, k=15)
    raw_seed_ari = float(adjusted_rand_score(res_s1["leiden_r2.0"], res_s1_seed2["leiden_r2.0"]))
    raw_seed_nmi = float(normalized_mutual_info_score(res_s1["leiden_r2.0"], res_s1_seed2["leiden_r2.0"]))
    say(f"Unbiased raw Leiden r=2.0 seed1 vs seed2 on S1 ({len(s1)} cells): ARI={raw_seed_ari:.4f}, NMI={raw_seed_nmi:.4f}")

    # Transfer S1 r=1.0 and r=2.0 to all cells via fast pynndescent NNDescent (reused index!)
    nb_s1 = build_knn_index_and_query(Z_scvi[s1], Z_scvi, k=15, seed=20261223)
    cl_r1 = vote_from_nbrs(nb_s1, res_s1["leiden_r1.0"])
    cl_r2 = vote_from_nbrs(nb_s1, res_s1["leiden_r2.0"])
    del nb_s1
    knn_smooth_agree = float((cl_r2[s1] == res_s1["leiden_r2.0"]).mean())
    knn_smooth_ari = float(adjusted_rand_score(res_s1["leiden_r2.0"], cl_r2[s1]))
    say(f"kNN vote smoothing on S1 (raw vs post-vote): agreement={knn_smooth_agree:.4f}, ARI={knn_smooth_ari:.4f}")

    # 2. Second independent stratified subsample S2 -> Leiden r=2.0 -> kNN vote to all cells -> unbiased post-vote ARI!
    s2 = stratified_subsample(sources, n_sub, seed=20261299)
    res_s2 = run_leiden_on_latent(Z_scvi[s2], resolutions=(2.0,), seed=20261299, k=15)
    nb_s2 = build_knn_index_and_query(Z_scvi[s2], Z_scvi, k=15, seed=20261299)
    cl_r2_s2 = vote_from_nbrs(nb_s2, res_s2["leiden_r2.0"])
    del nb_s2
    post_vote_ari = float(adjusted_rand_score(cl_r2, cl_r2_s2))
    post_vote_nmi = float(normalized_mutual_info_score(cl_r2, cl_r2_s2))
    say(f"Independent S1 vs S2 post-vote full-3.08M ARI={post_vote_ari:.4f}, NMI={post_vote_nmi:.4f}")

    # 3. Harmony comparator clustering (r=1.5, r=2.0 on S1 -> transfer to all cells via single reused NNDescent!)
    res_h = run_leiden_on_latent(Z_harm[s1], resolutions=(1.5, 2.0), seed=20261223, k=15)
    nb_h = build_knn_index_and_query(Z_harm[s1], Z_harm, k=15, seed=20261223)
    cl_h_r15 = vote_from_nbrs(nb_h, res_h["leiden_r1.5"])
    cl_h_r20 = vote_from_nbrs(nb_h, res_h["leiden_r2.0"])
    del nb_h
    harm_vs_scvi_ari = float(adjusted_rand_score(cl_r2, cl_h_r20))
    say(f"Harmony r=2.0 vs scVI r=2.0 cluster ARI={harm_vs_scvi_ari:.4f}")

    # Save cell cluster assignments
    cl_df = pd.DataFrame({
        "leiden_r1.0": cl_r1,
        "leiden_r2.0": cl_r2,
        "leiden_r2.0_sub2": cl_r2_s2,
        "harmony_r1.5": cl_h_r15,
        "harmony_r2.0": cl_h_r20,
    }, index=pd.Index(cell_ord, name="cell_id"))
    cl_df.to_csv(cdir / "cell_identity_clusters_private.tsv.gz", sep="\t")

    ari_summary = dict(
        n_cells=int(len(cell_ord)),
        n_subsample=int(len(s1)),
        n_clusters_r1=int(len(np.unique(cl_r1))),
        n_clusters_r2=int(len(np.unique(cl_r2))),
        n_clusters_harmony_r2=int(len(np.unique(cl_h_r20))),
        unbiased_raw_leiden_seed1_vs_seed2_ARI=round(raw_seed_ari, 4),
        unbiased_raw_leiden_seed1_vs_seed2_NMI=round(raw_seed_nmi, 4),
        knn_vote_smoothing_S1_agreement=round(knn_smooth_agree, 4),
        knn_vote_smoothing_S1_ARI=round(knn_smooth_ari, 4),
        independent_S1_vs_S2_post_vote_full_ARI=round(post_vote_ari, 4),
        independent_S1_vs_S2_post_vote_full_NMI=round(post_vote_nmi, 4),
        harmony_vs_scvi_r2_cluster_ARI=round(harm_vs_scvi_ari, 4),
    )
    (cdir / "tnk_identity_stability_ari.json").write_text(json.dumps(ari_summary, indent=2))
    say("Saved stability metrics:", json.dumps(ari_summary))

    # 4. Compute exact G-36 marker positivity, CD4/CD8 single-pos purity, CellTypist/R4, G-18 source bias per r=2.0 cluster!
    review_markers = [
        "CD3D", "CD3E", "CD4", "CD40LG", "CD8A", "CD8B",
        "FOXP3", "IL2RA", "IKZF2", "CCR8",
        "SLC4A10", "KLRB1", "ZBTB16",
        "TRDC", "TRGC1", "TRGC2", "TRDV1", "TRDV2", "TRGV9",
        "TYROBP", "FCGR3A", "NCAM1", "KLRD1", "KLRF1", "XCL1", "KLRC1", "KLRC2", "KIT", "IL1R1",
        "CCR7", "SELL", "TCF7", "IL7R", "GZMK", "GZMB", "PRF1", "FGFBP2", "ZNF683", "ITGAE",
        "PDCD1", "HAVCR2", "LAG3", "TOX", "ENTPD1", "CXCL13", "ISG15", "MKI67", "HSPA1A",
        "MS4A1", "LYZ", "EPCAM", "COL1A1",
    ]
    vsym = pd.Index(A.var["gene_symbol"].astype(str))
    present_m = [g for g in review_markers if g in vsym]
    cidx = np.array([int(np.flatnonzero(vsym == g)[0]) for g in present_m], dtype=np.int32)

    # Map cell_ord positions in A
    a_pos = pd.Index(A.obs_names).get_indexer(cell_ord)
    assert (a_pos >= 0).all()

    # Stream marker columns in chunks to keep RAM tiny
    det_chunks = []
    for s in range(0, len(a_pos), 300000):
        e = min(len(a_pos), s + 300000)
        # Ensure sorted slice if monotonic
        sub_p = a_pos[s:e]
        if len(sub_p) > 1 and (np.diff(sub_p) == 1).all():
            X_ch = sp.csr_matrix(A.X[int(sub_p[0]):int(sub_p[-1]) + 1])[:, cidx]
        else:
            X_ch = sp.csr_matrix(A.X[sub_p])[:, cidx]
        det_chunks.append((X_ch > 0).toarray().astype(np.uint8))
    D = np.vstack(det_chunks)
    del det_chunks
    say("Extracted marker detection matrix:", D.shape)

    # Load CellTypist-Low & R4 & old Stage-6 labels for comparison!
    v3_ct = pd.read_csv(
        run / "v3_broad_rebuilt" / "consensus_final" / "cell_broad_consensus_private.tsv.gz",
        sep="\t", index_col=0, usecols=lambda c: c in ("", "Unnamed: 0", "Immune_All_Low")
    )
    ct_low = v3_ct["Immune_All_Low"].reindex(cell_ord).fillna("NA").astype(str).to_numpy()

    s6_old = pd.read_csv(
        run / "stage6_fine" / "merged_atlas_v1" / "cell_atlas_fine_private.tsv.gz",
        sep="\t", index_col=0, usecols=lambda c: c in ("", "Unnamed: 0", "L2_compartment", "L3_state")
    )
    old_l3 = s6_old["L3_state"].reindex(cell_ord).fillna("NA").astype(str).to_numpy()

    # Check if R4 transfer exists in v4_t_nk (or optional R4_FALLBACK_PATH env var)
    r4_path = run / "stage6_fine" / "v4_t_nk" / "clusters" / "cell_r4_private.tsv.gz"
    if not r4_path.exists():
        env_r4 = os.environ.get("R4_FALLBACK_PATH", "").strip()
        alt_r4 = Path(env_r4) if env_r4 else None
        r4_path = alt_r4 if (alt_r4 is not None and alt_r4.exists()) else None
    r4_lbl = np.full(len(cell_ord), "NA", dtype=object)
    if r4_path is not None and r4_path.exists():
        r4_df = pd.read_csv(r4_path, sep="\t", index_col=0)
        rc = [c for c in r4_df.columns if "label" in c.lower() or "pred" in c.lower()][0]
        r4_lbl = r4_df[rc].reindex(cell_ord).fillna("NA").astype(str).to_numpy()

    i_cd4 = present_m.index("CD4")
    i_cd8a = present_m.index("CD8A")
    i_cd8b = present_m.index("CD8B")
    cd4_p = D[:, i_cd4] > 0
    cd8_p = (D[:, i_cd8a] > 0) | (D[:, i_cd8b] > 0)
    cd4_only = cd4_p & (~cd8_p)
    cd8_only = cd8_p & (~cd4_p)
    dp = cd4_p & cd8_p
    dn = (~cd4_p) & (~cd8_p)

    # Summarize every leiden_r2.0 cluster
    rows = []
    for cid in sorted(np.unique(cl_r2), key=lambda x: int(x) if x.isdigit() else 999999):
        m = cl_r2 == cid
        n = int(m.sum())
        c4o = float(cd4_only[m].mean())
        c8o = float(cd8_only[m].mean())
        c4_sh = c4o / max(c4o + c8o, 1e-9)
        scnt = pd.Series(sources[m]).value_counts()
        fr = scnt.to_numpy(dtype=float) / n
        n_eff = float(1.0 / np.sum(fr ** 2))
        ct_vc = pd.Series(ct_low[m]).value_counts()
        r4_vc = pd.Series(r4_lbl[m]).value_counts()
        old_vc = pd.Series(old_l3[m]).value_counts()
        row = dict(
            cluster=str(cid),
            cells=n,
            top_source=str(scnt.index[0]),
            top_source_frac=round(float(fr[0]), 4),
            flag_g18_ge50=bool(fr[0] >= 0.50),
            n_eff_sources=round(n_eff, 2),
            cd4_only=round(c4o, 4),
            cd8_only=round(c8o, 4),
            cd4_cd8_dp=round(float(dp[m].mean()), 4),
            cd4_cd8_dn=round(float(dn[m].mean()), 4),
            cd4_share_of_singlepos=round(c4_sh, 4),
            top_ct_low=f"{ct_vc.index[0]}({ct_vc.iloc[0]/n:.2f})" if len(ct_vc) else "NA",
            top2_ct_low=f"{ct_vc.index[1]}({ct_vc.iloc[1]/n:.2f})" if len(ct_vc) > 1 else "",
            top_r4=f"{r4_vc.index[0]}({r4_vc.iloc[0]/n:.2f})" if len(r4_vc) else "NA",
            top_old_stage6="; ".join(f"{k}({v/n:.2f})" for k, v in old_vc.head(3).items()),
        )
        for j, g in enumerate(present_m):
            row[g] = round(float(D[m, j].mean()), 3)
        rows.append(row)

    rev_df = pd.DataFrame(rows)
    rev_df.to_csv(cdir / "tnk_identity_cluster_review_r2.0.tsv", sep="\t", index=False)
    say(f"Wrote tnk_identity_cluster_review_r2.0.tsv ({len(rev_df)} clusters). DONE.")


def do_finalize(run: Path, id_dir: Path, labels_tsv: Path):
    t0 = time.time()
    say = lambda *m: print(f"[74b-fin {time.time()-t0:6.1f}s]", *m, flush=True)
    fdir = id_dir / "final_identity"
    fdir.mkdir(parents=True, exist_ok=True)

    A = ad.read_h5ad(id_dir / "counts_tnk_identity.h5ad", backed="r")
    cl_df = pd.read_csv(id_dir / "clusters" / "cell_identity_clusters_private.tsv.gz", sep="\t", index_col=0, dtype=str)
    lmap_df = pd.read_csv(labels_tsv, sep="\t", dtype=str)
    assert lmap_df["cluster"].is_unique
    cl_set = set(cl_df["leiden_r2.0"].unique())
    map_set = set(lmap_df["cluster"].unique())
    assert cl_set == map_set, f"Cluster map mismatch: missing={cl_set - map_set}, extra={map_set - cl_set}"

    id_map = dict(zip(lmap_df["cluster"], lmap_df["identity_node"]))
    ev_map = dict(zip(lmap_df["cluster"], lmap_df["evidence_grade"]))
    note_map = dict(zip(lmap_df["cluster"], lmap_df["rationale"]))

    cell_ids = cl_df.index
    obs = A.obs.loc[cell_ids].copy()
    id_node = cl_df["leiden_r2.0"].map(id_map).to_numpy()
    ev_grade = cl_df["leiden_r2.0"].map(ev_map).to_numpy()

    # Load old Stage-6 state_node & CellTypist-Low
    s6_old = pd.read_csv(
        run / "stage6_fine" / "merged_atlas_v1" / "cell_atlas_fine_private.tsv.gz",
        sep="\t", index_col=0, usecols=lambda c: c in ("", "Unnamed: 0", "L2_compartment", "L3_state")
    )
    old_l3 = s6_old["L3_state"].reindex(cell_ids).fillna("NA").astype(str).to_numpy()
    v3_ct = pd.read_csv(
        run / "v3_broad_rebuilt" / "consensus_final" / "cell_broad_consensus_private.tsv.gz",
        sep="\t", index_col=0, usecols=lambda c: c in ("", "Unnamed: 0", "Immune_All_Low")
    )
    ct_low = v3_ct["Immune_All_Low"].reindex(cell_ids).fillna("NA").astype(str).to_numpy()

    # 1. Compute 10 orthogonal continuous functional state program scores (single-cell log1p CP10K mean, G-33 mask-aware!)
    progs = json.loads(A.uns["continuous_programs"])
    vsym = pd.Index(A.var["gene_symbol"].astype(str))
    m_sh = A.varm["measured_in_shard"]  # (n_vars, n_shards)
    sh_names = list(A.uns["shard_names"])
    sh_to_j = {s: j for j, s in enumerate(sh_names)}
    ptr_codes = np.array([sh_to_j.get(p, -1) for p in obs["pointer"].astype(str)], dtype=np.int32)

    all_prog_genes = sorted({g for gs in progs.values() for g in gs} | {"CD4", "CD8A", "CD8B", "CD3D", "CD3E", "FOXP3", "SLC4A10", "TRDC", "TYROBP", "FCGR3A", "XCL1", "KIT"})
    present_pg = [g for g in all_prog_genes if g in vsym]
    pg_idx = np.array([int(np.flatnonzero(vsym == g)[0]) for g in present_pg], dtype=np.int32)
    pg_pos = {g: j for j, g in enumerate(present_pg)}
    # Shard measurement mask for present_pg: (len(present_pg), n_shards)
    pg_mask_sh = m_sh[pg_idx, :]

    # Compute library size on A (note: use n_genes/total_counts from cell_scope_v3 for exact CP10K!)
    sc_tot = pd.read_csv(
        run / "cell_scope_v3_private.tsv.gz", sep="\t", dtype={"cell_uid": str},
        usecols=["cell_uid", "source", "shard", "total_counts"]
    )
    sc_tot.index = (sc_tot["source"] + "::" + sc_tot["shard"] + "::" + sc_tot["cell_uid"]).to_numpy()
    tot_counts = pd.to_numeric(sc_tot["total_counts"].reindex(cell_ids), errors="coerce").fillna(1000.0).clip(lower=1.0).to_numpy(dtype=np.float32)

    a_pos = pd.Index(A.obs_names).get_indexer(cell_ids)
    prog_names = list(progs.keys())
    scores = np.full((len(cell_ids), len(prog_names)), np.nan, dtype=np.float32)
    id_marker_det = np.zeros((len(cell_ids), 12), dtype=np.uint8)
    chk_genes = ["CD4", "CD8A", "CD8B", "CD3D", "CD3E", "FOXP3", "SLC4A10", "TRDC", "TYROBP", "FCGR3A", "XCL1", "KIT"]
    chk_j = [pg_pos[g] for g in chk_genes]

    for s in range(0, len(a_pos), 300000):
        e = min(len(a_pos), s + 300000)
        sub_p = a_pos[s:e]
        if len(sub_p) > 1 and (np.diff(sub_p) == 1).all():
            X_ch = sp.csr_matrix(A.X[int(sub_p[0]):int(sub_p[-1]) + 1])[:, pg_idx].toarray().astype(np.float32)
        else:
            X_ch = sp.csr_matrix(A.X[sub_p])[:, pg_idx].toarray().astype(np.float32)
        id_marker_det[s:e] = (X_ch[:, chk_j] > 0).astype(np.uint8)
        # log1p(CP10K)
        X_ch = np.log1p(X_ch * (1e4 / tot_counts[s:e, None]))
        p_ch = ptr_codes[s:e]
        for pi, pname in enumerate(prog_names):
            js = [pg_pos[g] for g in progs[pname] if g in pg_pos]
            if not js:
                continue
            vals = X_ch[:, js]
            # G-33 mask: zero out unmeasured entries & divide by measured count!
            meas = pg_mask_sh[js, :][:, np.clip(p_ch, 0, len(sh_names) - 1)].T.astype(np.float32)
            denom = meas.sum(axis=1)
            scores[s:e, pi] = np.where(denom > 0, (vals * meas).sum(axis=1) / np.maximum(denom, 1.0), np.nan)
    say("Computed 10 orthogonal G-33 mask-aware continuous state scores.")

    # Transient state overlay flags (strictly orthogonal to identity_node!)
    p_idx = {k: i for i, k in enumerate(prog_names)}
    sc_prolif = scores[:, p_idx["cell_cycle_prolif"]]
    sc_isg = scores[:, p_idx["interferon_ISG"]]
    sc_stress = scores[:, p_idx["stress_HSP_IEG"]]
    # Conservative high-program thresholds (95th percentile or explicit log1p threshold)
    thr_prolif = max(float(np.nanquantile(sc_prolif, 0.96)), 0.50)
    thr_isg = max(float(np.nanquantile(sc_isg, 0.95)), 1.00)
    thr_stress = max(float(np.nanquantile(sc_stress, 0.95)), 1.20)
    flag_prolif = sc_prolif >= thr_prolif
    flag_isg = sc_isg >= thr_isg
    flag_stress = sc_stress >= thr_stress

    # 2. Nested within-identity secondary state_node (preserving biological state labels cleanly scoped INSIDE identity_node!)
    sc_tex = scores[:, p_idx["terminal_exhaustion"]]
    sc_gzmk = scores[:, p_idx["pre_exhaustion_GZMK"]]
    sc_cyto = scores[:, p_idx["cytotoxic_effector"]]
    sc_naive = scores[:, p_idx["naive_central_memory"]]
    sc_trm = scores[:, p_idx["tissue_residency"]]
    sc_tph = scores[:, p_idx["CD4_Tph_CXCL13"]]

    state_node = np.empty(len(cell_ids), dtype=object)
    # Assign clean within-identity discrete state using old Stage-6 state where identity matches, else orthogonal score-based state
    for i in range(len(cell_ids)):
        idn = id_node[i]
        ol3 = old_l3[i]
        if idn == "CD8_ab":
            if ol3 in ("CD8_Tex", "CD8_Tex_GZMK", "CD8_Tem_GZMK", "CD8_Temra", "CD8_Trm", "CD8_Tn", "CD8_NKlike"):
                state_node[i] = ol3
            else:
                # Reclaimed from previously mixed CD4_Tn / CD4_Tcm_Tm / prolif / ISG / T_memory_mixed!
                if sc_tex[i] >= 0.45:
                    state_node[i] = "CD8_Tex_reclaimed"
                elif sc_naive[i] >= 0.65 and sc_cyto[i] < 0.50:
                    state_node[i] = "CD8_Tn_reclaimed"
                elif sc_cyto[i] >= 0.90:
                    state_node[i] = "CD8_Temra_reclaimed"
                elif sc_gzmk[i] >= 0.35:
                    state_node[i] = "CD8_Tem_GZMK_reclaimed"
                else:
                    state_node[i] = "CD8_Tcm_Tm_reclaimed"
        elif idn == "CD4_conv":
            if ol3 in ("CD4_Tph_CXCL13", "CD4_Tn", "CD4_Tcm_Tm"):
                state_node[i] = ol3
            else:
                if sc_tph[i] >= 0.40:
                    state_node[i] = "CD4_Tph_CXCL13_reclaimed"
                elif sc_naive[i] >= 0.70:
                    state_node[i] = "CD4_Tn_reclaimed"
                else:
                    state_node[i] = "CD4_Tcm_Tm_reclaimed"
        elif idn == "CD4_Treg":
            state_node[i] = "CD4_Treg"
        elif idn == "MAIT":
            state_node[i] = "MAIT"
        elif idn == "gdT":
            state_node[i] = "gdT"
        elif idn == "NK_CD56dim":
            state_node[i] = "NK_CD56dim"
        elif idn == "NK_CD56bright":
            state_node[i] = "NK_CD56bright"
        elif idn == "ILC":
            state_node[i] = "ILC"
        else:
            state_node[i] = idn

    # 3. Validate rebuilt identity_node: CD4/CD8 purity, Harmony cross-embedding recall, S2 subsample recall, 16-source LOSO!
    cd4_p = id_marker_det[:, 0] > 0
    cd8_p = (id_marker_det[:, 1] > 0) | (id_marker_det[:, 2] > 0)
    cd4_o = cd4_p & (~cd8_p)
    cd8_o = cd8_p & (~cd4_p)
    sources = obs["source"].astype(str).to_numpy()

    def majority_back_recall(alt_clusters: np.ndarray, true_labels: np.ndarray):
        ct = pd.crosstab(alt_clusters, true_labels)
        maj = ct.idxmax(axis=1).to_dict()
        pred = pd.Series(alt_clusters).map(maj).to_numpy()
        rec = {}
        for lbl in sorted(np.unique(true_labels)):
            m = true_labels == lbl
            rec[lbl] = float((pred[m] == lbl).mean())
        return rec, float((pred == true_labels).mean())

    h_rec_r15, h_tot_r15 = majority_back_recall(cl_df["harmony_r1.5"].to_numpy(), id_node)
    h_rec_r20, h_tot_r20 = majority_back_recall(cl_df["harmony_r2.0"].to_numpy(), id_node)
    s2_rec, s2_tot = majority_back_recall(cl_df["leiden_r2.0_sub2"].to_numpy(), id_node)

    # 16-source LOSO marker profile correlation per identity_node
    id_val_rows = []
    for lbl in sorted(np.unique(id_node)):
        m = id_node == lbl
        n = int(m.sum())
        c4o = float(cd4_o[m].mean())
        c8o = float(cd8_o[m].mean())
        c4sh = c4o / max(c4o + c8o, 1e-9)
        scnt = pd.Series(sources[m]).value_counts()
        fr = scnt.to_numpy(dtype=float) / n
        n_eff = float(1.0 / np.sum(fr ** 2))
        # LOSO: correlation of 12-marker detection profile leaving out each source with >=50 cells
        full_vec = id_marker_det[m].mean(axis=0)
        loso_corrs = []
        for s_out, cnt in scnt.items():
            if cnt >= 50 and (n - cnt) >= 50:
                v_out = id_marker_det[m & (sources != s_out)].mean(axis=0)
                if np.std(full_vec) > 0 and np.std(v_out) > 0:
                    loso_corrs.append(float(np.corrcoef(full_vec, v_out)[0, 1]))
        ct_vc = pd.Series(ct_low[m]).value_counts()
        id_val_rows.append(dict(
            identity_node=lbl,
            cells=n,
            n_sources_ge50=int((scnt >= 50).sum()),
            top_source=str(scnt.index[0]),
            top_source_frac=round(float(fr[0]), 4),
            flag_g18_ge50=bool(fr[0] >= 0.50),
            n_eff_sources=round(n_eff, 2),
            cd4_only=round(c4o, 4),
            cd8_only=round(c8o, 4),
            cd4_share_of_singlepos=round(c4sh, 4),
            harmony_r15_recall=round(h_rec_r15.get(lbl, 0.0), 4),
            harmony_r20_recall=round(h_rec_r20.get(lbl, 0.0), 4),
            subsample2_recall=round(s2_rec.get(lbl, 0.0), 4),
            loso_min_marker_r=round(min(loso_corrs), 4) if loso_corrs else np.nan,
            frac_prolif_flag=round(float(flag_prolif[m].mean()), 4),
            frac_isg_flag=round(float(flag_isg[m].mean()), 4),
            frac_stress_flag=round(float(flag_stress[m].mean()), 4),
            top_ct_low=f"{ct_vc.index[0]}({ct_vc.iloc[0]/n:.2f})" if len(ct_vc) else "NA",
            **{f"det_{g}": round(float(id_marker_det[m, j].mean()), 3) for j, g in enumerate(chk_genes)},
        ))
    val_df = pd.DataFrame(id_val_rows).sort_values("cells", ascending=False)
    val_df.to_csv(fdir / "tnk_rebuilt_identity_validation.tsv", sep="\t", index=False)
    print(val_df[["identity_node", "cells", "cd4_share_of_singlepos", "harmony_r20_recall", "subsample2_recall", "loso_min_marker_r", "frac_prolif_flag", "frac_isg_flag"]].to_string(index=False), flush=True)

    # Crosstab old Stage-6 state vs rebuilt identity_node
    ct_old_new = pd.crosstab(pd.Series(old_l3, name="old_stage6_L3"), pd.Series(id_node, name="rebuilt_identity_node"))
    ct_old_new.to_csv(fdir / "crosstab_old_stage6_vs_rebuilt_identity.tsv", sep="\t")

    # Save full per-cell rebuilt T/NK identity + orthogonal state scores + flags!
    out_cell = pd.DataFrame({
        "identity_cluster_r2": cl_df["leiden_r2.0"].to_numpy(),
        "identity_node": id_node,
        "identity_evidence_grade": ev_grade,
        "state_node": state_node,
        "flag_proliferating": flag_prolif.astype(np.uint8),
        "flag_ISG_high": flag_isg.astype(np.uint8),
        "flag_stress_high": flag_stress.astype(np.uint8),
    }, index=cell_ids)
    for pi, pname in enumerate(prog_names):
        out_cell[f"prog_{pname}"] = np.round(scores[:, pi], 4)
    out_cell.to_csv(fdir / "cell_tnk_rebuilt_identity_and_states_private.tsv.gz", sep="\t")

    json.dump(dict(
        cells=int(len(cell_ids)),
        harmony_r15_overall_recall=round(h_tot_r15, 4),
        harmony_r20_overall_recall=round(h_tot_r20, 4),
        subsample2_overall_recall=round(s2_tot, 4),
        flag_thresholds=dict(prolif=round(thr_prolif, 4), isg=round(thr_isg, 4), stress=round(thr_stress, 4)),
        seconds=round(time.time() - t0, 1),
    ), open(fdir / "finalize_receipt.json", "w"), indent=2)
    say("P1-3 FINALIZE DONE.")


def main():
    os.umask(0o077)
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="cmd", required=True)
    pc = sub.add_parser("cluster")
    pc.add_argument("run_dir")
    pc.add_argument("id_dir")
    pc.add_argument("--sub", type=int, default=300000)

    pf = sub.add_parser("finalize")
    pf.add_argument("run_dir")
    pf.add_argument("id_dir")
    pf.add_argument("labels_tsv")

    a = p.parse_args()
    if a.cmd == "cluster":
        do_cluster(Path(a.run_dir), Path(a.id_dir), n_sub=a.sub)
    else:
        do_finalize(Path(a.run_dir), Path(a.id_dir), Path(a.labels_tsv))


if __name__ == "__main__":
    main()
