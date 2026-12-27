#!/usr/bin/env python3
"""Track B: Xenium Prime 5K Unsupervised Spatial Cellular Neighborhood (CN) Discovery.

Protocol: docs/EXPLORATORY_FULL_RERUN_ABC_PROTOCOL_20261227.md (Post-hoc Exploratory Full Rerun)
Literature basis:
  - Schürch et al. Cell 2020 (kNN=10 CN composition + unsupervised clustering, k=20/30 sensitivity)
  - Bhate et al. Cell Systems 2022 (multi-scale neighborhood enrichment)
  - Bilous et al. Nat Methods 2026 SPLIT (low-depth QC handling & >15 um spillover ring sensitivity)
  - Barmpoutis et al. PLoS ONE 2021 (B-cell aggregate >= 45 B cells / 200 um tile)
Guardrails: G-10 (patient-level & spatial stratified perm), G-13 (raw & CLR abundance),
            G-20 (BLAS=1), G-25 (strictly read-only reuse of existing annotated Xenium 5K),
            G-30 (no patient rows exported to public).
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import gc
import json
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import linear_sum_assignment
from scipy.spatial import cKDTree
from sklearn.cluster import MiniBatchKMeans
from sklearn.metrics import adjusted_rand_score, silhouette_score

warnings.filterwarnings("ignore")

SPATIAL_ROOT = Path("${PANCANCER_ROOT}/atlas31_v14_spatial_20261223")
ATLAS_DIR = Path("${PANCANCER_ROOT}/atlas31_v14_downstream_20261222")
OUT_DIR = Path("${PANCANCER_ROOT}/Pan-cancer/python/PanCancer/Project_v5/runs/20261227_rerun_trackB_xenium_cn_v1")
OUT_DIR.mkdir(parents=True, exist_ok=True)

STATES_24 = [
    "Malignant", "Epithelial_nonmalignant",
    "CD4T_CXCL13_pos", "CD4T_FOXP3_pos", "CD4T_other",
    "CD8T_Tex_pos", "CD8T_other", "NK_ILC", "T_NK_other",
    "B_GC", "B_other", "Plasma",
    "Mye_CXCL9_pos", "DC_LAMP3_pos", "Mye_DC_other", "Mye_Mac_MARCO_TREM2", "Mye_other", "Mast",
    "Str_CAF_matrix", "Str_CAF_inflam", "Str_Fib_other", "Str_Pericyte_SMC",
    "EC_tip_pos", "EC_other"
]
STATE_TO_IDX = {s: i for i, s in enumerate(STATES_24)}
N_STATES = len(STATES_24)

PROG_COLS = [
    "prog_CD8_Tex", "prog_CD4_Tph", "prog_CD4_Treg", "prog_Mye_CXCL9_IFN",
    "prog_Mye_TAM_TREM2", "prog_Mye_FOLR2_MRC1", "prog_DC_mregDC",
    "prog_CAF_myCAF", "prog_CAF_iCAF", "prog_EC_tip", "prog_EC_venous",
    "prog_Pericyte", "prog_Mal_Hypoxia", "prog_Mal_IFN", "prog_Mal_pEMT", "prog_Mal_Cycle"
]


def bh_fdr(pvals):
    p = np.asarray(pvals, dtype=float)
    out = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    if not np.any(ok):
        return out
    pv = p[ok]
    n = len(pv)
    order = np.argsort(pv)
    q = pv[order] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    res = np.empty_like(pv)
    res[order] = np.clip(q, 0.0, 1.0)
    out[ok] = res
    return out


def assign_24_states(df):
    """Assign mutually exclusive L4-aligned 24 spatial cell states on QC-passing cells."""
    broad = df["broad_label"].astype(str).values
    fine = df["fine_label_gated"].astype(str).values
    n = len(df)
    st = np.full(n, "Mye_other", dtype=object)

    # Base fallback by broad_label / fine_label_gated
    st[broad == "Parenchyma"] = "Epithelial_nonmalignant"
    st[fine == "Malignant"] = "Malignant"
    st[fine == "Epithelial_nonmalignant"] = "Epithelial_nonmalignant"
    st[broad == "CD4T"] = "CD4T_other"
    st[broad == "CD8T"] = "CD8T_other"
    st[broad == "NK_ILC"] = "NK_ILC"
    st[broad == "T_NK"] = "T_NK_other"
    st[broad == "B"] = "B_other"
    st[fine == "B_GC"] = "B_GC"
    st[broad == "Plasma"] = "Plasma"
    st[broad == "DC"] = "Mye_DC_other"
    st[broad == "Mast"] = "Mast"
    st[(broad == "Myeloid") | (broad == "Mono_Mac")] = "Mye_other"
    is_mac = (broad == "Myeloid") | (broad == "Mono_Mac")
    st[is_mac & ((fine == "Mye_Mac_MARCO") | (df["prog_Mye_TAM_TREM2"].values > 0.5))] = "Mye_Mac_MARCO_TREM2"
    st[(broad == "Fibroblast") | (broad == "Stromal")] = "Str_Fib_other"
    st[fine == "Str_CAF_matrix"] = "Str_CAF_matrix"
    st[fine == "Str_CAF_inflam"] = "Str_CAF_inflam"
    st[broad == "Mural"] = "Str_Pericyte_SMC"
    st[broad == "Endothelial"] = "EC_other"

    # Layer-3 functional marker overlays (mutually exclusive priority order)
    is_cd4_tnk = (broad == "CD4T") | (broad == "T_NK")
    is_cd8_tnk = (broad == "CD8T") | (broad == "T_NK")
    is_mye_dc = (broad == "Myeloid") | (broad == "Mono_Mac") | (broad == "DC")

    st[(broad == "Endothelial") & ((df["mk_EC_tip_mk_pos"].values == True) | (fine == "EC_tip"))] = "EC_tip_pos"
    st[is_mye_dc & (df["mk_DC_LAMP3_pos"].values == True)] = "DC_LAMP3_pos"
    st[is_mye_dc & (df["mk_Mye_CXCL9_10_pos"].values == True)] = "Mye_CXCL9_pos"
    st[is_cd8_tnk & (df["mk_CD8_Tex_mk_pos"].values == True)] = "CD8T_Tex_pos"
    st[is_cd4_tnk & (df["mk_CD4_FOXP3_pos"].values == True)] = "CD4T_FOXP3_pos"
    st[is_cd4_tnk & (df["mk_CD4_CXCL13_pos"].values == True)] = "CD4T_CXCL13_pos"

    codes = np.array([STATE_TO_IDX[x] for x in st], dtype=np.int16)
    return codes


def assign_macro_compartments(df, tile_size=200.0):
    """Assign each cell to a 200um macro tissue compartment per section:
       0 = B_aggregate (>=45 B cells / 200um tile, Barmpoutis 2021)
       1 = Tumor_core (>=50% Parenchyma/Malignant in tile)
       2 = Stroma_immune_margin (all other tiles)."""
    n = len(df)
    comp = np.full(n, 2, dtype=np.int8)
    broad = df["broad_label"].astype(str).values
    is_b = (broad == "B")
    is_par = (broad == "Parenchyma")
    x = df["x"].values
    y = df["y"].values
    sec = df["section_key"].astype(str).values
    for s in np.unique(sec):
        m = np.where(sec == s)[0]
        gx = np.floor((x[m] - x[m].min()) / tile_size).astype(np.int64)
        gy = np.floor((y[m] - y[m].min()) / tile_size).astype(np.int64)
        tid = gx * 100000 + gy
        _, inv, cnts = np.unique(tid, return_inverse=True, return_counts=True)
        n_tiles = len(cnts)
        b_cnt = np.bincount(inv, weights=is_b[m].astype(np.float64), minlength=n_tiles)
        p_cnt = np.bincount(inv, weights=is_par[m].astype(np.float64), minlength=n_tiles)
        tile_comp = np.full(n_tiles, 2, dtype=np.int8)
        tile_comp[(p_cnt / np.maximum(1, cnts)) >= 0.50] = 1
        tile_comp[b_cnt >= 45] = 0
        comp[m] = tile_comp[inv]
    return comp


def compute_knn_compositions(df, state_codes, ks=(10, 20, 30)):
    """Compute per-section kNN composition matrices (float32) + >15um spillover-mitigated ring composition."""
    n = len(df)
    max_k = max(ks)
    comps = {k: np.zeros((n, N_STATES), dtype=np.float32) for k in ks}
    comp_ring15 = np.zeros((n, N_STATES), dtype=np.float32)

    x = df["x"].values.astype(np.float64)
    y = df["y"].values.astype(np.float64)
    sec = df["section_key"].astype(str).values
    sec_nbr10 = {}  # save small index only during section loop if needed

    for s in np.unique(sec):
        m = np.where(sec == s)[0]
        if len(m) <= max_k + 1:
            continue
        xy = np.column_stack([x[m], y[m]])
        tree = cKDTree(xy)
        dists, idx = tree.query(xy, k=max_k + 1, workers=1)
        nbr_local = idx[:, 1:]  # (len(m), max_k)
        d_local = dists[:, 1:]
        st_m = state_codes[m]
        nbr_st = st_m[nbr_local]  # (len(m), max_k)

        for k in ks:
            c_mat = np.zeros((len(m), N_STATES), dtype=np.float32)
            sub_st = nbr_st[:, :k]
            for st_i in range(N_STATES):
                c_mat[:, st_i] = (sub_st == st_i).sum(axis=1) / float(k)
            comps[k][m] = c_mat

        # Spillover-mitigated ring (>15 um among k=30 neighbors, Bilous 2026 SPLIT)
        ring_mask = d_local > 15.0
        ring_denom = np.maximum(1, ring_mask.sum(axis=1)).astype(np.float32)
        c_ring = np.zeros((len(m), N_STATES), dtype=np.float32)
        for st_i in range(N_STATES):
            c_ring[:, st_i] = ((nbr_st == st_i) & ring_mask).sum(axis=1) / ring_denom
        comp_ring15[m] = c_ring

    return comps, comp_ring15


def hungarian_match_cosine(C1, C2):
    """Match cluster centroids C1 (K, D) and C2 (K, D) by maximum cosine similarity."""
    n1 = C1 / np.maximum(1e-12, np.linalg.norm(C1, axis=1, keepdims=True))
    n2 = C2 / np.maximum(1e-12, np.linalg.norm(C2, axis=1, keepdims=True))
    sim = n1 @ n2.T
    r_ind, c_ind = linear_sum_assignment(-sim)
    return float(sim[r_ind, c_ind].mean()), float(sim[r_ind, c_ind].min()), r_ind, c_ind


def select_K_unsupervised(comp10, pat_keys, K_grid=(8, 10, 12, 15), seed=20261227):
    """Select K purely by unsupervised split-half patient stability + silhouette (zero clinical labels)."""
    rng = np.random.default_rng(seed)
    uniq_pats = np.unique(pat_keys)
    n = len(comp10)
    sil_idx = rng.choice(n, size=min(40000, n), replace=False)
    X_sil = comp10[sil_idx]
    rows = []
    for K in K_grid:
        km_full = MiniBatchKMeans(n_clusters=K, random_state=seed, batch_size=16384, n_init=10, max_iter=200)
        labels_full = km_full.fit_predict(comp10)
        sil = float(silhouette_score(X_sil, labels_full[sil_idx], metric="euclidean"))

        split_cos, split_min_cos, split_ari = [], [], []
        for rep in range(5):
            perm_p = rng.permutation(uniq_pats)
            half = len(perm_p) // 2
            mA = np.isin(pat_keys, perm_p[:half])
            mB = ~mA
            if mA.sum() < K * 10 or mB.sum() < K * 10:
                continue
            kmA = MiniBatchKMeans(n_clusters=K, random_state=seed + rep * 17 + 1, batch_size=16384, n_init=5, max_iter=150).fit(comp10[mA])
            kmB = MiniBatchKMeans(n_clusters=K, random_state=seed + rep * 17 + 2, batch_size=16384, n_init=5, max_iter=150).fit(comp10[mB])
            mc, mnc, _, _ = hungarian_match_cosine(kmA.cluster_centers_, kmB.cluster_centers_)
            predB_from_A = kmA.predict(comp10[mB])
            ari = float(adjusted_rand_score(kmB.labels_, predB_from_A))
            split_cos.append(mc); split_min_cos.append(mnc); split_ari.append(ari)

        rows.append(dict(
            K=K, silhouette=sil,
            split_mean_cos=float(np.mean(split_cos)),
            split_min_cos=float(np.mean(split_min_cos)),
            split_ari=float(np.mean(split_ari)),
            combined_score=float(0.5 * np.mean(split_ari) + 0.3 * np.mean(split_mean_cos if False else split_cos) + 0.2 * max(0.0, sil))
        ))
    sel_df = pd.DataFrame(rows)
    # Prefer K>=10 if stability >= 0.85 else highest combined_score
    best_row = sel_df.sort_values("combined_score", ascending=False).iloc[0]
    best_K = int(best_row["K"])
    return best_K, sel_df


def label_cn_bio(centroids, base_freq):
    """Generate transparent, data-driven biological names from top enriched states (log2 fold over cohort freq)."""
    names = []
    for k_i in range(len(centroids)):
        fold = (centroids[k_i] + 1e-4) / (base_freq + 1e-4)
        log2_fc = np.log2(fold)
        # Weight by both fold enrichment and absolute presence (>= 0.02)
        score = log2_fc * (centroids[k_i] >= 0.02).astype(float)
        top_idx = np.argsort(-score)[:3]
        top_tags = [STATES_24[j] for j in top_idx if score[j] > 0.3][:3]
        if not top_tags:
            top_tags = [STATES_24[np.argmax(centroids[k_i])]]
        names.append(f"CN{k_i+1:02d}_" + "__".join(top_tags[:2]))
    return names


def spatial_null_verification(df, state_codes, macro_comp, cn_labels, centroids, n_perm=100, seed=20261227):
    """Verify spatial coherence of each CN's top-2 defining states under:
       (1) Within-section free label permutation
       (2) Within-section x macro-compartment stratified label permutation (B-agg / Tumor_core / Stroma_margin).
    Uses a stratified subsample of up to 250k cells across sections (exact per-section kNN=10) for fast, exact null!"""
    rng = np.random.default_rng(seed)
    K = len(centroids)
    base_freq = np.bincount(state_codes, minlength=N_STATES).astype(float) / len(state_codes)

    # Identify top 2 defining states per CN + key literature target pairs
    cn_pairs = []
    for k_i in range(K):
        l2fc = np.log2((centroids[k_i] + 1e-4) / (base_freq + 1e-4))
        elig = np.where(centroids[k_i] >= 0.015)[0]
        if len(elig) >= 2:
            top2 = elig[np.argsort(-l2fc[elig])[:2]]
            cn_pairs.append((f"CN{k_i+1:02d}", int(top2[0]), int(top2[1]), STATES_24[top2[0]], STATES_24[top2[1]]))
        else:
            t0 = int(np.argmax(centroids[k_i]))
            cn_pairs.append((f"CN{k_i+1:02d}", t0, t0, STATES_24[t0], STATES_24[t0]))

    # Add explicit canonical biological niche pairs to test identically
    canon_pairs = [
        ("Canon_Tph_Tex", STATE_TO_IDX["CD4T_CXCL13_pos"], STATE_TO_IDX["CD8T_Tex_pos"], "CD4T_CXCL13_pos", "CD8T_Tex_pos"),
        ("Canon_Tph_CXCL9Mye", STATE_TO_IDX["CD4T_CXCL13_pos"], STATE_TO_IDX["Mye_CXCL9_pos"], "CD4T_CXCL13_pos", "Mye_CXCL9_pos"),
        ("Canon_Tex_CXCL9Mye", STATE_TO_IDX["CD8T_Tex_pos"], STATE_TO_IDX["Mye_CXCL9_pos"], "CD8T_Tex_pos", "Mye_CXCL9_pos"),
        ("Canon_Tph_mregDC", STATE_TO_IDX["CD4T_CXCL13_pos"], STATE_TO_IDX["DC_LAMP3_pos"], "CD4T_CXCL13_pos", "DC_LAMP3_pos"),
        ("Canon_TLS_B_Tph", STATE_TO_IDX["B_other"], STATE_TO_IDX["CD4T_CXCL13_pos"], "B_other", "CD4T_CXCL13_pos"),
        ("Canon_Angio_ECtip_Peri", STATE_TO_IDX["EC_tip_pos"], STATE_TO_IDX["Str_Pericyte_SMC"], "EC_tip_pos", "Str_Pericyte_SMC"),
        ("Canon_MacTREM2_myCAF", STATE_TO_IDX["Mye_Mac_MARCO_TREM2"], STATE_TO_IDX["Str_CAF_matrix"], "Mye_Mac_MARCO_TREM2", "Str_CAF_matrix"),
    ]
    all_pairs = cn_pairs + canon_pairs

    # Compute per-section k=10 neighbor graph on full cohort (section by section so memory stays tiny!)
    x = df["x"].values.astype(np.float64)
    y = df["y"].values.astype(np.float64)
    sec = df["section_key"].astype(str).values
    uniq_secs = np.unique(sec)

    # Accumulate weighted numerator & denominator across sections for observed & each permutation
    n_pairs = len(all_pairs)
    obs_num = np.zeros(n_pairs, dtype=np.float64)
    obs_den = np.zeros(n_pairs, dtype=np.float64)
    null_sec_num = np.zeros((n_perm, n_pairs), dtype=np.float64)
    null_sec_den = np.zeros((n_perm, n_pairs), dtype=np.float64)
    null_str_num = np.zeros((n_perm, n_pairs), dtype=np.float64)
    null_str_den = np.zeros((n_perm, n_pairs), dtype=np.float64)

    for s in uniq_secs:
        m = np.where(sec == s)[0]
        if len(m) < 50:
            continue
        # Subsample very large sections to <= 35,000 cells ONLY for the 100-perm loop?
        # No, we can compute full-section kNN on ALL cells up to 120k easily in ~0.2s per section!
        xy = np.column_stack([x[m], y[m]])
        tree = cKDTree(xy)
        _, idx = tree.query(xy, k=11, workers=1)
        nbr = idx[:, 1:]  # (nm, 10)
        st_m = state_codes[m]
        mc_m = macro_comp[m]
        comp_idxs = [np.where(mc_m == c)[0] for c in (0, 1, 2) if np.any(mc_m == c)]

        # Observed
        for p_i, (_, sa, sb, _, _) in enumerate(all_pairs):
            ma = st_m == sa
            cnt_a = int(ma.sum())
            if cnt_a > 0:
                obs_num[p_i] += float((st_m[nbr[ma]] == sb).sum())
                obs_den[p_i] += float(cnt_a * 10)

        # Permutations
        for b in range(n_perm):
            sp_sec = rng.permutation(st_m)
            sp_str = st_m.copy()
            for ci in comp_idxs:
                if len(ci) > 1:
                    sp_str[ci] = rng.permutation(sp_str[ci])
            for p_i, (_, sa, sb, _, _) in enumerate(all_pairs):
                ma1 = sp_sec == sa
                c1 = int(ma1.sum())
                if c1 > 0:
                    null_sec_num[b, p_i] += float((sp_sec[nbr[ma1]] == sb).sum())
                    null_sec_den[b, p_i] += float(c1 * 10)
                ma2 = sp_str == sa
                c2 = int(ma2.sum())
                if c2 > 0:
                    null_str_num[b, p_i] += float((sp_str[nbr[ma2]] == sb).sum())
                    null_str_den[b, p_i] += float(c2 * 10)

    rows = []
    for p_i, (tag, sa, sb, name_a, name_b) in enumerate(all_pairs):
        obs_rate = obs_num[p_i] / max(1.0, obs_den[p_i])
        n_sec = null_sec_num[:, p_i] / np.maximum(1.0, null_sec_den[:, p_i])
        n_str = null_str_num[:, p_i] / np.maximum(1.0, null_str_den[:, p_i])
        z_sec = (obs_rate - n_sec.mean()) / max(1e-8, n_sec.std())
        z_str = (obs_rate - n_str.mean()) / max(1e-8, n_str.std())
        p_sec = float((np.sum(n_sec >= obs_rate - 1e-12) + 1) / (n_perm + 1))
        p_str = float((np.sum(n_str >= obs_rate - 1e-12) + 1) / (n_perm + 1))
        rows.append(dict(
            pair_tag=tag, anchor_state=name_a, partner_state=name_b,
            obs_nbr_frac=obs_rate,
            null_sec_mean=float(n_sec.mean()), log2_enr_sec=float(np.log2((obs_rate + 1e-6) / (n_sec.mean() + 1e-6))),
            z_sec=float(z_sec), p_sec=p_sec,
            null_strat_mean=float(n_str.mean()), log2_enr_strat=float(np.log2((obs_rate + 1e-6) / (n_str.mean() + 1e-6))),
            z_strat=float(z_str), p_strat=p_str,
            n_anchor_cells=int(obs_den[p_i] / 10)
        ))
    return pd.DataFrame(rows)


def cliff_delta(x, y):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    diff = x[:, None] - y[None, :]
    return float((np.sum(diff > 0) - np.sum(diff < 0)) / (len(x) * len(y)))


def analyze_cohort(panel_name, seed=20261227):
    t0 = time.time()
    p_dir = OUT_DIR / panel_name
    p_dir.mkdir(parents=True, exist_ok=True)
    fp = SPATIAL_ROOT / panel_name / "annot" / "cells_layered_PRIVATE.pkl"
    print(f"\n[TrackB] Loading {panel_name} from {fp}...", flush=True)
    df_all = pd.read_pickle(fp)
    n_total = len(df_all)
    # Exclude low_depth in primary per Bilous 2026 SPLIT
    df = df_all[df_all["broad_label"].astype(str) != "low_depth"].reset_index(drop=True)
    del df_all
    gc.collect()
    print(f"[TrackB] {panel_name}: QC-passing {len(df)}/{n_total} cells, {df['patient_key'].nunique()} patients, {df['section_key'].nunique()} sections", flush=True)

    state_codes = assign_24_states(df)
    macro_comp = assign_macro_compartments(df, tile_size=200.0)
    base_freq = np.bincount(state_codes, minlength=N_STATES).astype(float) / len(state_codes)

    # State summary
    st_sum = pd.DataFrame(dict(state=STATES_24, n_cells=np.bincount(state_codes, minlength=N_STATES), frac=base_freq))
    st_sum.to_csv(p_dir / "cell_state_counts.tsv", sep="\t", index=False)

    # kNN compositions (k=10 primary, k=20, k=30, ring>15um sensitivity)
    print(f"[TrackB] {panel_name}: computing kNN compositions (k=10, 20, 30 & ring>15um)...", flush=True)
    comps, comp_ring15 = compute_knn_compositions(df, state_codes, ks=(10, 20, 30))

    # Unsupervised K selection on k=10 (blinded to clinical labels)
    print(f"[TrackB] {panel_name}: selecting K via split-half patient stability + silhouette...", flush=True)
    pat_keys = df["patient_key"].astype(str).values
    best_K, sel_df = select_K_unsupervised(comps[10], pat_keys, K_grid=(8, 10, 12, 15), seed=seed)
    sel_df.to_csv(p_dir / "unsupervised_K_selection.tsv", sep="\t", index=False)
    print(f"[TrackB] {panel_name}: selected K={best_K}\n" + sel_df.to_string(index=False), flush=True)

    # Fit final primary k=10 model + sensitivities (k=20, k=30, ring>15um)
    km10 = MiniBatchKMeans(n_clusters=best_K, random_state=seed, batch_size=16384, n_init=10, max_iter=200)
    lbl10 = km10.fit_predict(comps[10])
    # Sort CNs by cell count descending for clean numbering
    order_cn = np.argsort(-np.bincount(lbl10, minlength=best_K))
    remap = {old: new for new, old in enumerate(order_cn)}
    lbl10 = np.array([remap[c] for c in lbl10], dtype=np.int16)
    centroids10 = km10.cluster_centers_[order_cn]
    cn_names = label_cn_bio(centroids10, base_freq)

    # Sensitivity fits at k=20, k=30, ring>15um & concordance
    sens_rows = []
    sens_lbls = {}
    for tag, X_s in [("k20", comps[20]), ("k30", comps[30]), ("ring_gt15um", comp_ring15)]:
        km_s = MiniBatchKMeans(n_clusters=best_K, random_state=seed, batch_size=16384, n_init=10, max_iter=200)
        ls = km_s.fit_predict(X_s)
        mcos, mincos, r_ind, c_ind = hungarian_match_cosine(centroids10, km_s.cluster_centers_)
        # Map ls onto k10 CN indices
        c2r = {int(c): int(r) for r, c in zip(r_ind, c_ind)}
        ls_aligned = np.array([c2r[x] for x in ls], dtype=np.int16)
        ari = float(adjusted_rand_score(lbl10, ls_aligned))
        sens_lbls[tag] = ls_aligned
        sens_rows.append(dict(panel=panel_name, sensitivity=tag, K=best_K, centroid_mean_cos=mcos, centroid_min_cos=mincos, cell_ari_vs_k10=ari))
    pd.DataFrame(sens_rows).to_csv(p_dir / "knn_scale_and_spillover_concordance.tsv", sep="\t", index=False)

    # CN composition matrix (centroids + log2 fold enrichment)
    cent_df = pd.DataFrame(centroids10, columns=STATES_24)
    cent_df.insert(0, "cn_name", cn_names)
    cent_df.insert(0, "cn_id", [f"CN{i+1:02d}" for i in range(best_K)])
    cent_df["n_cells"] = np.bincount(lbl10, minlength=best_K)
    cent_df["frac_cells"] = cent_df["n_cells"] / len(lbl10)
    # Macro-compartment distribution inside each CN
    for mc_i, mc_name in [(0, "frac_in_B_agg"), (1, "frac_in_Tumor_core"), (2, "frac_in_Stroma_margin")]:
        cent_df[mc_name] = [float((macro_comp[lbl10 == i] == mc_i).mean()) for i in range(best_K)]
    cent_df.to_csv(p_dir / "cn_centroids_k10.tsv", sep="\t", index=False)

    # CN program enrichment (mean z-score of 16 continuous Layer-3 programs per CN)
    prog_mat = df[PROG_COLS].values.astype(np.float64)
    prog_z = (prog_mat - np.nanmean(prog_mat, axis=0)) / np.maximum(1e-8, np.nanstd(prog_mat, axis=0))
    prog_rows = []
    for i in range(best_K):
        m = lbl10 == i
        row = dict(cn_id=f"CN{i+1:02d}", cn_name=cn_names[i], n_cells=int(m.sum()))
        for j, pc in enumerate(PROG_COLS):
            row[pc] = float(np.nanmean(prog_z[m, j]))
        prog_rows.append(row)
    pd.DataFrame(prog_rows).to_csv(p_dir / "cn_program_enrichment_z.tsv", sep="\t", index=False)

    # Spatial Null Verification (section + macro-compartment stratified permutations)
    print(f"[TrackB] {panel_name}: running spatial null permutations (B=100 section + compartment-stratified)...", flush=True)
    null_df = spatial_null_verification(df, state_codes, macro_comp, lbl10, centroids10, n_perm=100, seed=seed)
    null_df.insert(0, "panel", panel_name)
    null_df.to_csv(p_dir / "spatial_null_verification.tsv", sep="\t", index=False)

    # Patient-level CN abundance (raw & CLR) + depth/malignant audit
    df_tmp = pd.DataFrame(dict(
        patient_key=pat_keys,
        section_key=df["section_key"].astype(str).values,
        cn=lbl10,
        depth=df["depth"].values,
        is_mal=(state_codes == STATE_TO_IDX["Malignant"]).astype(float)
    ))
    for tag, arr in sens_lbls.items():
        df_tmp[f"cn_{tag}"] = arr
    if "response" in df.columns:
        df_tmp["response"] = df["response"].astype(str).values
    if "treatment" in df.columns:
        df_tmp["treatment"] = df["treatment"].astype(str).values
    if "region" in df.columns:
        df_tmp["region"] = df["region"].astype(str).values

    # Patient-level counts & proportions
    pt_cn = pd.crosstab(df_tmp["patient_key"], df_tmp["cn"])
    for i in range(best_K):
        if i not in pt_cn.columns:
            pt_cn[i] = 0
    pt_cn = pt_cn[list(range(best_K))]
    pt_prop = pt_cn.div(pt_cn.sum(axis=1), axis=0)
    eps = 1e-4
    log_p = np.log(pt_prop.values + eps)
    pt_clr = pd.DataFrame(log_p - log_p.mean(axis=1, keepdims=True), index=pt_prop.index, columns=[f"CN{i+1:02d}_clr" for i in range(best_K)])
    pt_prop.columns = [f"CN{i+1:02d}" for i in range(best_K)]
    pt_cov = df_tmp.groupby("patient_key").agg(n_cells=("cn", "size"), med_depth=("depth", "median"), mal_frac=("is_mal", "mean"))
    pt_all = pd.concat([pt_cov, pt_prop, pt_clr], axis=1)

    # Depth & malignant confounding audit (desensitized aggregate summary only)
    conf_rows = []
    for i in range(best_K):
        cid = f"CN{i+1:02d}"
        r_d, p_d = stats.spearmanr(pt_all[cid], pt_all["med_depth"])
        r_m, p_m = stats.spearmanr(pt_all[cid], pt_all["mal_frac"])
        r_dc, _ = stats.spearmanr(pt_all[cid + "_clr"], pt_all["med_depth"])
        conf_rows.append(dict(
            panel=panel_name, cn_id=cid, cn_name=cn_names[i],
            median_pt_prop=float(pt_all[cid].median()), iqr_pt_prop=float(pt_all[cid].quantile(0.75) - pt_all[cid].quantile(0.25)),
            spearman_depth_raw=float(r_d), p_depth_raw=float(p_d),
            spearman_depth_clr=float(r_dc), spearman_mal_frac=float(r_m), p_mal_frac=float(p_m)
        ))
    pd.DataFrame(conf_rows).to_csv(p_dir / "cn_patient_depth_and_purity_audit.tsv", sep="\t", index=False)

    # TNBC pCR vs RD patient-level association (25 pCR vs 19 RD; B=5000 perm + depth/mal adjustment + scale sensitivities)
    if panel_name == "TNBC_Xenium5K" and "response" in df_tmp.columns:
        pt_resp = df_tmp.groupby("patient_key")["response"].first()
        pt_all["response"] = pt_resp
        pt_all["resp_bin"] = (pt_all["response"] == "pCR").astype(int)
        rng = np.random.default_rng(seed)
        B = 5000
        tnbc_rows = []
        y_resp = pt_all["resp_bin"].values
        cov_X = np.column_stack([
            np.ones(len(pt_all)),
            (pt_all["med_depth"].values - pt_all["med_depth"].mean()) / pt_all["med_depth"].std(),
            (pt_all["mal_frac"].values - pt_all["mal_frac"].mean()) / pt_all["mal_frac"].std()
        ])
        Q_cov, _ = np.linalg.qr(cov_X)

        for scale_tag, col_arr in [("k10_raw", None), ("k10_clr", "clr"), ("k20_raw", "k20"), ("k30_raw", "k30"), ("ring_gt15um_raw", "ring_gt15um")]:
            if scale_tag == "k10_raw":
                mat_df = pt_prop
            elif scale_tag == "k10_clr":
                mat_df = pt_clr.copy()
                mat_df.columns = [f"CN{i+1:02d}" for i in range(best_K)]
            else:
                ct_s = pd.crosstab(df_tmp["patient_key"], df_tmp[f"cn_{col_arr}"])
                for i in range(best_K):
                    if i not in ct_s.columns: ct_s[i] = 0
                ct_s = ct_s[list(range(best_K))]
                mat_df = ct_s.div(ct_s.sum(axis=1), axis=0)
                mat_df.columns = [f"CN{i+1:02d}" for i in range(best_K)]
            mat_df = mat_df.loc[pt_all.index]

            sub_rows = []
            for i in range(best_K):
                cid = f"CN{i+1:02d}"
                v = mat_df[cid].values.astype(float)
                v_pcr = v[y_resp == 1]
                v_rd = v[y_resp == 0]
                mwu_u, mwu_p = stats.mannwhitneyu(v_pcr, v_rd, alternative="two-sided")
                cd = cliff_delta(v_pcr, v_rd)
                diff_med = float(np.median(v_pcr) - np.median(v_rd))
                diff_mean = float(np.mean(v_pcr) - np.mean(v_rd))
                # Patient-level permutation p (unadjusted mean diff)
                ge = 0
                for _ in range(B):
                    yp = rng.permutation(y_resp)
                    dp = float(v[yp == 1].mean() - v[yp == 0].mean())
                    if abs(dp) >= abs(diff_mean) - 1e-12:
                        ge += 1
                p_perm_unadj = float((ge + 1) / (B + 1))

                # Depth & malignant-fraction adjusted partial regression + permutation p
                v_res = v - Q_cov @ (Q_cov.T @ v)
                r_res = y_resp - Q_cov @ (Q_cov.T @ y_resp)
                beta_adj = float((r_res @ v_res) / (r_res @ r_res))
                ge_a = 0
                for _ in range(B):
                    yp = rng.permutation(y_resp)
                    rp = yp - Q_cov @ (Q_cov.T @ yp)
                    ba = float((rp @ v_res) / (rp @ rp))
                    if abs(ba) >= abs(beta_adj) - 1e-12:
                        ge_a += 1
                p_perm_adj = float((ge_a + 1) / (B + 1))

                sub_rows.append(dict(
                    scale=scale_tag, cn_id=cid, cn_name=cn_names[i],
                    n_pCR=int(y_resp.sum()), n_RD=int((1 - y_resp).sum()),
                    med_pCR=float(np.median(v_pcr)), med_RD=float(np.median(v_rd)),
                    diff_med_pCR_minus_RD=diff_med, diff_mean_pCR_minus_RD=diff_mean,
                    cliffs_delta=cd, p_mwu=float(mwu_p),
                    p_perm_unadj=p_perm_unadj, beta_adj_depth_mal=beta_adj, p_perm_adj=p_perm_adj
                ))
            sdf = pd.DataFrame(sub_rows)
            sdf["q_bh_unadj"] = bh_fdr(sdf["p_perm_unadj"].values)
            sdf["q_bh_adj"] = bh_fdr(sdf["p_perm_adj"].values)
            tnbc_rows.append(sdf)
        tnbc_out = pd.concat(tnbc_rows, ignore_index=True)
        tnbc_out.to_csv(p_dir / "tnbc_pcr_vs_rd_cn_association.tsv", sep="\t", index=False)
        print("[TrackB] TNBC pCR vs RD (k10_raw):\n" + tnbc_out[tnbc_out["scale"] == "k10_raw"][["cn_id", "cn_name", "med_pCR", "med_RD", "cliffs_delta", "p_perm_unadj", "q_bh_unadj", "p_perm_adj", "q_bh_adj"]].to_string(index=False), flush=True)

    # RCC Tumour core vs Tumour-normal interface paired contrast (9 treatment-naive separated from 1 Post-ICB DI10)
    if panel_name == "RCC_Xenium5K" and "region" in df_tmp.columns:
        naive_df = df_tmp[df_tmp["treatment"] == "Treatment-naive"]
        icb_df = df_tmp[df_tmp["treatment"] != "Treatment-naive"]
        pr = pd.crosstab([naive_df["patient_key"], naive_df["region"]], naive_df["cn"])
        for i in range(best_K):
            if i not in pr.columns: pr[i] = 0
        pr = pr[list(range(best_K))].div(pr.sum(axis=1), axis=0)
        rcc_rows = []
        rng = np.random.default_rng(seed)
        for i in range(best_K):
            piv = pr[i].unstack("region").dropna()
            if "Tumour core" in piv.columns and "Tumour-normal interface" in piv.columns:
                diffs = (piv["Tumour core"] - piv["Tumour-normal interface"]).values
                obs = float(np.mean(diffs))
                ge = sum(abs(np.mean(diffs * rng.choice([-1.0, 1.0], size=len(diffs)))) >= abs(obs) - 1e-12 for _ in range(2000))
                # Also report Post-ICB patient separately
                icb_prop = float((icb_df["cn"] == i).mean()) if len(icb_df) else np.nan
                naive_prop = float((naive_df["cn"] == i).mean())
                rcc_rows.append(dict(
                    cn_id=f"CN{i+1:02d}", cn_name=cn_names[i], n_paired_naive=len(diffs),
                    med_core=float(piv["Tumour core"].median()), med_interface=float(piv["Tumour-normal interface"].median()),
                    mean_core_minus_iface=obs, p_perm_paired=float((ge + 1) / 2001),
                    naive_overall_frac=naive_prop, post_icb_DI10_frac=icb_prop
                ))
        rcc_out = pd.DataFrame(rcc_rows)
        if len(rcc_out):
            rcc_out["q_bh_paired"] = bh_fdr(rcc_out["p_perm_paired"].values)
        rcc_out.to_csv(p_dir / "rcc_core_vs_interface_and_icb.tsv", sep="\t", index=False)

    # Save private patient-level table on server only (for internal inspection, never copied to public repo)
    pt_all.to_csv(p_dir / "_private_patient_cn_abundance.tsv", sep="\t")

    # Return stratified subsample for harmonized cross-cancer CN alignment
    rng = np.random.default_rng(seed)
    sub_idx = rng.choice(len(comps[10]), size=min(200000, len(comps[10])), replace=False)
    print(f"[TrackB] {panel_name} done in {time.time() - t0:.1f}s.", flush=True)
    return dict(
        panel=panel_name, best_K=best_K, centroids=centroids10, cn_names=cn_names,
        sub_comp10=comps[10][sub_idx].copy(),
        sub_pat=pat_keys[sub_idx].copy(),
        sub_prog=prog_z[sub_idx].copy()
    )


def map_cns_to_atlas31_cms(all_cohort_results):
    """Map discovered spatial CN centroids onto Atlas31 L4 v1.4 13 CMs via shared lineage/functional composition."""
    mem = pd.read_csv(ATLAS_DIR / "cluster/members.tsv", sep="\t")
    # Map Atlas31 L4 cluster names to our 24 spatial states
    def map_l4_to_24(node):
        s = str(node)
        if "CXCL13" in s and "CD4T" in s: return "CD4T_CXCL13_pos"
        if "Treg" in s and "CD4T" in s: return "CD4T_FOXP3_pos"
        if s.startswith("CD4T_"): return "CD4T_other"
        if "Tex" in s and "CD8T" in s: return "CD8T_Tex_pos"
        if s.startswith("CD8T_"): return "CD8T_other"
        if s.startswith("NKILC_"): return "NK_ILC"
        if "B_GC" in s: return "B_GC"
        if s.startswith("B_"): return "B_other"
        if s.startswith("Plasma_"): return "Plasma"
        if "CXCL9" in s: return "Mye_CXCL9_pos"
        if "mreg" in s or "LAMP3" in s: return "DC_LAMP3_pos"
        if s.startswith("DC_"): return "Mye_DC_other"
        if "SPP1" in s or "LAM" in s or "TREM2" in s: return "Mye_Mac_MARCO_TREM2"
        if s.startswith("MonoMac_"): return "Mye_other"
        if "Mast" in s: return "Mast"
        if "MatrixCAF" in s: return "Str_CAF_matrix"
        if "iCAF" in s: return "Str_CAF_inflam"
        if s.startswith("Fib"): return "Str_Fib_other"
        if s.startswith("Mural_"): return "Str_Pericyte_SMC"
        if "Tip" in s and s.startswith("EC_"): return "EC_tip_pos"
        if s.startswith("EC_"): return "EC_other"
        return "Mye_other"

    cm_col = "cm" if "cm" in mem.columns else ("module" if "module" in mem.columns else mem.columns[0])
    nd_col = "node" if "node" in mem.columns else ("member" if "member" in mem.columns else mem.columns[1])
    cm_vecs = {}
    for cm, g in mem.groupby(cm_col):
        v = np.zeros(N_STATES, dtype=float)
        for nd in g[nd_col]:
            v[STATE_TO_IDX[map_l4_to_24(nd)]] += 1.0
        v /= max(1.0, v.sum())
        cm_vecs[str(cm)] = v

    # Exclude Malignant/Epithelial_nonmalignant (indices 0,1) when aligning TME CMs to spatial CNs!
    tme_mask = np.arange(N_STATES) >= 2
    rows = []
    for res in all_cohort_results:
        panel = res["panel"]
        C = res["centroids"]
        for i, cname in enumerate(res["cn_names"]):
            v_cn = C[i, tme_mask]
            n_cn = np.linalg.norm(v_cn)
            if n_cn < 1e-8:
                continue
            for cm, v_cm_full in sorted(cm_vecs.items()):
                v_cm = v_cm_full[tme_mask]
                n_cm = np.linalg.norm(v_cm)
                cos = float((v_cn @ v_cm) / (n_cn * n_cm)) if n_cm > 0 else 0.0
                rows.append(dict(panel=panel, cn_id=f"CN{i+1:02d}", cn_name=cname, atlas31_cm=cm, tme_cosine=cos))
    df_map = pd.DataFrame(rows)
    df_map.to_csv(OUT_DIR / "cn_to_atlas31_13cm_alignment.tsv", sep="\t", index=False)
    # Also save top-1 / top-2 CM per CN
    top_map = df_map.sort_values(["panel", "cn_id", "tme_cosine"], ascending=[True, True, False]).groupby(["panel", "cn_id"]).head(2)
    top_map.to_csv(OUT_DIR / "cn_to_atlas31_top2_matches.tsv", sep="\t", index=False)


def run_pan_cohort_harmonized_cn(all_cohort_results, K_pan=12, seed=20261227):
    """Fit unified pan-cancer CN model on balanced subsamples (200k/cohort) across TNBC + MEL + RCC."""
    X_pan = np.vstack([r["sub_comp10"] for r in all_cohort_results])
    P_pan = np.concatenate([np.full(len(r["sub_comp10"]), r["panel"]) for r in all_cohort_results])
    Z_pan = np.vstack([r["sub_prog"] for r in all_cohort_results])
    base_freq = X_pan.mean(axis=0)

    km = MiniBatchKMeans(n_clusters=K_pan, random_state=seed, batch_size=16384, n_init=10, max_iter=200)
    lbl = km.fit_predict(X_pan)
    order = np.argsort(-np.bincount(lbl, minlength=K_pan))
    remap = {old: new for new, old in enumerate(order)}
    lbl = np.array([remap[c] for c in lbl], dtype=np.int16)
    cents = km.cluster_centers_[order]
    names = label_cn_bio(cents, base_freq)

    cent_df = pd.DataFrame(cents, columns=STATES_24)
    cent_df.insert(0, "pan_cn_name", names)
    cent_df.insert(0, "pan_cn_id", [f"PanCN{i+1:02d}" for i in range(K_pan)])
    for pan in ["TNBC_Xenium5K", "MEL_Xenium5K", "RCC_Xenium5K"]:
        m = P_pan == pan
        cent_df[f"frac_in_{pan}"] = [float((lbl[m] == i).mean()) for i in range(K_pan)]
    # Check pan-cancer sharing: present >= 1% in how many of 3 cancers
    cent_df["n_cancers_ge1pct"] = sum((cent_df[f"frac_in_{p}"] >= 0.01).astype(int) for p in ["TNBC_Xenium5K", "MEL_Xenium5K", "RCC_Xenium5K"])
    for j, pc in enumerate(PROG_COLS):
        cent_df[pc] = [float(np.nanmean(Z_pan[lbl == i, j])) for i in range(K_pan)]
    cent_df.to_csv(OUT_DIR / "pan_cancer_harmonized_12cn_summary.tsv", sep="\t", index=False)
    print("[TrackB] Pan-cancer harmonized 12 CNs:\n" + cent_df[["pan_cn_id", "pan_cn_name", "frac_in_TNBC_Xenium5K", "frac_in_MEL_Xenium5K", "frac_in_RCC_Xenium5K", "n_cancers_ge1pct"]].to_string(index=False), flush=True)


def main():
    t0 = time.time()
    # Priority order: TNBC first, then MEL, then RCC
    results = []
    for panel in ["TNBC_Xenium5K", "MEL_Xenium5K", "RCC_Xenium5K"]:
        results.append(analyze_cohort(panel, seed=20261227))
    map_cns_to_atlas31_cms(results)
    run_pan_cohort_harmonized_cn(results, K_pan=12, seed=20261227)

    receipt = dict(
        status="COMPLETE",
        elapsed_sec=round(time.time() - t0, 1),
        panels={r["panel"]: r["best_K"] for r in results}
    )
    (OUT_DIR / "COMPLETED.json").write_text(json.dumps(receipt, indent=2))
    print(f"[TrackB] ALL DONE in {receipt['elapsed_sec']}s: {receipt}", flush=True)


if __name__ == "__main__":
    main()
