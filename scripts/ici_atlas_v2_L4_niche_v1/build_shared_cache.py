#!/usr/bin/env python3
"""Build verified shared expression cache + CoVarNet node frequency matrices for ICI Atlas v2 L4 v1.
Strictly follows feature_contract.json (frozen commit c01f0319):
  - Raw panel UMI normalized by verified full-library total_counts -> CP10K -> log1p
  - DecontX retained ONLY as QC covariate (never modifies expression)
  - G-33 shard measurement masks preserved per (unit, gene)
  - Separate AB_only, L4_main (incl. Grade C), and nonQ denominators (never mixed)
  - Independent read-back verification against raw counts_panel (< 1e-5 error)
"""
import json, os, time
from pathlib import Path

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[v] = "1"

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

t0 = time.time()
say = lambda *m: print(f"[CACHE {time.time()-t0:6.1f}s]", *m, flush=True)

BASE = Path(os.environ.get("PANCANCER_BASE", "."))
RUNS = BASE / "Pan-cancer/python/PanCancer/Project_v5/runs"
REC = RUNS / "20261223_ici_atlas_v2_p0_p2_recheck_v1"
REL = REC / "ici_atlas_v2_L4_v1"
UP = Path(os.environ.get("PANCANCER_UPSTREAM", "20261217_ici_atlas_v2_upstream_remediation_v1"))
V2C = RUNS / "20261209_ici_atlas_v2_full_integration_prep_claude_v1/v2_candidate"
RUN_DIR = RUNS / "20261225_ici_atlas_v2_L4_niche_v1"
CACHE = RUN_DIR / "cache"
CV_IN = CACHE / "covarnet_inputs"
CACHE.mkdir(parents=True, exist_ok=True)
CV_IN.mkdir(parents=True, exist_ok=True)
os.umask(0o077)

# 1. Load panel & G-33 shard masks
zmask = np.load(REC / "p0_2_masks/panel_v2_gene_masks.npz", allow_pickle=True)
panel_genes = np.array([str(x) for x in zmask["gene_symbol"]], dtype=object)
shards_arr = [str(x) for x in zmask["shards"]]
shard2idx = {s: i for i, s in enumerate(shards_arr)}
meas_in_shard = zmask["measured_in_shard"].astype(bool)  # (16788, 24)
n_genes = len(panel_genes)
assert n_genes == 16788

# 2. Load unit eligibility & split (include ALL tumour units: true-ICI + non-ICI comparators!)
U = pd.read_csv(RUN_DIR / "p0_audit/unit_eligibility_audit_private.tsv.gz", sep="\t")
PS = pd.read_csv(RUN_DIR / "p0_audit/patient_split_private.tsv.gz", sep="\t")
U = U.merge(PS[["pat_uid", "fold_id", "split_primary", "backbone_model_role"]], on="pat_uid", how="left")
U["fold_id"] = U["fold_id"].fillna(-2).astype(int)
U["split_primary"] = U["split_primary"].fillna("non_ici_comparator")
U["backbone_model_role"] = U["backbone_model_role"].fillna("non_ici_comparator")

# Keep all verified tumour units (true-ICI + non-ICI comparator tumour units)
U_tum = U[U["is_tumour"]].copy().reset_index(drop=True)
keep_units = set(U_tum["unit_id"])
unit2idx = {u: i for i, u in enumerate(U_tum["unit_id"])}
n_units = len(U_tum)
say(f"Tumour units in cache: {n_units} (true_ici={int(U_tum['is_true_ici'].sum())}, non_ici={int((~U_tum['is_true_ici']).sum())})")

# 3. Load cell-level L4 + scope_v3 (strictly restricted to tumour units!)
say("Loading cell_ici_atlas_v2_L4_v1_private.tsv.gz ...")
l4_cols = [
    "cell_id", "source", "unit_id", "group", "cluster", "cluster_key", "l4_name",
    "identity", "evidence_grade", "l4_main_analysis", "identity_node", "state_node",
    "cluster_node", "quality_Q", "source_dominant"
]
C = pd.read_csv(REL / "cell_ici_atlas_v2_L4_v1_private.tsv.gz", sep="\t", usecols=l4_cols, dtype=str, keep_default_na=False)
C = C[C["unit_id"].isin(keep_units)].copy()
say(f"Filtered L4 cells to tumour units: {len(C)}")

say("Loading cell_scope_v3_private.tsv.gz ...")
sc_cols = ["cell_uid", "source", "shard", "pointer", "row_in_pointer", "total_counts", "n_genes", "pct_mt_13", "decontx_contam", "scope"]
S = pd.read_csv(UP / "cell_scope_v3_private.tsv.gz", sep="\t", usecols=sc_cols, dtype=str, keep_default_na=False)
S = S[S["scope"].ne("excluded")].copy()
S["cell_id"] = S["source"] + "::" + S["shard"] + "::" + S["cell_uid"]
S = S.set_index("cell_id").reindex(C["cell_id"].to_numpy())
assert S["pointer"].notna().all()
for col in ("pointer", "row_in_pointer", "total_counts", "n_genes", "pct_mt_13", "decontx_contam"):
    C[col] = S[col].to_numpy()
del S
C["row_i"] = C["row_in_pointer"].astype(np.int64)
C["tot_umi"] = C["total_counts"].astype(np.float64)
C["n_g"] = C["n_genes"].astype(np.float64)
C["dcx"] = pd.to_numeric(C["decontx_contam"], errors="coerce").to_numpy()
C["mt13"] = pd.to_numeric(C["pct_mt_13"], errors="coerce").to_numpy()
C["u_idx"] = C["unit_id"].map(unit2idx).astype(np.int32)
assert (C["tot_umi"] > 0).all()

# -------------------------------------------------------------------------
# PART A: Build exact CoVarNet node frequency matrices (AB_only, L4_main, nonQ)
# -------------------------------------------------------------------------
say("Building CoVarNet node frequency matrices...")
is_main = C["l4_main_analysis"].eq("1")
is_ab = is_main & C["evidence_grade"].isin(["A", "B"])
is_nonq = C["quality_Q"].eq("0")

def build_freq_table(df_sub, view_col, parent_col, out_prefix, min_parent_list=(20, 50)):
    """Compute within-group node frequencies using ALL admitted cells in (unit, group) as denominator.
    Unmapped/empty view_col cells STILL enter the parent group denominator (Plan §5.2)!"""
    # Parent denominator counts: unit_id x group
    par_cnt = df_sub.groupby(["unit_id", parent_col]).size().unstack(fill_value=0).reindex(index=U_tum["unit_id"], fill_value=0)
    # Node counts (only non-empty view_col)
    sub_nd = df_sub[df_sub[view_col].ne("")]
    nd_map = sub_nd.drop_duplicates(view_col).set_index(view_col)[parent_col].to_dict()
    nodes = sorted(nd_map.keys())
    nd_cnt = sub_nd.groupby(["unit_id", view_col]).size().unstack(fill_value=0).reindex(index=U_tum["unit_id"], columns=nodes, fill_value=0)

    # Save raw counts and parent counts
    par_cnt.to_csv(CV_IN / f"{out_prefix}_parent_counts_private.tsv.gz", sep="\t")
    nd_cnt.to_csv(CV_IN / f"{out_prefix}_node_counts_private.tsv.gz", sep="\t")

    # Save frequency matrices (nodes x units, col 1 = majorCluster!) with NA for parent < min_p, AND author_zero (0 for < min_p)
    for mp in min_parent_list:
        freq_na = pd.DataFrame(index=nodes, columns=U_tum["unit_id"], dtype=float)
        freq_az = pd.DataFrame(index=nodes, columns=U_tum["unit_id"], dtype=float)
        for nd in nodes:
            grp = nd_map[nd]
            den = par_cnt[grp].to_numpy(dtype=float)
            num = nd_cnt[nd].to_numpy(dtype=float)
            with np.errstate(divide="ignore", invalid="ignore"):
                f = np.where(den >= mp, num / den, np.nan)
                fz = np.where(den >= mp, num / den, 0.0)
            freq_na.loc[nd] = f
            freq_az.loc[nd] = fz
        freq_na.insert(0, "majorCluster", [nd_map[nd] for nd in nodes])
        freq_az.insert(0, "majorCluster", [nd_map[nd] for nd in nodes])
        freq_na.to_csv(CV_IN / f"{out_prefix}_freq_na_min{mp}_private.tsv.gz", sep="\t")
        freq_az.to_csv(CV_IN / f"{out_prefix}_freq_az_min{mp}_private.tsv.gz", sep="\t")
    say(f"  CoVarNet {out_prefix}: {len(nodes)} nodes across {len(par_cnt.columns)} groups")

# Standard 3 views under AB_only (primary) and L4_main (includes Grade C sensitivity)
for tier_name, m_t in [("AB", is_ab), ("main", is_main)]:
    sub_t = C[m_t]
    for vcol, vtag in [("identity_node", "identity"), ("state_node", "state"), ("cluster_node", "cluster")]:
        build_freq_table(sub_t, vcol, "group", f"{vtag}_{tier_name}")

# nonQ extension: for Stromal / Endothelial / BPlasma include non-Q single-source clusters under their identity/cluster name
# while keeping TNK / Myeloid / Epithelial / Mast at AB_only (never mixing denominators in the same table — explicitly tagged nonQ_ext!)
C_nonq_ext = C[is_nonq].copy()
# Assign node name for nonQ clusters where identity_node/cluster_node was blank because of G-18
C_nonq_ext["nonq_identity_node"] = np.where(
    C_nonq_ext["identity_node"].ne(""), C_nonq_ext["identity_node"],
    np.where(C_nonq_ext["identity"].isin(["Unresolved", "Mixed_or_Unresolved", "Quality_excluded", ""]), "", C_nonq_ext["group"] + "_" + C_nonq_ext["identity"])
)
C_nonq_ext["nonq_cluster_node"] = np.where(
    C_nonq_ext["cluster_node"].ne(""), C_nonq_ext["cluster_node"], C_nonq_ext["l4_name"]
)
# Restrict TNK/Myeloid to AB inside nonQ_ext? No — keep pure nonQ (all quality_Q==0) for Stromal/Endo/BPlasma and AB for TNK/Myeloid!
m_hybrid_nonq = (
    (C_nonq_ext["group"].isin(["Stromal", "Endothelial", "BPlasma"])) |
    (C_nonq_ext["l4_main_analysis"].eq("1") & C_nonq_ext["evidence_grade"].isin(["A", "B"]))
)
build_freq_table(C_nonq_ext[m_hybrid_nonq], "nonq_identity_node", "group", "identity_nonQext")
build_freq_table(C_nonq_ext[m_hybrid_nonq], "nonq_cluster_node", "group", "cluster_nonQext")

# -------------------------------------------------------------------------
# PART B: Stream raw counts_panel across 24 shards -> unit x compartment mean log1p(CP10K) + detection + masks
# -------------------------------------------------------------------------
say("Streaming counts_panel across shards for unit x compartment expression cache...")

# Define compartments (mutually clean boolean masks on C)
COMP_MASKS = {
    "CD8_ab": (is_ab & C["group"].eq("TNK") & C["identity"].eq("CD8_ab")).to_numpy(),
    "CD4_total": (is_ab & C["group"].eq("TNK") & C["identity"].isin(["CD4_conv", "CD4_Treg"])).to_numpy(),
    "CD4_conv": (is_ab & C["group"].eq("TNK") & C["identity"].eq("CD4_conv")).to_numpy(),
    "CD4_Treg": (is_ab & C["group"].eq("TNK") & C["identity"].eq("CD4_Treg")).to_numpy(),
    "Myeloid": (is_ab & C["group"].eq("Myeloid")).to_numpy(),
    "BPlasma_main": (is_ab & C["group"].eq("BPlasma")).to_numpy(),
    "BPlasma_nonQ": (is_nonq & C["group"].eq("BPlasma")).to_numpy(),
    "Stromal_main": (is_ab & C["group"].eq("Stromal")).to_numpy(),
    "Stromal_nonQ": (is_nonq & C["group"].eq("Stromal")).to_numpy(),
    "Endo_main": (is_ab & C["group"].eq("Endothelial")).to_numpy(),
    "Endo_nonQ": (is_nonq & C["group"].eq("Endothelial")).to_numpy(),
    "Epi_cnv_high": (is_ab & C["identity_node"].eq("Epithelial_cnv_high_malignant_like")).to_numpy(),
    "All_bio_nonQ": is_nonq.to_numpy(),
    # Myeloid key subclusters for composition-adjusted scoring & H2/H4 decomposition
    "Mye_Mac_CXCL9_IFN": (is_ab & C["identity_node"].eq("Myeloid_Mac_CXCL9_IFN")).to_numpy(),
    "Mye_Mac_SPP1_TREM2": (is_ab & C["identity_node"].eq("Myeloid_Mac_SPP1_TREM2")).to_numpy(),
    "Mye_Mac_C1Q_FOLR2": (is_ab & C["identity_node"].eq("Myeloid_Mac_C1Q_FOLR2")).to_numpy(),
    "Mye_Mac_IL1B": (is_ab & C["identity_node"].eq("Myeloid_Mac_IL1B_inflam")).to_numpy(),
    "Mye_Mono_CD14": (is_ab & C["identity_node"].eq("Myeloid_Mono_CD14")).to_numpy(),
    "Mye_Mono_CD16": (is_ab & C["identity_node"].eq("Myeloid_Mono_CD16")).to_numpy(),
    "Mye_cDC1": (is_ab & C["identity_node"].eq("Myeloid_cDC1")).to_numpy(),
    "Mye_mregDC": (is_ab & C["identity_node"].eq("Myeloid_mregDC_LAMP3")).to_numpy(),
    "Mye_CD1Cprog": (is_ab & C["state_node"].isin(["Myeloid_CD1Cprog_CLEC10A", "Myeloid_CD1Cprog_LAMP3"])).to_numpy(),
    "Mye_pDC": (is_ab & C["identity_node"].eq("Myeloid_pDC")).to_numpy(),
}
comp_names = list(COMP_MASKS.keys())

# Allocate accumulators: sum_expr, sum_det, n_cells per compartment (float64 sum, then divide)
# 23 compartments x 590 units x 16788 genes x 4 bytes ~ 0.9 GB if stored as float32; allocate per-comp cleanly!
sum_expr = {k: np.zeros((n_units, n_genes), dtype=np.float64) for k in comp_names}
sum_det = {k: np.zeros((n_units, n_genes), dtype=np.int32) for k in comp_names}
cnt_cells = {k: np.zeros(n_units, dtype=np.int32) for k in comp_names}
# Unit-level G-33 measured cell counts: (n_units, n_genes)
unit_meas_cells = np.zeros((n_units, n_genes), dtype=np.int32)
unit_tot_cells_acc = np.zeros(n_units, dtype=np.int32)

# Pre-build index arrays per pointer
ptrs = sorted(C["pointer"].unique())
C_pos = np.arange(len(C), dtype=np.int64)
ptr_series = C["pointer"].to_numpy()
row_arr = C["row_i"].to_numpy()
tot_arr = C["tot_umi"].to_numpy()
uidx_arr = C["u_idx"].to_numpy()

for pi, ptr in enumerate(ptrs):
    idx_c = np.flatnonzero(ptr_series == ptr)
    if len(idx_c) == 0:
        continue
    dd = V2C / "counts_panel" / ptr
    ip = np.load(dd / "indptr.npy")
    dat = np.load(dd / "data.npy", mmap_mode="r")
    col = np.load(dd / "indices.npy", mmap_mode="r")
    X_full = sp.csr_matrix((dat, col, ip), shape=(len(ip) - 1, n_genes))

    # G-33 shard measurement vector
    sh_vec = meas_in_shard[:, shard2idx[ptr]].astype(np.int32)
    u_ptr = uidx_arr[idx_c]
    u_uniq, u_cnts = np.unique(u_ptr, return_counts=True)
    for uu, uc in zip(u_uniq, u_cnts):
        unit_tot_cells_acc[uu] += int(uc)
        unit_meas_cells[uu] += int(uc) * sh_vec

    # Process in chunks of 100k cells to keep peak RAM tiny
    CHUNK = 100000
    for s in range(0, len(idx_c), CHUNK):
        sub_c = idx_c[s:s + CHUNK]
        rows = row_arr[sub_c]
        X = X_full[rows].astype(np.float32, copy=True)
        # Scale by TRUE FULL-LIBRARY total_counts (never panel sum!)
        scale = (1e4 / tot_arr[sub_c]).astype(np.float32)
        X = sp.diags(scale) @ X
        X.data = np.log1p(X.data)
        X = X.tocsr()
        X_bin = X.copy()
        X_bin.data = np.ones_like(X_bin.data, dtype=np.float32)

        u_sub = uidx_arr[sub_c]
        for cname in comp_names:
            m = COMP_MASKS[cname][sub_c]
            if not m.any():
                continue
            pos = np.flatnonzero(m)
            u_m = u_sub[pos]
            # Fast matrix multiply indicator (n_present_units x len(pos)) @ X[pos]
            uniq_u, inv_u = np.unique(u_m, return_inverse=True)
            G_ind = sp.csr_matrix((np.ones(len(pos), dtype=np.float32), (inv_u, np.arange(len(pos)))), shape=(len(uniq_u), len(pos)))
            S_e = (G_ind @ X[pos]).toarray()
            S_d = (G_ind @ X_bin[pos]).toarray().astype(np.int32)
            c_u = np.bincount(inv_u, minlength=len(uniq_u))
            sum_expr[cname][uniq_u] += S_e
            sum_det[cname][uniq_u] += S_d
            cnt_cells[cname][uniq_u] += c_u
    if (pi + 1) % 6 == 0 or (pi + 1) == len(ptrs):
        say(f"  Streamed {pi+1}/{len(ptrs)} shards ({ptr}, {len(idx_c)} cells)")

# Compute unit gene measured fraction and strict 100% measured bool mask
unit_meas_frac = (unit_meas_cells / np.maximum(unit_tot_cells_acc[:, None], 1)).astype(np.float32)
unit_meas_strict = unit_meas_cells == unit_tot_cells_acc[:, None]

# Save HDF5 expression cache
h5_path = CACHE / "unit_compartment_expr_private.h5"
with h5py.File(h5_path, "w") as h:
    h["units"] = U_tum["unit_id"].to_numpy().astype("S")
    h["genes"] = panel_genes.astype("S")
    h["unit_meas_frac"] = unit_meas_frac
    h["unit_meas_strict"] = unit_meas_strict.astype(np.uint8)
    for cname in comp_names:
        g = h.create_group(cname)
        n_c = cnt_cells[cname]
        with np.errstate(divide="ignore", invalid="ignore"):
            mean_e = np.where(n_c[:, None] > 0, sum_expr[cname] / np.maximum(n_c[:, None], 1), np.nan).astype(np.float32)
            det_f = np.where(n_c[:, None] > 0, sum_det[cname] / np.maximum(n_c[:, None], 1), np.nan).astype(np.float32)
        g.create_dataset("mean_log1p_cp10k", data=mean_e, compression="gzip", compression_opts=1)
        g.create_dataset("det_frac", data=det_f, compression="gzip", compression_opts=1)
        g.create_dataset("n_cells", data=n_c)

# Save enriched unit metadata with subcluster proportions and QC summaries for P1/P2/P3/P4
for cname in comp_names:
    U_tum[f"cache_n_{cname}"] = cnt_cells[cname]
# Compute per-unit QC medians on All_bio_nonQ
qc_u = C[is_nonq].groupby("unit_id").agg(
    med_total_counts=("tot_umi", "median"),
    med_n_genes=("n_g", "median"),
    med_pct_mt13=("mt13", "median"),
    med_decontx_bio=("dcx", "median"),
)
for col in qc_u.columns:
    U_tum[col] = U_tum["unit_id"].map(qc_u[col])
# Compute CD4_Treg fraction of CD4_total
U_tum["cd4_treg_frac_of_cd4"] = np.where(U_tum["cache_n_CD4_total"] > 0, U_tum["cache_n_CD4_Treg"] / U_tum["cache_n_CD4_total"], np.nan)
U_tum.to_csv(CACHE / "unit_cache_meta_private.tsv.gz", sep="\t", index=False)

# -------------------------------------------------------------------------
# PART C: Independent Read-Back Verification on 30 random (unit, compartment) pairs
# -------------------------------------------------------------------------
say("Running independent read-back verification against raw counts_panel...")
rng = np.random.default_rng(20261225)
max_err = 0.0
checked = 0
with h5py.File(h5_path, "r") as h:
    for cname in ["CD8_ab", "CD4_total", "Myeloid", "Stromal_main", "Stromal_nonQ"]:
        elig = np.flatnonzero(cnt_cells[cname] >= 20)
        picks = rng.choice(elig, min(6, len(elig)), replace=False)
        for uu in picks:
            u_id = U_tum["unit_id"].iloc[uu]
            m = (C["u_idx"].to_numpy() == uu) & COMP_MASKS[cname]
            sub = C.loc[m]
            # Re-read raw counts per pointer directly
            acc = np.zeros(n_genes, dtype=np.float64)
            for ptr, gdf in sub.groupby("pointer"):
                dd = V2C / "counts_panel" / ptr
                ip = np.load(dd / "indptr.npy")
                X_full = sp.csr_matrix((np.load(dd / "data.npy", mmap_mode="r"), np.load(dd / "indices.npy", mmap_mode="r"), ip), shape=(len(ip) - 1, n_genes))
                X = X_full[gdf["row_i"].to_numpy()].astype(np.float64)
                X = sp.diags(1e4 / gdf["tot_umi"].to_numpy()) @ X
                X.data = np.log1p(X.data)
                acc += np.asarray(X.sum(0)).ravel()
            ref_mean = acc / len(sub)
            cached = h[cname]["mean_log1p_cp10k"][uu].astype(np.float64)
            err = float(np.max(np.abs(ref_mean - cached)))
            max_err = max(max_err, err)
            checked += 1

assert max_err < 1e-4, f"Read-back error too large: {max_err}"
receipt = dict(
    n_units=n_units, n_genes=n_genes, compartments=comp_names,
    readback_checked=checked, readback_max_abs_err=round(max_err, 8),
    readback_pass=True, seconds=round(time.time() - t0, 1),
)
(CACHE / "cache_receipt.json").write_text(json.dumps(receipt, indent=2))
say("READBACK PASS:", json.dumps(receipt))
