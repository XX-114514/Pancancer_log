#!/usr/bin/env python3
"""P1: Complete Legacy Candidates (H1-H5, C0, H6 status) & User Primary CD8 Paired Evaluation
on ICI Atlas v2 L4 v1 verified shared cache.

Strictly enforces frozen feature_contract.json (commit c01f0319):
  - G-10: Only within-source patient-block permutation p & matched gene-null p interpreted (zero Wald/SE)
  - G-33: Mask-aware scoring (>=80% measured & >=5 genes per non-empty side else NaN; never zero-fills)
  - G-38: Non-ICI chemo/untreated arms strictly quarantined as separate comparator
  - Endpoints (pathological vs imaging_clinical) NEVER merged; GSE246613 = pathological; GSE266919 with/without sensitivity
  - Pre-only baseline response (zero post leakage); pre->earliest-on, pre->latest-post, pre->mean-post separated
  - Families BH-corrected separately: H1_structure, CD8_paired_primary, H2_H5_exploratory, clinical families
"""
import json, os, time
from pathlib import Path

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[v] = "1"

import h5py
import numpy as np
import pandas as pd
from scipy.stats import norm, rankdata, spearmanr

t0 = time.time()
say = lambda *m: print(f"[P1 {time.time()-t0:6.1f}s]", *m, flush=True)

BASE = Path(os.environ.get("PANCANCER_BASE", "."))
RUN_DIR = BASE / "Pan-cancer/python/PanCancer/Project_v5/runs/20261225_ici_atlas_v2_L4_niche_v1"
CACHE = RUN_DIR / "cache"
OUT = RUN_DIR / "p1_legacy"
OUT.mkdir(parents=True, exist_ok=True)
os.umask(0o077)

FC = json.loads((RUN_DIR / "deliverables/feature_contract.json").read_text())
PROGS = FC["legacy_candidates_contract"]["programs"]

U = pd.read_csv(CACHE / "unit_cache_meta_private.tsv.gz", sep="\t")
H5 = h5py.File(CACHE / "unit_compartment_expr_private.h5", "r")
h5_units = [x.decode() if isinstance(x, bytes) else str(x) for x in H5["units"][:]]
h5_genes = [x.decode() if isinstance(x, bytes) else str(x) for x in H5["genes"][:]]
assert h5_units == list(U["unit_id"]), "Unit order mismatch between meta and H5!"
g2i = {g: i for i, g in enumerate(h5_genes)}
unit_meas_strict = H5["unit_meas_strict"][:].astype(bool)  # (n_units, 16788)
unit_meas_frac = H5["unit_meas_frac"][:]                   # (n_units, 16788)

N_PERM = 10000
N_NULL = 1000
rng = np.random.default_rng(20261225)

def bh_adjust(pvals):
    p = np.asarray(pvals, dtype=float)
    q = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    if not ok.any():
        return q
    pv = p[ok]
    m = len(pv)
    order = np.argsort(pv)
    ranked = pv[order] * m / np.arange(1, m + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    ranked = np.clip(ranked, 0.0, 1.0)
    out = np.empty(m)
    out[order] = ranked
    q[ok] = out
    return q

def normal_score_within_source(vals, sources):
    """Within-source van der Waerden normal scores, centered to mean 0 per source (matches 54_tex_continuous.py)."""
    v = np.asarray(vals, dtype=float)
    s = np.asarray(sources)
    out = np.full(len(v), np.nan, dtype=float)
    for src in np.unique(s):
        idx = np.flatnonzero((s == src) & np.isfinite(v))
        if len(idx) < 3:
            continue
        r = rankdata(v[idx])
        z = norm.ppf(r / (len(idx) + 1.0))
        z = z - z.mean()
        out[idx] = z
    return out

def load_comp_expr(cname):
    E = H5[cname]["mean_log1p_cp10k"][:].astype(np.float64)
    D = H5[cname]["det_frac"][:].astype(np.float64)
    n = H5[cname]["n_cells"][:].astype(int)
    return E, D, n

# Exact program -> (compartment, genes, min_cells) registry to score
SCORE_SPECS = [
    ("H1_CD8_terminal_exhaustion", "CD8_ab", PROGS["H1_CD8_terminal_exhaustion"]["genes"], 20),
    ("H1_CD8_pre_exhaustion_GZMK", "CD8_ab", PROGS["H1_CD8_pre_exhaustion_GZMK"]["genes"], 20),
    ("H1_ctrl_CD8_cytotoxic", "CD8_ab", PROGS["H1_ctrl_CD8_cytotoxic"]["genes"], 20),
    ("H1_ctrl_CD8_naive_mem", "CD8_ab", PROGS["H1_ctrl_CD8_naive_mem"]["genes"], 20),
    ("H3_CD8_prolif", "CD8_ab", PROGS["H3_CD8_prolif"]["genes"], 20),
    ("H1_CD4_Tph_CXCL13", "CD4_total", PROGS["H1_CD4_Tph_CXCL13"]["genes"], 20),
    ("H1_CD4conv_Tph_CXCL13", "CD4_conv", PROGS["H1_CD4_Tph_CXCL13"]["genes"], 20),
    ("H3_CD4_Treg", "CD4_total", PROGS["H3_CD4_Treg"]["genes"], 20),
    ("H3_CD4_prolif", "CD4_total", PROGS["H3_CD4_prolif"]["genes"], 20),
    ("H2_Mye_CXCL9_IFN", "Myeloid", PROGS["H2_Mye_CXCL9_IFN"]["genes"], 20),
    ("H2_Mye_CXCL9_in_MacCXCL9", "Mye_Mac_CXCL9_IFN", PROGS["H2_Mye_CXCL9_IFN"]["genes"], 10),
    ("H2_Mye_cDC1_APC", "Myeloid", PROGS["H2_Mye_cDC1_APC"]["genes"], 20),
    ("H2_Mye_mregDC_LAMP3", "Myeloid", PROGS["H2_Mye_mregDC_LAMP3"]["genes"], 20),
    ("H4_Mye_SPP1_TREM2", "Myeloid", PROGS["H4_Mye_SPP1_TREM2"]["genes"], 20),
    ("H4_Mye_C1Q_FOLR2", "Myeloid", PROGS["H4_Mye_C1Q_FOLR2"]["genes"], 20),
    ("H4_Stromal_CAF_matrix_main", "Stromal_main", PROGS["H4_Stromal_CAF_matrix"]["genes"], 20),
    ("H4_Stromal_CAF_matrix_nonQ", "Stromal_nonQ", PROGS["H4_Stromal_CAF_matrix"]["genes"], 20),
    ("H4_Endo_tip_main", "Endo_main", PROGS["H4_Endo_angiogenic_tip"]["genes"], 20),
    ("H4_Endo_tip_nonQ", "Endo_nonQ", PROGS["H4_Endo_angiogenic_tip"]["genes"], 20),
    ("H5_ISG_CD8", "CD8_ab", PROGS["H5_shared_ISG"]["genes"], 20),
    ("H5_ISG_CD4", "CD4_total", PROGS["H5_shared_ISG"]["genes"], 20),
    ("H5_ISG_Myeloid", "Myeloid", PROGS["H5_shared_ISG"]["genes"], 20),
    ("H5_prolif_CD8", "CD8_ab", PROGS["H5_shared_prolif"]["genes"], 20),
    ("H5_prolif_CD4", "CD4_total", PROGS["H5_shared_prolif"]["genes"], 20),
    ("H5_prolif_Myeloid", "Myeloid", PROGS["H5_shared_prolif"]["genes"], 20),
    ("C0_stress_CD8", "CD8_ab", PROGS["C0_stress_HSP_IEG"]["genes"], 20),
    ("C0_stress_CD4", "CD4_total", PROGS["C0_stress_HSP_IEG"]["genes"], 20),
    ("C0_stress_Myeloid", "Myeloid", PROGS["C0_stress_HSP_IEG"]["genes"], 20),
    ("C0_stress_AllBio", "All_bio_nonQ", PROGS["C0_stress_HSP_IEG"]["genes"], 50),
    ("C0_blood_hb_AllBio", "All_bio_nonQ", PROGS["C0_blood_hb"]["genes"], 50),
    ("C0_platelet_AllBio", "All_bio_nonQ", PROGS["C0_platelet"]["genes"], 50),
]

all_cand_genes = {g for _, _, gs, _ in SCORE_SPECS for g in gs}

# Cache compartment matrices once & build expression/detection-matched 1,000 random gene nulls per (score_name)
comp_cache = {}
needed_comps = sorted({c for _, c, _, _ in SCORE_SPECS})
for c in needed_comps:
    comp_cache[c] = load_comp_expr(c)
say("Loaded", len(needed_comps), "compartment matrices from H5.")

# Strictly true-ICI verified tumour mask for matching expression/detection deciles
true_ici_mask = (U["is_tumour"] & U["is_true_ici"] & U["patient_verified"]).to_numpy()

def score_and_nulls(name, cname, genes, min_cells):
    E, D, n = comp_cache[cname]
    gidx = np.array([g2i[g] for g in genes], dtype=int)
    elig_u = n >= min_cells
    # G-33 mask-aware mean per unit (require >=80% measured & >=min(5, len(genes)) measured)
    min_side = min(5, len(genes))
    m_sub = unit_meas_strict[:, gidx]  # (n_units, k)
    cov = m_sub.mean(axis=1)
    n_meas = m_sub.sum(axis=1)
    ok_u = elig_u & (cov >= 0.80) & (n_meas >= min_side)
    vals = np.full(len(U), np.nan, dtype=float)
    for ui in np.flatnonzero(ok_u):
        meas_cols = gidx[m_sub[ui]]
        vals[ui] = float(np.nanmean(E[ui, meas_cols]))

    # Build 1,000 expression + detection matched random gene sets inside true-ICI eligible units
    ref_u = ok_u & true_ici_mask
    if ref_u.sum() < 15:
        return vals, None, 0
    # Pool: genes strictly measured in ALL ref_u units, finite expression, not in all_cand_genes
    full_meas = unit_meas_strict[ref_u].all(axis=0)
    pool_mask = full_meas & np.isfinite(E[ref_u]).all(axis=0) & (~np.isin(h5_genes, list(all_cand_genes)))
    pool_idx = np.flatnonzero(pool_mask)
    if len(pool_idx) < 200:
        # Relax to >=95% of ref_u units if needed (e.g. small shard)
        full_meas = unit_meas_strict[ref_u].mean(axis=0) >= 0.95
        pool_mask = full_meas & np.isfinite(E[ref_u]).all(axis=0) & (~np.isin(h5_genes, list(all_cand_genes)))
        pool_idx = np.flatnonzero(pool_mask)

    mean_e = np.nanmean(E[ref_u][:, pool_idx], axis=0)
    mean_d = np.nanmean(D[ref_u][:, pool_idx], axis=0)
    # 5x5 joint expression x detection grid (25 strata) for tight matching
    ebins = pd.qcut(rankdata(mean_e), 5, labels=False)
    dbins = pd.qcut(rankdata(mean_d), 5, labels=False)
    strata = {}
    for b1 in range(5):
        for b2 in range(5):
            strata[(b1, b2)] = pool_idx[(ebins == b1) & (dbins == b2)]
    e_edges = np.quantile(mean_e, [0.2, 0.4, 0.6, 0.8])
    d_edges = np.quantile(mean_d, [0.2, 0.4, 0.6, 0.8])

    # Target gene strata
    t_strata = []
    for gi in gidx:
        # Mean over ref_u units where gene is measured
        ru_g = ref_u & unit_meas_strict[:, gi]
        if ru_g.sum() == 0:
            ru_g = ref_u
        te = float(np.nanmean(E[ru_g, gi]))
        td = float(np.nanmean(D[ru_g, gi]))
        b1 = int(np.searchsorted(e_edges, te))
        b2 = int(np.searchsorted(d_edges, td))
        cand = strata[(b1, b2)]
        if len(cand) < 10:
            cand = pool_idx[ebins == b1]
        t_strata.append(cand)

    # Generate N_NULL random gene-set score matrices (n_units x N_NULL)
    # Vectorized fast draw: build (k, N_NULL) gene index matrix
    draws = np.vstack([rng.choice(st, size=N_NULL, replace=True) for st in t_strata])  # (k, N_NULL)
    null_mat = np.full((len(U), N_NULL), np.nan, dtype=np.float32)
    eu = np.flatnonzero(elig_u)
    E_sub = E[eu]
    # Average over k genes in chunks for speed and low memory
    acc = np.zeros((len(eu), N_NULL), dtype=np.float64)
    for j in range(len(genes)):
        acc += E_sub[:, draws[j]]
    null_mat[eu] = (acc / len(genes)).astype(np.float32)
    return vals, null_mat, len(pool_idx)

SCORES = {}
NULLS = {}
POOL_SIZES = {}
for name, cname, gs, mc in SCORE_SPECS:
    v, nm, psz = score_and_nulls(name, cname, gs, mc)
    SCORES[name] = v
    NULLS[name] = nm
    POOL_SIZES[name] = psz

# Derived difference: pre_exhaustion_GZMK - terminal_exhaustion (exact continuity with user primary CD8 plan!)
SCORES["diff_preex_minus_terminal"] = SCORES["H1_CD8_pre_exhaustion_GZMK"] - SCORES["H1_CD8_terminal_exhaustion"]
NULLS["diff_preex_minus_terminal"] = NULLS["H1_CD8_pre_exhaustion_GZMK"] - NULLS["H1_CD8_terminal_exhaustion"]
POOL_SIZES["diff_preex_minus_terminal"] = POOL_SIZES["H1_CD8_terminal_exhaustion"]

# Also add myeloid composition fractions for H2 (cDC1, mregDC, Mac_CXCL9) and CD4 Treg fraction
for col_f, num_c, den_c in [
    ("prop_Mye_cDC1", "cache_n_Mye_cDC1", "cache_n_Myeloid"),
    ("prop_Mye_mregDC", "cache_n_Mye_mregDC", "cache_n_Myeloid"),
    ("prop_Mye_Mac_CXCL9", "cache_n_Mye_Mac_CXCL9_IFN", "cache_n_Myeloid"),
    ("prop_CD4_Treg_of_CD4", "cache_n_CD4_Treg", "cache_n_CD4_total"),
]:
    SCORES[col_f] = np.where(U[den_c].to_numpy() >= 20, U[num_c].to_numpy() / np.maximum(U[den_c].to_numpy(), 1), np.nan)
    NULLS[col_f] = None

# Save private unit-level legacy score matrix for P3/P4 reuse!
score_df = U[["unit_id", "source", "pat_uid", "scope", "tissue_class", "tp_use", "phase_harmonised",
              "treatment_arm", "is_true_ici", "response", "endpoint_family", "fold_id", "split_primary",
              "backbone_model_role", "cache_n_CD8_ab", "cache_n_CD4_total", "cache_n_Myeloid",
              "cache_n_Stromal_main", "cache_n_Stromal_nonQ", "cache_n_Endo_main", "cache_n_Endo_nonQ",
              "med_total_counts", "med_n_genes", "med_decontx_bio"]].copy()
for k, v in SCORES.items():
    score_df[f"s_{k}"] = np.round(v, 5)
score_df.to_csv(OUT / "unit_legacy_scores_private.tsv.gz", sep="\t", index=False)
say("Computed and saved all", len(SCORES), "legacy unit scores + 1,000 matched gene nulls.")

# -------------------------------------------------------------------------
# PART 1: STRUCTURAL CO-VARIATION TESTS (whole-patient-block permutation + matched gene null + LOSO)
# -------------------------------------------------------------------------
def patient_block_corr_test(mask_idx, x_name, y_name, family, n_perm=N_PERM, do_loso=True):
    """Within-source normal-score centered Pearson r, whole-patient-block permutation within (source, block_size),
    plus 1,000 matched gene nulls (both x and y swapped simultaneously to preserve matching!)."""
    vx = SCORES[x_name][mask_idx]
    vy = SCORES[y_name][mask_idx]
    ok = np.isfinite(vx) & np.isfinite(vy)
    idx = mask_idx[ok]
    if len(idx) < 20:
        return None
    sub = U.iloc[idx]
    # Keep sources with >= 5 units and >= 3 distinct patients
    src_u = sub.groupby("source")["unit_id"].size()
    src_p = sub.groupby("source")["pat_uid"].nunique()
    good_s = src_u.index[(src_u >= 5) & (src_p >= 3)]
    keep = sub["source"].isin(good_s).to_numpy()
    idx = idx[keep]
    sub = U.iloc[idx].reset_index(drop=True)
    if len(sub) < 20 or sub["source"].nunique() < 2:
        return None

    srcs = sub["source"].to_numpy()
    pats = sub["pat_uid"].to_numpy()
    zx = normal_score_within_source(SCORES[x_name][idx], srcs)
    zy = normal_score_within_source(SCORES[y_name][idx], srcs)
    fin = np.isfinite(zx) & np.isfinite(zy)
    zx, zy, srcs, pats, idx = zx[fin], zy[fin], srcs[fin], pats[fin], idx[fin]
    if len(zx) < 20:
        return None

    # Pooled Pearson r on within-source centered normal scores + source-equal-weight mean r
    def calc_r(a, b):
        return float(np.dot(a, b) / np.sqrt(max(np.dot(a, a) * np.dot(b, b), 1e-30)))

    r_pool = calc_r(zx, zy)
    per_src_r = {}
    for s in sorted(np.unique(srcs)):
        ms = srcs == s
        if ms.sum() >= 5:
            per_src_r[s] = calc_r(zx[ms], zy[ms])
    r_eq = float(np.mean(list(per_src_r.values())))

    # Whole-patient-block permutation within (source, block_size) strata (exact match to 54_tex_continuous.py!)
    df_blk = pd.DataFrame({"s": srcs, "p": pats, "i": np.arange(len(srcs))})
    blocks = []
    for (s, p), g in df_blk.groupby(["s", "p"], sort=False):
        blocks.append((s, len(g), g["i"].to_numpy()))
    strata_blk = {}
    for s, sz, arr in blocks:
        strata_blk.setdefault((s, sz), []).append(arr)

    # Also build patient-level (1 unit/patient mean) check for zero-pseudoreplication sensitivity!
    pt_df = pd.DataFrame({"s": srcs, "p": pats, "x": zx, "y": zy}).groupby(["s", "p"], as_index=False).mean()
    r_pat_mean = calc_r(pt_df["x"].to_numpy(), pt_df["y"].to_numpy())

    # Pre-normalize zx, zy for ultra-fast dot product in permutation loop
    zx_u = zx / np.sqrt(max(np.dot(zx, zx), 1e-30))
    zy_u = zy / np.sqrt(max(np.dot(zy, zy), 1e-30))
    ge = 0
    perm_idx = np.arange(len(zx))
    for _ in range(n_perm):
        p_arr = perm_idx.copy()
        for (_, sz), blist in strata_blk.items():
            if len(blist) < 2:
                continue
            order = rng.permutation(len(blist))
            for k_b, src_b in enumerate(order):
                p_arr[blist[k_b]] = blist[src_b]
        rp = float(np.dot(zx_u, zy_u[p_arr]))
        if abs(rp) >= abs(r_pool):
            ge += 1
    p_perm = (1 + ge) / (1 + n_perm)

    # Matched gene null (swap both x and y when both have gene nulls; swap the gene-based side when one is proportion)
    nx_m = NULLS.get(x_name)
    ny_m = NULLS.get(y_name)
    p_gnull = np.nan
    gnull_med = np.nan
    if nx_m is not None or ny_m is not None:
        gn_rs = []
        for t in range(N_NULL):
            ax = normal_score_within_source(nx_m[idx, t], srcs) if nx_m is not None else zx
            ay = normal_score_within_source(ny_m[idx, t], srcs) if ny_m is not None else zy
            okt = np.isfinite(ax) & np.isfinite(ay)
            if okt.sum() >= 20:
                gn_rs.append(calc_r(ax[okt], ay[okt]))
        gn_rs = np.asarray(gn_rs)
        if len(gn_rs) >= 100:
            p_gnull = (1 + int((np.abs(gn_rs) >= abs(r_pool)).sum())) / (1 + len(gn_rs))
            gnull_med = float(np.median(gn_rs))

    # Leave-one-source-out worst r & sign flip check
    loso_min_r, loso_max_r, loso_sign_flip = np.nan, np.nan, False
    if do_loso and len(per_src_r) >= 3:
        lrs = []
        for s_out in per_src_r:
            m = srcs != s_out
            lrs.append(calc_r(zx[m], zy[m]))
        loso_min_r = float(min(lrs))
        loso_max_r = float(max(lrs))
        loso_sign_flip = any(np.sign(x) != np.sign(r_pool) for x in lrs)

    n_same_dir = sum(1 for v in per_src_r.values() if np.sign(v) == np.sign(r_pool))
    return dict(
        family=family, x=x_name, y=y_name,
        units=len(zx), patients=int(len(pt_df)), sources=len(per_src_r),
        r_pooled=round(r_pool, 4), r_source_eq=round(r_eq, 4), r_patient_mean=round(r_pat_mean, 4),
        p_perm=round(p_perm, 5), p_gene_null=round(p_gnull, 5) if np.isfinite(p_gnull) else np.nan,
        gene_null_median_r=round(gnull_med, 4) if np.isfinite(gnull_med) else np.nan,
        sources_same_dir=f"{n_same_dir}/{len(per_src_r)}",
        loso_min_r=round(loso_min_r, 4) if np.isfinite(loso_min_r) else np.nan,
        loso_sign_flip=loso_sign_flip,
        per_source_r=";".join(f"{k}:{v:.2f}" for k, v in per_src_r.items()),
    )

ti_idx = np.flatnonzero(true_ici_mask)
bb_idx = np.flatnonzero(true_ici_mask & U["scope"].eq("backbone").to_numpy())

STRUCT_PAIRS = [
    # H1 primary family
    ("H1_primary", "H1_CD8_terminal_exhaustion", "H1_CD4_Tph_CXCL13", ti_idx),
    ("H1_primary", "H1_CD8_terminal_exhaustion", "H1_CD4conv_Tph_CXCL13", ti_idx),
    ("H1_primary", "H1_CD8_pre_exhaustion_GZMK", "H1_CD4_Tph_CXCL13", ti_idx),
    ("H1_primary", "H1_CD8_terminal_exhaustion", "H1_ctrl_CD8_cytotoxic", ti_idx),
    ("H1_primary", "H1_CD8_terminal_exhaustion", "H1_ctrl_CD8_naive_mem", ti_idx),
    # H2 exploratory family (separate myeloid partner hypotheses!)
    ("H2_exploratory", "H1_CD8_terminal_exhaustion", "H2_Mye_CXCL9_IFN", ti_idx),
    ("H2_exploratory", "H1_CD8_terminal_exhaustion", "H2_Mye_CXCL9_in_MacCXCL9", ti_idx),
    ("H2_exploratory", "H1_CD4_Tph_CXCL13", "H2_Mye_CXCL9_IFN", ti_idx),
    ("H2_exploratory", "H1_CD8_terminal_exhaustion", "H2_Mye_cDC1_APC", ti_idx),
    ("H2_exploratory", "H1_CD4_Tph_CXCL13", "H2_Mye_cDC1_APC", ti_idx),
    ("H2_exploratory", "H1_CD8_terminal_exhaustion", "prop_Mye_cDC1", ti_idx),
    ("H2_exploratory", "H1_CD8_terminal_exhaustion", "H2_Mye_mregDC_LAMP3", ti_idx),
    ("H2_exploratory", "H1_CD4_Tph_CXCL13", "H2_Mye_mregDC_LAMP3", ti_idx),
    ("H2_exploratory", "H1_CD8_terminal_exhaustion", "prop_Mye_mregDC", ti_idx),
    ("H2_exploratory", "H1_CD8_terminal_exhaustion", "prop_Mye_Mac_CXCL9", ti_idx),
    # H3 exploratory family (Treg / proliferation)
    ("H3_exploratory", "H1_CD8_terminal_exhaustion", "H3_CD4_Treg", ti_idx),
    ("H3_exploratory", "H1_CD8_terminal_exhaustion", "prop_CD4_Treg_of_CD4", ti_idx),
    ("H3_exploratory", "H1_CD4_Tph_CXCL13", "H3_CD4_Treg", ti_idx),
    ("H3_exploratory", "H1_CD8_terminal_exhaustion", "H3_CD8_prolif", ti_idx),
    ("H3_exploratory", "H1_CD8_terminal_exhaustion", "H3_CD4_prolif", ti_idx),
    ("H3_exploratory", "H1_CD4_Tph_CXCL13", "H3_CD4_prolif", ti_idx),
    ("H3_exploratory", "H1_CD4_Tph_CXCL13", "H3_CD8_prolif", ti_idx),
    # H4 exploratory family (myeloid - stromal/vascular, strictly backbone, main vs nonQ separated!)
    ("H4_exploratory", "H4_Mye_SPP1_TREM2", "H4_Stromal_CAF_matrix_main", bb_idx),
    ("H4_exploratory", "H4_Mye_SPP1_TREM2", "H4_Stromal_CAF_matrix_nonQ", bb_idx),
    ("H4_exploratory", "H4_Mye_C1Q_FOLR2", "H4_Stromal_CAF_matrix_main", bb_idx),
    ("H4_exploratory", "H4_Mye_C1Q_FOLR2", "H4_Stromal_CAF_matrix_nonQ", bb_idx),
    ("H4_exploratory", "H4_Mye_SPP1_TREM2", "H4_Endo_tip_main", bb_idx),
    ("H4_exploratory", "H4_Mye_SPP1_TREM2", "H4_Endo_tip_nonQ", bb_idx),
    ("H4_exploratory", "H4_Mye_C1Q_FOLR2", "H4_Endo_tip_main", bb_idx),
    ("H4_exploratory", "H4_Mye_C1Q_FOLR2", "H4_Endo_tip_nonQ", bb_idx),
    ("H4_exploratory", "H4_Stromal_CAF_matrix_nonQ", "H4_Endo_tip_nonQ", bb_idx),
    # H5 exploratory family (shared ISG & prolif across immune types)
    ("H5_exploratory", "H5_ISG_CD8", "H5_ISG_CD4", ti_idx),
    ("H5_exploratory", "H5_ISG_CD8", "H5_ISG_Myeloid", ti_idx),
    ("H5_exploratory", "H5_ISG_CD4", "H5_ISG_Myeloid", ti_idx),
    ("H5_exploratory", "H5_prolif_CD8", "H5_prolif_CD4", ti_idx),
    ("H5_exploratory", "H5_prolif_CD8", "H5_prolif_Myeloid", ti_idx),
    ("H5_exploratory", "H5_prolif_CD4", "H5_prolif_Myeloid", ti_idx),
    # C0 technical reference family
    ("C0_tech_control", "C0_stress_CD8", "C0_stress_CD4", ti_idx),
    ("C0_tech_control", "C0_stress_CD8", "C0_stress_Myeloid", ti_idx),
    ("C0_tech_control", "C0_stress_CD4", "C0_stress_Myeloid", ti_idx),
    ("C0_tech_control", "H1_CD8_terminal_exhaustion", "C0_stress_AllBio", ti_idx),
    ("C0_tech_control", "H4_Mye_SPP1_TREM2", "C0_stress_AllBio", bb_idx),
    ("C0_tech_control", "H4_Mye_SPP1_TREM2", "C0_blood_hb_AllBio", bb_idx),
    ("C0_tech_control", "H4_Stromal_CAF_matrix_nonQ", "C0_stress_AllBio", bb_idx),
    ("C0_tech_control", "H4_Stromal_CAF_matrix_nonQ", "C0_blood_hb_AllBio", bb_idx),
]

struct_rows = []
for fam, x, y, m_i in STRUCT_PAIRS:
    r = patient_block_corr_test(m_i, x, y, fam)
    if r:
        struct_rows.append(r)

S_RES = pd.DataFrame(struct_rows)
# Apply BH separately per family (H1_primary vs H2-H5_exploratory combined vs C0_tech_control!)
S_RES["bh_group"] = np.where(S_RES["family"].eq("H1_primary"), "H1_primary",
                    np.where(S_RES["family"].eq("C0_tech_control"), "C0_tech_control", "H2_H5_exploratory"))
S_RES["q_perm"] = np.nan
S_RES["q_gene_null"] = np.nan
for bg, g in S_RES.groupby("bh_group"):
    S_RES.loc[g.index, "q_perm"] = np.round(bh_adjust(g["p_perm"]), 5)
    S_RES.loc[g.index, "q_gene_null"] = np.round(bh_adjust(g["p_gene_null"]), 5)
S_RES["verdict"] = np.where(
    (S_RES["q_perm"] < 0.05) & ((S_RES["q_gene_null"] < 0.05) | S_RES["q_gene_null"].isna()),
    "confirmed_both_q_lt_0.05",
    np.where((S_RES["q_perm"] < 0.10) & ((S_RES["q_gene_null"] < 0.10) | S_RES["q_gene_null"].isna()),
             "exploratory_q_lt_0.10",
             np.where(S_RES["q_perm"] < 0.05, "perm_only_failed_gene_null", "null"))
)
# Add explicit H6 deferred row
S_RES = pd.concat([S_RES, pd.DataFrame([dict(
    family="H6_literature_mcp2", x="JerbyArnon2022_Melanoma_MCP2", y="Deferred_SuppTable4_reCAPTCHA",
    units=0, patients=0, sources=0, verdict="deferred_awaiting_verified_supp_table_4",
    per_source_r="GSE120575_GSE115978_overlap=0"
)])], ignore_index=True)
S_RES.to_csv(OUT / "p1_legacy_structural_covariation.tsv", sep="\t", index=False)
say("PART 1 Structural Covariation done:", len(S_RES), "rows")
print("\n=== P1 STRUCTURAL CO-VARIATION (H1-H5, C0, H6) ===", flush=True)
print(S_RES[["family", "x", "y", "units", "patients", "sources", "r_pooled", "r_patient_mean", "p_perm", "q_perm", "p_gene_null", "q_gene_null", "sources_same_dir", "verdict"]].to_string(index=False), flush=True)

# -------------------------------------------------------------------------
# PART 2: PAIRED TREATMENT CHANGE (USER CD8 PRIMARY + ALL LEGACY PROGRAMS + NON-ICI CHEMO)
# -------------------------------------------------------------------------
def build_paired_deltas(df_u, vals, contrast="mean_post"):
    """Compute per-patient (post - pre) on within-source normal-scored values.
    Contrasts:
      - mean_post: mean(all phase=='post') - pre  [legacy definition]
      - earliest_on: GSE236581 I->II, GSE246613 Base->PD1, GSE286827 pre->post, others pre->post
      - latest_post: GSE236581 I->IV (or latest of II/III/IV), GSE246613 Base->RTPD1, GSE286827 pre->post2 (or post), others pre->post
    """
    srcs = df_u["source"].to_numpy()
    z = normal_score_within_source(vals, srcs)
    d = df_u.assign(z=z)
    d = d[np.isfinite(d["z"])].copy()
    pre = d[d["phase_harmonised"].eq("pre")].groupby(["source", "pat_uid"], as_index=False)["z"].mean().rename(columns={"z": "z_pre"})
    post_all = d[d["phase_harmonised"].eq("post")].copy()
    if contrast == "mean_post":
        post = post_all.groupby(["source", "pat_uid"], as_index=False)["z"].mean().rename(columns={"z": "z_post"})
    elif contrast == "earliest_on":
        m_on = (
            ((post_all["source"].eq("GSE236581")) & (post_all["tp_use"].eq("II"))) |
            ((post_all["source"].eq("GSE246613")) & (post_all["tp_use"].eq("PD1"))) |
            ((post_all["source"].eq("GSE286827")) & (post_all["tp_use"].eq("post"))) |
            (~post_all["source"].isin(["GSE236581", "GSE246613", "GSE286827"]))
        )
        post = post_all[m_on].groupby(["source", "pat_uid"], as_index=False)["z"].mean().rename(columns={"z": "z_post"})
    elif contrast == "latest_post":
        # Pick latest timepoint per patient
        tp_ord = {"II": 1, "III": 2, "IV": 3, "PD1": 1, "RTPD1": 2, "post": 1, "post2": 2}
        post_all["ord"] = post_all["tp_use"].map(tp_ord).fillna(1)
        post = post_all.sort_values("ord").groupby(["source", "pat_uid"], as_index=False).last()[["source", "pat_uid", "z"]].rename(columns={"z": "z_post"})
    else:
        raise ValueError(contrast)
    M = pre.merge(post, on=["source", "pat_uid"], how="inner")
    M["delta"] = M["z_post"] - M["z_pre"]
    return M

def paired_signflip_test(df_sub, mask_idx, prog_name, contrast, regime_label, family):
    M = build_paired_deltas(df_sub, SCORES[prog_name][mask_idx], contrast=contrast)
    if len(M) < 5:
        return None
    # Source-equal-weight mean delta across sources with >= 5 paired patients (and also report all-patient mean!)
    per_s = {s: g["delta"].to_numpy() for s, g in M.groupby("source") if len(g) >= 5}
    if not per_s:
        # Still record descriptive if >= 5 total
        all_d = M["delta"].to_numpy()
        obs = float(all_d.mean())
        draws = (rng.choice([-1.0, 1.0], (N_PERM, len(all_d))) * all_d).mean(axis=1)
        p_perm = (1 + int((np.abs(draws) >= abs(obs)).sum())) / (1 + N_PERM)
        return dict(family=family, regime=regime_label, contrast=contrast, program=prog_name,
                    patients=len(all_d), sources_ge5=0, mean_delta_eq=round(obs, 4), mean_delta_pooled=round(obs, 4),
                    p_perm=round(p_perm, 5), p_gene_null=np.nan, status="descriptive_lt5_per_source",
                    per_source_delta=";".join(f"{k}(n={len(g)}):{g['delta'].mean():.2f}" for k, g in M.groupby("source")))

    obs_eq = float(np.mean([v.mean() for v in per_s.values()]))
    obs_pool = float(M[M["source"].isin(per_s)]["delta"].mean())
    null_eq = np.mean([(rng.choice([-1.0, 1.0], (N_PERM, len(v))) * v).mean(axis=1) for v in per_s.values()], axis=0)
    p_perm = (1 + int((np.abs(null_eq) >= abs(obs_eq)).sum())) / (1 + N_PERM)

    # Matched gene null on identical patients & identical source-equal-weight statistic!
    nm = NULLS.get(prog_name)
    p_gnull = np.nan
    if nm is not None:
        gn_vals = []
        keep_s = set(per_s.keys())
        for t in range(N_NULL):
            Mt = build_paired_deltas(df_sub, nm[mask_idx, t], contrast=contrast)
            Mt = Mt[Mt["source"].isin(keep_s)]
            if len(Mt) >= 5 and Mt["source"].nunique() == len(keep_s):
                gn_vals.append(float(Mt.groupby("source")["delta"].mean().mean()))
        if len(gn_vals) >= 100:
            gn_arr = np.asarray(gn_vals)
            p_gnull = (1 + int((np.abs(gn_arr) >= abs(obs_eq)).sum())) / (1 + len(gn_arr))

    # Per-source breakdown
    ps_str = ";".join(f"{k}(n={len(v)}):{v.mean():+.2f}" for k, v in sorted(per_s.items()))
    same_dir = sum(1 for v in per_s.values() if np.sign(v.mean()) == np.sign(obs_eq))
    return dict(
        family=family, regime=regime_label, contrast=contrast, program=prog_name,
        patients=sum(len(v) for v in per_s.values()), sources_ge5=len(per_s),
        mean_delta_eq=round(obs_eq, 4), mean_delta_pooled=round(obs_pool, 4),
        p_perm=round(p_perm, 5), p_gene_null=round(p_gnull, 5) if np.isfinite(p_gnull) else np.nan,
        sources_same_dir=f"{same_dir}/{len(per_s)}",
        status="evaluable_multi_source" if len(per_s) >= 2 else "single_source_descriptive",
        per_source_delta=ps_str,
    )

# Build strict CD8 mask (111 paired patients!) and AB>=20 true-ICI mask, plus chemo-only comparator mask
cd8_strict_mask = true_ici_mask & (U["n_CD8_id_AB"] >= 100).to_numpy() & (U["n_CD4_total_AB"] >= 100).to_numpy() & (U["n_TNK_AB"] >= 200).to_numpy()
chemo_mask = (U["is_tumour"] & (~U["is_true_ici"]) & U["treatment_arm"].str.contains("Chemo_only", na=False)).to_numpy()

CD8_PRIMARY_PROGS = ["H1_CD8_terminal_exhaustion", "H1_CD8_pre_exhaustion_GZMK", "diff_preex_minus_terminal",
                     "H1_ctrl_CD8_cytotoxic", "H1_ctrl_CD8_naive_mem", "H3_CD8_prolif"]
LEGACY_ALL_PROGS = [
    "H1_CD8_terminal_exhaustion", "H1_CD8_pre_exhaustion_GZMK", "diff_preex_minus_terminal",
    "H1_CD4_Tph_CXCL13", "H3_CD4_Treg", "H3_CD8_prolif", "H3_CD4_prolif",
    "H2_Mye_CXCL9_IFN", "H2_Mye_cDC1_APC", "H2_Mye_mregDC_LAMP3",
    "H4_Mye_SPP1_TREM2", "H4_Mye_C1Q_FOLR2", "H4_Stromal_CAF_matrix_main", "H4_Stromal_CAF_matrix_nonQ",
    "H4_Endo_tip_nonQ", "H5_ISG_CD8", "H5_ISG_CD4", "H5_ISG_Myeloid",
    "C0_stress_CD8", "C0_stress_AllBio", "C0_blood_hb_AllBio",
]

pair_rows = []
# 2A: User's primary CD8 paired family (strict CD8 111 pairs across all 3 contrasts!)
idx_cd8 = np.flatnonzero(cd8_strict_mask)
for con in ("mean_post", "earliest_on", "latest_post"):
    for p in CD8_PRIMARY_PROGS:
        r = paired_signflip_test(U.iloc[idx_cd8], idx_cd8, p, con, "CD8_strict_111", "CD8_paired_primary")
        if r: pair_rows.append(r)

# 2B: Full legacy programs on AB>=20 true-ICI (mean_post + earliest_on + latest_post)
for con in ("mean_post", "earliest_on", "latest_post"):
    for p in LEGACY_ALL_PROGS:
        r = paired_signflip_test(U.iloc[ti_idx], ti_idx, p, con, "true_ici_AB20", "legacy_paired_all")
        if r: pair_rows.append(r)

# 2C: Non-ICI chemo-only comparator (GSE169246 Paclitaxel + GSE266919 NabPTX) — strictly separate!
idx_ch = np.flatnonzero(chemo_mask)
for p in ["H1_CD8_terminal_exhaustion", "H1_CD8_pre_exhaustion_GZMK", "H1_CD4_Tph_CXCL13", "H2_Mye_CXCL9_IFN", "H3_CD4_Treg", "H5_ISG_CD8", "H5_ISG_Myeloid"]:
    r = paired_signflip_test(U.iloc[idx_ch], idx_ch, p, "mean_post", "non_ici_chemo_comparator", "non_ici_comparator")
    if r: pair_rows.append(r)

P_RES = pd.DataFrame(pair_rows)
P_RES["q_perm"] = np.nan
P_RES["q_gene_null"] = np.nan
for (fam, reg, con), g in P_RES.groupby(["family", "regime", "contrast"]):
    P_RES.loc[g.index, "q_perm"] = np.round(bh_adjust(g["p_perm"]), 5)
    P_RES.loc[g.index, "q_gene_null"] = np.round(bh_adjust(g["p_gene_null"]), 5)
P_RES["verdict"] = np.where(
    P_RES["status"].ne("evaluable_multi_source"), P_RES["status"],
    np.where((P_RES["q_perm"] < 0.05) & (P_RES["q_gene_null"] < 0.05), "confirmed_both_q_lt_0.05",
    np.where((P_RES["q_perm"] < 0.10) & (P_RES["q_gene_null"] < 0.10), "exploratory_q_lt_0.10",
    np.where(P_RES["q_perm"] < 0.05, "perm_only_failed_gene_null", "null")))
)
P_RES.to_csv(OUT / "p1_legacy_paired_change.tsv", sep="\t", index=False)
say("PART 2 Paired Change done:", len(P_RES), "rows")
print("\n=== USER PRIMARY CD8 PAIRED FAMILY (STRICT 111 PAIRS) ===", flush=True)
print(P_RES[P_RES["family"].eq("CD8_paired_primary")][["contrast", "program", "patients", "sources_ge5", "mean_delta_eq", "p_perm", "q_perm", "p_gene_null", "q_gene_null", "sources_same_dir", "verdict"]].to_string(index=False), flush=True)

# 2D: Paired within-patient DELTA co-variation (does ΔTex track ΔTph and ΔCXCL9_Mye?)
delta_cov_rows = []
for x, y in [("H1_CD8_terminal_exhaustion", "H1_CD4_Tph_CXCL13"),
             ("H1_CD8_terminal_exhaustion", "H2_Mye_CXCL9_IFN"),
             ("H1_CD4_Tph_CXCL13", "H2_Mye_CXCL9_IFN"),
             ("H1_CD8_terminal_exhaustion", "H3_CD4_Treg"),
             ("H5_ISG_CD8", "H5_ISG_Myeloid"),
             ("H5_ISG_CD8", "H5_ISG_CD4")]:
    Mx = build_paired_deltas(U.iloc[ti_idx], SCORES[x][ti_idx], "mean_post").rename(columns={"delta": "dx"})
    My = build_paired_deltas(U.iloc[ti_idx], SCORES[y][ti_idx], "mean_post").rename(columns={"delta": "dy"})
    M = Mx[["source", "pat_uid", "dx"]].merge(My[["source", "pat_uid", "dy"]], on=["source", "pat_uid"])
    # Center delta within source
    good_s = M.groupby("source").size()
    M = M[M["source"].isin(good_s.index[good_s >= 5])].copy()
    if len(M) < 15: continue
    dx = (M["dx"] - M.groupby("source")["dx"].transform("mean")).to_numpy()
    dy = (M["dy"] - M.groupby("source")["dy"].transform("mean")).to_numpy()
    srcs = M["source"].to_numpy()
    obs_r = float(np.dot(dx, dy) / np.sqrt(max(np.dot(dx, dx) * np.dot(dy, dy), 1e-30)))
    # Within-source permutation of patients
    s_groups = [np.flatnonzero(srcs == s) for s in np.unique(srcs)]
    dx_u = dx / np.sqrt(max(np.dot(dx, dx), 1e-30))
    dy_u = dy / np.sqrt(max(np.dot(dy, dy), 1e-30))
    ge = 0
    for _ in range(N_PERM):
        p = np.arange(len(dx))
        for g in s_groups:
            p[g] = rng.permutation(g)
        if abs(float(np.dot(dx_u, dy_u[p]))) >= abs(obs_r):
            ge += 1
    p_perm = (1 + ge) / (1 + N_PERM)
    # Matched gene null on paired deltas
    nx_m, ny_m = NULLS[x], NULLS[y]
    gn_r = []
    for t in range(N_NULL):
        Mxt = build_paired_deltas(U.iloc[ti_idx], nx_m[ti_idx, t], "mean_post").rename(columns={"delta": "dx"})
        Myt = build_paired_deltas(U.iloc[ti_idx], ny_m[ti_idx, t], "mean_post").rename(columns={"delta": "dy"})
        Mt = Mxt[["source", "pat_uid", "dx"]].merge(Myt[["source", "pat_uid", "dy"]], on=["source", "pat_uid"])
        Mt = Mt[Mt["source"].isin(good_s.index[good_s >= 5])]
        if len(Mt) >= 15:
            ax = (Mt["dx"] - Mt.groupby("source")["dx"].transform("mean")).to_numpy()
            ay = (Mt["dy"] - Mt.groupby("source")["dy"].transform("mean")).to_numpy()
            gn_r.append(float(np.dot(ax, ay) / np.sqrt(max(np.dot(ax, ax) * np.dot(ay, ay), 1e-30))))
    p_gn = (1 + int((np.abs(gn_r) >= abs(obs_r)).sum())) / (1 + len(gn_r)) if len(gn_r) >= 100 else np.nan
    delta_cov_rows.append(dict(x=x, y=y, paired_patients=len(M), sources=int(M["source"].nunique()),
                               r_delta_pooled=round(obs_r, 4), p_perm=round(p_perm, 5), p_gene_null=round(p_gn, 5)))
DC_RES = pd.DataFrame(delta_cov_rows)
DC_RES["q_perm"] = np.round(bh_adjust(DC_RES["p_perm"]), 5)
DC_RES["q_gene_null"] = np.round(bh_adjust(DC_RES["p_gene_null"]), 5)
DC_RES.to_csv(OUT / "p1_legacy_paired_delta_covariation.tsv", sep="\t", index=False)
print("\n=== P1 PAIRED DELTA (POST-PRE) CO-VARIATION ===", flush=True)
print(DC_RES.to_string(index=False), flush=True)

# -------------------------------------------------------------------------
# PART 3: BASELINE PRE-ONLY RESPONSE (R vs NR) & CHANGE x RESPONSE INTERACTION (SEPARATE ENDPOINT FAMILIES!)
# -------------------------------------------------------------------------
def two_group_endpoint_test(df_sub, mask_idx, prog_name, endpoint_family, question, regime_label, excl_266919=False):
    """Within-source equal-weight mean(R - NR), stratified patient R/NR label permutation (10,000x) + 1,000 gene nulls."""
    sub = df_sub.copy()
    sub["_val"] = SCORES[prog_name][mask_idx]
    if excl_266919:
        sub = sub[sub["source"].ne("GSE266919")]
    sub = sub[sub["endpoint_family"].eq(endpoint_family) & sub["response"].isin(["R", "NR"])].copy()
    if question == "baseline_pre_R_vs_NR":
        sub = sub[sub["phase_harmonised"].eq("pre") & np.isfinite(sub["_val"])].copy()
        if len(sub) < 10:
            return None
        # Within-source normal score on PRE-ONLY units!
        sub["_z"] = normal_score_within_source(sub["_val"].to_numpy(), sub["source"].to_numpy())
        pt = sub[np.isfinite(sub["_z"])].groupby(["source", "pat_uid"], as_index=False).agg(val=("_z", "mean"), resp=("response", "first"))
    elif question == "post_only_descriptive":
        sub = sub[sub["phase_harmonised"].eq("post") & np.isfinite(sub["_val"])].copy()
        if len(sub) < 10:
            return None
        sub["_z"] = normal_score_within_source(sub["_val"].to_numpy(), sub["source"].to_numpy())
        pt = sub[np.isfinite(sub["_z"])].groupby(["source", "pat_uid"], as_index=False).agg(val=("_z", "mean"), resp=("response", "first"))
    elif question == "interaction_delta_R_vs_NR":
        M = build_paired_deltas(sub, sub["_val"].to_numpy(), "mean_post")
        resp_map = sub.groupby(["source", "pat_uid"])["response"].first().reset_index()
        pt = M.merge(resp_map, on=["source", "pat_uid"]).rename(columns={"delta": "val", "response": "resp"})
    else:
        raise ValueError(question)

    # Qualifying sources: >= 5 R AND >= 5 NR
    qual = {}
    all_desc = []
    for s, g in pt.groupby("source"):
        r_v = g.loc[g["resp"].eq("R"), "val"].to_numpy()
        nr_v = g.loc[g["resp"].eq("NR"), "val"].to_numpy()
        if len(r_v) >= 1 and len(nr_v) >= 1:
            all_desc.append(f"{s}({len(r_v)}R/{len(nr_v)}NR):{r_v.mean()-nr_v.mean():+.2f}")
        if len(r_v) >= 5 and len(nr_v) >= 5:
            qual[s] = (g["val"].to_numpy(), (g["resp"].to_numpy() == "R"))

    if not qual:
        return dict(question=question, endpoint_family=endpoint_family, regime=regime_label, excl_266919=excl_266919,
                    program=prog_name, qual_sources=0, total_R=0, total_NR=0,
                    diff_R_minus_NR_eq=np.nan, p_perm=np.nan, p_gene_null=np.nan,
                    status="underpowered_descriptive_only", per_source=";".join(all_desc))

    obs_eq = float(np.mean([v[g].mean() - v[~g].mean() for v, g in qual.values()]))
    # 10,000 within-source label permutations
    null_d = np.zeros(N_PERM)
    for v, g in qual.values():
        n_tot = len(v); n_r = int(g.sum()); n_nr = n_tot - n_r
        s_tot = v.sum()
        # Fast vectorized permutation
        diffs = np.empty(N_PERM)
        for pi in range(N_PERM):
            sel = rng.choice(n_tot, n_r, replace=False)
            sr = v[sel].sum()
            diffs[pi] = sr / n_r - (s_tot - sr) / n_nr
        null_d += diffs
    null_d /= len(qual)
    p_perm = (1 + int((np.abs(null_d) >= abs(obs_eq)).sum())) / (1 + N_PERM)

    # 1,000 matched gene nulls on identical qualifying sources
    nm = NULLS.get(prog_name)
    p_gn = np.nan
    if nm is not None:
        keep_s = set(qual.keys())
        gn_vals = []
        sub_idx_pos = df_sub.index.get_indexer(sub.index)
        for t in range(N_NULL):
            vt = nm[mask_idx, t][sub_idx_pos]
            if question in ("baseline_pre_R_vs_NR", "post_only_descriptive"):
                zt = normal_score_within_source(vt, sub["source"].to_numpy())
                tmp = pd.DataFrame({"s": sub["source"].to_numpy(), "p": sub["pat_uid"].to_numpy(), "r": sub["response"].to_numpy(), "z": zt})
                tmp = tmp[tmp["s"].isin(keep_s) & np.isfinite(tmp["z"])]
                qpt = tmp.groupby(["s", "p"], as_index=False).agg(z=("z", "mean"), r=("r", "first"))
                sdiffs = []
                for s in keep_s:
                    gs = qpt[qpt["s"].eq(s)]
                    rv = gs.loc[gs["r"].eq("R"), "z"]; nrv = gs.loc[gs["r"].eq("NR"), "z"]
                    if len(rv) >= 5 and len(nrv) >= 5:
                        sdiffs.append(float(rv.mean() - nrv.mean()))
                if len(sdiffs) == len(keep_s):
                    gn_vals.append(float(np.mean(sdiffs)))
            else:
                Mt = build_paired_deltas(sub, vt, "mean_post")
                Mt = Mt.merge(sub.groupby(["source", "pat_uid"])["response"].first().reset_index(), on=["source", "pat_uid"])
                sdiffs = []
                for s in keep_s:
                    gs = Mt[Mt["source"].eq(s)]
                    rv = gs.loc[gs["response"].eq("R"), "delta"]; nrv = gs.loc[gs["response"].eq("NR"), "delta"]
                    if len(rv) >= 5 and len(nrv) >= 5:
                        sdiffs.append(float(rv.mean() - nrv.mean()))
                if len(sdiffs) == len(keep_s):
                    gn_vals.append(float(np.mean(sdiffs)))
        if len(gn_vals) >= 100:
            p_gn = (1 + int((np.abs(gn_vals) >= abs(obs_eq)).sum())) / (1 + len(gn_vals))

    tot_r = sum(int(g.sum()) for _, g in qual.values())
    tot_nr = sum(int((~g).sum()) for _, g in qual.values())
    return dict(
        question=question, endpoint_family=endpoint_family, regime=regime_label, excl_266919=excl_266919,
        program=prog_name, qual_sources=len(qual), total_R=tot_r, total_NR=tot_nr,
        diff_R_minus_NR_eq=round(obs_eq, 4), p_perm=round(p_perm, 5),
        p_gene_null=round(p_gn, 5) if np.isfinite(p_gn) else np.nan,
        status="evaluable_multi_source" if len(qual) >= 2 else "single_source_descriptive",
        per_source=";".join(all_desc),
    )

clin_rows = []
for ef in ("pathological", "imaging_clinical"):
    for reg, m_i, progs_use in [
        ("CD8_strict", idx_cd8, CD8_PRIMARY_PROGS + ["H1_CD4_Tph_CXCL13", "H3_CD4_Treg", "H5_ISG_CD8"]),
        ("true_ici_AB20", ti_idx, LEGACY_ALL_PROGS),
    ]:
        for excl266 in ([False, True] if ef == "imaging_clinical" else [False]):
            for q in ("baseline_pre_R_vs_NR", "interaction_delta_R_vs_NR", "post_only_descriptive"):
                for p in progs_use:
                    r = two_group_endpoint_test(U.iloc[m_i], m_i, p, ef, q, reg, excl_266919=excl266)
                    if r: clin_rows.append(r)

C_RES = pd.DataFrame(clin_rows)
C_RES["q_perm"] = np.nan
C_RES["q_gene_null"] = np.nan
for (q, ef, reg, ex), g in C_RES.groupby(["question", "endpoint_family", "regime", "excl_266919"]):
    ev = g[g["status"].eq("evaluable_multi_source")]
    if len(ev):
        C_RES.loc[ev.index, "q_perm"] = np.round(bh_adjust(ev["p_perm"]), 5)
        C_RES.loc[ev.index, "q_gene_null"] = np.round(bh_adjust(ev["p_gene_null"]), 5)
C_RES["verdict"] = np.where(
    C_RES["status"].ne("evaluable_multi_source"), C_RES["status"],
    np.where((C_RES["q_perm"] < 0.05) & (C_RES["q_gene_null"] < 0.05), "confirmed_both_q_lt_0.05",
    np.where((C_RES["q_perm"] < 0.10) & (C_RES["q_gene_null"] < 0.10), "exploratory_q_lt_0.10",
    np.where(C_RES["q_perm"] < 0.05, "perm_only_failed_gene_null", "null")))
)
C_RES.to_csv(OUT / "p1_legacy_clinical_response_and_interaction.tsv", sep="\t", index=False)
say("PART 3 Clinical Response & Interaction done:", len(C_RES), "rows")
print("\n=== P1 BASELINE PRE-ONLY R vs NR & INTERACTION (EVALUABLE MULTI-SOURCE) ===", flush=True)
ev_c = C_RES[C_RES["status"].eq("evaluable_multi_source") & C_RES["question"].isin(["baseline_pre_R_vs_NR", "interaction_delta_R_vs_NR"])]
print(ev_c[["question", "endpoint_family", "regime", "excl_266919", "program", "qual_sources", "total_R", "total_NR", "diff_R_minus_NR_eq", "p_perm", "q_perm", "p_gene_null", "q_gene_null", "verdict"]].to_string(index=False), flush=True)

H5.close()
say("P1 COMPLETE.")
