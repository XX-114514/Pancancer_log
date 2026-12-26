#!/usr/bin/env python3
"""P4b Audit Reconciliation (read-only over v1 artifacts -> writes strictly to p4b_audit_reconciliation/):
Directly resolves all quantitative verification points from docs/reviews/ICI_L4_GEMINI_EXECUTION_REVIEW_20261225.md
and docs/ICI_L4_NEXT_RUN_20261225.md WITHOUT overwriting any v1 outputs:
  1. Exact RAW-SCALE CD8 paired primary test (111 strict pairs across all 9 sources AND 109 pairs across 8 sources >=5),
     with 10,000x two-sided sign-flip permutation, 1,000x matched gene null on raw scale, and LOSO sign check.
  2. CoVarNet full-union zero-padded cosine verification (draw50, seed3, LOSO4) + retained loading mass check.
  3. DIALOGUE strict >=5 per non-empty side check + family-wise joint BH max(p_perm, p_gnull) audit.
  4. Exploratory (post-P1) same-specimen / same-timepoint 3-lineage paired-delta triad (Tex-Tph-Mye_CXCL9)
     with frozen-row matched gene nulls, shared-gene removal, and ISG partialization.
"""
import json, os, time
from pathlib import Path

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[v] = "1"

import h5py
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.stats import norm, rankdata

t0 = time.time()
say = lambda *m: print(f"[P4b {time.time()-t0:6.1f}s]", *m, flush=True)

BASE = Path(os.environ.get("PANCANCER_BASE", "."))
RUN_DIR = BASE / "Pan-cancer/python/PanCancer/Project_v5/runs/20261225_ici_atlas_v2_L4_niche_v1"
CACHE = RUN_DIR / "cache"
P1 = RUN_DIR / "p1_legacy"
P2A = RUN_DIR / "p2a_covarnet"
P2B = RUN_DIR / "p2b_dialogue/analysis"
OUT = RUN_DIR / "p4b_audit_reconciliation"
OUT.mkdir(parents=True, exist_ok=True)
os.umask(0o077)

rng = np.random.default_rng(20261225)
N_PERM = 10000
N_GNULL = 1000

def bh_adjust(pvals):
    p = np.asarray(pvals, dtype=float)
    q = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    if not ok.any(): return q
    pv = p[ok]; m = len(pv); order = np.argsort(pv)
    ranked = np.clip(np.minimum.accumulate((pv[order] * m / np.arange(1, m + 1))[::-1])[::-1], 0.0, 1.0)
    out = np.empty(m); out[order] = ranked; q[ok] = out
    return q

FC = json.loads((RUN_DIR / "deliverables/feature_contract.json").read_text())
U = pd.read_csv(CACHE / "unit_cache_meta_private.tsv.gz", sep="\t").set_index("unit_id")
LEG = pd.read_csv(P1 / "unit_legacy_scores_private.tsv.gz", sep="\t").set_index("unit_id")
H5 = h5py.File(CACHE / "unit_compartment_expr_private.h5", "r")
h5_genes = [x.decode() if isinstance(x, bytes) else str(x) for x in H5["genes"][:]]
g2i = {g: i for i, g in enumerate(h5_genes)}
unit_meas_strict = H5["unit_meas_strict"][:].astype(bool)

# =========================================================================
# 1. EXACT RAW-SCALE CD8 PAIRED PRIMARY TEST (111 strict pairs, 9 sources vs 8 >=5)
# =========================================================================
say("1) Computing exact RAW-SCALE CD8 paired primary test (9 all-sources & 8 >=5-pair sources)...")
cd8_strict_df = U[U["is_true_ici"] & U["patient_verified"] & (U["n_CD8_id_AB"] >= 100) & (U["n_CD4_total_AB"] >= 100) & (U["n_TNK_AB"] >= 200)].copy()
E_cd8 = H5["CD8_ab"]["mean_log1p_cp10k"][:].astype(np.float64)
D_cd8 = H5["CD8_ab"]["det_frac"][:].astype(np.float64)
nc_cd8 = H5["CD8_ab"]["n_cells"][:].astype(int)

PROGS_FC = FC["legacy_candidates_contract"]["programs"]
CD8_PROGS = {
    "H1_CD8_terminal_exhaustion": PROGS_FC["H1_CD8_terminal_exhaustion"]["genes"],
    "H1_CD8_pre_exhaustion_GZMK": PROGS_FC["H1_CD8_pre_exhaustion_GZMK"]["genes"],
    "H1_ctrl_CD8_cytotoxic": PROGS_FC["H1_ctrl_CD8_cytotoxic"]["genes"],
    "H1_ctrl_CD8_naive_mem": PROGS_FC["H1_ctrl_CD8_naive_mem"]["genes"],
    "H3_CD8_prolif": PROGS_FC["H3_CD8_prolif"]["genes"],
}

# Build expression x detection (5x5) matched random pool on CD8_strict units
u_idx_strict = U.index.get_indexer(cd8_strict_df.index)
meas_ok = unit_meas_strict[u_idx_strict].all(axis=0)
Es = E_cd8[u_idx_strict]
Ds = D_cd8[u_idx_strict]
all_cd8_genes = {g for gs in CD8_PROGS.values() for g in gs}
pool_cd8 = np.flatnonzero(meas_ok & np.isfinite(Es).all(axis=0) & (Es.std(axis=0) > 1e-8) & (~np.isin(h5_genes, list(all_cd8_genes))))
me = Es[:, pool_cd8].mean(axis=0); md = Ds[:, pool_cd8].mean(axis=0)
eb = pd.qcut(rankdata(me), 5, labels=False); db = pd.qcut(rankdata(md), 5, labels=False)
strata = {(i, j): pool_cd8[(eb == i) & (db == j)] for i in range(5) for j in range(5)}
ee = np.quantile(me, [0.2, 0.4, 0.6, 0.8]); de = np.quantile(md, [0.2, 0.4, 0.6, 0.8])

def draw_raw_gene_null(gene_list):
    # Sample WITHOUT replacement per draw across the gene_list to preserve unique gene count!
    g_bins = []
    for g in gene_list:
        gi = g2i[g]
        b1 = int(np.searchsorted(ee, float(Es[:, gi].mean())))
        b2 = int(np.searchsorted(de, float(Ds[:, gi].mean())))
        st = strata[(b1, b2)]
        if len(st) < 15: st = pool_cd8[eb == b1]
        g_bins.append(st)
    mat = np.empty((len(u_idx_strict), N_GNULL), dtype=np.float64)
    for t in range(N_GNULL):
        chosen = []
        used = set()
        for st in g_bins:
            avail = [x for x in st if x not in used]
            pick = int(rng.choice(avail if avail else st))
            chosen.append(pick); used.add(pick)
        mat[:, t] = Es[:, chosen].mean(axis=1)
    return mat

def raw_paired_deltas(df_sub, val_vec, contrast="mean_post"):
    d = df_sub[["source", "pat_uid", "phase_harmonised", "tp_use"]].copy()
    d["v"] = val_vec
    d = d[np.isfinite(d["v"])]
    pre = d[d["phase_harmonised"].eq("pre")].groupby(["source", "pat_uid"], as_index=False)["v"].mean().rename(columns={"v": "v_pre"})
    post_all = d[d["phase_harmonised"].eq("post")].copy()
    if contrast == "mean_post":
        post = post_all.groupby(["source", "pat_uid"], as_index=False)["v"].mean().rename(columns={"v": "v_post"})
    elif contrast == "earliest_on":
        m_on = (
            ((post_all["source"].eq("GSE236581")) & (post_all["tp_use"].eq("II"))) |
            ((post_all["source"].eq("GSE246613")) & (post_all["tp_use"].eq("PD1"))) |
            ((post_all["source"].eq("GSE286827")) & (post_all["tp_use"].eq("post"))) |
            (~post_all["source"].isin(["GSE236581", "GSE246613", "GSE286827"]))
        )
        post = post_all[m_on].groupby(["source", "pat_uid"], as_index=False)["v"].mean().rename(columns={"v": "v_post"})
    elif contrast == "latest_post":
        tp_ord = {"II": 1, "III": 2, "IV": 3, "PD1": 1, "RTPD1": 2, "post": 1, "post2": 2}
        post_all["ord"] = post_all["tp_use"].map(tp_ord).fillna(1)
        post = post_all.sort_values("ord").groupby(["source", "pat_uid"], as_index=False).last()[["source", "pat_uid", "v"]].rename(columns={"v": "v_post"})
    M = pre.merge(post, on=["source", "pat_uid"], how="inner")
    M["delta"] = M["v_post"] - M["v_pre"]
    return M

raw_gn_mats = {p: draw_raw_gene_null(gs) for p, gs in CD8_PROGS.items()}
raw_gn_mats["diff_preex_minus_terminal"] = raw_gn_mats["H1_CD8_pre_exhaustion_GZMK"] - raw_gn_mats["H1_CD8_terminal_exhaustion"]

raw_cd8_rows = []
for con in ("mean_post", "earliest_on", "latest_post"):
    for min_per_src, scope_lbl in [(1, "all_sources_strict111"), (5, "sources_ge5_strict109")]:
        for prog in list(CD8_PROGS.keys()) + ["diff_preex_minus_terminal"]:
            if prog == "diff_preex_minus_terminal":
                obs_vec = LEG.loc[cd8_strict_df.index, "s_H1_CD8_pre_exhaustion_GZMK"].to_numpy(float) - LEG.loc[cd8_strict_df.index, "s_H1_CD8_terminal_exhaustion"].to_numpy(float)
            else:
                obs_vec = LEG.loc[cd8_strict_df.index, f"s_{prog}"].to_numpy(float)
            M = raw_paired_deltas(cd8_strict_df, obs_vec, contrast=con)
            per_s = {s: g["delta"].to_numpy() for s, g in M.groupby("source") if len(g) >= min_per_src}
            obs_eq = float(np.mean([a.mean() for a in per_s.values()]))
            # 10,000x two-sided within-source sign-flip permutation
            s_nulls = []
            for s, arr in sorted(per_s.items()):
                flips = rng.choice([-1.0, 1.0], (N_PERM, len(arr)))
                s_nulls.append((flips * arr).mean(axis=1))
            null_eq = np.mean(s_nulls, axis=0)
            p_perm = (1 + int((np.abs(null_eq) >= abs(obs_eq) - 1e-12).sum())) / (1 + N_PERM)
            # LOSO sign check
            s_means = {s: float(a.mean()) for s, a in per_s.items()}
            loso_vals = [float(np.mean([v for k, v in s_means.items() if k != s_out])) for s_out in s_means]
            loso_flip = any((v * obs_eq) <= 0 for v in loso_vals)

            # Exact frozen-row 1,000x matched gene null on RAW scale!
            gn_mat = raw_gn_mats[prog]
            keep_s = set(per_s.keys())
            # Build fixed row map for pre/post once
            df_t = cd8_strict_df.reset_index()
            srcs = df_t["source"].to_numpy(); pats = df_t["pat_uid"].to_numpy()
            ph = df_t["phase_harmonised"].to_numpy(); tp = df_t["tp_use"].to_numpy()
            is_pre = ph == "pre"; is_post = ph == "post"
            if con == "earliest_on":
                is_post = is_post & (
                    ((srcs == "GSE236581") & (tp == "II")) |
                    ((srcs == "GSE246613") & (tp == "PD1")) |
                    ((srcs == "GSE286827") & (tp == "post")) |
                    (~np.isin(srcs, ["GSE236581", "GSE246613", "GSE286827"]))
                )
            tp_ord_map = {"II": 1, "III": 2, "IV": 3, "PD1": 1, "RTPD1": 2, "post": 1, "post2": 2}
            gn_s_means = []
            for s in sorted(keep_s):
                ms = srcs == s
                pre_m, post_m = {}, {}
                for i in np.flatnonzero(ms & is_pre): pre_m.setdefault(pats[i], []).append(i)
                for i in np.flatnonzero(ms & is_post): post_m.setdefault(pats[i], []).append(i)
                cp = sorted(set(pre_m) & set(post_m))
                ds = np.empty((len(cp), N_GNULL))
                for pi, p in enumerate(cp):
                    vp = gn_mat[pre_m[p]].mean(axis=0)
                    p_is = post_m[p]
                    if con == "latest_post" and len(p_is) > 1:
                        best = max(p_is, key=lambda idx: tp_ord_map.get(str(tp[idx]), 1))
                        vq = gn_mat[best]
                    else:
                        vq = gn_mat[p_is].mean(axis=0)
                    ds[pi] = vq - vp
                gn_s_means.append(ds.mean(axis=0))
            gn_eq = np.mean(np.vstack(gn_s_means), axis=0)
            p_gn = (1 + int((np.abs(gn_eq) >= abs(obs_eq) - 1e-12).sum())) / (1 + N_GNULL)

            raw_cd8_rows.append(dict(
                contrast=con, scope=scope_lbl, program=prog,
                n_sources=len(per_s), n_patients=sum(len(a) for a in per_s.values()),
                raw_delta_eq=round(obs_eq, 5), p_perm=round(p_perm, 5), p_gene_null=round(p_gn, 5),
                loso_min=round(min(loso_vals), 5), loso_max=round(max(loso_vals), 5), loso_sign_flip=loso_flip,
                per_source=";".join(f"{k}(n={len(per_s[k])}):{s_means[k]:+.4f}" for k in sorted(per_s)),
            ))

RAW_CD8 = pd.DataFrame(raw_cd8_rows)
for (con, sc), g in RAW_CD8.groupby(["contrast", "scope"]):
    RAW_CD8.loc[g.index, "q_perm"] = np.round(bh_adjust(g["p_perm"]), 5)
    RAW_CD8.loc[g.index, "q_gene_null"] = np.round(bh_adjust(g["p_gene_null"]), 5)
RAW_CD8.to_csv(OUT / "p4b_raw_scale_cd8_paired_primary.tsv", sep="\t", index=False)
print("\n=== RAW-SCALE CD8 PAIRED PRIMARY (111 STRICT PAIRS & 109 >=5-PAIR SUBSET) ===", flush=True)
print(RAW_CD8[["contrast", "scope", "program", "n_sources", "n_patients", "raw_delta_eq", "p_perm", "q_perm", "p_gene_null", "q_gene_null", "loso_sign_flip"]].to_string(index=False), flush=True)

# =========================================================================
# 2. COVARNET FULL-UNION ZERO-PADDED COSINE AUDIT (Audit #2)
# =========================================================================
say("2) Auditing CoVarNet stability with full-union zero-padded cosine & retained loading mass...")
def match_w_union(W_ref: pd.DataFrame, W_cmp: pd.DataFrame):
    union_nodes = sorted(set(W_ref.index) | set(W_cmp.index))
    A = W_ref.reindex(union_nodes, fill_value=0.0).to_numpy(dtype=float)
    B = W_cmp.reindex(union_nodes, fill_value=0.0).to_numpy(dtype=float)
    A_n = A / np.maximum(np.linalg.norm(A, axis=0, keepdims=True), 1e-30)
    B_n = B / np.maximum(np.linalg.norm(B, axis=0, keepdims=True), 1e-30)
    C = A_n.T @ B_n
    ri, ci = linear_sum_assignment(-C)
    common = set(W_ref.index) & set(W_cmp.index)
    out = {}
    for r, c in zip(ri, ci):
        cm_r = W_ref.columns[r]
        w_l1 = W_ref[cm_r] / max(W_ref[cm_r].sum(), 1e-30)
        retained_mass = float(w_l1.loc[w_l1.index.isin(common)].sum())
        out[cm_r] = (float(C[r, c]), retained_mass, len(common), len(union_nodes))
    return out

union_rows = []
for dname in ["identity_immune_AB20", "identity_4v_main_AB20", "identity_4v_nonQ20", "identity_6v_nonQ20",
              "state_4v_nonQ_mainC20", "state_4v_nonQ_AB20", "cluster_immune_AB20", "cluster_4v_nonQ20"]:
    ddir = P2A / dname
    if not (ddir / "W_medoid_L1norm.tsv").exists(): continue
    W_ref = pd.read_csv(ddir / "W_medoid_L1norm.tsv", sep="\t", index_col=0)
    v1_s = pd.read_csv(ddir / "module_stability_summary.tsv", sep="\t").set_index("cm")
    # Load all 50 draw W matrices & 4 LOSO fixedK W matrices
    sel_k = W_ref.shape[1]
    draw_ws = [pd.read_csv(p, sep="\t", index_col=0) for p in sorted((ddir / f"draws_K{sel_k:02d}").glob("W_draw*.tsv"))]
    loso_ws = {p.parent.name.replace("minus_", ""): pd.read_csv(p, sep="\t", index_col=0)
               for p in sorted((ddir / "loso").glob(f"minus_*/W_fixedK{sel_k:02d}.tsv"))}
    d_matches = [match_w_union(W_ref, Wd) for Wd in draw_ws]
    l_matches = {s: match_w_union(W_ref, Wl) for s, Wl in loso_ws.items()}
    for cm in W_ref.columns:
        dc = [m[cm][0] for m in d_matches if cm in m]
        lc = [m[cm][0] for m in l_matches.values() if cm in m]
        lmass = [m[cm][1] for m in l_matches.values() if cm in m]
        union_rows.append(dict(
            design=dname, cm=cm,
            v1_draw_med_cos=round(float(v1_s.loc[cm, "draw50_med_cos"]), 4),
            union_draw_med_cos=round(float(np.median(dc)), 4) if dc else np.nan,
            v1_loso_min_cos=round(float(v1_s.loc[cm, "loso_min_cos_fixedK"]), 4),
            union_loso_min_cos=round(float(min(lc)), 4) if lc else np.nan,
            loso_min_retained_mass=round(float(min(lmass)), 4) if lmass else np.nan,
            diff_loso=round(float(min(lc)) - float(v1_s.loc[cm, "loso_min_cos_fixedK"]), 4) if lc else np.nan,
        ))
UD = pd.DataFrame(union_rows)
UD.to_csv(OUT / "p4b_covarnet_union_zero_cosine_audit.tsv", sep="\t", index=False)
print("\n=== COVARNET FULL-UNION ZERO-PADDED COSINE AUDIT (MAX DIFF & TOP MODULES) ===", flush=True)
print(f"Total modules audited: {len(UD)}; max |union - v1_inter| LOSO diff = {UD['diff_loso'].abs().max():.4f}; modules with diff < -0.01: {(UD['diff_loso'] < -0.01).sum()}", flush=True)
print(UD[(UD["v1_loso_min_cos"] >= 0.80) | (UD["diff_loso"].abs() > 0.01)].to_string(index=False), flush=True)

# =========================================================================
# 3. DIALOGUE STRICT >=5 PER NON-EMPTY SIDE + JOINT BH AUDIT (Audit #3)
# =========================================================================
say("3) Auditing DIALOGUE strict >=5 per non-empty side & family-wise joint BH max(p_perm, p_gnull)...")
dlg_m = pd.read_csv(P2B / "p2b_dialogue_all_mcps_summary.tsv", sep="\t")
dlg_audit = []
for r in dlg_m.itertuples(index=False):
    # Parse view_gene_counts like "CD8_ab:+179/-190; CD4_total:+182/-188; ..."
    parts = [p.strip() for p in str(r.view_gene_counts).split(";")]
    small_sides = []
    for p in parts:
        vnm, cnts = p.split(":")
        up_n, dn_n = [int(x.replace("+", "").replace("-", "")) for x in cnts.split("/")]
        if 0 < up_n < 5: small_sides.append(f"{vnm}:+{up_n}")
        if 0 < dn_n < 5: small_sides.append(f"{vnm}:-{dn_n}")
    p_joint = max(float(r.eval_bb_perm_p), float(r.eval_bb_gnull_p)) if (pd.notna(r.eval_bb_perm_p) and pd.notna(r.eval_bb_gnull_p)) else np.nan
    dlg_audit.append(dict(
        design=r.design, mcp=r.mcp, eval_bb_mean_r=r.eval_bb_mean_r,
        p_perm=r.eval_bb_perm_p, p_gnull=r.eval_bb_gnull_p, p_joint_max=p_joint,
        small_sides_1to4=",".join(small_sides), n_small_sides=len(small_sides),
        pass_stability=r.pass_stability,
    ))
DA = pd.DataFrame(dlg_audit)
for dnm, g in DA.groupby("design"):
    DA.loc[g.index, "q_joint_bh"] = np.round(bh_adjust(g["p_joint_max"]), 5)
DA.to_csv(OUT / "p4b_dialogue_joint_bh_and_side_audit.tsv", sep="\t", index=False)
print("\n=== DIALOGUE JOINT BH & SMALL-SIDE (1..4 GENES) AUDIT ===", flush=True)
print(DA[DA["design"].isin(["3v_immune_core", "4v_main", "4v_nonQ"])].to_string(index=False), flush=True)

# =========================================================================
# 4. EXPLORATORY (POST-P1) SAME-SPECIMEN / SAME-TIMEPOINT 3-LINEAGE TRIAD & ISG ADJUSTMENT
#    Directly tests docs/ICI_L4_NEXT_RUN_20261225.md §"优先解决三谱系同步变化能否超出共同 IFN 应答"
# =========================================================================
say("4) Running exploratory (post-P1) same-specimen/same-timepoint 3-lineage delta triad & ISG adjustment...")
# Require SAME specimen unit to pass CD8_ab>=20, CD4_total>=20, Myeloid>=20 AND have finite Tex, Tph, Mye_CXCL9, ISG_CD8, ISG_CD4, ISG_Myeloid!
tri_cols = ["s_H1_CD8_terminal_exhaustion", "s_H1_CD4_Tph_CXCL13", "s_H2_Mye_CXCL9_IFN",
            "s_H5_ISG_CD8", "s_H5_ISG_CD4", "s_H5_ISG_Myeloid"]
# Also compute no-shared-gene version of Mye_CXCL9_IFN (remove any gene overlapping H5_ISG or H1_Tex/Tph!)
g_tex = set(PROGS_FC["H1_CD8_terminal_exhaustion"]["genes"])
g_tph = set(PROGS_FC["H1_CD4_Tph_CXCL13"]["genes"])
g_cx9 = set(PROGS_FC["H2_Mye_CXCL9_IFN"]["genes"])
g_isg = set(PROGS_FC["H5_shared_ISG"]["genes"])
say(f"Gene overlaps: Tex&Tph={sorted(g_tex&g_tph)}, Cx9&ISG={sorted(g_cx9&g_isg)}, Cx9&Tex={sorted(g_cx9&g_tex)}, Cx9&Tph={sorted(g_cx9&g_tph)}")

# Compute non-overlapping gene scores on the exact same unit intersection!
def score_comp_genes(comp, glist):
    E = H5[comp]["mean_log1p_cp10k"][:].astype(np.float64)
    nc = H5[comp]["n_cells"][:].astype(int)
    idx = [g2i[g] for g in glist if g in g2i]
    out = np.full(len(U), np.nan)
    for ui in np.flatnonzero(nc >= 20):
        ms = unit_meas_strict[ui, idx]
        if ms.mean() >= 0.80 and ms.sum() >= 3:
            out[ui] = float(np.nanmean(E[ui, [idx[k] for k in range(len(idx)) if ms[k]]]))
    return pd.Series(out, index=U.index)

no_ov_tex = sorted(g_tex - g_tph - g_cx9 - g_isg)
no_ov_tph = sorted(g_tph - g_tex - g_cx9 - g_isg)
no_ov_cx9 = sorted(g_cx9 - g_tex - g_tph - g_isg)
say(f"Non-overlapping gene counts: Tex={len(no_ov_tex)}, Tph={len(no_ov_tph)}, Mye_CXCL9={len(no_ov_cx9)} ({no_ov_cx9})")

tri_df = U[U["is_true_ici"] & U["patient_verified"]].copy()
for c in tri_cols:
    tri_df[c] = LEG.loc[tri_df.index, c]
tri_df["s_tex_noov"] = score_comp_genes("CD8_ab", no_ov_tex).reindex(tri_df.index)
tri_df["s_tph_noov"] = score_comp_genes("CD4_total", no_ov_tph).reindex(tri_df.index)
tri_df["s_cx9_noov"] = score_comp_genes("Myeloid", no_ov_cx9).reindex(tri_df.index)
tri_df = tri_df.dropna(subset=tri_cols + ["s_tex_noov", "s_tph_noov", "s_cx9_noov"]).copy()

# Match SAME-SPECIMEN pre and post per patient (identical unit set for all 3 lineages!)
pre_t = tri_df[tri_df["phase_harmonised"].eq("pre")].groupby(["source", "pat_uid"], as_index=False)[tri_cols + ["s_tex_noov", "s_tph_noov", "s_cx9_noov"]].mean()
post_t = tri_df[tri_df["phase_harmonised"].eq("post")].groupby(["source", "pat_uid"], as_index=False)[tri_cols + ["s_tex_noov", "s_tph_noov", "s_cx9_noov"]].mean()
M_tri = pre_t.merge(post_t, on=["source", "pat_uid"], suffixes=("_pre", "_post"))
sc_t = M_tri.groupby("source").size()
M_tri = M_tri[M_tri["source"].isin(sc_t.index[sc_t >= 5])].reset_index(drop=True)
say(f"Same-specimen 3-lineage paired intersection: {len(M_tri)} patients across {M_tri['source'].nunique()} sources (>=5 pairs/src)")

# Raw deltas (post - pre) on identical patient-specimen set, centered within source!
def within_src_center(v, srcs):
    out = np.empty_like(v, dtype=float)
    for s in np.unique(srcs):
        m = srcs == s
        out[m] = v[m] - v[m].mean()
    return out

def partial_resid(y, X_list, srcs):
    """Within-source OLS residualization of y on X_list."""
    out = np.empty_like(y, dtype=float)
    for s in np.unique(srcs):
        m = srcs == s
        ys = y[m] - y[m].mean()
        Xs = np.column_stack([x[m] - x[m].mean() for x in X_list])
        coef, *_ = np.linalg.lstsq(Xs, ys, rcond=None)
        out[m] = ys - Xs @ coef
    return out

srcs_m = M_tri["source"].to_numpy()
d_vars = {}
for c in tri_cols + ["s_tex_noov", "s_tph_noov", "s_cx9_noov"]:
    d_vars[c] = within_src_center((M_tri[f"{c}_post"] - M_tri[f"{c}_pre"]).to_numpy(float), srcs_m)

def eval_triad_edge(x, y, srcs, label, adj_desc):
    xu = x / np.sqrt(max(np.dot(x, x), 1e-30))
    yu = y / np.sqrt(max(np.dot(y, y), 1e-30))
    r_pool = float(np.dot(xu, yu))
    # Per-source r & source-equal-weight mean r
    per_s = {}
    for s in sorted(np.unique(srcs)):
        m = srcs == s
        if m.sum() >= 5 and np.std(x[m]) > 1e-12 and np.std(y[m]) > 1e-12:
            per_s[s] = float(np.corrcoef(x[m], y[m])[0, 1])
    r_eq = float(np.mean(list(per_s.values())))
    # 10,000 within-source permutations (one-sided positive AND two-sided)
    s_groups = [np.flatnonzero(srcs == s) for s in np.unique(srcs)]
    ge_pos = 0; ge_abs = 0
    for _ in range(N_PERM):
        p = np.arange(len(srcs))
        for g in s_groups: p[g] = rng.permutation(g)
        rv = float(np.dot(xu, yu[p]))
        if rv >= r_pool - 1e-12: ge_pos += 1
        if abs(rv) >= abs(r_pool) - 1e-12: ge_abs += 1
    # Patient-stratified bootstrap 95% CI (2,000x)
    boots = np.empty(2000)
    for b in range(2000):
        idx_b = np.concatenate([rng.choice(g, size=len(g), replace=True) for g in s_groups])
        xb = within_src_center(x[idx_b], srcs[idx_b]); yb = within_src_center(y[idx_b], srcs[idx_b])
        den = np.linalg.norm(xb) * np.linalg.norm(yb)
        boots[b] = float(np.dot(xb, yb) / den) if den > 1e-12 else np.nan
    ci_lo, ci_hi = np.nanpercentile(boots, [2.5, 97.5])
    return dict(
        edge=label, adjustment=adj_desc, n_patients=len(srcs), n_sources=len(per_s),
        r_pooled=round(r_pool, 4), r_source_eq=round(r_eq, 4),
        boot95_lo=round(float(ci_lo), 4), boot95_hi=round(float(ci_hi), 4),
        p_perm_pos=round((1 + ge_pos) / (1 + N_PERM), 5),
        p_perm_2sided=round((1 + ge_abs) / (1 + N_PERM), 5),
        sources_pos=f"{sum(1 for v in per_s.values() if v > 0)}/{len(per_s)}",
        per_source=";".join(f"{k}:{v:+.2f}" for k, v in sorted(per_s.items())),
    )

triad_rows = []
# A. Raw unadjusted same-specimen intersection
for lbl, ca, cb in [("Tex-Tph", "s_H1_CD8_terminal_exhaustion", "s_H1_CD4_Tph_CXCL13"),
                    ("Tex-MyeCXCL9", "s_H1_CD8_terminal_exhaustion", "s_H2_Mye_CXCL9_IFN"),
                    ("Tph-MyeCXCL9", "s_H1_CD4_Tph_CXCL13", "s_H2_Mye_CXCL9_IFN")]:
    triad_rows.append(eval_triad_edge(d_vars[ca], d_vars[cb], srcs_m, lbl, "raw_same_specimen_unadjusted"))
# B. Non-overlapping gene lists only (removing shared CXCL13/ISG genes)
for lbl, ca, cb in [("Tex-Tph", "s_tex_noov", "s_tph_noov"),
                    ("Tex-MyeCXCL9", "s_tex_noov", "s_cx9_noov"),
                    ("Tph-MyeCXCL9", "s_tph_noov", "s_cx9_noov")]:
    triad_rows.append(eval_triad_edge(d_vars[ca], d_vars[cb], srcs_m, lbl, "no_shared_genes"))
# C. Adjusted for all 3 lineage ISG deltas (ΔISG_CD8, ΔISG_CD4, ΔISG_Myeloid)
isg_covs = [d_vars["s_H5_ISG_CD8"], d_vars["s_H5_ISG_CD4"], d_vars["s_H5_ISG_Myeloid"]]
for lbl, ca, cb in [("Tex-Tph", "s_H1_CD8_terminal_exhaustion", "s_H1_CD4_Tph_CXCL13"),
                    ("Tex-MyeCXCL9", "s_H1_CD8_terminal_exhaustion", "s_H2_Mye_CXCL9_IFN"),
                    ("Tph-MyeCXCL9", "s_H1_CD4_Tph_CXCL13", "s_H2_Mye_CXCL9_IFN")]:
    xa = partial_resid(d_vars[ca], isg_covs, srcs_m)
    yb = partial_resid(d_vars[cb], isg_covs, srcs_m)
    triad_rows.append(eval_triad_edge(xa, yb, srcs_m, lbl, "adjusted_for_3lineage_ISG_deltas"))
# D. Non-overlapping genes AND adjusted for all 3 lineage ISG deltas!
for lbl, ca, cb in [("Tex-Tph", "s_tex_noov", "s_tph_noov"),
                    ("Tex-MyeCXCL9", "s_tex_noov", "s_cx9_noov"),
                    ("Tph-MyeCXCL9", "s_tph_noov", "s_cx9_noov")]:
    xa = partial_resid(d_vars[ca], isg_covs, srcs_m)
    yb = partial_resid(d_vars[cb], isg_covs, srcs_m)
    triad_rows.append(eval_triad_edge(xa, yb, srcs_m, lbl, "no_shared_genes_AND_adjusted_for_ISG"))

TRI = pd.DataFrame(triad_rows)
TRI.to_csv(OUT / "p4b_exploratory_trilineage_delta_isg_adjusted.tsv", sep="\t", index=False)
print("\n=== EXPLORATORY (POST-P1) SAME-SPECIMEN 3-LINEAGE DELTA TRIAD & ISG ADJUSTMENT ===", flush=True)
print(TRI[["adjustment", "edge", "n_patients", "n_sources", "r_pooled", "r_source_eq", "boot95_lo", "boot95_hi", "p_perm_pos", "sources_pos"]].to_string(index=False), flush=True)

H5.close()
say("P4b AUDIT RECONCILIATION COMPLETE.")
