#!/usr/bin/env python3
"""P3: Held-Out Structural Validation for CoVarNet & DIALOGUE, Full Confound Screening (G-14b, G-45),
CoVarNet x DIALOGUE x Legacy Candidates Convergence Matrix (with composition-standardized check),
Deliverable 3 (module_evidence.tsv), and Deliverable 4 (candidate_bridge.tsv).

Strictly follows frozen feature_contract.json (commit c01f0319):
  - Structural gating 100% independent of clinical response/outcome labels!
  - Patient-block within-source permutations (2,000x) + module-family maxT
  - Signed rho reported for EVERY confound check (G-45)
  - All passing AND failing modules reported honestly (zero cherry-picking)
"""
import itertools, json, os, time
from pathlib import Path

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[v] = "1"

import numpy as np
import pandas as pd
from scipy.stats import norm, rankdata, spearmanr

t0 = time.time()
say = lambda *m: print(f"[P3 {time.time()-t0:6.1f}s]", *m, flush=True)

BASE = Path(os.environ.get("PANCANCER_BASE", "."))
RUN_DIR = BASE / "Pan-cancer/python/PanCancer/Project_v5/runs/20261225_ici_atlas_v2_L4_niche_v1"
CACHE = RUN_DIR / "cache"
CV_IN = CACHE / "covarnet_inputs"
P1 = RUN_DIR / "p1_legacy"
P2A = RUN_DIR / "p2a_covarnet"
P2B = RUN_DIR / "p2b_dialogue/analysis"
OUT = RUN_DIR / "p3_eval_integration"
DELIV = RUN_DIR / "deliverables"
OUT.mkdir(parents=True, exist_ok=True)
DELIV.mkdir(parents=True, exist_ok=True)
os.umask(0o077)

rng = np.random.default_rng(20261225)
N_PERM = 2000

def bh_adjust(pvals):
    p = np.asarray(pvals, dtype=float)
    q = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    if not ok.any(): return q
    pv = p[ok]; m = len(pv); order = np.argsort(pv)
    ranked = np.clip(np.minimum.accumulate((pv[order] * m / np.arange(1, m + 1))[::-1])[::-1], 0.0, 1.0)
    out = np.empty(m); out[order] = ranked; q[ok] = out
    return q

def normal_score_within_source(vals, sources):
    v = np.asarray(vals, dtype=float); s = np.asarray(sources)
    out = np.full(len(v), np.nan)
    for src in np.unique(s):
        idx = np.flatnonzero((s == src) & np.isfinite(v))
        if len(idx) < 3: continue
        z = norm.ppf(rankdata(v[idx]) / (len(idx) + 1.0))
        out[idx] = z - z.mean()
    return out

def source_r2(vals, sources):
    ok = np.isfinite(vals)
    if ok.sum() < 5: return np.nan
    v = vals[ok]; s = np.asarray(sources)[ok]
    tot = float(np.sum((v - v.mean()) ** 2))
    if tot < 1e-12: return 0.0
    ss_b = sum(float(len(v[s == k]) * (v[s == k].mean() - v.mean()) ** 2) for k in np.unique(s))
    return round(ss_b / tot, 4)

_PERM_MAT_CACHE = {}

def _get_perm_mat(srcs, n_perm):
    key = (tuple(srcs), int(n_perm))
    if key in _PERM_MAT_CACHE:
        return _PERM_MAT_CACHE[key]
    n = len(srcs)
    P = np.tile(np.arange(n, dtype=np.int32), (n_perm, 1))
    s_groups = [np.flatnonzero(srcs == s) for s in np.unique(srcs)]
    for g in s_groups:
        lg = len(g)
        if lg > 1:
            # Independent within-source permutation per row
            for pi in range(n_perm):
                P[pi, g] = rng.permutation(g)
    if len(_PERM_MAT_CACHE) > 32:
        _PERM_MAT_CACHE.clear()
    _PERM_MAT_CACHE[key] = P
    return P

def within_source_spearman_perm(x_vals, y_vals, sources, pats, n_perm=1000):
    """Vectorized patient-aggregated within-source rank correlation (signed rho!) + within-source patient permutation p."""
    df = pd.DataFrame({"s": sources, "p": pats, "x": x_vals, "y": y_vals}).dropna()
    if len(df) < 12: return np.nan, np.nan, 0
    pt = df.groupby(["s", "p"], as_index=False)[["x", "y"]].mean()
    sc = pt.groupby("s").size()
    pt = pt[pt["s"].isin(sc.index[sc >= 4])].reset_index(drop=True)
    if len(pt) < 12: return np.nan, np.nan, len(pt)
    zx = normal_score_within_source(pt["x"].to_numpy(), pt["s"].to_numpy())
    zy = normal_score_within_source(pt["y"].to_numpy(), pt["s"].to_numpy())
    ok = np.isfinite(zx) & np.isfinite(zy)
    if ok.sum() < 12: return np.nan, np.nan, int(ok.sum())
    zx = zx[ok]; zy = zy[ok]; srcs = pt["s"].to_numpy()[ok]
    zx_u = zx / np.sqrt(max(np.dot(zx, zx), 1e-30))
    zy_u = zy / np.sqrt(max(np.dot(zy, zy), 1e-30))
    obs = float(np.dot(zx_u, zy_u))
    P = _get_perm_mat(srcs, n_perm)
    null_vals = zy_u[P] @ zx_u
    ge = int((np.abs(null_vals) >= abs(obs) - 1e-12).sum())
    return round(obs, 4), round((1 + ge) / (1 + n_perm), 5), len(zx)

# Load unit metadata + legacy scores (including C0 technical references!)
U = pd.read_csv(CACHE / "unit_cache_meta_private.tsv.gz", sep="\t").set_index("unit_id")
LEG = pd.read_csv(P1 / "unit_legacy_scores_private.tsv.gz", sep="\t").set_index("unit_id")
assert list(U.index) == list(LEG.index)

# Compute Coverage PC1 & PC2 on log1p lineage cell counts across backbone true-ICI units (G-14b)
bb_true = U.index[U["is_true_ici"] & U["scope"].eq("backbone")]
cov_cols = ["cache_n_CD8_ab", "cache_n_CD4_conv", "cache_n_CD4_Treg", "cache_n_Myeloid",
            "cache_n_BPlasma_main", "cache_n_Stromal_main", "cache_n_Stromal_nonQ",
            "cache_n_Endo_main", "cache_n_Endo_nonQ", "cache_n_Epi_cnv_high"]
M_cov = np.log1p(U.loc[bb_true, cov_cols].to_numpy(dtype=float))
M_cov_z = (M_cov - M_cov.mean(0)) / np.maximum(M_cov.std(0), 1e-8)
U_svd, s_svd, _ = np.linalg.svd(M_cov_z, full_matrices=False)
U["cov_PC1"] = np.nan; U["cov_PC2"] = np.nan
U.loc[bb_true, "cov_PC1"] = U_svd[:, 0] * s_svd[0]
U.loc[bb_true, "cov_PC2"] = U_svd[:, 1] * s_svd[1]
U["log10_total_cells"] = np.log10(np.maximum(U["total_cells"].to_numpy(dtype=float), 1.0))
U["log10_med_umi"] = np.log10(np.maximum(U["med_total_counts"].to_numpy(dtype=float), 1.0))
U["C0_stress_AllBio"] = LEG["s_C0_stress_AllBio"]
U["C0_blood_hb_AllBio"] = LEG["s_C0_blood_hb_AllBio"]

CONFOUND_VARS = ["cov_PC1", "cov_PC2", "log10_total_cells", "log10_med_umi",
                 "med_decontx_bio", "C0_stress_AllBio", "C0_blood_hb_AllBio"]

# -------------------------------------------------------------------------
# PART 1: CoVarNet Held-Out Structural Validation + Confound Screening (Plan §5.4)
# -------------------------------------------------------------------------
say("Running CoVarNet held-out structural permutation (maxT) & confound screening...")
cv_stab = pd.read_csv(P2A / "p2a_covarnet_all_designs_stability.tsv", sep="\t")
MAIN_CV_DESIGNS = {
    "identity_immune_AB20": ("identity_AB", 20),
    "identity_4v_main_AB20": ("identity_AB", 20),
    "identity_4v_nonQ20": ("identity_nonQext", 20),
    "identity_6v_nonQ20": ("identity_nonQext", 20),
    "state_4v_nonQ_mainC20": ("state_main", 20),
    "state_4v_nonQ_AB20": ("state_AB", 20),
    "cluster_immune_AB20": ("cluster_AB", 20),
    "cluster_4v_nonQ20": ("cluster_nonQext", 20),
}

cv_module_rows = []
cv_H_store = {}  # module_id -> Series indexed by unit_id (for convergence matrix & P4!)

for dname, (prefix, mp) in MAIN_CV_DESIGNS.items():
    ddir = P2A / dname
    if not (ddir / "H_projected_unnorm_private.tsv.gz").exists():
        continue
    H_df = pd.read_csv(ddir / "H_projected_unnorm_private.tsv.gz", sep="\t", index_col=0)
    W_l1 = pd.read_csv(ddir / "W_medoid_L1norm.tsv", sep="\t", index_col=0)
    scale_df = pd.read_csv(ddir / "medoid_export/train_scale.tsv", sep="\t")
    maj_map = scale_df.set_index("node")["majorCluster"].to_dict()
    F_na = pd.read_csv(CV_IN / f"{prefix}_freq_na_min{mp}_private.tsv.gz", sep="\t", index_col=0)
    d_stab = cv_stab[cv_stab["design"].eq(dname)].set_index("cm")
    rec = json.loads((ddir / "design_receipt.json").read_text())

    # Network edge counts (G-14c: r>0.2 vs r>0.5)
    e02_f = ddir / "medoid_export/module_edges_r0p2.tsv"
    e05_f = ddir / "medoid_export/module_edges_r0p5.tsv"
    e02 = pd.read_csv(e02_f, sep="\t") if e02_f.exists() and e02_f.stat().st_size > 20 else pd.DataFrame(columns=["cm"])
    e05 = pd.read_csv(e05_f, sep="\t") if e05_f.exists() and e05_f.stat().st_size > 20 else pd.DataFrame(columns=["cm"])

    # Held-out EVAL backbone patients with complete finite frequencies across W_l1 nodes
    eval_bb_u = [u for u in H_df.columns if u in U.index and U.loc[u, "backbone_model_role"] == "eval"]
    F_eval_u = F_na.loc[W_l1.index, eval_bb_u].T  # units x nodes
    meta_e = U.loc[eval_bb_u, ["source", "pat_uid", "phase_harmonised"]].copy()
    # Patient-level aggregation (1 row per held-out patient -> zero pseudoreplication!)
    # Also compute phase-adjusted residual check separately
    F_pt = F_eval_u.groupby([meta_e["source"], meta_e["pat_uid"]]).mean().reset_index()
    sc = F_pt.groupby("source").size()
    F_pt = F_pt[F_pt["source"].isin(sc.index[sc >= 4])].reset_index(drop=True)
    eval_srcs = F_pt["source"].to_numpy()
    uniq_s = sorted(np.unique(eval_srcs))

    # Pre-normalize each node within source on held-out patients
    nodes = list(W_l1.index)
    Z_nd = {}
    for nd in nodes:
        z = normal_score_within_source(F_pt[nd].to_numpy(dtype=float), eval_srcs)
        Z_nd[nd] = z

    # Identify each module's cross-group effective member pairs (W_L1 >= 0.01 among top 15)
    mod_pairs = {}
    for cm in W_l1.columns:
        eff = W_l1[cm].sort_values(ascending=False).head(15)
        eff = eff[eff >= 0.01]
        pairs = [(a, b) for a, b in itertools.combinations(eff.index, 2) if maj_map[a] != maj_map[b]]
        mod_pairs[cm] = pairs

    # Compute observed source-equal-weight mean cross-group r per module + per-source direction
    def eval_cross_r(perm_by_group=None):
        res_cm = {}
        res_src = {}
        for cm, pairs in mod_pairs.items():
            if not pairs:
                res_cm[cm] = np.nan; res_src[cm] = {}; continue
            s_vals = {}
            for s in uniq_s:
                ms = eval_srcs == s
                prs = []
                for a, b in pairs:
                    za = Z_nd[a] if perm_by_group is None else Z_nd[a][perm_by_group[maj_map[a]]]
                    zb = Z_nd[b] if perm_by_group is None else Z_nd[b][perm_by_group[maj_map[b]]]
                    va, vb = za[ms], zb[ms]
                    ok = np.isfinite(va) & np.isfinite(vb)
                    if ok.sum() >= 4:
                        na, nb = np.linalg.norm(va[ok]), np.linalg.norm(vb[ok])
                        if na > 1e-12 and nb > 1e-12:
                            prs.append(float(np.dot(va[ok], vb[ok]) / (na * nb)))
                if prs:
                    s_vals[s] = float(np.mean(prs))
            res_cm[cm] = float(np.mean(list(s_vals.values()))) if s_vals else np.nan
            res_src[cm] = s_vals
        return res_cm, res_src

    obs_cm, obs_src = eval_cross_r(None)

    # 2,000 within-source patient-block parent-group permutations -> per-module perm_p AND family maxT_p!
    all_groups = sorted({maj_map[n] for n in nodes})
    s_indices = [np.flatnonzero(eval_srcs == s) for s in uniq_s]
    null_mat = {cm: np.full(N_PERM, np.nan) for cm in W_l1.columns}
    max_null = np.zeros(N_PERM)
    for pi in range(N_PERM):
        pbg = {}
        for gi, grp in enumerate(all_groups):
            if gi == 0:
                pbg[grp] = np.arange(len(eval_srcs))
            else:
                p = np.arange(len(eval_srcs))
                for idx_s in s_indices:
                    p[idx_s] = rng.permutation(idx_s)
                pbg[grp] = p
        rcm, _ = eval_cross_r(pbg)
        vals_pi = []
        for cm, v in rcm.items():
            null_mat[cm][pi] = v
            if np.isfinite(v): vals_pi.append(v)
        if vals_pi:
            max_null[pi] = max(vals_pi)

    # Phase-adjusted sensitivity on held-out units (subtract mean of pre vs post within source!)
    F_eu_adj = F_eval_u.copy()
    for (s, ph), g_idx in meta_e.groupby(["source", "phase_harmonised"]).groups.items():
        if len(g_idx) >= 2:
            F_eu_adj.loc[g_idx] = F_eu_adj.loc[g_idx] - F_eu_adj.loc[g_idx].mean(axis=0)
    F_pt_adj = F_eu_adj.groupby([meta_e["source"], meta_e["pat_uid"]]).mean().reset_index()
    F_pt_adj = F_pt_adj[F_pt_adj["source"].isin(uniq_s)].reset_index(drop=True)
    obs_adj_cm = {}
    for cm, pairs in mod_pairs.items():
        if not pairs: obs_adj_cm[cm] = np.nan; continue
        prs = []
        for a, b in pairs:
            va = F_pt_adj[a].to_numpy(float); vb = F_pt_adj[b].to_numpy(float)
            ok = np.isfinite(va) & np.isfinite(vb)
            if ok.sum() >= 6 and np.std(va[ok]) > 1e-12 and np.std(vb[ok]) > 1e-12:
                prs.append(float(np.corrcoef(va[ok], vb[ok])[0, 1]))
        obs_adj_cm[cm] = float(np.mean(prs)) if prs else np.nan

    # Confound checks across all projected backbone true-ICI units (dev+eval for confound sensitivity, plus eval-only!)
    proj_bb = [u for u in H_df.columns if u in bb_true]
    srcs_bb = U.loc[proj_bb, "source"].to_numpy()
    pats_bb = U.loc[proj_bb, "pat_uid"].to_numpy()

    for cm in W_l1.columns:
        sr = d_stab.loc[cm]
        mod_id = str(sr["module_id"])
        cv_H_store[mod_id] = H_df.loc[cm]

        obs_r = obs_cm[cm]
        nm_cm = null_mat[cm]
        fin_nm = nm_cm[np.isfinite(nm_cm)]
        perm_p = (1 + int((fin_nm >= obs_r).sum())) / (1 + len(fin_nm)) if (np.isfinite(obs_r) and len(fin_nm) >= 100) else np.nan
        maxt_p = (1 + int((max_null >= obs_r).sum())) / (1 + N_PERM) if np.isfinite(obs_r) else np.nan
        n_src_pos = sum(1 for v in obs_src[cm].values() if v > 0)

        h_vals = H_df.loc[cm, proj_bb].to_numpy(dtype=float)
        cf_res = {}
        for cv_var in CONFOUND_VARS:
            rho, pp, _ = within_source_spearman_perm(h_vals, U.loc[proj_bb, cv_var].to_numpy(dtype=float), srcs_bb, pats_bb, n_perm=500)
            cf_res[cv_var] = rho
        cov_max_abs = max(abs(cf_res["cov_PC1"]) if np.isfinite(cf_res["cov_PC1"]) else 0.0,
                          abs(cf_res["cov_PC2"]) if np.isfinite(cf_res["cov_PC2"]) else 0.0)
        s_r2 = source_r2(h_vals, srcs_bb)

        # Evaluate all 5 Plan §5.4 structural gates
        g1_multi = bool(sr["pass_multigroup"])
        g2_stab = bool(sr["pass_draw_seed"])
        g3_loso = bool(sr["pass_loso_all_ge0p80"])
        g4_eval = bool(np.isfinite(maxt_p) and maxt_p < 0.05 and n_src_pos >= 2 and obs_r > 0)
        g5_cov = bool(cov_max_abs < 0.40)

        fails = []
        if str(sr["rank_selection"]) != "paper_rule": fails.append("no_unique_rank_exploratory")
        if not g1_multi: fails.append("single_group")
        if not g2_stab: fails.append("unstable_draws_or_seeds")
        if not g3_loso: fails.append("source_dependent_loso_lt0.80")
        if not g4_eval: fails.append("failed_heldout_maxT")
        if not g5_cov: fails.append("coverage_pc_confound_ge0.40")
        status = "robust_candidate" if not fails else "failed:" + "|".join(fails)

        cv_module_rows.append(dict(
            method="CoVarNet", design=dname, module_id=mod_id, label=cm,
            rank_or_k=int(sr["rank_K"]), rank_selection=str(sr["rank_selection"]),
            n_groups_or_views=int(sr["n_parent_groups"]),
            summary_members_or_genes=str(sr["top_members"]),
            edges_r0p2=int((e02["cm"] == cm).sum()) if "cm" in e02.columns else 0,
            edges_r0p5=int((e05["cm"] == cm).sum()) if "cm" in e05.columns else 0,
            seed_min_cos=float(sr["seed3_min_cos"]),
            draw_med_cos=float(sr["draw50_med_cos"]),
            draw_pass_frac=float(sr["draw50_frac_ge_0p90"]),
            loso_min_cos=float(sr["loso_min_cos_fixedK"]),
            loso_detail=str(sr["loso_per_source"]),
            eval_n_pats=len(F_pt), eval_struct_r=round(obs_r, 4) if np.isfinite(obs_r) else np.nan,
            eval_phase_adj_r=round(obs_adj_cm[cm], 4) if np.isfinite(obs_adj_cm[cm]) else np.nan,
            eval_perm_p=round(perm_p, 5) if np.isfinite(perm_p) else np.nan,
            eval_maxT_or_gnull_p=round(maxt_p, 5) if np.isfinite(maxt_p) else np.nan,
            eval_sources_pos=f"{n_src_pos}/{len(obs_src[cm])}",
            eval_compstd_r=np.nan, ext_query_r=np.nan, ext_query_p=np.nan,
            tech_core_frac=np.nan, cc_core_frac=np.nan,
            conf_covPC1_rho=cf_res["cov_PC1"], conf_covPC2_rho=cf_res["cov_PC2"],
            conf_cov_max_abs=round(cov_max_abs, 4),
            conf_cells_rho=cf_res["log10_total_cells"], conf_umi_rho=cf_res["log10_med_umi"],
            conf_decontx_rho=cf_res["med_decontx_bio"],
            conf_hsp_ieg_rho=cf_res["C0_stress_AllBio"], conf_blood_hb_rho=cf_res["C0_blood_hb_AllBio"],
            source_R2=s_r2,
            eval_proj_clip_low=rec["proj_qc_eval"]["frac_entries_clipped_low"],
            eval_proj_extrap_high=rec["proj_qc_eval"]["frac_entries_extrap_high"],
            eval_proj_med_resid=rec["proj_qc_eval"]["median_rel_resid"],
            gate_status=status,
        ))
say("CoVarNet held-out & confound checks done:", len(cv_module_rows), "modules.")

# -------------------------------------------------------------------------
# PART 2: DIALOGUE Confound Screening & Unified module_evidence.tsv (Deliverable 3)
# -------------------------------------------------------------------------
say("Running DIALOGUE confound checks & assembling unified module_evidence.tsv...")
dlg_sum = pd.read_csv(P2B / "p2b_dialogue_all_mcps_summary.tsv", sep="\t")
dlg_sc = pd.read_csv(P2B / "p2b_dialogue_unit_scores_private.tsv.gz", sep="\t").set_index("unit_id")

dlg_module_rows = []
dlg_comp_store = {}  # key -> Series indexed by unit_id (for convergence matrix!)

for r in dlg_sum.itertuples(index=False):
    mod_id = str(r.module_id)
    # Find all signed component columns belonging to this module_id
    comp_cols = [c for c in dlg_sc.columns if c.startswith(mod_id + "__") and c.endswith("__signed")]
    cstd_cols = [c for c in dlg_sc.columns if c.startswith(mod_id + "__") and c.endswith("__compstd")]
    if not comp_cols:
        continue
    # Compute mean z-scored across active views on backbone true-ICI for module-level confound summary
    # (individual view components are ALSO stored for full convergence & clinical reporting!)
    bb_sub = dlg_sc.loc[bb_true, comp_cols]
    for cc in comp_cols:
        dlg_comp_store[cc] = dlg_sc[cc]
    for cc in cstd_cols:
        dlg_comp_store[cc] = dlg_sc[cc]

    # Simple equal-weight composite across views ONLY for confound check (within-source standardized per view)
    srcs_bb = U.loc[bb_true, "source"].to_numpy()
    pats_bb = U.loc[bb_true, "pat_uid"].to_numpy()
    z_views = [normal_score_within_source(bb_sub[c].to_numpy(dtype=float), srcs_bb) for c in comp_cols]
    comp_mean = np.nanmean(np.vstack(z_views), axis=0)
    dlg_comp_store[f"{mod_id}__composite_z"] = pd.Series(comp_mean, index=bb_true).reindex(U.index)

    cf_res = {}
    for cv_var in CONFOUND_VARS:
        rho, _, _ = within_source_spearman_perm(comp_mean, U.loc[bb_true, cv_var].to_numpy(dtype=float), srcs_bb, pats_bb, n_perm=500)
        cf_res[cv_var] = rho
    cov_max_abs = max(abs(cf_res["cov_PC1"]) if np.isfinite(cf_res["cov_PC1"]) else 0.0,
                      abs(cf_res["cov_PC2"]) if np.isfinite(cf_res["cov_PC2"]) else 0.0)
    s_r2 = source_r2(np.nanmean(bb_sub.to_numpy(dtype=float), axis=1), srcs_bb)

    fails = []
    if int(r.n_active_views) < 2: fails.append("lt2_active_views")
    if not bool(r.pass_stability): fails.append("unstable_draws_seeds_or_loso")
    if not bool(r.pass_heldout_coupling): fails.append("failed_heldout_coupling")
    if bool(r.is_tech_dominant): fails.append("technical_gene_dominant")
    if cov_max_abs >= 0.40: fails.append("coverage_pc_confound_ge0.40")
    status = "robust_candidate" if not fails else "failed:" + "|".join(fails)

    dlg_module_rows.append(dict(
        method="DIALOGUE", design=str(r.design), module_id=mod_id, label=str(r.mcp),
        rank_or_k=int(str(r.module_id).split("__k")[1].split("__")[0]),
        rank_selection=f"fixed_k({r.sig_tier})",
        n_groups_or_views=int(r.n_active_views),
        summary_members_or_genes=str(r.top_genes_by_view)[:300],
        edges_r0p2=np.nan, edges_r0p5=np.nan,
        seed_min_cos=float(r.seed_min_cos) if pd.notna(r.seed_min_cos) else np.nan,
        draw_med_cos=float(r.draw_med_cos) if pd.notna(r.draw_med_cos) else np.nan,
        draw_pass_frac=float(r.draw_frac_ge0p80) if pd.notna(r.draw_frac_ge0p80) else np.nan,
        loso_min_cos=float(r.loso_min_cos) if pd.notna(r.loso_min_cos) else np.nan,
        loso_detail=str(r.loso_per_source),
        eval_n_pats=int(r.eval_bb_pats), eval_struct_r=float(r.eval_bb_mean_r) if pd.notna(r.eval_bb_mean_r) else np.nan,
        eval_phase_adj_r=float(r.eval_bb_phase_adj_r) if hasattr(r, "eval_bb_phase_adj_r") and pd.notna(r.eval_bb_phase_adj_r) else np.nan,
        eval_perm_p=float(r.eval_bb_perm_p) if pd.notna(r.eval_bb_perm_p) else np.nan,
        eval_maxT_or_gnull_p=float(r.eval_bb_gnull_p) if pd.notna(r.eval_bb_gnull_p) else np.nan,
        eval_sources_pos=str(r.eval_bb_sources_pos) if hasattr(r, "eval_bb_sources_pos") and pd.notna(r.eval_bb_sources_pos) else "",
        eval_compstd_r=float(r.eval_bb_compstd_r) if pd.notna(r.eval_bb_compstd_r) else np.nan,
        ext_query_r=float(r.ext_query_mean_r) if pd.notna(r.ext_query_mean_r) else np.nan,
        ext_query_p=float(r.ext_query_perm_p) if pd.notna(r.ext_query_perm_p) else np.nan,
        tech_core_frac=float(r.core_tech_frac), cc_core_frac=float(r.core_cc_frac),
        conf_covPC1_rho=cf_res["cov_PC1"], conf_covPC2_rho=cf_res["cov_PC2"],
        conf_cov_max_abs=round(cov_max_abs, 4),
        conf_cells_rho=cf_res["log10_total_cells"], conf_umi_rho=cf_res["log10_med_umi"],
        conf_decontx_rho=cf_res["med_decontx_bio"],
        conf_hsp_ieg_rho=cf_res["C0_stress_AllBio"], conf_blood_hb_rho=cf_res["C0_blood_hb_AllBio"],
        source_R2=s_r2,
        eval_proj_clip_low=np.nan, eval_proj_extrap_high=np.nan, eval_proj_med_resid=np.nan,
        gate_status=status,
    ))

MOD_EV = pd.DataFrame(cv_module_rows + dlg_module_rows)
MOD_EV.to_csv(DELIV / "module_evidence.tsv", sep="\t", index=False)
MOD_EV.to_csv(OUT / "module_evidence.tsv", sep="\t", index=False)
say("WROTE Deliverable 3: module_evidence.tsv (", len(MOD_EV), "total modules;",
    int(MOD_EV["gate_status"].eq("robust_candidate").sum()), "robust_candidate)")
print("\n=== MODULE EVIDENCE SUMMARY (BY METHOD & DESIGN) ===", flush=True)
print(MOD_EV.groupby(["method", "design", "gate_status"]).size().to_string(), flush=True)

# -------------------------------------------------------------------------
# PART 3: CoVarNet x DIALOGUE x Legacy Candidates Convergence Matrix on Held-Out EVAL (Plan §8 & Deliverable 4)
# -------------------------------------------------------------------------
say("Computing held-out CM x MCP x Legacy Candidates convergence & composition-standardized disentangling...")
eval_u = U.index[U["is_true_ici"] & U["scope"].eq("backbone") & U["backbone_model_role"].eq("eval")]
srcs_e = U.loc[eval_u, "source"].to_numpy()
pats_e = U.loc[eval_u, "pat_uid"].to_numpy()

# Select key CoVarNet designs (identity_immune_AB20, identity_4v_nonQ20, identity_4v_main_AB20, state_4v_nonQ_mainC20)
# and key DIALOGUE designs (3v_immune_core, 4v_nonQ, 4v_main) for full matrix (ALL modules in those designs, NO cherry-picking!)
KEY_CV = [m for m in cv_H_store if any(f"__{d}__" in m for d in ("identity_immune_AB20", "identity_4v_nonQ20", "identity_4v_main_AB20", "state_4v_nonQ_mainC20"))]
KEY_DLG_MODS = dlg_sum[dlg_sum["design"].isin(["3v_immune_core", "4v_nonQ", "4v_main"]) & (dlg_sum["n_active_views"] >= 2)]["module_id"].tolist()

# 3A: CM x DIALOGUE MCP (raw broad-view AND composition-standardized!) on held-out eval
cm_mcp_rows = []
for cm_id in KEY_CV:
    h_e = cv_H_store[cm_id].reindex(eval_u).to_numpy(dtype=float)
    for mcp_id in KEY_DLG_MODS:
        # Test each view component of the MCP
        v_cols = [c for c in dlg_sc.columns if c.startswith(mcp_id + "__") and c.endswith("__signed")]
        for vc in v_cols:
            vname = vc.split("__")[-2]
            m_e = dlg_sc.loc[eval_u, vc].to_numpy(dtype=float)
            rho, pp, npat = within_source_spearman_perm(h_e, m_e, srcs_e, pats_e, n_perm=N_PERM)
            # Check composition-standardized version if available (CD4_total or Myeloid)
            cstd_col = vc.replace("__signed", "__compstd")
            rho_cstd, pp_cstd = np.nan, np.nan
            if cstd_col in dlg_sc.columns:
                mc_e = dlg_sc.loc[eval_u, cstd_col].to_numpy(dtype=float)
                rho_cstd, pp_cstd, _ = within_source_spearman_perm(h_e, mc_e, srcs_e, pats_e, n_perm=1000)
            cm_mcp_rows.append(dict(
                covarnet_module=cm_id, dialogue_module=mcp_id, dialogue_view=vname,
                eval_patients=npat, rho_eval_raw=rho, p_perm_raw=pp,
                rho_eval_compstd=rho_cstd, p_perm_compstd=pp_cstd,
                comp_driven_flag=(np.isfinite(rho) and abs(rho) >= 0.30 and np.isfinite(rho_cstd) and abs(rho_cstd) < 0.5 * abs(rho)),
            ))
CM_MCP = pd.DataFrame(cm_mcp_rows)
if len(CM_MCP):
    CM_MCP["bh_q_raw"] = np.round(bh_adjust(CM_MCP["p_perm_raw"]), 5)
    CM_MCP["bh_q_compstd"] = np.round(bh_adjust(CM_MCP["p_perm_compstd"]), 5)
CM_MCP.to_csv(OUT / "cm_x_dialogue_heldout_convergence.tsv", sep="\t", index=False)

# 3B: Deliverable 4 — candidate_bridge.tsv (Legacy H1-H5 & C0 -> New CoVarNet CMs AND New DIALOGUE MCPs)
LEGACY_BRIDGE_COLS = [
    ("H1", "s_H1_CD8_terminal_exhaustion"),
    ("H1", "s_H1_CD8_pre_exhaustion_GZMK"),
    ("H1", "s_H1_CD4_Tph_CXCL13"),
    ("H2", "s_H2_Mye_CXCL9_IFN"),
    ("H2", "s_H2_Mye_cDC1_APC"),
    ("H2", "s_H2_Mye_mregDC_LAMP3"),
    ("H3", "s_H3_CD4_Treg"),
    ("H3", "s_H3_CD8_prolif"),
    ("H3", "s_H3_CD4_prolif"),
    ("H4", "s_H4_Mye_SPP1_TREM2"),
    ("H4", "s_H4_Mye_C1Q_FOLR2"),
    ("H4", "s_H4_Stromal_CAF_matrix_main"),
    ("H4", "s_H4_Stromal_CAF_matrix_nonQ"),
    ("H4", "s_H4_Endo_tip_nonQ"),
    ("H5", "s_H5_ISG_CD8"),
    ("H5", "s_H5_ISG_Myeloid"),
    ("H5", "s_H5_prolif_CD8"),
    ("H5", "s_H5_prolif_Myeloid"),
    ("C0", "s_C0_stress_AllBio"),
    ("C0", "s_C0_blood_hb_AllBio"),
]

bridge_rows = []
for hid, lcol in LEGACY_BRIDGE_COLS:
    l_e = LEG.loc[eval_u, lcol].to_numpy(dtype=float)
    # Match against ALL KEY_CV modules
    for cm_id in KEY_CV:
        h_e = cv_H_store[cm_id].reindex(eval_u).to_numpy(dtype=float)
        rho, pp, npat = within_source_spearman_perm(l_e, h_e, srcs_e, pats_e, n_perm=N_PERM)
        bridge_rows.append(dict(
            legacy_id=hid, legacy_program=lcol[2:], target_method="CoVarNet",
            target_module=cm_id, target_view="composition_H",
            eval_patients=npat, rho_eval=rho, p_perm=pp,
            target_gate=MOD_EV.set_index("module_id").loc[cm_id, "gate_status"],
        ))
    # Match against ALL KEY_DLG_MODS view components
    for mcp_id in KEY_DLG_MODS:
        v_cols = [c for c in dlg_sc.columns if c.startswith(mcp_id + "__") and c.endswith("__signed")]
        for vc in v_cols:
            vname = vc.split("__")[-2]
            m_e = dlg_sc.loc[eval_u, vc].to_numpy(dtype=float)
            rho, pp, npat = within_source_spearman_perm(l_e, m_e, srcs_e, pats_e, n_perm=N_PERM)
            bridge_rows.append(dict(
                legacy_id=hid, legacy_program=lcol[2:], target_method="DIALOGUE",
                target_module=mcp_id, target_view=vname,
                eval_patients=npat, rho_eval=rho, p_perm=pp,
                target_gate=MOD_EV.set_index("module_id").loc[mcp_id, "gate_status"],
            ))

# Add explicit H6 deferred bridge row
bridge_rows.append(dict(
    legacy_id="H6", legacy_program="JerbyArnon2022_Melanoma_MCP2", target_method="Deferred",
    target_module="NA_reCAPTCHA_SuppTable4", target_view="NA",
    eval_patients=0, rho_eval=np.nan, p_perm=np.nan,
    target_gate="deferred_awaiting_verified_supp_table_4",
))

BR = pd.DataFrame(bridge_rows)
for tm, g in BR[BR["p_perm"].notna()].groupby("target_method"):
    BR.loc[g.index, "bh_q"] = np.round(bh_adjust(g["p_perm"]), 5)
BR["correspondence_tier"] = np.where(
    BR["target_gate"].eq("deferred_awaiting_verified_supp_table_4"), "deferred",
    np.where((BR["bh_q"] < 0.05) & (BR["rho_eval"].abs() >= 0.40), "strong_eval_correspondence",
    np.where((BR["bh_q"] < 0.05) & (BR["rho_eval"].abs() >= 0.25), "moderate_eval_correspondence", "weak_or_none"))
)
BR.to_csv(DELIV / "candidate_bridge.tsv", sep="\t", index=False)
BR.to_csv(OUT / "candidate_bridge.tsv", sep="\t", index=False)
say("WROTE Deliverable 4: candidate_bridge.tsv (", len(BR), "rows)")

# Print top correspondences per legacy program
top_br = BR[BR["correspondence_tier"].isin(["strong_eval_correspondence", "moderate_eval_correspondence"])].sort_values(["legacy_id", "legacy_program", "rho_eval"], ascending=[True, True, False])
print("\n=== TOP HELD-OUT LEGACY <-> NEW MODULE CORRESPONDENCES (BH q < 0.05) ===", flush=True)
if len(top_br):
    print(top_br.groupby(["legacy_id", "legacy_program", "target_method"]).head(2)[
        ["legacy_id", "legacy_program", "target_method", "target_module", "target_view", "rho_eval", "bh_q", "target_gate"]
    ].to_string(index=False), flush=True)
else:
    print("  (No correspondences passed BH q < 0.05 with |rho| >= 0.25 on held-out eval.)", flush=True)

say("P3 COMPLETE.")
