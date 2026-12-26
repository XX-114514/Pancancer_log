#!/usr/bin/env python3
"""P4: Endpoint-Stratified Clinical Inference (Baseline Pre-Only, Paired pre->on / pre->post / mean_post,
Change x Response Interaction, 3-Fold OOF Extension, Exploratory Beyond-CD8 Conditional Association,
Non-ICI Comparator), Deliverable 5 (clinical_evidence.tsv), and All 4 Publication Figure Groups.

Strictly follows frozen feature_contract.json (commit c01f0319):
  - G-10 / G-19: ONLY within-source patient permutations (10,000x, floor 1/10001) & matched gene nulls (1,000x)
  - G-38: Non-ICI arms quarantined strictly as separate comparator
  - Endpoints (pathological vs imaging_clinical) NEVER merged; GSE266919 with & without sensitivity
  - Zero patient rows ever written to deliverables/
"""
import json, os, time
from pathlib import Path

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[v] = "1"
os.environ["MPLBACKEND"] = "Agg"

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment, nnls
from scipy.stats import norm, rankdata

t0 = time.time()
say = lambda *m: print(f"[P4 {time.time()-t0:6.1f}s]", *m, flush=True)

BASE = Path(os.environ.get("PANCANCER_BASE", "."))
RUN_DIR = BASE / "Pan-cancer/python/PanCancer/Project_v5/runs/20261225_ici_atlas_v2_L4_niche_v1"
CACHE = RUN_DIR / "cache"
P1 = RUN_DIR / "p1_legacy"
P2A = RUN_DIR / "p2a_covarnet"
P2B = RUN_DIR / "p2b_dialogue"
P3 = RUN_DIR / "p3_eval_integration"
OUT = RUN_DIR / "p4_clinical"
DELIV = RUN_DIR / "deliverables"
FIGDIR = DELIV / "figures"
OUT.mkdir(parents=True, exist_ok=True)
FIGDIR.mkdir(parents=True, exist_ok=True)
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

def normal_score_within_source(vals, sources):
    v = np.asarray(vals, dtype=float); s = np.asarray(sources)
    out = np.full(len(v), np.nan)
    for src in np.unique(s):
        idx = np.flatnonzero((s == src) & np.isfinite(v))
        if len(idx) < 3: continue
        z = norm.ppf(rankdata(v[idx]) / (len(idx) + 1.0))
        out[idx] = z - z.mean()
    return out

def build_paired_deltas(df_u, vals, contrast="mean_post"):
    z = normal_score_within_source(vals, df_u["source"].to_numpy())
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
        tp_ord = {"II": 1, "III": 2, "IV": 3, "PD1": 1, "RTPD1": 2, "post": 1, "post2": 2}
        post_all["ord"] = post_all["tp_use"].map(tp_ord).fillna(1)
        post = post_all.sort_values("ord").groupby(["source", "pat_uid"], as_index=False).last()[["source", "pat_uid", "z"]].rename(columns={"z": "z_post"})
    else:
        raise ValueError(contrast)
    M = pre.merge(post, on=["source", "pat_uid"], how="inner")
    M["delta"] = M["z_post"] - M["z_pre"]
    return M

# Load core metadata, legacy tables, module evidence, DIALOGUE scores, H5 expression for gene nulls
U = pd.read_csv(CACHE / "unit_cache_meta_private.tsv.gz", sep="\t").set_index("unit_id")
LEG = pd.read_csv(P1 / "unit_legacy_scores_private.tsv.gz", sep="\t").set_index("unit_id")
MOD_EV = pd.read_csv(P3 / "module_evidence.tsv", sep="\t")
DLG_SC = pd.read_csv(P2B / "analysis/p2b_dialogue_unit_scores_private.tsv.gz", sep="\t").set_index("unit_id")
DLG_SUM = pd.read_csv(P2B / "analysis/p2b_dialogue_all_mcps_summary.tsv", sep="\t")

H5 = h5py.File(CACHE / "unit_compartment_expr_private.h5", "r")
h5_genes = [x.decode() if isinstance(x, bytes) else str(x) for x in H5["genes"][:]]
g2i = {g: i for i, g in enumerate(h5_genes)}
unit_meas_strict = H5["unit_meas_strict"][:].astype(bool)

# Pre-build paired sign-flip & response label test helpers
def normal_score_mat_within_source(mat, sources):
    """Vectorized column-wise rank-based normal scores within each source (mat: n_units x n_cols)."""
    n, k = mat.shape
    out = np.full((n, k), np.nan, dtype=np.float64)
    s_arr = np.asarray(sources)
    for src in np.unique(s_arr):
        idx = np.flatnonzero(s_arr == src)
        if len(idx) < 3:
            continue
        sub = mat[idx]
        # Fast vectorized rank along axis 0 when all finite in this source (common case for gene nulls!)
        fin_rows = np.isfinite(sub[:, 0])
        if fin_rows.sum() < 3:
            continue
        sub_f = sub[fin_rows]
        if np.isfinite(sub_f).all():
            rk = np.apply_along_axis(rankdata, 0, sub_f)
            z = norm.ppf(rk / (sub_f.shape[0] + 1.0))
            z -= z.mean(axis=0, keepdims=True)
            out[idx[fin_rows]] = z
        else:
            for c in range(k):
                vc = sub[:, c]
                ok = np.isfinite(vc)
                if ok.sum() >= 3:
                    zc = norm.ppf(rankdata(vc[ok]) / (ok.sum() + 1.0))
                    out[idx[ok], c] = zc - zc.mean()
    return out

def eval_paired_gene_null_vec(df_sub, gn_mat, keep_sources, contrast="mean_post"):
    """Fast NumPy vectorized evaluation of 1,000 gene-null paired equal-weight source means."""
    Z = normal_score_mat_within_source(gn_mat, df_sub["source"].to_numpy())
    k = Z.shape[1]
    srcs = df_sub["source"].to_numpy()
    pats = df_sub["pat_uid"].to_numpy()
    ph = df_sub["phase_harmonised"].to_numpy()
    tp = df_sub["tp_use"].to_numpy()

    is_pre = ph == "pre"
    is_post = ph == "post"
    if contrast == "earliest_on":
        m_on = (
            ((srcs == "GSE236581") & (tp == "II")) |
            ((srcs == "GSE246613") & (tp == "PD1")) |
            ((srcs == "GSE286827") & (tp == "post")) |
            (~np.isin(srcs, ["GSE236581", "GSE246613", "GSE286827"]))
        )
        is_post = is_post & m_on
    tp_ord_map = {"II": 1, "III": 2, "IV": 3, "PD1": 1, "RTPD1": 2, "post": 1, "post2": 2}

    s_means = []
    for s in sorted(keep_sources):
        ms = srcs == s
        pre_i = np.flatnonzero(ms & is_pre)
        post_i = np.flatnonzero(ms & is_post)
        # Map patient -> unit indices
        pre_map = {}
        for i in pre_i:
            pre_map.setdefault(pats[i], []).append(i)
        post_map = {}
        for i in post_i:
            post_map.setdefault(pats[i], []).append(i)
        common_p = sorted(set(pre_map) & set(post_map))
        if not common_p:
            return np.array([])
        deltas_s = np.empty((len(common_p), k), dtype=np.float64)
        for pi, p in enumerate(common_p):
            z_pre = np.nanmean(Z[pre_map[p]], axis=0)
            p_idxs = post_map[p]
            if contrast == "latest_post" and len(p_idxs) > 1:
                best = max(p_idxs, key=lambda idx: tp_ord_map.get(str(tp[idx]), 1))
                z_post = Z[best]
            else:
                z_post = np.nanmean(Z[p_idxs], axis=0)
            deltas_s[pi] = z_post - z_pre
        s_means.append(np.nanmean(deltas_s, axis=0))
    return np.nanmean(np.vstack(s_means), axis=0)

def run_paired_test(df_sub, vals_series, feature_id, method, design, gate_status, eval_set, contrast,
                    gene_null_mat=None, sign_draws_map=None):
    v = vals_series.reindex(df_sub.index).to_numpy(dtype=float)
    M = build_paired_deltas(df_sub, v, contrast=contrast)
    if len(M) < 5:
        return None
    per_s = {s: g["delta"].to_numpy() for s, g in M.groupby("source") if len(g) >= 5}
    all_desc = ";".join(f"{k}(n={len(g)}):{g['delta'].mean():+.2f}" for k, g in M.groupby("source"))
    if not per_s:
        return dict(method=method, design=design, feature_id=feature_id, gate_status=gate_status,
                    question=f"paired_{contrast}", endpoint_family="all_true_ici" if "non_ici" not in eval_set else "non_ici_comparator",
                    eval_set=eval_set, excl_266919=False, qual_sources=0, n_patients=len(M),
                    n_R=np.nan, n_NR=np.nan, effect_eq=round(float(M["delta"].mean()), 4),
                    p_perm=np.nan, p_gene_null=np.nan, status="underpowered_descriptive_only", per_source=all_desc)
    obs_eq = float(np.mean([arr.mean() for arr in per_s.values()]))
    # Use shared patient-level sign flips per source if provided (preserves multi-component dependence per Plan §9.2!)
    s_nulls = []
    for s, arr in sorted(per_s.items()):
        pats_s = tuple(M.loc[M["source"].eq(s), "pat_uid"].tolist())
        if sign_draws_map is not None and (s, pats_s) in sign_draws_map:
            flips = sign_draws_map[(s, pats_s)]
        else:
            flips = rng.choice([-1.0, 1.0], (N_PERM, len(arr)))
            if sign_draws_map is not None:
                sign_draws_map[(s, pats_s)] = flips
        s_nulls.append((flips * arr).mean(axis=1))
    null_eq = np.mean(s_nulls, axis=0)
    p_perm = (1 + int((np.abs(null_eq) >= abs(obs_eq)).sum())) / (1 + N_PERM)

    p_gn = np.nan
    if gene_null_mat is not None:
        gn_vals = eval_paired_gene_null_vec(df_sub, gene_null_mat, set(per_s.keys()), contrast=contrast)
        gn_vals = gn_vals[np.isfinite(gn_vals)]
        if len(gn_vals) >= 100:
            p_gn = (1 + int((np.abs(gn_vals) >= abs(obs_eq)).sum())) / (1 + len(gn_vals))

    return dict(
        method=method, design=design, feature_id=feature_id, gate_status=gate_status,
        question=f"paired_{contrast}", endpoint_family="all_true_ici" if "non_ici" not in eval_set else "non_ici_comparator",
        eval_set=eval_set, excl_266919=False, qual_sources=len(per_s),
        n_patients=sum(len(arr) for arr in per_s.values()), n_R=np.nan, n_NR=np.nan,
        effect_eq=round(obs_eq, 4), p_perm=round(p_perm, 5),
        p_gene_null=round(p_gn, 5) if np.isfinite(p_gn) else np.nan,
        status="evaluable_multi_source" if len(per_s) >= 2 else "single_source_descriptive",
        per_source=all_desc,
    )

def run_two_group_test(df_sub, vals_series, feature_id, method, design, gate_status, eval_set, endpoint_family, question, excl_266919=False, gene_null_mat=None):
    sub = df_sub.copy()
    sub["_val"] = vals_series.reindex(sub.index).to_numpy(dtype=float)
    if excl_266919:
        sub = sub[sub["source"].ne("GSE266919")]
    sub = sub[sub["endpoint_family"].eq(endpoint_family) & sub["response"].isin(["R", "NR"])].copy()
    if question == "baseline_pre_R_vs_NR":
        sub = sub[sub["phase_harmonised"].eq("pre") & np.isfinite(sub["_val"])].copy()
        if len(sub) < 6: return None
        sub["_z"] = normal_score_within_source(sub["_val"].to_numpy(), sub["source"].to_numpy())
        pt = sub[np.isfinite(sub["_z"])].groupby(["source", "pat_uid"], as_index=False).agg(val=("_z", "mean"), resp=("response", "first"))
    elif question == "interaction_delta_R_vs_NR":
        M = build_paired_deltas(sub, sub["_val"].to_numpy(), "mean_post")
        if len(M) < 6: return None
        rm = sub.groupby(["source", "pat_uid"])["response"].first().reset_index()
        pt = M.merge(rm, on=["source", "pat_uid"]).rename(columns={"delta": "val", "response": "resp"})
    else:
        raise ValueError(question)

    qual = {}
    all_desc = []
    for s, g in pt.groupby("source"):
        rv = g.loc[g["resp"].eq("R"), "val"].to_numpy()
        nrv = g.loc[g["resp"].eq("NR"), "val"].to_numpy()
        if len(rv) >= 1 and len(nrv) >= 1:
            all_desc.append(f"{s}({len(rv)}R/{len(nrv)}NR):{rv.mean()-nrv.mean():+.2f}")
        if len(rv) >= 5 and len(nrv) >= 5:
            qual[s] = (g["val"].to_numpy(), g["resp"].to_numpy() == "R")

    if not qual:
        return dict(method=method, design=design, feature_id=feature_id, gate_status=gate_status,
                    question=question, endpoint_family=endpoint_family, eval_set=eval_set,
                    excl_266919=excl_266919, qual_sources=0, n_patients=len(pt),
                    n_R=int(pt["resp"].eq("R").sum()), n_NR=int(pt["resp"].eq("NR").sum()),
                    effect_eq=np.nan, p_perm=np.nan, p_gene_null=np.nan,
                    status="underpowered_descriptive_only", per_source=";".join(all_desc))

    obs_eq = float(np.mean([v[g].mean() - v[~g].mean() for v, g in qual.values()]))
    null_d = np.zeros(N_PERM)
    for v, g in qual.values():
        nt = len(v); nr = int(g.sum()); nnr = nt - nr; stot = v.sum()
        diffs = np.empty(N_PERM)
        for pi in range(N_PERM):
            sel = rng.choice(nt, nr, replace=False)
            sr = v[sel].sum()
            diffs[pi] = sr / nr - (stot - sr) / nnr
        null_d += diffs
    null_d /= len(qual)
    p_perm = (1 + int((np.abs(null_d) >= abs(obs_eq)).sum())) / (1 + N_PERM)

    p_gn = np.nan
    if gene_null_mat is not None:
        keep_s = set(qual.keys())
        pos_in_df = df_sub.index.get_indexer(sub.index)
        gn_vals = []
        for t in range(gene_null_mat.shape[1]):
            vt = gene_null_mat[pos_in_df, t]
            if question == "baseline_pre_R_vs_NR":
                zt = normal_score_within_source(vt, sub["source"].to_numpy())
                tmp = pd.DataFrame({"s": sub["source"].to_numpy(), "p": sub["pat_uid"].to_numpy(), "r": sub["response"].to_numpy(), "z": zt})
                tmp = tmp[tmp["s"].isin(keep_s) & np.isfinite(tmp["z"])]
                qpt = tmp.groupby(["s", "p"], as_index=False).agg(z=("z", "mean"), r=("r", "first"))
                sd = [float(g.loc[g["r"].eq("R"), "z"].mean() - g.loc[g["r"].eq("NR"), "z"].mean())
                      for s, g in qpt.groupby("s") if (g["r"].eq("R").sum() >= 5 and g["r"].eq("NR").sum() >= 5)]
            else:
                Mt = build_paired_deltas(sub, vt, "mean_post").merge(sub.groupby(["source", "pat_uid"])["response"].first().reset_index(), on=["source", "pat_uid"])
                sd = [float(g.loc[g["response"].eq("R"), "delta"].mean() - g.loc[g["response"].eq("NR"), "delta"].mean())
                      for s, g in Mt[Mt["source"].isin(keep_s)].groupby("source") if (g["response"].eq("R").sum() >= 5 and g["response"].eq("NR").sum() >= 5)]
            if len(sd) == len(keep_s):
                gn_vals.append(float(np.mean(sd)))
        if len(gn_vals) >= 100:
            p_gn = (1 + int((np.abs(gn_vals) >= abs(obs_eq)).sum())) / (1 + len(gn_vals))

    return dict(
        method=method, design=design, feature_id=feature_id, gate_status=gate_status,
        question=question, endpoint_family=endpoint_family, eval_set=eval_set,
        excl_266919=excl_266919, qual_sources=len(qual),
        n_patients=sum(len(v) for v, _ in qual.values()),
        n_R=sum(int(g.sum()) for _, g in qual.values()),
        n_NR=sum(int((~g).sum()) for _, g in qual.values()),
        effect_eq=round(obs_eq, 4), p_perm=round(p_perm, 5),
        p_gene_null=round(p_gn, 5) if np.isfinite(p_gn) else np.nan,
        status="evaluable_multi_source" if len(qual) >= 2 else "single_source_descriptive",
        per_source=";".join(all_desc),
    )

# Helper: build 1,000 expression/detection-matched random signed gene-program scores for a DIALOGUE component
def build_dialogue_gene_null_mat(df_sub, comp_name, n_up, n_dn, up_genes, dn_genes):
    if comp_name not in H5:
        return None
    u_idx = U.index.get_indexer(df_sub.index)
    E = H5[comp_name]["mean_log1p_cp10k"][u_idx].astype(np.float64)
    D = H5[comp_name]["det_frac"][u_idx].astype(np.float64)
    nc = H5[comp_name]["n_cells"][u_idx].astype(int)
    elig = nc >= 20
    if elig.sum() < 10:
        return None
    meas_e = unit_meas_strict[u_idx][elig].all(axis=0)
    excl_set = set(up_genes) | set(dn_genes)
    pool = np.flatnonzero(meas_e & np.isfinite(E[elig]).all(axis=0) & (E[elig].std(axis=0) > 1e-8) & (~np.isin(h5_genes, list(excl_set))))
    if len(pool) < 200:
        meas_e = unit_meas_strict[u_idx][elig].mean(axis=0) >= 0.90
        pool = np.flatnonzero(meas_e & np.isfinite(E[elig]).all(axis=0) & (E[elig].std(axis=0) > 1e-8) & (~np.isin(h5_genes, list(excl_set))))
    if len(pool) < 100:
        return None
    me = np.nanmean(E[elig][:, pool], axis=0)
    md = np.nanmean(D[elig][:, pool], axis=0)
    eb = pd.qcut(rankdata(me), 5, labels=False)
    db = pd.qcut(rankdata(md), 5, labels=False)
    strata = {(i, j): pool[(eb == i) & (db == j)] for i in range(5) for j in range(5)}
    ee = np.quantile(me, [0.2, 0.4, 0.6, 0.8])
    de = np.quantile(md, [0.2, 0.4, 0.6, 0.8])

    def draw_side(gs):
        if not gs: return np.zeros((len(df_sub), N_GNULL), dtype=np.float32)
        picks = []
        for g in gs:
            if g not in g2i: continue
            gi = g2i[g]
            b1 = int(np.searchsorted(ee, float(np.nanmean(E[elig, gi]))))
            b2 = int(np.searchsorted(de, float(np.nanmean(D[elig, gi]))))
            st = strata[(b1, b2)]
            if len(st) < 10: st = pool[eb == b1]
            picks.append(rng.choice(st, size=N_GNULL, replace=True))
        if not picks: return np.zeros((len(df_sub), N_GNULL), dtype=np.float32)
        acc = np.zeros((elig.sum(), N_GNULL), dtype=np.float64)
        Ee = E[elig]
        for arr in picks:
            acc += Ee[:, arr]
        out = np.full((len(df_sub), N_GNULL), np.nan, dtype=np.float32)
        out[elig] = (acc / len(picks)).astype(np.float32)
        return out

    return draw_side(up_genes) - draw_side(dn_genes)

# -------------------------------------------------------------------------
# PART 1: Collect P1 Legacy Clinical Results + Run New Module Held-Out Clinical Tests
# -------------------------------------------------------------------------
all_clin = []

# 1A: Import P1 Legacy Fixed Candidates into unified clinical_evidence.tsv schema
p1_pair = pd.read_csv(P1 / "p1_legacy_paired_change.tsv", sep="\t")
for r in p1_pair.itertuples(index=False):
    all_clin.append(dict(
        method="Legacy_Fixed", design=str(r.family), feature_id=str(r.program), gate_status="pre_registered_fixed_candidate",
        question=f"paired_{r.contrast}", endpoint_family="non_ici_comparator" if "non_ici" in str(r.regime) else "all_true_ici",
        eval_set=str(r.regime), excl_266919=False, qual_sources=int(r.sources_ge5), n_patients=int(r.patients),
        n_R=np.nan, n_NR=np.nan, effect_eq=float(r.mean_delta_eq),
        p_perm=float(r.p_perm), p_gene_null=float(r.p_gene_null) if pd.notna(r.p_gene_null) else np.nan,
        status=str(r.status), per_source=str(r.per_source_delta),
    ))

p1_resp = pd.read_csv(P1 / "p1_legacy_clinical_response_and_interaction.tsv", sep="\t")
for r in p1_resp.itertuples(index=False):
    all_clin.append(dict(
        method="Legacy_Fixed", design="legacy_clinical", feature_id=str(r.program), gate_status="pre_registered_fixed_candidate",
        question=str(r.question), endpoint_family=str(r.endpoint_family),
        eval_set=str(r.regime), excl_266919=bool(r.excl_266919),
        qual_sources=int(r.qual_sources), n_patients=int(r.total_R + r.total_NR),
        n_R=int(r.total_R), n_NR=int(r.total_NR),
        effect_eq=float(r.diff_R_minus_NR_eq) if pd.notna(r.diff_R_minus_NR_eq) else np.nan,
        p_perm=float(r.p_perm) if pd.notna(r.p_perm) else np.nan,
        p_gene_null=float(r.p_gene_null) if pd.notna(r.p_gene_null) else np.nan,
        status=str(r.status), per_source=str(r.per_source),
    ))

# 1B: New CoVarNet Modules — Held-Out EVAL ONLY (primary), PLUS 3-fold OOF check if cosine >= 0.90!
say("Testing CoVarNet modules on held-out eval set...")
eval_bb_df = U[U["is_true_ici"] & U["scope"].eq("backbone") & U["backbone_model_role"].eq("eval")].copy()
eval_plus_q_df = U[U["is_true_ici"] & (U["backbone_model_role"].isin(["eval", "external_query_transfer"]))].copy()
chemo_df = U[U["is_tumour"] & (~U["is_true_ici"]) & U["treatment_arm"].str.contains("Chemo_only", na=False)].copy()

mod_gate_map = MOD_EV.set_index("module_id")["gate_status"].to_dict()
sign_map_bb = {}

for dname in ["identity_immune_AB20", "identity_4v_main_AB20", "identity_4v_nonQ20", "identity_6v_nonQ20", "state_4v_nonQ_mainC20", "state_4v_nonQ_AB20"]:
    hpath = P2A / dname / "H_projected_unnorm_private.tsv.gz"
    if not hpath.exists(): continue
    H_df = pd.read_csv(hpath, sep="\t", index_col=0)
    d_stab = pd.read_csv(P2A / dname / "module_stability_summary.tsv", sep="\t").set_index("cm")
    for cm in H_df.index:
        mod_id = str(d_stab.loc[cm, "module_id"])
        gstat = mod_gate_map.get(mod_id, "unknown")
        ser = H_df.loc[cm]
        for con in ("mean_post", "earliest_on", "latest_post"):
            res = run_paired_test(eval_bb_df, ser, mod_id, "CoVarNet", dname, gstat, "eval_backbone_heldout", con, sign_draws_map=sign_map_bb)
            if res: all_clin.append(res)
        for ef in ("pathological", "imaging_clinical"):
            for q in ("baseline_pre_R_vs_NR", "interaction_delta_R_vs_NR"):
                res = run_two_group_test(eval_bb_df, ser, mod_id, "CoVarNet", dname, gstat, "eval_backbone_heldout", ef, q)
                if res: all_clin.append(res)

# Check pre-registered 3-fold OOF cross-fitting extension for CoVarNet identity_4v_nonQ (ONLY if 3 folds align >= 0.90!)
oof_dirs = [P2A / f"identity_4v_nonQ_oof_hold{f}" for f in (0, 1, 2)]
oof_receipt = {"covarnet_identity_4v_nonQ": {}}
if all((d / "W_medoid_L1norm.tsv").exists() for d in oof_dirs):
    Ws_oof = [pd.read_csv(d / "W_medoid_L1norm.tsv", sep="\t", index_col=0) for d in oof_dirs]
    Hs_oof = [pd.read_csv(d / "H_projected_unnorm_private.tsv.gz", sep="\t", index_col=0) for d in oof_dirs]
    # Check if all 3 folds selected the same K and align >= 0.90 to fold 0
    if Ws_oof[0].shape[1] == Ws_oof[1].shape[1] == Ws_oof[2].shape[1]:
        def match_w(W0, Wk):
            cmn = [n for n in W0.index if n in Wk.index]
            A = W0.loc[cmn].to_numpy(float); B = Wk.loc[cmn].to_numpy(float)
            A /= np.maximum(np.linalg.norm(A, axis=0, keepdims=True), 1e-30)
            B /= np.maximum(np.linalg.norm(B, axis=0, keepdims=True), 1e-30)
            C = A.T @ B; r, c = linear_sum_assignment(-C)
            return {W0.columns[ri]: (Wk.columns[ci], float(C[ri, ci])) for ri, ci in zip(r, c)}
        m01 = match_w(Ws_oof[0], Ws_oof[1])
        m02 = match_w(Ws_oof[0], Ws_oof[2])
        bb_all_df = U[U["is_true_ici"] & U["scope"].eq("backbone") & U["fold_id"].isin([0, 1, 2])].copy()
        for cm0 in Ws_oof[0].columns:
            c1, s1 = m01[cm0]; c2, s2 = m02[cm0]
            oof_receipt["covarnet_identity_4v_nonQ"][cm0] = dict(cos_f0_f1=round(s1, 4), cos_f0_f2=round(s2, 4), pass_ge_0p90=(s1 >= 0.90 and s2 >= 0.90))
            if s1 >= 0.90 and s2 >= 0.90:
                # Assemble single concatenated OOF vector (fold 0 from hold0, fold 1 from hold1, fold 2 from hold2)
                s_oof = pd.Series(index=bb_all_df.index, dtype=float)
                for f_id, (Hf, cmf) in enumerate([(Hs_oof[0], cm0), (Hs_oof[1], c1), (Hs_oof[2], c2)]):
                    u_f = bb_all_df.index[bb_all_df["fold_id"].eq(f_id)].intersection(Hf.columns)
                    s_oof.loc[u_f] = Hf.loc[cmf, u_f]
                for ef in ("pathological",):
                    for q in ("baseline_pre_R_vs_NR", "interaction_delta_R_vs_NR"):
                        res = run_two_group_test(bb_all_df, s_oof, f"OOF_identity_4v_nonQ__{cm0}", "CoVarNet_OOF_ext", "identity_4v_nonQ_oof", "oof_3fold_cos_ge_0.90", "oof_3fold_backbone", ef, q)
                        if res: all_clin.append(res)
    else:
        oof_receipt["covarnet_identity_4v_nonQ"]["status"] = f"rank_mismatch_across_folds_{[w.shape[1] for w in Ws_oof]}"

# 1C: New DIALOGUE MCPs — Held-Out EVAL Backbone + Unseen External Query Transfer (with 1,000 matched gene nulls!)
say("Testing DIALOGUE MCP components on held-out eval + external query transfer + non-ICI chemo comparator...")
sign_map_eq = {}
for r in DLG_SUM[DLG_SUM["design"].isin(["3v_immune_core", "4v_main", "4v_nonQ"]) & (DLG_SUM["n_active_views"] >= 2)].itertuples(index=False):
    mod_id = str(r.module_id)
    dname = str(r.design)
    gstat = mod_gate_map.get(mod_id, "unknown")
    # Load exact medoid signatures so we can run matched gene nulls!
    med_dir = P2B / dname / str(r.medoid_draw)
    s2 = pd.read_csv(med_dir / "mcp_signatures_reduced.tsv", sep="\t")
    s1 = pd.read_csv(med_dir / "mcp_signatures_full.tsv", sep="\t")
    sig_df = s2 if str(r.sig_tier) == "reduced_sig2" else s1
    sig_m = sig_df[sig_df["mcp"].eq(str(r.mcp))]

    v_cols = [c for c in DLG_SC.columns if c.startswith(mod_id + "__") and c.endswith("__signed")]
    for vc in v_cols:
        vname = vc.split("__")[-2]
        ser = DLG_SC[vc]
        ug = sorted(sig_m.loc[sig_m["view"].eq(vname) & sig_m["direction"].eq("up"), "gene"].unique())
        dg = sorted(sig_m.loc[sig_m["view"].eq(vname) & sig_m["direction"].eq("down"), "gene"].unique())
        if len(ug) < 5 and len(dg) < 5:
            continue

        # Held-out eval_backbone paired change (with matched gene null!)
        gn_bb = build_dialogue_gene_null_mat(eval_bb_df, vname, len(ug), len(dg), ug, dg)
        for con in ("mean_post", "earliest_on", "latest_post"):
            res = run_paired_test(eval_bb_df, ser, f"{mod_id}__{vname}", "DIALOGUE", dname, gstat,
                                  "eval_backbone_heldout", con, gene_null_mat=gn_bb, sign_draws_map=sign_map_bb)
            if res: all_clin.append(res)

        # For 3-view immune core: ALSO test on eval_plus_external_query (7 sources, 48 paired!) AND non-ICI chemo comparator!
        if dname == "3v_immune_core":
            gn_eq = build_dialogue_gene_null_mat(eval_plus_q_df, vname, len(ug), len(dg), ug, dg)
            for con in ("mean_post", "earliest_on", "latest_post"):
                res = run_paired_test(eval_plus_q_df, ser, f"{mod_id}__{vname}", "DIALOGUE", dname, gstat,
                                      "eval_plus_query_unseen", con, gene_null_mat=gn_eq, sign_draws_map=sign_map_eq)
                if res: all_clin.append(res)
            # Non-ICI chemo comparator (100% unseen!)
            res_ch = run_paired_test(chemo_df, ser, f"{mod_id}__{vname}", "DIALOGUE", dname, gstat,
                                     "non_ici_chemo_comparator", "mean_post")
            if res_ch: all_clin.append(res_ch)
            # Baseline R vs NR & interaction on eval_plus_query (with & without GSE266919!)
            for ef in ("pathological", "imaging_clinical"):
                for ex266 in ([False, True] if ef == "imaging_clinical" else [False]):
                    for q in ("baseline_pre_R_vs_NR", "interaction_delta_R_vs_NR"):
                        res = run_two_group_test(eval_plus_q_df, ser, f"{mod_id}__{vname}", "DIALOGUE", dname, gstat,
                                                 "eval_plus_query_unseen", ef, q, excl_266919=ex266, gene_null_mat=gn_eq)
                        if res: all_clin.append(res)
        else:
            for ef in ("pathological", "imaging_clinical"):
                for q in ("baseline_pre_R_vs_NR", "interaction_delta_R_vs_NR"):
                    res = run_two_group_test(eval_bb_df, ser, f"{mod_id}__{vname}", "DIALOGUE", dname, gstat,
                                             "eval_backbone_heldout", ef, q, gene_null_mat=gn_bb)
                    if res: all_clin.append(res)

# Check pre-registered 3-fold OOF cross-fitting extension for DIALOGUE 3v_immune_core (ONLY if 3 folds align >= 0.90!)
dlg_oof_f = P2B / "analysis/p2b_dialogue_3v_oof_alignment.tsv"
if dlg_oof_f.exists():
    doof = pd.read_csv(dlg_oof_f, sep="\t")
    oof_receipt["dialogue_3v_immune_core"] = doof.to_dict(orient="records")
    bb_all_df = U[U["is_true_ici"] & U["scope"].eq("backbone") & U["fold_id"].isin([0, 1, 2])].copy()
    for ro in doof[doof["pass_ge_0p90"]].itertuples(index=False):
        m0 = str(ro.fold0_mcp)
        for vname in ("CD8_ab", "CD4_total", "Myeloid"):
            col_oof = f"OOF_3v__{m0}__{vname}__signed"
            if col_oof not in DLG_SC.columns:
                continue
            s_oof = DLG_SC[col_oof]
            for ef in ("pathological",):
                for q in ("baseline_pre_R_vs_NR", "interaction_delta_R_vs_NR"):
                    res = run_two_group_test(bb_all_df, s_oof, f"OOF_3v__{m0}__{vname}", "DIALOGUE_OOF_ext", "3v_immune_core_oof",
                                             "oof_3fold_cos_ge_0.90", "oof_3fold_backbone", ef, q)
                    if res: all_clin.append(res)

# 1D: Exploratory Beyond-CD8 Conditional Association (Plan §9.5 — strictly exploratory!)
say("Running Plan §9.5 exploratory beyond-CD8 conditional associations...")
ti_df = U[U["is_true_ici"] & U["patient_verified"]].copy()
PARTNER_CANDS = [
    ("Legacy_H1_CD4_Tph_CXCL13", LEG["s_H1_CD4_Tph_CXCL13"]),
    ("Legacy_H2_Mye_CXCL9_IFN", LEG["s_H2_Mye_CXCL9_IFN"]),
    ("Legacy_H2_Mye_cDC1_APC", LEG["s_H2_Mye_cDC1_APC"]),
    ("Legacy_H3_CD4_Treg", LEG["s_H3_CD4_Treg"]),
    ("Legacy_H5_ISG_Myeloid", LEG["s_H5_ISG_Myeloid"]),
]
cond_rows = []
for ef in ("pathological", "imaging_clinical"):
    sub = ti_df[ti_df["endpoint_family"].eq(ef) & ti_df["phase_harmonised"].eq("pre") & ti_df["response"].isin(["R", "NR"])].copy()
    sub["cd8_tex"] = LEG.loc[sub.index, "s_H1_CD8_terminal_exhaustion"]
    for pname, pser in PARTNER_CANDS:
        sub["partner"] = pser.reindex(sub.index)
        d = sub.dropna(subset=["cd8_tex", "partner"]).copy()
        d["z_cd8"] = normal_score_within_source(d["cd8_tex"].to_numpy(), d["source"].to_numpy())
        d["z_part"] = normal_score_within_source(d["partner"].to_numpy(), d["source"].to_numpy())
        pt = d.dropna(subset=["z_cd8", "z_part"]).groupby(["source", "pat_uid"], as_index=False).agg(
            z_cd8=("z_cd8", "mean"), z_part=("z_part", "mean"), resp=("response", "first"))
        # Regress z_cd8 out of z_part within each qualifying source (>=5 R and >=5 NR), then permute R/NR labels!
        qual = {}
        for s, g in pt.groupby("source"):
            if (g["resp"].eq("R").sum() >= 5) and (g["resp"].eq("NR").sum() >= 5):
                x = g["z_cd8"].to_numpy(); y = g["z_part"].to_numpy()
                beta = np.dot(x, y) / max(np.dot(x, x), 1e-12)
                resid = y - beta * x
                qual[s] = (resid, g["resp"].to_numpy() == "R")
        if len(qual) >= 2:
            obs = float(np.mean([v[g].mean() - v[~g].mean() for v, g in qual.values()]))
            null = np.zeros(N_PERM)
            for v, g in qual.values():
                nt = len(v); nr = int(g.sum()); nnr = nt - nr; st = v.sum()
                ds = np.empty(N_PERM)
                for pi in range(N_PERM):
                    sel = rng.choice(nt, nr, replace=False); sr = v[sel].sum()
                    ds[pi] = sr / nr - (st - sr) / nnr
                null += ds
            null /= len(qual)
            pp = (1 + int((np.abs(null) >= abs(obs)).sum())) / (1 + N_PERM)
            cond_rows.append(dict(endpoint_family=ef, partner=pname, conditioned_on="H1_CD8_terminal_exhaustion",
                                  qual_sources=len(qual), n_patients=sum(len(v) for v, _ in qual.values()),
                                  cond_diff_R_minus_NR_eq=round(obs, 4), p_perm=round(pp, 5),
                                  note="exploratory_conditional_association_not_prediction_validation"))
COND_DF = pd.DataFrame(cond_rows)
if len(COND_DF):
    for ef, g in COND_DF.groupby("endpoint_family"):
        COND_DF.loc[g.index, "bh_q"] = np.round(bh_adjust(g["p_perm"]), 5)
COND_DF.to_csv(OUT / "exploratory_beyond_cd8_conditional.tsv", sep="\t", index=False)

# Assemble unified clinical_evidence.tsv (Deliverable 5) & apply family-wise BH!
CLIN = pd.DataFrame(all_clin)
CLIN["q_perm"] = np.nan
CLIN["q_gene_null"] = np.nan
CLIN["q_perm_gated_primary"] = np.nan
CLIN["q_gene_null_gated_primary"] = np.nan

# Family-wise BH: Legacy families preserve their own separate families;
# New modules (CoVarNet + DIALOGUE combined per question x endpoint x eval_set per Plan §9.4!)
# Report BOTH gated-only (robust_candidate per Plan §11) AND all-primary-modules BH!
CLIN["bh_family"] = np.where(
    CLIN["method"].eq("Legacy_Fixed"),
    CLIN["design"] + "__" + CLIN["question"] + "__" + CLIN["endpoint_family"] + "__" + CLIN["eval_set"] + "__ex266=" + CLIN["excl_266919"].astype(str),
    "NEW_MODULES__" + CLIN["question"] + "__" + CLIN["endpoint_family"] + "__" + CLIN["eval_set"] + "__ex266=" + CLIN["excl_266919"].astype(str)
)
for fam, g in CLIN[CLIN["status"].eq("evaluable_multi_source")].groupby("bh_family"):
    CLIN.loc[g.index, "q_perm"] = np.round(bh_adjust(g["p_perm"]), 5)
    if g["p_gene_null"].notna().any():
        CLIN.loc[g.index, "q_gene_null"] = np.round(bh_adjust(g["p_gene_null"]), 5)

# Gated primary BH strictly across structurally passing new modules (plus legacy pre-registered)
gated_mask = CLIN["status"].eq("evaluable_multi_source") & CLIN["gate_status"].isin(["robust_candidate", "pre_registered_fixed_candidate", "oof_3fold_cos_ge_0.90"])
for fam, g in CLIN[gated_mask].groupby("bh_family"):
    CLIN.loc[g.index, "q_perm_gated_primary"] = np.round(bh_adjust(g["p_perm"]), 5)
    if g["p_gene_null"].notna().any():
        CLIN.loc[g.index, "q_gene_null_gated_primary"] = np.round(bh_adjust(g["p_gene_null"]), 5)

# Verdict uses gated primary BH for structurally passing modules & legacy; failed-gate modules marked explicitly!
qp_eff = CLIN["q_perm_gated_primary"].fillna(CLIN["q_perm"])
qg_eff = CLIN["q_gene_null_gated_primary"].fillna(CLIN["q_gene_null"])
CLIN["verdict"] = np.where(
    CLIN["status"].ne("evaluable_multi_source"), CLIN["status"],
    np.where(
        CLIN["gate_status"].str.startswith("failed:"), "structural_gate_failed_descriptive",
        np.where(
            (qp_eff < 0.05) & ((qg_eff < 0.05) | qg_eff.isna()),
            "confirmed_candidate_q_lt_0.05",
            np.where((qp_eff < 0.10) & ((qg_eff < 0.10) | qg_eff.isna()),
                     "exploratory_q_lt_0.10",
                     np.where(qp_eff < 0.05, "perm_only_failed_gene_null", "null"))
        )
    )
)
CLIN.to_csv(DELIV / "clinical_evidence.tsv", sep="\t", index=False)
CLIN.to_csv(OUT / "clinical_evidence.tsv", sep="\t", index=False)
(OUT / "oof_extension_receipt.json").write_text(json.dumps(oof_receipt, indent=2))
say("WROTE Deliverable 5: clinical_evidence.tsv (", len(CLIN), "rows)")

# Print key clinical findings (both positive and negative!)
ev_new = CLIN[(CLIN["method"].isin(["CoVarNet", "DIALOGUE", "CoVarNet_OOF_ext"])) & (CLIN["status"].eq("evaluable_multi_source"))]
print("\n=== NEW MODULES HELD-OUT EVALUABLE CLINICAL TESTS (TOP 25 BY p_perm) ===", flush=True)
if len(ev_new):
    print(ev_new.sort_values("p_perm").head(25)[["method", "design", "feature_id", "gate_status", "question", "eval_set", "qual_sources", "n_patients", "effect_eq", "p_perm", "q_perm", "p_gene_null", "q_gene_null", "verdict"]].to_string(index=False), flush=True)
if len(COND_DF):
    print("\n=== EXPLORATORY BEYOND-CD8 CONDITIONAL ASSOCIATION (PLAN §9.5) ===", flush=True)
    print(COND_DF.to_string(index=False), flush=True)

# -------------------------------------------------------------------------
# PART 2: GENERATE ALL 4 PUBLICATION-GRADE FIGURE GROUPS (Plan §12)
# -------------------------------------------------------------------------
say("Generating all 4 publication-grade figure groups...")
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 200})

# FIG 1: Eligibility, Denominators (3v vs 4v_main vs 4v_nonQ vs 6v_nonQ), Split & MDE Power
des = pd.read_csv(DELIV / "cohort_design_summary.tsv", sep="\t")
pow_df = pd.read_csv(RUN_DIR / "p0_calibration/power_mde_simulation.tsv", sep="\t")
fig, axes = plt.subplots(1, 3, figsize=(15, 4.8))

# 1A: Backbone vs Query 3v / 4v_main / 4v_nonQ / 6v_nonQ units by source
all_s = des[des["split"].eq("ALL")].sort_values(["scope", "u_3v_AB20"], ascending=[True, False])
x = np.arange(len(all_s))
w = 0.2
axes[0].bar(x - 1.5*w, all_s["u_3v_AB20"], w, label="3-view Immune (AB>=20)", color="#2b5c8f")
axes[0].bar(x - 0.5*w, all_s["u_4v_main20"], w, label="4-view Main Stromal", color="#5da5da")
axes[0].bar(x + 0.5*w, all_s["u_4v_nonQ20"], w, label="4-view nonQ Stromal", color="#faa43a")
axes[0].bar(x + 1.5*w, all_s["u_6v_nonQ20"], w, label="6-view nonQ", color="#60bd68")
axes[0].set_xticks(x); axes[0].set_xticklabels(all_s["source"], rotation=55, ha="right", fontsize=7.5)
axes[0].set_ylabel("Eligible Tumour Units"); axes[0].set_title("A. Multi-View Unit Denominators (Main vs nonQ)")
axes[0].legend(frameon=False, fontsize=7.5)

# 1B: Backbone Dev / Eval / Transfer split patients
bb_sp = des[des["scope"].eq("backbone") & des["split"].isin(["dev", "eval", "transfer"])].pivot(index="source", columns="split", values="pats_all").fillna(0)
bb_sp.plot(kind="bar", stacked=True, ax=axes[1], color={"dev": "#2b5c8f", "eval": "#e15759", "transfer": "#bab0ac"})
axes[1].set_ylabel("Verified True-ICI Patients"); axes[1].set_title("B. Blind Source-Stratified Split (2/3 Dev, 1/3 Eval)")
axes[1].tick_params(axis="x", rotation=35); axes[1].legend(frameon=False, fontsize=8)

# 1C: MDE power landscape
p_plot = pow_df[pow_df["mde_80pct_alpha05"].notna() & pow_df["mde_80pct_alpha05"].astype(str).ne("NA")].copy()
p_plot["mde_num"] = p_plot["mde_80pct_alpha05"].astype(str).str.replace(">", "", regex=False).astype(float)
p_plot["lbl"] = p_plot["question"].str.replace("_R_vs_NR", "", regex=False) + "\n(" + p_plot["regime"] + ", " + p_plot["endpoint_family"].str[:4] + ")"
p_plot = p_plot.sort_values("mde_num")
cols_p = ["#2ca02c" if s == "evaluable_multi_source" else "#ff7f0e" for s in p_plot["status"]]
axes[2].barh(np.arange(len(p_plot)), p_plot["mde_num"], color=cols_p)
axes[2].set_yticks(np.arange(len(p_plot))); axes[2].set_yticklabels(p_plot["lbl"], fontsize=6.5)
axes[2].axvline(0.5, ls="--", c="gray", lw=0.8); axes[2].axvline(1.0, ls=":", c="gray", lw=0.8)
axes[2].set_xlabel("80% Power MDE (Cohen d, alpha=0.05)"); axes[2].set_title("C. Pre-Run MDE Landscape")
plt.tight_layout()
fig.savefig(FIGDIR / "fig1_cohort_eligibility_and_missingness.png", dpi=240, bbox_inches="tight")
fig.savefig(FIGDIR / "fig1_cohort_eligibility_and_missingness.pdf", bbox_inches="tight")
plt.close(fig)

# FIG 2: Module Discovery & Stability (CoVarNet CCC + Stability + DIALOGUE Stability & Held-Out Coupling)
fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8))

# 2A: CoVarNet CCC curves across primary designs
for dname, col_c in [("identity_immune_AB20", "#1f77b4"), ("identity_4v_main_AB20", "#2ca02c"),
                     ("identity_4v_nonQ20", "#ff7f0e"), ("identity_6v_nonQ20", "#d62728"),
                     ("state_4v_nonQ_mainC20", "#9467bd"), ("cluster_4v_nonQ20", "#8c564b")]:
    rsf = P2A / dname / "export_draw001/rank_survey.tsv"
    if rsf.exists():
        rs = pd.read_csv(rsf, sep="\t")
        axes[0].plot(rs["rank"], rs["cophenetic"], marker="o", ms=3, lw=1.3, label=dname, color=col_c)
        sel = rs[rs["selected"]]
        if len(sel):
            axes[0].scatter(sel["rank"], sel["cophenetic"], s=55, color=col_c, edgecolor="black", zorder=5)
axes[0].set_xlabel("NMF Rank K"); axes[0].set_ylabel("Cophenetic Correlation (CCC)")
axes[0].set_title("A. CoVarNet Rank Survey (Balanced Draw 001)"); axes[0].legend(frameon=False, fontsize=6.5)

# 2B: CoVarNet Draw-50 vs LOSO Min Cosine scatter
cv_ev = MOD_EV[MOD_EV["method"].eq("CoVarNet")].copy()
c_gate = ["#2ca02c" if g == "robust_candidate" else "#d62728" for g in cv_ev["gate_status"]]
axes[1].scatter(cv_ev["draw_med_cos"], cv_ev["loso_min_cos"], c=c_gate, alpha=0.75, s=35, edgecolor="k", lw=0.4)
axes[1].axvline(0.90, ls="--", c="gray", lw=0.8); axes[1].axhline(0.80, ls="--", c="gray", lw=0.8)
axes[1].set_xlabel("50-Draw Balanced Median Cosine"); axes[1].set_ylabel("Full-LOSO Min Cosine (4 Folds)")
axes[1].set_title(f"B. CoVarNet Stability (Green=Pass All 5 Gates: {int(cv_ev['gate_status'].eq('robust_candidate').sum())}/{len(cv_ev)})")

# 2C: DIALOGUE Held-Out Coupling (Raw vs Composition-Standardized) + LOSO Stability
dl_ev = MOD_EV[MOD_EV["method"].eq("DIALOGUE") & MOD_EV["eval_struct_r"].notna()].copy()
if len(dl_ev):
    c_dl = ["#2ca02c" if g == "robust_candidate" else ("#ff7f0e" if "technical" in g else "#4c78a8") for g in dl_ev["gate_status"]]
    axes[2].scatter(dl_ev["loso_min_cos"].fillna(0), dl_ev["eval_struct_r"], c=c_dl, s=45, alpha=0.85, edgecolor="k", lw=0.4)
    axes[2].axvline(0.80, ls="--", c="gray", lw=0.8); axes[2].axhline(0.0, ls=":", c="gray", lw=0.8)
    for r in dl_ev.sort_values("eval_struct_r", ascending=False).head(6).itertuples():
        axes[2].annotate(f"{r.design[:6]}:{r.label}", (r.loso_min_cos if pd.notna(r.loso_min_cos) else 0, r.eval_struct_r), fontsize=6.5)
axes[2].set_xlabel("Full-LOSO Min Signed-Weight Cosine"); axes[2].set_ylabel("Held-Out Eval Mean Cross-Type r")
axes[2].set_title(f"C. DIALOGUE Stability vs Held-Out Coupling (Pass: {int(dl_ev['gate_status'].eq('robust_candidate').sum())}/{len(dl_ev)})")
plt.tight_layout()
fig.savefig(FIGDIR / "fig2_module_discovery_and_stability.png", dpi=240, bbox_inches="tight")
fig.savefig(FIGDIR / "fig2_module_discovery_and_stability.pdf", bbox_inches="tight")
plt.close(fig)

# FIG 3: Legacy H1-H5/C0 Structural Replication (Perm p vs Matched Gene-Null p) & Candidate Bridge Heatmap
s_leg = pd.read_csv(P1 / "p1_legacy_structural_covariation.tsv", sep="\t")
s_leg = s_leg[s_leg["r_pooled"].notna()].copy()
br = pd.read_csv(DELIV / "candidate_bridge.tsv", sep="\t")

fig, axes = plt.subplots(1, 2, figsize=(15, 6.2))
# 3A: Legacy H1-H5 structural correlation forest/dot plot
s_top = s_leg[s_leg["family"].isin(["H1_primary", "H2_exploratory", "H3_exploratory", "H4_exploratory", "H5_exploratory"])].copy()
s_top["pair_lbl"] = s_top["family"].str[:2] + ": " + s_top["x"].str.replace("H[1-5]_", "", regex=True) + " <-> " + s_top["y"].str.replace("H[1-5]_", "", regex=True)
s_top = s_top.sort_values("r_pooled")
y_pos = np.arange(len(s_top))
c_v = ["#2ca02c" if v == "confirmed_both_q_lt_0.05" else ("#ff7f0e" if v == "perm_only_failed_gene_null" else "#888888") for v in s_top["verdict"]]
axes[0].barh(y_pos, s_top["r_pooled"], color=c_v, height=0.72)
axes[0].axvline(0, c="black", lw=0.7)
axes[0].set_yticks(y_pos); axes[0].set_yticklabels(s_top["pair_lbl"], fontsize=6.5)
axes[0].set_xlabel("Within-Source Pooled Pearson r")
axes[0].set_title("A. Legacy H1-H5 Axes on ICI L4 v1\n(Green=Both Perm & Gene-Null q<0.05; Orange=Failed Gene-Null)")

# 3B: Candidate Bridge Heatmap (Legacy Programs x Top New Modules by max |rho_eval|)
br_ok = br[br["rho_eval"].notna()].copy()
br_ok["tgt"] = br_ok["target_method"].str[:3] + ":" + br_ok["target_module"].str.replace("ICI_L4v1__", "", regex=False) + "|" + br_ok["target_view"].str[:5]
top_tgts = br_ok.groupby("tgt")["rho_eval"].apply(lambda s: s.abs().max()).sort_values(ascending=False).head(14).index.tolist()
piv = br_ok[br_ok["tgt"].isin(top_tgts)].pivot_table(index="legacy_program", columns="tgt", values="rho_eval", aggfunc="mean")
if not piv.empty:
    im = axes[1].imshow(piv.to_numpy(), cmap="RdBu_r", vmin=-0.8, vmax=0.8, aspect="auto")
    axes[1].set_yticks(np.arange(len(piv.index))); axes[1].set_yticklabels(piv.index, fontsize=7)
    axes[1].set_xticks(np.arange(len(piv.columns))); axes[1].set_xticklabels(piv.columns, rotation=55, ha="right", fontsize=6.5)
    plt.colorbar(im, ax=axes[1], fraction=0.04, pad=0.03, label="Held-Out Eval Within-Source rho")
axes[1].set_title("B. Held-Out Bridge: Legacy Candidates x Top New CMs / MCPs")
plt.tight_layout()
fig.savefig(FIGDIR / "fig3_candidate_bridge_and_convergence.png", dpi=240, bbox_inches="tight")
fig.savefig(FIGDIR / "fig3_candidate_bridge_and_convergence.pdf", bbox_inches="tight")
plt.close(fig)

# FIG 4: Clinical Effects by Separate Endpoints & Contrasts (Paired CD8/Legacy vs Chemo + Baseline Path vs Imaging)
fig, axes = plt.subplots(1, 3, figsize=(15.5, 5.2))

# 4A: User CD8 primary paired (111 strict pairs across 3 contrasts)
cd8_p = p1_pair[p1_pair["family"].eq("CD8_paired_primary")].copy()
progs_o = ["H1_CD8_terminal_exhaustion", "H1_CD8_pre_exhaustion_GZMK", "diff_preex_minus_terminal",
           "H1_ctrl_CD8_cytotoxic", "H1_ctrl_CD8_naive_mem", "H3_CD8_prolif"]
x4 = np.arange(len(progs_o))
for ci, (con, col_c) in enumerate([("earliest_on", "#1f77b4"), ("mean_post", "#ff7f0e"), ("latest_post", "#2ca02c")]):
    sub = cd8_p[cd8_p["contrast"].eq(con)].set_index("program").reindex(progs_o)
    axes[0].bar(x4 + (ci - 1) * 0.25, sub["mean_delta_eq"], 0.24, label=con, color=col_c)
axes[0].axhline(0, c="black", lw=0.7)
axes[0].set_xticks(x4); axes[0].set_xticklabels([p.replace("H1_", "").replace("H3_", "") for p in progs_o], rotation=40, ha="right", fontsize=7.5)
axes[0].set_ylabel("Source-Equal-Weight Delta (post - pre)")
axes[0].set_title("A. User Primary CD8 Paired Family (111 Strict Pairs)")
axes[0].legend(frameon=False, fontsize=7.5)

# 4B: Baseline Pre-Only R - NR: Pathological vs Imaging/Clinical (STRICTLY SEPARATE!)
base_r = p1_resp[p1_resp["question"].eq("baseline_pre_R_vs_NR") & p1_resp["regime"].eq("CD8_strict") & (~p1_resp["excl_266919"])].copy()
if len(base_r):
    bpiv = base_r.pivot(index="program", columns="endpoint_family", values="diff_R_minus_NR_eq")
    xb = np.arange(len(bpiv))
    if "pathological" in bpiv.columns:
        axes[1].bar(xb - 0.18, bpiv["pathological"].fillna(0), 0.34, label="Pathological (pre-only, 2 src)", color="#d62728")
    if "imaging_clinical" in bpiv.columns:
        axes[1].bar(xb + 0.18, bpiv["imaging_clinical"].fillna(0), 0.34, label="Imaging/Clinical (pre-only, 2 src)", color="#1f77b4")
    axes[1].axhline(0, c="black", lw=0.7)
    axes[1].set_xticks(xb); axes[1].set_xticklabels([p.replace("H1_", "").replace("H3_", "").replace("H5_", "") for p in bpiv.index], rotation=40, ha="right", fontsize=7.5)
    axes[1].legend(frameon=False, fontsize=7.5)
axes[1].set_ylabel("Source-Equal-Weight Diff (R - NR, Pre-Only)")
axes[1].set_title("B. Baseline Pre-Only R vs NR by Endpoint Family")

# 4C: Held-Out New Modules Paired Change (mean_post on eval_backbone & eval_plus_query)
new_p = CLIN[(CLIN["method"].isin(["CoVarNet", "DIALOGUE"])) & CLIN["question"].eq("paired_mean_post") & CLIN["status"].eq("evaluable_multi_source")].copy()
if len(new_p):
    new_top = new_p.sort_values("p_perm").head(12).copy()
    new_top["lbl"] = new_top["method"].str[:3] + ":" + new_top["feature_id"].str.replace("ICI_L4v1__", "", regex=False).str[:30]
    yn = np.arange(len(new_top))
    cn = ["#2ca02c" if v == "confirmed_candidate_q_lt_0.05" else ("#ff7f0e" if v == "perm_only_failed_gene_null" else "#7f7f7f") for v in new_top["verdict"]]
    axes[2].barh(yn, new_top["effect_eq"], color=cn)
    axes[2].axvline(0, c="black", lw=0.7)
    axes[2].set_yticks(yn); axes[2].set_yticklabels(new_top["lbl"], fontsize=6.5)
axes[2].set_xlabel("Held-Out Source-Equal-Weight Delta (post - pre)")
axes[2].set_title("C. New Modules Held-Out Paired Change (Top 12 by p)")

plt.tight_layout()
fig.savefig(FIGDIR / "fig4_clinical_effects_by_endpoint.png", dpi=240, bbox_inches="tight")
fig.savefig(FIGDIR / "fig4_clinical_effects_by_endpoint.pdf", bbox_inches="tight")
plt.close(fig)

H5.close()
say("P4 CLINICAL & ALL 4 FIGURE GROUPS COMPLETE.")
