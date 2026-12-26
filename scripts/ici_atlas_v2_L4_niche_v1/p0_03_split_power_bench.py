#!/usr/bin/env python3
"""P0-03: Blind deterministic patient 3-fold (2/3 dev, 1/3 eval) split stratified ONLY by source,
cohort_design_summary.tsv generation, exact MDE/power simulation (ZERO real expression/outcome values),
and real-scale resource benchmarking (CoVarNet nsNMF + DIALOGUE 3-view + Python permutations).
"""
import json, os, subprocess, time
from pathlib import Path

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[v] = "1"

import numpy as np
import pandas as pd

t0 = time.time()
say = lambda *m: print(f"[P0-03 {time.time()-t0:6.1f}s]", *m, flush=True)

BASE = Path(os.environ.get("PANCANCER_BASE", "."))
RUN_DIR = BASE / "Pan-cancer/python/PanCancer/Project_v5/runs/20261225_ici_atlas_v2_L4_niche_v1"
AUDIT = RUN_DIR / "p0_audit"
CAL = RUN_DIR / "p0_calibration"
CAL.mkdir(parents=True, exist_ok=True)
os.umask(0o077)

U = pd.read_csv(AUDIT / "unit_eligibility_audit_private.tsv.gz", sep="\t")
# Strictly true-ICI verified tumour patients for split assignment; non-ICI tagged separately
T = U[U["is_tumour"] & U["is_true_ici"] & U["patient_verified"]].copy()

# 1. Deterministic blind 3-fold patient split stratified ONLY by source (seed=20261225).
# NEVER touches response, phase, cell counts, or expression.
# Rule:
#   - Backbone true-ICI sources with >= 15 verified tumour patients -> 3-fold split:
#     fold 0 (~1/3) = primary held-out eval; folds 1,2 (~2/3) = primary dev.
#   - Backbone true-ICI sources with < 15 patients (GSE294109, n=12) -> transfer_only (never in dev fit).
#   - Query tumour sources -> backbone_model_role = external_query_transfer (100% held-out relative to
#     backbone-trained models); also record source-stratified 3-fold id for query sources with >= 12 patients.
rng = np.random.default_rng(20261225)
pat_rows = []
for (src, scope), g in T.groupby(["source", "scope"], sort=True):
    pats = sorted(g["pat_uid"].unique())
    n = len(pats)
    perm = rng.permutation(n)
    if scope == "backbone" and n >= 15:
        n_eval = int(round(n / 3.0))
        n_f1 = (n - n_eval) // 2
        fids = np.empty(n, dtype=int)
        fids[perm[:n_eval]] = 0
        fids[perm[n_eval:n_eval + n_f1]] = 1
        fids[perm[n_eval + n_f1:]] = 2
        roles = ["eval" if f == 0 else "dev" for f in fids]
        bb_roles = roles
    elif scope == "backbone":
        fids = np.full(n, -1, dtype=int)
        roles = ["transfer_only"] * n
        bb_roles = ["transfer_only"] * n
    else:
        bb_roles = ["external_query_transfer"] * n
        if n >= 12:
            n_eval = int(round(n / 3.0))
            n_f1 = (n - n_eval) // 2
            fids = np.empty(n, dtype=int)
            fids[perm[:n_eval]] = 0
            fids[perm[n_eval:n_eval + n_f1]] = 1
            fids[perm[n_eval + n_f1:]] = 2
            roles = ["eval" if f == 0 else "dev" for f in fids]
        else:
            fids = np.full(n, -1, dtype=int)
            roles = ["transfer_only"] * n
    for puid, fid, r, bbr in zip(pats, fids, roles, bb_roles):
        pat_rows.append(dict(
            source=src, scope=scope, pat_uid=puid,
            fold_id=int(fid), split_primary=r, backbone_model_role=bbr
        ))

PS = pd.DataFrame(pat_rows)
assert PS["pat_uid"].is_unique
PS.to_csv(AUDIT / "patient_split_private.tsv.gz", sep="\t", index=False)

T = T.merge(PS[["pat_uid", "fold_id", "split_primary", "backbone_model_role"]], on="pat_uid", how="left")

# Build cohort_design_summary.tsv (Deliverable 1 — sanitized, zero patient rows!)
des_rows = []
for src, d in T.groupby("source", sort=True):
    scope_v = d["scope"].iloc[0]
    efam = d["endpoint_family"].iloc[0]
    cap_v = "|".join(sorted(d["capture_scope"].unique()))
    arms = "|".join(sorted(d["treatment_arm"].unique()))
    for split_lbl, sub in [
        ("ALL", d),
        ("dev", d[d["backbone_model_role"].eq("dev")]),
        ("eval", d[d["backbone_model_role"].eq("eval")]),
        ("transfer", d[d["backbone_model_role"].isin(["transfer_only", "external_query_transfer"])]),
    ]:
        if sub.empty:
            continue
        m3 = (sub["n_CD8_id_AB"] >= 20) & (sub["n_CD4_total_AB"] >= 20) & (sub["n_Myeloid_AB"] >= 20)
        m4m = m3 & (sub["n_Stromal_AB"] >= 20)
        m4q = m3 & (sub["n_Stromal_nonQ"] >= 20)
        m5q = m4q & (sub["n_BPlasma_nonQ"] >= 20)
        m6m = m4m & (sub["n_BPlasma_AB"] >= 20) & (sub["n_Endo_AB"] >= 20)
        m6q = m5q & (sub["n_Endo_nonQ"] >= 20)
        m3_50 = (sub["n_CD8_id_AB"] >= 50) & (sub["n_CD4_total_AB"] >= 50) & (sub["n_Myeloid_AB"] >= 50)
        m_cd8 = (sub["n_CD8_id_AB"] >= 100) & (sub["n_CD4_total_AB"] >= 100) & (sub["n_TNK_AB"] >= 200)

        def pair_cnt(mask):
            p_pre = set(sub.loc[mask & sub["phase_harmonised"].eq("pre"), "pat_uid"])
            p_post = set(sub.loc[mask & sub["phase_harmonised"].eq("post"), "pat_uid"])
            pp = p_pre & p_post
            pr = sub.loc[sub["pat_uid"].isin(pp) & sub["response"].eq("R"), "pat_uid"].nunique()
            pnr = sub.loc[sub["pat_uid"].isin(pp) & sub["response"].eq("NR"), "pat_uid"].nunique()
            return len(pp), pr, pnr

        p3, p3r, p3nr = pair_cnt(m3)
        p4m, p4mr, p4mnr = pair_cnt(m4m)
        p4q, p4qr, p4qnr = pair_cnt(m4q)
        p6q, p6qr, p6qnr = pair_cnt(m6q)
        pcd8, pcd8r, pcd8nr = pair_cnt(m_cd8)

        pre_m3 = sub[m3 & sub["phase_harmonised"].eq("pre")]
        pre_m4q = sub[m4q & sub["phase_harmonised"].eq("pre")]
        pre_cd8 = sub[m_cd8 & sub["phase_harmonised"].eq("pre")]

        des_rows.append(dict(
            source=src, scope=scope_v, split=split_lbl, capture_scope=cap_v,
            endpoint_family=efam, arms=arms,
            units_all=len(sub), pats_all=sub["pat_uid"].nunique(),
            u_3v_AB20=int(m3.sum()), p_3v_AB20=sub.loc[m3, "pat_uid"].nunique(),
            u_3v_AB50=int(m3_50.sum()), p_3v_AB50=sub.loc[m3_50, "pat_uid"].nunique(),
            u_4v_main20=int(m4m.sum()), p_4v_main20=sub.loc[m4m, "pat_uid"].nunique(),
            u_4v_nonQ20=int(m4q.sum()), p_4v_nonQ20=sub.loc[m4q, "pat_uid"].nunique(),
            u_5v_nonQ20=int(m5q.sum()), p_5v_nonQ20=sub.loc[m5q, "pat_uid"].nunique(),
            u_6v_main20=int(m6m.sum()), p_6v_main20=sub.loc[m6m, "pat_uid"].nunique(),
            u_6v_nonQ20=int(m6q.sum()), p_6v_nonQ20=sub.loc[m6q, "pat_uid"].nunique(),
            preR_3v=pre_m3.loc[pre_m3["response"].eq("R"), "pat_uid"].nunique(),
            preNR_3v=pre_m3.loc[pre_m3["response"].eq("NR"), "pat_uid"].nunique(),
            pair_3v=p3, pairR_3v=p3r, pairNR_3v=p3nr,
            preR_4v_nonQ=pre_m4q.loc[pre_m4q["response"].eq("R"), "pat_uid"].nunique(),
            preNR_4v_nonQ=pre_m4q.loc[pre_m4q["response"].eq("NR"), "pat_uid"].nunique(),
            pair_4v_main=p4m, pair_4v_nonQ=p4q, pairR_4v_nonQ=p4qr, pairNR_4v_nonQ=p4qnr,
            pair_6v_nonQ=p6q,
            preR_cd8strict=pre_cd8.loc[pre_cd8["response"].eq("R"), "pat_uid"].nunique(),
            preNR_cd8strict=pre_cd8.loc[pre_cd8["response"].eq("NR"), "pat_uid"].nunique(),
            pair_cd8strict=pcd8, pairR_cd8strict=pcd8r, pairNR_cd8strict=pcd8nr,
        ))

DES = pd.DataFrame(des_rows)
DES.to_csv(AUDIT / "cohort_design_summary.tsv", sep="\t", index=False)
print("\n=== BACKBONE SPLIT SUMMARY (DEV vs EVAL vs TRANSFER) ===", flush=True)
bb_des = DES[DES["scope"].eq("backbone") & DES["split"].isin(["dev", "eval", "transfer"])]
print(bb_des[["source", "split", "endpoint_family", "pats_all", "p_3v_AB20", "p_4v_main20", "p_4v_nonQ20", "p_6v_nonQ20",
              "preR_3v", "preNR_3v", "pair_3v", "pair_4v_nonQ", "pairR_3v", "pairNR_3v"]].to_string(index=False), flush=True)

# Check balanced sampling patient cap per view in DEV (4 major backbone sources)
dev_bb = DES[DES["scope"].eq("backbone") & DES["split"].eq("dev")]
print("\n=== BALANCED SAMPLING PATIENT CAPS IN DEV (4 MAJOR BACKBONE SOURCES) ===", flush=True)
cap_summary = {}
for col in ["p_3v_AB20", "p_3v_AB50", "p_4v_main20", "p_4v_nonQ20", "p_5v_nonQ20", "p_6v_main20", "p_6v_nonQ20"]:
    vals = {str(k): int(v) for k, v in zip(dev_bb["source"], dev_bb[col])}
    ge10 = {k: v for k, v in vals.items() if v >= 10}
    cap = min(ge10.values()) if len(ge10) >= 3 else 0
    cap_summary[col] = dict(per_src=vals, n_src_ge10=len(ge10), balanced_cap=cap, total_per_draw=cap * len(ge10))
    print(f"  {col:14s}: per_src={vals} | n_src_ge10={len(ge10)} | balanced_cap={cap} (total_per_draw={cap * len(ge10)})")

# 2. Power / MDE simulation (purely from sample sizes, zero real expression/outcomes!)
rng_p = np.random.default_rng(20261226)
def mde_two_group(src_counts, alpha=0.05, target_power=0.80, n_sim=400, n_perm=400):
    if not src_counts:
        return "NA", 0, 0
    tot = sum(a + b for a, b in src_counts)
    for d_eff in np.linspace(0.2, 2.5, 24):
        hits = 0
        for _ in range(n_sim):
            xs, gs, obs_s = [], [], []
            for nR, nNR in src_counts:
                x = np.concatenate([rng_p.normal(d_eff, 1.0, nR), rng_p.normal(0.0, 1.0, nNR)])
                g = np.array([1] * nR + [0] * nNR)
                xs.append(x); gs.append(g)
                obs_s.append(x[g == 1].mean() - x[g == 0].mean())
            obs = abs(np.mean(obs_s))
            ge = 0
            for _p in range(n_perm):
                ps = []
                for x, g in zip(xs, gs):
                    gp = rng_p.permutation(g)
                    ps.append(x[gp == 1].mean() - x[gp == 0].mean())
                if abs(np.mean(ps)) >= obs:
                    ge += 1
            if (ge + 1) / (n_perm + 1) < alpha:
                hits += 1
        if hits / n_sim >= target_power:
            return f"{d_eff:.2f}", len(src_counts), tot
    return ">2.50", len(src_counts), tot

def mde_paired(src_ns, alpha=0.05, target_power=0.80, n_sim=400, n_perm=400):
    if not src_ns:
        return "NA", 0, 0
    tot = sum(src_ns)
    for d_eff in np.linspace(0.15, 2.0, 38):
        hits = 0
        for _ in range(n_sim):
            ds = [rng_p.normal(d_eff, 1.0, n) for n in src_ns]
            obs = abs(np.mean([v.mean() for v in ds]))
            ge = 0
            for _p in range(n_perm):
                pv = np.mean([(v * rng_p.choice([-1.0, 1.0], len(v))).mean() for v in ds])
                if abs(pv) >= obs:
                    ge += 1
            if (ge + 1) / (n_perm + 1) < alpha:
                hits += 1
        if hits / n_sim >= target_power:
            return f"{d_eff:.2f}", len(src_ns), tot
    return ">2.00", len(src_ns), tot

pow_rows = []
def collect_counts(df_sub, colR, colNR, min_per_arm=5):
    return [(int(r[colR]), int(r[colNR])) for _, r in df_sub.iterrows() if int(r[colR]) >= min_per_arm and int(r[colNR]) >= min_per_arm]

ALL_D = DES[DES["split"].eq("ALL")]
EVAL_BB = DES[DES["scope"].eq("backbone") & DES["split"].eq("eval")]
Q_TR = DES[DES["scope"].eq("query_tumour") & DES["split"].eq("ALL")]
EVAL_PLUS_Q = pd.concat([EVAL_BB, Q_TR], ignore_index=True)

scenarios = [
    ("baseline_R_vs_NR", "pathological", "full_legacy_CD8strict", ALL_D[ALL_D["endpoint_family"].eq("pathological")], "preR_cd8strict", "preNR_cd8strict"),
    ("baseline_R_vs_NR", "imaging_clinical", "full_legacy_CD8strict", ALL_D[ALL_D["endpoint_family"].eq("imaging_clinical")], "preR_cd8strict", "preNR_cd8strict"),
    ("baseline_R_vs_NR", "pathological", "full_legacy_3v_AB20", ALL_D[ALL_D["endpoint_family"].eq("pathological")], "preR_3v", "preNR_3v"),
    ("baseline_R_vs_NR", "imaging_clinical", "full_legacy_3v_AB20", ALL_D[ALL_D["endpoint_family"].eq("imaging_clinical")], "preR_3v", "preNR_3v"),
    ("baseline_R_vs_NR", "pathological", "eval_backbone_3v_AB20", EVAL_BB[EVAL_BB["endpoint_family"].eq("pathological")], "preR_3v", "preNR_3v"),
    ("baseline_R_vs_NR", "imaging_clinical", "eval_backbone_3v_AB20", EVAL_BB[EVAL_BB["endpoint_family"].eq("imaging_clinical")], "preR_3v", "preNR_3v"),
    ("baseline_R_vs_NR", "pathological", "eval_plus_query_3v_AB20", EVAL_PLUS_Q[EVAL_PLUS_Q["endpoint_family"].eq("pathological")], "preR_3v", "preNR_3v"),
    ("baseline_R_vs_NR", "imaging_clinical", "eval_plus_query_3v_AB20", EVAL_PLUS_Q[EVAL_PLUS_Q["endpoint_family"].eq("imaging_clinical")], "preR_3v", "preNR_3v"),
    ("interaction_delta_R_vs_NR", "pathological", "full_legacy_CD8strict", ALL_D[ALL_D["endpoint_family"].eq("pathological")], "pairR_cd8strict", "pairNR_cd8strict"),
    ("interaction_delta_R_vs_NR", "imaging_clinical", "full_legacy_CD8strict", ALL_D[ALL_D["endpoint_family"].eq("imaging_clinical")], "pairR_cd8strict", "pairNR_cd8strict"),
    ("interaction_delta_R_vs_NR", "pathological", "full_legacy_3v_AB20", ALL_D[ALL_D["endpoint_family"].eq("pathological")], "pairR_3v", "pairNR_3v"),
    ("interaction_delta_R_vs_NR", "pathological", "eval_backbone_3v_AB20", EVAL_BB[EVAL_BB["endpoint_family"].eq("pathological")], "pairR_3v", "pairNR_3v"),
    ("interaction_delta_R_vs_NR", "pathological", "full_legacy_4v_nonQ", ALL_D[ALL_D["endpoint_family"].eq("pathological")], "pairR_4v_nonQ", "pairNR_4v_nonQ"),
]
for q, ef, regime, df_s, cR, cNR in scenarios:
    cnts = collect_counts(df_s, cR, cNR, min_per_arm=5)
    mde, nsrc, tot = mde_two_group(cnts)
    pow_rows.append(dict(
        question=q, endpoint_family=ef, regime=regime, qual_sources_ge5_each=nsrc,
        total_patients=tot, source_R_NR=";".join(f"{a}/{b}" for a, b in cnts),
        mde_80pct_alpha05=mde,
        status="evaluable_multi_source" if nsrc >= 2 else ("single_source_descriptive" if nsrc == 1 else "underpowered_descriptive_only")
    ))

paired_scenarios = [
    ("paired_pre_post", "all_true_ici", "full_legacy_CD8strict", ALL_D, "pair_cd8strict"),
    ("paired_pre_post", "all_true_ici", "full_legacy_3v_AB20", ALL_D, "pair_3v"),
    ("paired_pre_post", "all_true_ici", "eval_backbone_3v_AB20", EVAL_BB, "pair_3v"),
    ("paired_pre_post", "all_true_ici", "eval_plus_query_3v_AB20", EVAL_PLUS_Q, "pair_3v"),
    ("paired_pre_post", "all_true_ici", "full_legacy_4v_nonQ", ALL_D, "pair_4v_nonQ"),
    ("paired_pre_post", "all_true_ici", "eval_backbone_4v_nonQ", EVAL_BB, "pair_4v_nonQ"),
    ("paired_pre_post", "all_true_ici", "eval_backbone_6v_nonQ", EVAL_BB, "pair_6v_nonQ"),
]
for q, ef, regime, df_s, col in paired_scenarios:
    ns = [int(r[col]) for _, r in df_s.iterrows() if int(r[col]) >= 5]
    mde, nsrc, tot = mde_paired(ns)
    pow_rows.append(dict(
        question=q, endpoint_family=ef, regime=regime, qual_sources_ge5_each=nsrc,
        total_patients=tot, source_R_NR=";".join(str(x) for x in ns),
        mde_80pct_alpha05=mde,
        status="evaluable_multi_source" if nsrc >= 2 else ("single_source_descriptive" if nsrc == 1 else "underpowered_descriptive_only")
    ))

POW = pd.DataFrame(pow_rows)
POW.to_csv(CAL / "power_mde_simulation.tsv", sep="\t", index=False)
print("\n=== POWER / MDE SIMULATION (80% POWER AT ALPHA=0.05, COHEN d) ===", flush=True)
print(POW.to_string(index=False), flush=True)

# 3. Resource micro-benchmarks (NO clinical labels!)
bench = {}
t_cv = time.time()
r_cv = """
suppressPackageStartupMessages(library(NMF))
set.seed(20261225L)
X <- matrix(runif(37L * 60L, 0.01, 1.0), nrow = 37L, ncol = 60L)
fast_connectivity <- function(object, i, y, x, stopconv = 40, check.interval = 10, ...) {
  if (i == 0L) { last_partition <<- NULL; stable_checks <<- 0L; return(FALSE) }
  if (i %% check.interval != 0L) return(FALSE)
  membership <- max.col(t(coef(x, all = FALSE)), ties.method = "first")
  partition <- match(membership, unique(membership))
  if (identical(partition, last_partition)) stable_checks <<- stable_checks + 1L else { last_partition <<- partition; stable_checks <<- 0L }
  stable_checks > stopconv
}
method <- getNMFMethod("nsNMF"); method@Stop <- fast_connectivity
m <- nmf(X, 8L, method = method, nrun = 30L, seed = 20261225L, .options = "-p", maxIter = 2000L)
cat("CCC=", round(as.numeric(cophcor(m)), 4), "\\n")
"""
subprocess.run([str(BASE / "miniconda3/envs/scrna_r/bin/Rscript"), "--vanilla", "-e", r_cv], capture_output=True, text=True, check=True)
bench["covarnet_37x60_K8_30starts_sec"] = round(time.time() - t_cv, 2)
say("CoVarNet 37x60 K8 30-starts:", bench["covarnet_37x60_K8_30starts_sec"], "s")

t_cv2 = time.time()
r_cv2 = r_cv.replace("37L * 60L", "123L * 60L").replace("nrow = 37L", "nrow = 123L").replace("nmf(X, 8L", "nmf(X, 10L")
subprocess.run([str(BASE / "miniconda3/envs/scrna_r/bin/Rscript"), "--vanilla", "-e", r_cv2], capture_output=True, text=True, check=True)
bench["covarnet_123x60_K10_30starts_sec"] = round(time.time() - t_cv2, 2)
say("CoVarNet 123x60 K10 30-starts:", bench["covarnet_123x60_K10_30starts_sec"], "s")

t_dl = time.time()
dl_dir = CAL / "bench_dialogue_3v"
dl_dir.mkdir(parents=True, exist_ok=True)
r_dl = f"""
pdf(NULL)
suppressPackageStartupMessages(library(DIALOGUE))
set.seed(20261225L)
ns <- 60L; nc <- 150L; ng <- 2000L
samps <- sprintf("S%02d", 1:ns); genes <- sprintf("G%04d", 1:ng)
lat <- rnorm(ns, 0, 1.5); s_idx <- rep(1:ns, each = nc)
views <- c("CD8", "CD4", "Myeloid")
rA <- lapply(views, function(v) {{
  cells <- sprintf("%s_C%05d", v, 1:(ns * nc))
  E <- matrix(abs(rnorm(ng * ns * nc, 0.5, 0.4)), nrow = ng, ncol = ns * nc, dimnames = list(genes, cells))
  for (g in 1:40)  E[g, ] <- pmax(0, E[g, ] + 0.8 * lat[s_idx])
  for (g in 41:80) E[g, ] <- pmax(0, E[g, ] - 0.8 * lat[s_idx])
  for (b in 1:10) {{ bg <- rnorm(ns, 0, 0.7); for (g in (80+(b-1)*20+1):(80+b*20)) E[g, ] <- pmax(0, E[g, ] + 0.5 * bg[s_idx]) }}
  X <- matrix(rnorm(ns * nc * 20L, 0, 1), nrow = ns * nc, ncol = 20L, dimnames = list(cells, paste0("PC", 1:20)))
  for (j in 1:15) {{ bg <- rnorm(ns, 0, 1.2); X[, j] <- X[, j] + bg[s_idx] }}
  X[, 1] <- X[, 1] + 1.5 * lat[s_idx]
  cQ <- log10(colSums(E) + 1); gQ <- log10(colSums(E > 0) + 1)
  make.cell.type(name = v, tpm = E, samples = rep(samps, each = nc), X = X, metadata = data.frame(geneQ = gQ, row.names = cells), cellQ = cQ)
}})
names(rA) <- views
param <- DLG.get.param(k = 5L, results.dir = "{dl_dir}/", seed1 = 20261225L, abn.c = 20, n.genes = 200,
                       conf = c("cellQ", "geneQ"), covar = c("cellQ", "geneQ"), pheno = NULL, plot.flag = FALSE, full.version = TRUE)
R <- DIALOGUE.run(rA, main = "bench3v", param = param, plot.flag = FALSE)
cat("DLG_BENCH_OK\\n")
"""
subprocess.run([str(BASE / "miniconda3/envs/mofacell_dialogue_r/bin/Rscript"), "--vanilla", "-e", r_dl], capture_output=True, text=True, check=True)
bench["dialogue_3v_60samp_150cell_2000g_k5_sec"] = round(time.time() - t_dl, 2)
say("DIALOGUE 3-view 60samp x 150cell x 2000g k=5:", bench["dialogue_3v_60samp_150cell_2000g_k5_sec"], "s")

t_py = time.time()
Y = rng_p.normal(size=(150, 1000))
x = rng_p.normal(size=(150,))
for _ in range(10000):
    _ = np.dot(x, rng_p.permutation(x))
_ = x @ Y
bench["py_10k_perm_plus_1k_genenull_sec"] = round(time.time() - t_py, 3)

out_json = dict(balanced_caps=cap_summary, resource_benchmark=bench)
(CAL / "p0_03_benchmark_and_caps.json").write_text(json.dumps(out_json, indent=2))
print("\n=== RESOURCE BENCHMARK (1 THREAD, REAL SCALE, ZERO CLINICAL LABELS) ===", flush=True)
print(json.dumps(bench, indent=2), flush=True)
say("P0-03 COMPLETE.")
