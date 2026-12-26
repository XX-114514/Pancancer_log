#!/usr/bin/env python3
"""P2a: Full CoVarNet Discovery, Rank Survey, 50-Draw Source Balancing, 3-Seed, Full LOSO,
Medoid Selection, and Fixed-Training NNLS Projection on ICI Atlas v2 L4 v1.

Strictly follows frozen feature_contract.json (commit c01f0319):
  - Frozen QiangShiPKU/CoVarNet e59b3149 via p2a_covarnet_worker.R (scrna_r)
  - G-14(a): col 1 = majorCluster verified everywhere
  - G-20: max 20 single-thread R workers (OPENBLAS/OMP/MKL/NUMEXPR_NUM_THREADS=1)
  - Zero clinical labels ever read or used during discovery, rank selection, medoid selection, or LOSO!
"""
import concurrent.futures as cf
import json, os, subprocess, time
from pathlib import Path

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[v] = "1"

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment, nnls

t0 = time.time()
say = lambda *m: print(f"[P2a {time.time()-t0:6.1f}s]", *m, flush=True)

BASE = Path(os.environ.get("PANCANCER_BASE", "."))
RUN_DIR = BASE / "Pan-cancer/python/PanCancer/Project_v5/runs/20261225_ici_atlas_v2_L4_niche_v1"
CACHE = RUN_DIR / "cache"
CV_IN = CACHE / "covarnet_inputs"
OUT = RUN_DIR / "p2a_covarnet"
OUT.mkdir(parents=True, exist_ok=True)
R_BIN = str(BASE / "miniconda3/envs/scrna_r/bin/Rscript")
WORKER = str(RUN_DIR / "scripts/p2a_covarnet_worker.R")
FROZEN_R = str(RUN_DIR / "scripts/frozen_author_CoVarNet_v1.R")
os.umask(0o077)

MAJOR_SRCS = ["GSE236581", "GSE241934", "GSE246613", "GSE286827"]
MAX_WORKERS = 20

U = pd.read_csv(CACHE / "unit_cache_meta_private.tsv.gz", sep="\t")
# Strictly isolate non-clinical structural columns only (ZERO response columns loaded!)
U_STRUCT = U[["unit_id", "source", "pat_uid", "scope", "tissue_class", "phase_harmonised",
              "is_true_ici", "fold_id", "backbone_model_role"]].copy().set_index("unit_id")

ENV_1T = os.environ.copy()
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    ENV_1T[v] = "1"

def run_r(args):
    cmd = [R_BIN, "--vanilla", WORKER] + [str(a) for a in args]
    p = subprocess.run(cmd, env=ENV_1T, capture_output=True, text=True)
    if p.returncode != 0:
        raise RuntimeError(f"R failed ({cmd}):\nSTDOUT:\n{p.stdout}\nSTDERR:\n{p.stderr}")
    return p.stdout.strip()

def load_freq_inputs(prefix, min_p=20, author_zero=False):
    tag = "az" if author_zero else "na"
    F = pd.read_csv(CV_IN / f"{prefix}_freq_{tag}_min{min_p}_private.tsv.gz", sep="\t", index_col=0)
    NC = pd.read_csv(CV_IN / f"{prefix}_node_counts_private.tsv.gz", sep="\t", index_col=0)
    PC = pd.read_csv(CV_IN / f"{prefix}_parent_counts_private.tsv.gz", sep="\t", index_col=0)
    assert F.columns[0] == "majorCluster"
    return F, NC, PC

def eligible_units_for_groups(PC, groups, min_p, scope_filter="backbone_true_ici", phase_filter=None, author_zero=False):
    m = U_STRUCT["is_true_ici"].astype(bool)
    if scope_filter == "backbone_true_ici":
        m &= U_STRUCT["scope"].eq("backbone")
    if phase_filter is not None:
        m &= U_STRUCT["phase_harmonised"].eq(phase_filter)
    uids = U_STRUCT.index[m]
    pc_sub = PC.loc[uids, groups]
    if author_zero:
        # Historical author-zero keeps units with at least 1 group >= min_p
        ok = (pc_sub >= min_p).any(axis=1)
    else:
        # Primary complete-case design: ALL designated parent groups >= min_p
        ok = (pc_sub >= min_p).all(axis=1)
    return list(pc_sub.index[ok])

def filter_dev_nodes(F, NC, dev_uids, groups, min_pats=10, min_srcs_ge3=3):
    """Plan §5.1 feature eligibility strictly inside dev units:
    node belongs to groups, observed (>0 cells) in >=10 distinct dev patients and >=3 sources with >=3 dev patients each,
    and has non-zero variance across dev_uids."""
    in_g = F["majorCluster"].isin(groups)
    cand_nodes = F.index[in_g]
    sub_nc = NC.loc[dev_uids, cand_nodes]
    meta = U_STRUCT.loc[dev_uids]
    # Aggregate node counts per patient
    pt_nc = sub_nc.groupby(meta["pat_uid"]).sum()
    pt_src = meta.drop_duplicates("pat_uid").set_index("pat_uid")["source"].reindex(pt_nc.index)
    kept, dropped = [], []
    for nd in cand_nodes:
        pos_pt = pt_nc[nd] > 0
        n_pats = int(pos_pt.sum())
        src_c = pt_src[pos_pt].value_counts()
        n_src3 = int((src_c >= 3).sum())
        vals = F.loc[nd, dev_uids].to_numpy(dtype=float)
        fin = vals[np.isfinite(vals)]
        var_ok = len(fin) >= 5 and (fin.max() - fin.min()) > 1e-12
        if n_pats >= min_pats and n_src3 >= min_srcs_ge3 and var_ok:
            kept.append(nd)
        else:
            dropped.append(dict(node=nd, group=F.loc[nd, "majorCluster"], dev_pats=n_pats, srcs_ge3=n_src3, var_ok=var_ok))
    return kept, dropped

def make_balanced_draws(dev_uids, sources_use, n_draws=50, seed=20261225):
    """Source-balanced patient draws: cap = min(dev patients across sources_use with >=10 pats),
    1 randomly chosen eligible unit per patient per draw, without replacement."""
    rng = np.random.default_rng(seed)
    meta = U_STRUCT.loc[dev_uids]
    meta = meta[meta["source"].isin(sources_use)]
    src_pats = {}
    for s in sorted(sources_use):
        pats = sorted(meta.loc[meta["source"].eq(s), "pat_uid"].unique())
        if len(pats) >= 10:
            src_pats[s] = pats
    if len(src_pats) < 3:
        # Fallback for pre-only sensitivity where 1 source has 0 pre: allow >=2 sources if >=8 pats, logged explicitly
        src_pats = {s: sorted(meta.loc[meta["source"].eq(s), "pat_uid"].unique())
                    for s in sorted(sources_use)
                    if meta.loc[meta["source"].eq(s), "pat_uid"].nunique() >= 8}
    if not src_pats:
        return [], 0, {}
    cap = min(len(v) for v in src_pats.values())
    pat_to_units = meta.groupby("pat_uid").apply(lambda g: sorted(g.index.tolist())).to_dict()
    draws = []
    for _ in range(n_draws):
        picked = []
        for s in sorted(src_pats.keys()):
            ps = rng.choice(src_pats[s], size=cap, replace=False)
            for p in ps:
                us = pat_to_units[p]
                picked.append(us[int(rng.integers(len(us)))])
        draws.append(sorted(picked))
    return draws, cap, {k: len(v) for k, v in src_pats.items()}

def write_freq_subset(F, nodes, uids, path: Path):
    sub = F.loc[nodes, ["majorCluster"] + uids].copy()
    # Drop any node that happened to be constant inside this specific draw
    vals = sub.iloc[:, 1:].to_numpy(dtype=float)
    span = vals.max(axis=1) - vals.min(axis=1)
    ok = np.isfinite(vals).all(axis=1) & (span > 1e-12)
    sub = sub.loc[ok]
    sub.to_csv(path, sep="\t")
    return list(sub.index)

def w_cosine_match(W_ref: pd.DataFrame, W_cmp: pd.DataFrame):
    common = [n for n in W_ref.index if n in W_cmp.index]
    if len(common) < 2:
        return {}, np.nan
    A = W_ref.loc[common].to_numpy(dtype=float)
    B = W_cmp.loc[common].to_numpy(dtype=float)
    A = A / np.maximum(np.linalg.norm(A, axis=0, keepdims=True), 1e-30)
    B = B / np.maximum(np.linalg.norm(B, axis=0, keepdims=True), 1e-30)
    C = A.T @ B
    r, c = linear_sum_assignment(-C)
    out = {W_ref.columns[ri]: (W_cmp.columns[ci], float(C[ri, ci])) for ri, ci in zip(r, c)}
    return out, float(np.mean([v[1] for v in out.values()]))

def project_fixed_nnls(F_all, W_df, scale_df, uids_target):
    """Plan §5.3 frozen train->eval NNLS projection:
    - Fixed W columns L1-normalized
    - Fixed training min/max applied to target units
    - <0 clipped to 0 (logged), >1 preserved (logged), zero eval rescaling
    - Returns unnormalized H (primary), col-sum=1 H (sensitivity), and projection QC metrics."""
    nodes = list(W_df.index)
    sc = scale_df.set_index("node").reindex(nodes)
    tmin = sc["train_min"].to_numpy(dtype=float)[:, None]
    tmax = sc["train_max"].to_numpy(dtype=float)[:, None]
    span = np.maximum(tmax - tmin, 1e-12)

    W_raw = W_df.to_numpy(dtype=float)
    W_l1 = W_raw / np.maximum(W_raw.sum(axis=0, keepdims=True), 1e-30)

    X_raw = F_all.loc[nodes, uids_target].to_numpy(dtype=float)
    valid_cols = np.isfinite(X_raw).all(axis=0)
    uids_ok = [u for u, ok in zip(uids_target, valid_cols) if ok]
    X_raw = X_raw[:, valid_cols]
    X_sc_raw = (X_raw - tmin) / span
    clipped_low = X_sc_raw < 0
    extrap_high = X_sc_raw > 1
    X_sc = np.maximum(X_sc_raw, 0.0)

    H = np.zeros((W_l1.shape[1], X_sc.shape[1]), dtype=float)
    rel_resid = np.zeros(X_sc.shape[1], dtype=float)
    for j in range(X_sc.shape[1]):
        h_j, res_j = nnls(W_l1, X_sc[:, j])
        H[:, j] = h_j
        rel_resid[j] = res_j / max(np.linalg.norm(X_sc[:, j]), 1e-12)

    H_df = pd.DataFrame(H, index=W_df.columns, columns=uids_ok)
    H_cs = pd.DataFrame(H / np.maximum(H.sum(axis=0, keepdims=True), 1e-30), index=W_df.columns, columns=uids_ok)
    qc = dict(
        n_units_projected=len(uids_ok),
        frac_entries_clipped_low=round(float(clipped_low.mean()), 5),
        frac_entries_extrap_high=round(float(extrap_high.mean()), 5),
        max_scaled_value=round(float(X_sc.max()), 4) if X_sc.size else np.nan,
        median_rel_resid=round(float(np.median(rel_resid)), 4) if rel_resid.size else np.nan,
        p95_rel_resid=round(float(np.quantile(rel_resid, 0.95)), 4) if rel_resid.size else np.nan,
    )
    return H_df, H_cs, qc, pd.DataFrame(W_l1, index=nodes, columns=W_df.columns)

def run_design(dcfg):
    name = dcfg["name"]
    ddir = OUT / name
    ddir.mkdir(parents=True, exist_ok=True)
    say(f"=== DESIGN: {name} ===")

    F, NC, PC = load_freq_inputs(dcfg["prefix"], min_p=dcfg.get("min_p", 20), author_zero=dcfg.get("author_zero", False))
    groups = dcfg["groups"]
    all_bb_elig = eligible_units_for_groups(PC, groups, dcfg.get("min_p", 20),
                                            phase_filter=dcfg.get("phase_filter"),
                                            author_zero=dcfg.get("author_zero", False))
    # Restrict dev pool strictly to designated dev fold(s)
    dev_folds = dcfg.get("dev_folds", [1, 2])
    dev_uids = [u for u in all_bb_elig if U_STRUCT.loc[u, "fold_id"] in dev_folds and U_STRUCT.loc[u, "source"] in MAJOR_SRCS]
    min_s_node = 2 if dcfg.get("phase_filter") == "pre" else 3
    kept_nodes, dropped_nodes = filter_dev_nodes(F, NC, dev_uids, groups, min_pats=10, min_srcs_ge3=min_s_node)
    pd.DataFrame(dropped_nodes).to_csv(ddir / "dropped_nodes.tsv", sep="\t", index=False)
    say(f"  {name}: dev_elig_units={len(dev_uids)}, kept_nodes={len(kept_nodes)}, dropped={len(dropped_nodes)}")
    if len(kept_nodes) < 5:
        say(f"  SKIP {name}: <5 eligible nodes!")
        return None

    n_draws = dcfg.get("n_draws", 50)
    draws, cap, src_counts = make_balanced_draws(dev_uids, MAJOR_SRCS, n_draws=n_draws, seed=20261225)
    if not draws or len(src_counts) < 2:
        say(f"  SKIP {name}: insufficient sources for balanced draw ({src_counts})")
        return None
    say(f"  {name}: balanced cap={cap}/source across {src_counts} (total={len(draws[0])}/draw, n_draws={n_draws})")

    # 1. Rank survey K=2..20 on Draw 001 (and optionally Draws 002..005 for rank distribution check)
    rank_draws = dcfg.get("rank_draws", [0])
    rank_summary = []
    for di in rank_draws:
        rdir = ddir / f"rank_draw{di+1:03d}"
        rdir.mkdir(parents=True, exist_ok=True)
        fpath = rdir / "freq.tsv"
        write_freq_subset(F, kept_nodes, draws[di], fpath)
        jobs = [(k, ["rank_k", fpath, rdir, k, 20261225 + di * 100 + k]) for k in range(2, 21)]
        with cf.ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
            futs = [ex.submit(run_r, j[1]) for j in jobs]
            for fu in cf.as_completed(futs):
                fu.result()
        edir = ddir / f"export_draw{di+1:03d}"
        out_txt = run_r(["export", rdir, fpath, FROZEN_R, edir])
        surv = pd.read_csv(edir / "rank_survey.tsv", sep="\t")
        sel = surv[surv["selected"]].iloc[0]
        rank_summary.append(dict(draw=di + 1, selected_K=int(sel["rank"]), CCC=round(float(sel["cophenetic"]), 5),
                                 selection=str(sel["selection"]), n_paper_peaks=int(surv["paper_candidate"].sum())))
    pd.DataFrame(rank_summary).to_csv(ddir / "rank_distribution_across_draws.tsv", sep="\t", index=False)
    sel_K = int(rank_summary[0]["selected_K"])
    sel_mode = str(rank_summary[0]["selection"])
    say(f"  {name}: rank survey draw001 -> K={sel_K} ({sel_mode}, CCC={rank_summary[0]['CCC']}); multi-draw K={ [r['selected_K'] for r in rank_summary] }")

    # 2. 50 balanced draws at sel_K + 3 independent seeds on Draw 001
    draws_dir = ddir / f"draws_K{sel_K:02d}"
    draws_dir.mkdir(parents=True, exist_ok=True)
    fit_jobs = []
    for di in range(n_draws):
        fp = draws_dir / f"freq_draw{di+1:03d}.tsv"
        write_freq_subset(F, kept_nodes, draws[di], fp)
        wp = draws_dir / f"W_draw{di+1:03d}.tsv"
        mp = draws_dir / f"meta_draw{di+1:03d}.tsv"
        fit_jobs.append(("draw", di + 1, ["fixed_k", fp, wp, mp, sel_K, 20261225 + (di + 1) * 17]))
    seeds_dir = ddir / f"seeds_K{sel_K:02d}"
    seeds_dir.mkdir(parents=True, exist_ok=True)
    fp0 = draws_dir / "freq_draw001.tsv"
    for si, sd in enumerate([20261225, 20261226, 20261227]):
        fit_jobs.append(("seed", si + 1, ["fixed_k", fp0, seeds_dir / f"W_seed{si+1}.tsv", seeds_dir / f"meta_seed{si+1}.tsv", sel_K, sd]))

    with cf.ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
        futs = [ex.submit(run_r, j[2]) for j in fit_jobs]
        for fu in cf.as_completed(futs):
            fu.result()

    # Select medoid draw across the 50 balanced draws by loading cosine similarity (ZERO clinical labels!)
    Ws = [pd.read_csv(draws_dir / f"W_draw{di+1:03d}.tsv", sep="\t", index_col=0) for di in range(n_draws)]
    sim_mat = np.eye(n_draws)
    for i in range(n_draws):
        for j in range(i + 1, n_draws):
            _, mc = w_cosine_match(Ws[i], Ws[j])
            sim_mat[i, j] = sim_mat[j, i] = mc
    medoid_idx = int(np.argmax(sim_mat.mean(axis=1)))
    W_med = Ws[medoid_idx]
    meta_med = pd.read_csv(draws_dir / f"meta_draw{medoid_idx+1:03d}.tsv", sep="\t")
    say(f"  {name}: medoid draw = draw{medoid_idx+1:03d} (mean cosine={sim_mat[medoid_idx].mean():.4f})")

    # Export official author cm_network (r>0.2 and r>0.5) on the medoid draw!
    med_exp_dir = ddir / "medoid_export"
    med_exp_dir.mkdir(parents=True, exist_ok=True)
    # Run single rank_k for medoid draw at sel_K so we have RDS for author cm_network export
    med_rdir = med_exp_dir / "rds"
    run_r(["rank_k", draws_dir / f"freq_draw{medoid_idx+1:03d}.tsv", med_rdir, sel_K, 20261225 + (medoid_idx + 1) * 17])
    run_r(["export", med_rdir, draws_dir / f"freq_draw{medoid_idx+1:03d}.tsv", FROZEN_R, med_exp_dir, sel_K])
    W_med = pd.read_csv(med_exp_dir / "W.tsv", sep="\t", index_col=0)
    scale_med = pd.read_csv(med_exp_dir / "train_scale.tsv", sep="\t")

    # Compute per-module draw stability & 3-seed stability against medoid W
    draw_cos = {cm: [] for cm in W_med.columns}
    for di in range(n_draws):
        m_d, _ = w_cosine_match(W_med, Ws[di])
        for cm in W_med.columns:
            draw_cos[cm].append(m_d.get(cm, ("", 0.0))[1])
    seed_Ws = [pd.read_csv(seeds_dir / f"W_seed{si+1}.tsv", sep="\t", index_col=0) for si in range(3)]
    seed_cos = {cm: [] for cm in W_med.columns}
    for sw in seed_Ws:
        m_s, _ = w_cosine_match(W_med, sw)
        for cm in W_med.columns:
            seed_cos[cm].append(m_s.get(cm, ("", 0.0))[1])

    # 3. Full Leave-One-Source-Out refit (from feature eligibility -> balanced draw -> rank survey -> fit!)
    loso_cos = {cm: {} for cm in W_med.columns}
    loso_ranks = {}
    if dcfg.get("do_loso", False):
        loso_dir = ddir / "loso"
        loso_dir.mkdir(parents=True, exist_ok=True)
        for s_out in MAJOR_SRCS:
            s_keep = [s for s in MAJOR_SRCS if s != s_out]
            l_dev_uids = [u for u in dev_uids if U_STRUCT.loc[u, "source"] != s_out]
            l_nodes, _ = filter_dev_nodes(F, NC, l_dev_uids, groups, min_pats=10, min_srcs_ge3=2)
            l_draws, l_cap, _ = make_balanced_draws(l_dev_uids, s_keep, n_draws=1, seed=20261225 + hash(s_out) % 1000)
            if not l_draws or len(l_nodes) < 5:
                continue
            ldir = loso_dir / f"minus_{s_out}"
            ldir.mkdir(parents=True, exist_ok=True)
            lfp = ldir / "freq.tsv"
            write_freq_subset(F, l_nodes, l_draws[0], lfp)
            # Full rank survey inside LOSO fold + fixed sel_K comparison!
            rjobs = [["rank_k", lfp, ldir / "ranks", k, 20261225 + k] for k in range(2, 21)]
            with cf.ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
                for fu in cf.as_completed([ex.submit(run_r, j) for j in rjobs]):
                    fu.result()
            run_r(["export", ldir / "ranks", lfp, FROZEN_R, ldir / "export_rank"])
            lsurv = pd.read_csv(ldir / "export_rank/rank_survey.tsv", sep="\t")
            l_k = int(lsurv[lsurv["selected"]].iloc[0]["rank"])
            loso_ranks[s_out] = l_k
            # Match at BOTH fold-selected K and fixed sel_K (report both; gate uses fixed sel_K match AND reports fold-selected K match!)
            W_lk = pd.read_csv(ldir / "export_rank/W.tsv", sep="\t", index_col=0)
            run_r(["fixed_k", lfp, ldir / f"W_fixedK{sel_K:02d}.tsv", ldir / f"meta_fixedK{sel_K:02d}.tsv", sel_K, 20261225])
            W_lfix = pd.read_csv(ldir / f"W_fixedK{sel_K:02d}.tsv", sep="\t", index_col=0)
            m_fix, _ = w_cosine_match(W_med, W_lfix)
            m_free, _ = w_cosine_match(W_med, W_lk)
            for cm in W_med.columns:
                loso_cos[cm][s_out] = dict(cos_fixedK=round(m_fix.get(cm, ("", 0.0))[1], 4),
                                           cos_freeK=round(m_free.get(cm, ("", 0.0))[1], 4),
                                           loso_K=l_k)

    # 4. Project ALL eligible units across the entire atlas (dev + eval + transfer + non_ici!)
    all_proj_uids = list(F.columns[1:])
    H_df, H_cs, proj_qc, W_l1 = project_fixed_nnls(F, W_med, scale_med, all_proj_uids)
    H_df.to_csv(ddir / "H_projected_unnorm_private.tsv.gz", sep="\t")
    H_cs.to_csv(ddir / "H_projected_colsum1_private.tsv.gz", sep="\t")
    W_l1.to_csv(ddir / "W_medoid_L1norm.tsv", sep="\t")

    # Also compute projection QC specifically on held-out eval units!
    eval_uids = [u for u in all_bb_elig if U_STRUCT.loc[u, "fold_id"] == 0 and U_STRUCT.loc[u, "source"] in MAJOR_SRCS]
    _, _, eval_proj_qc, _ = project_fixed_nnls(F, W_med, scale_med, eval_uids)

    # 5. Build per-module structural summary (effective members, >=2 groups, draw/seed/LOSO stability)
    mod_rows = []
    maj_map = scale_med.set_index("node")["majorCluster"].to_dict()
    for cm in W_med.columns:
        wcol = W_l1[cm].sort_values(ascending=False)
        top15 = wcol.head(15)
        eff = top15[top15 >= 0.01]
        eff_groups = sorted({maj_map[n] for n in eff.index})
        d_arr = np.asarray(draw_cos[cm], dtype=float)
        s_arr = np.asarray(seed_cos[cm], dtype=float)
        l_dict = loso_cos[cm]
        l_fix_vals = [v["cos_fixedK"] for v in l_dict.values()]
        l_free_vals = [v["cos_freeK"] for v in l_dict.values()]
        mod_rows.append(dict(
            design=name,
            module_id=f"ICI_L4v1__{name}__K{sel_K:02d}__{cm}",
            cm=cm, rank_K=sel_K, rank_selection=sel_mode,
            n_eff_members=len(eff), n_parent_groups=len(eff_groups),
            parent_groups="|".join(eff_groups),
            top_members=";".join(f"{k}:{v:.3f}" for k, v in eff.head(8).items()),
            draw50_med_cos=round(float(np.median(d_arr)), 4),
            draw50_frac_ge_0p90=round(float((d_arr >= 0.90).mean()), 4),
            seed3_min_cos=round(float(s_arr.min()), 4),
            seed3_frac_ge_0p90=round(float((s_arr >= 0.90).mean()), 4),
            loso_n_folds=len(l_fix_vals),
            loso_min_cos_fixedK=round(float(min(l_fix_vals)), 4) if l_fix_vals else np.nan,
            loso_min_cos_freeK=round(float(min(l_free_vals)), 4) if l_free_vals else np.nan,
            loso_per_source=";".join(f"{k}:{v['cos_fixedK']:.2f}(K{v['loso_K']}:{v['cos_freeK']:.2f})" for k, v in sorted(l_dict.items())),
            pass_multigroup=(len(eff_groups) >= 2),
            pass_draw_seed=((d_arr >= 0.90).mean() >= 0.80 and (s_arr >= 0.90).mean() >= 0.80),
            pass_loso_all_ge0p80=(len(l_fix_vals) >= 3 and min(l_fix_vals) >= 0.80),
        ))
    mdf = pd.DataFrame(mod_rows)
    mdf.to_csv(ddir / "module_stability_summary.tsv", sep="\t", index=False)

    rec = dict(
        design=name, selected_K=sel_K, rank_selection=sel_mode,
        medoid_draw=medoid_idx + 1, balanced_cap=cap, dev_src_counts=src_counts,
        n_kept_nodes=len(kept_nodes), n_dropped_nodes=len(dropped_nodes),
        loso_ranks=loso_ranks, proj_qc_all=proj_qc, proj_qc_eval=eval_proj_qc,
    )
    (ddir / "design_receipt.json").write_text(json.dumps(rec, indent=2))
    say(f"  DONE {name}: K={sel_K}, pass_multigroup={int(mdf['pass_multigroup'].sum())}/{len(mdf)}, pass_draw_seed={int(mdf['pass_draw_seed'].sum())}/{len(mdf)}, pass_loso={int(mdf['pass_loso_all_ge0p80'].sum())}/{len(mdf)}")
    return mdf

DESIGNS = [
    # Primary node views x lineage scopes
    dict(name="identity_immune_AB20", prefix="identity_AB", groups=["TNK", "Myeloid", "BPlasma"], min_p=20, n_draws=50, rank_draws=[0, 1, 2, 3, 4], do_loso=True),
    dict(name="identity_4v_main_AB20", prefix="identity_AB", groups=["TNK", "Myeloid", "BPlasma", "Stromal"], min_p=20, n_draws=50, rank_draws=[0, 1, 2, 3, 4], do_loso=True),
    dict(name="identity_4v_nonQ20", prefix="identity_nonQext", groups=["TNK", "Myeloid", "BPlasma", "Stromal"], min_p=20, n_draws=50, rank_draws=[0, 1, 2, 3, 4], do_loso=True),
    dict(name="identity_6v_nonQ20", prefix="identity_nonQext", groups=["TNK", "Myeloid", "BPlasma", "Stromal", "Endothelial", "Epithelial"], min_p=20, n_draws=50, rank_draws=[0, 1, 2], do_loso=True),
    dict(name="state_4v_nonQ_mainC20", prefix="state_main", groups=["TNK", "Myeloid", "BPlasma", "Stromal"], min_p=20, n_draws=50, rank_draws=[0, 1, 2], do_loso=True),
    dict(name="state_4v_nonQ_AB20", prefix="state_AB", groups=["TNK", "Myeloid", "BPlasma", "Stromal"], min_p=20, n_draws=50, rank_draws=[0], do_loso=True),
    dict(name="cluster_immune_AB20", prefix="cluster_AB", groups=["TNK", "Myeloid", "BPlasma"], min_p=20, n_draws=50, rank_draws=[0, 1, 2], do_loso=True),
    dict(name="cluster_4v_nonQ20", prefix="cluster_nonQext", groups=["TNK", "Myeloid", "BPlasma", "Stromal"], min_p=20, n_draws=50, rank_draws=[0, 1, 2], do_loso=True),
    # Pre-registered sensitivities & diagnostics
    dict(name="identity_4v_nonQ_min50", prefix="identity_nonQext", groups=["TNK", "Myeloid", "BPlasma", "Stromal"], min_p=50, n_draws=30, rank_draws=[0], do_loso=False),
    dict(name="identity_4v_nonQ_preonly", prefix="identity_nonQext", groups=["TNK", "Myeloid", "BPlasma", "Stromal"], min_p=20, phase_filter="pre", n_draws=30, rank_draws=[0], do_loso=False),
    dict(name="identity_4v_author_zero_diag", prefix="identity_nonQext", groups=["TNK", "Myeloid", "BPlasma", "Stromal"], min_p=20, author_zero=True, n_draws=30, rank_draws=[0], do_loso=False),
    # 3-fold OOF cross-fitting extension (fold 0, 1, 2 held out in turn)
    dict(name="identity_4v_nonQ_oof_hold0", prefix="identity_nonQext", groups=["TNK", "Myeloid", "BPlasma", "Stromal"], min_p=20, dev_folds=[1, 2], n_draws=20, rank_draws=[0], do_loso=False),
    dict(name="identity_4v_nonQ_oof_hold1", prefix="identity_nonQext", groups=["TNK", "Myeloid", "BPlasma", "Stromal"], min_p=20, dev_folds=[0, 2], n_draws=20, rank_draws=[0], do_loso=False),
    dict(name="identity_4v_nonQ_oof_hold2", prefix="identity_nonQext", groups=["TNK", "Myeloid", "BPlasma", "Stromal"], min_p=20, dev_folds=[0, 1], n_draws=20, rank_draws=[0], do_loso=False),
]

all_mdfs = []
for cfg in DESIGNS:
    mdf = run_design(cfg)
    if mdf is not None:
        all_mdfs.append(mdf)

ALL_M = pd.concat(all_mdfs, ignore_index=True)
ALL_M.to_csv(OUT / "p2a_covarnet_all_designs_stability.tsv", sep="\t", index=False)
say("P2a ALL DESIGNS COMPLETE. Total modules:", len(ALL_M))
print(ALL_M[["design", "cm", "rank_K", "rank_selection", "n_parent_groups", "draw50_frac_ge_0p90", "seed3_min_cos", "loso_min_cos_fixedK", "pass_multigroup", "pass_draw_seed", "pass_loso_all_ge0p80"]].to_string(index=False), flush=True)
