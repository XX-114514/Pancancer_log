#!/usr/bin/env python3
"""P1-4: Epithelial CNV malignancy calling on ICI Atlas v2 (295,671 Epithelial_malignant cells)
strictly porting Atlas31's cnv_recall_v1/recall.py protocol + G-33 shard measurement mask filter
+ empirical negative-control calibration on 60 normal_adjacent epithelial units (37,748 cells).

Protocol (mirrors origin/main:scripts/cnv_recall_v1/recall.py):
- Per unit (source|patient_key|timepoint|tissue_class) with >= 20 Epithelial_malignant cells:
  - Reference = clean Stage-6 non-qc_flag immune (T/NK/B/Plasma/Myeloid/Mast) + stromal + endothelial
    cells from the SAME unit (if < 100 own ref cells, borrow from same patient then same source
    capped at 600, recorded in ref_source; total ref capped at 2,000 cells).
  - Gene panel = autosomal genes in gene_panel_v2.tsv mapped via hg38_gencode_v27.txt,
    masking MHC/IGH/IGK/IGL/TRA/TRB/TRG loci AND (G-33) restricted strictly to genes measured
    in the unit's shard(s) so zero-filled unmeasured genes never induce artificial deletions.
  - infercnvpy (window_size=100, step=10), 25% of reference cells held out as empirical controls.
  - Arm-level calls calibrated at control [0.5%, 99.5%] quantiles; k = max(2, q99(control_n_arms) + 1).
  - Leiden (r=1.0) CNV subclones on CNV PCA; subclone signature requires < 20% ref cells, >= 10 cells,
    and >= 50% of cluster cells altered in the same direction on an arm.
  - Cell calls: cnv_high, cnv_low, cnv_negative, indeterminate (or not_evaluable if obs<20 or ref<100).

Usage:
  Worker shard mode:
    75_p1_4_epithelial_cnv.py worker RUN_DIR PREP_DIR GENEPOS_TXT OUT_DIR TASK_IDX N_TASKS
  Aggregate mode:
    75_p1_4_epithelial_cnv.py aggregate RUN_DIR PREP_DIR OUT_DIR
"""
import argparse, json, os, sys, time
from pathlib import Path

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[v] = "1"

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

CEN = {
    "1": 123.4, "2": 93.9, "3": 90.9, "4": 50.0, "5": 48.8, "6": 59.8, "7": 60.1, "8": 45.2,
    "9": 43.0, "10": 39.8, "11": 53.4, "12": 35.5, "13": 17.7, "14": 17.2, "15": 19.0, "16": 36.8,
    "17": 25.1, "18": 18.5, "19": 26.2, "20": 28.1, "21": 12.0, "22": 15.0,
}
ACRO = {"13", "14", "15", "21", "22"}
MASK_LOCI = [
    ("chr6", 28.5, 33.5, "MHC"),
    ("chr14", 105.5, 107.0, "IGH"),
    ("chr2", 88.8, 90.3, "IGK"),
    ("chr22", 22.0, 22.95, "IGL"),
    ("chr14", 21.6, 22.6, "TRA"),
    ("chr7", 142.2, 142.9, "TRB"),
    ("chr7", 38.2, 38.4, "TRG"),
]
WIN, STEP = 100, 10


def build_base_table(run: Path):
    sc_cols = [
        "cell_uid", "source", "shard", "pointer", "row_in_pointer", "patient_key",
        "timepoint", "timepoint_verified", "tissue_class", "scope",
        "author_major", "author_fine", "v1_residual_doublet",
    ]
    sc_hdr = set(pd.read_csv(run / "cell_scope_v3_private.tsv.gz", sep="\t", nrows=0).columns)
    use_sc = [c for c in sc_cols if c in sc_hdr]
    C = pd.read_csv(
        run / "cell_scope_v3_private.tsv.gz", sep="\t", dtype={"cell_uid": str},
        keep_default_na=False, na_values=[""], usecols=use_sc
    )
    C = C[C["scope"].ne("excluded")].copy()
    C.index = (C["source"] + "::" + C["shard"] + "::" + C["cell_uid"]).to_numpy()

    M = pd.read_csv(
        run / "stage6_fine" / "merged_atlas_v1" / "cell_atlas_fine_private.tsv.gz",
        sep="\t", index_col=0,
        usecols=lambda c: c in ("", "Unnamed: 0", "L1_broad", "L2_compartment", "L3_state", "stability_tier")
    )
    C = C.join(M, how="inner")
    assert len(C) == len(M) == 4757021

    tv = C["timepoint_verified"].fillna("").astype(str) if "timepoint_verified" in C.columns else pd.Series("", index=C.index)
    tp = np.where(tv.ne(""), tv, C["timepoint"].fillna("NA").astype(str))
    C["tp_use"] = tp
    C["tissue_use"] = C["tissue_class"].fillna("unverified").replace("", "unverified").astype(str)
    C["patient_key"] = C["patient_key"].fillna(C["source"] + "::unknown").astype(str)
    C["unit_id"] = C["source"] + "|" + C["patient_key"] + "|" + C["tp_use"] + "|" + C["tissue_use"]

    v1_dbl = C["v1_residual_doublet"].astype(str).str.lower().isin({"true", "1", "1.0"}) if "v1_residual_doublet" in C.columns else pd.Series(False, index=C.index)
    C["is_v1_dbl"] = v1_dbl
    C["is_obs"] = C["L1_broad"].eq("Epithelial_malignant") & (~C["is_v1_dbl"])
    C["is_ref"] = (~C["L1_broad"].eq("Epithelial_malignant")) & (~C["stability_tier"].eq("qc_flag")) & (~C["is_v1_dbl"])
    return C


def load_pointer_csr(counts_dir: Path, ptr: str, rows: np.ndarray, n_panel: int) -> sp.csr_matrix:
    d = counts_dir / ptr
    ip = np.load(d / "indptr.npy", mmap_mode="r")
    ind = np.load(d / "indices.npy", mmap_mode="r")
    dat = np.load(d / "data.npy", mmap_mode="r")
    # Slice exact row indices efficiently
    # Group contiguous runs or extract row-by-row via CSR
    order = np.argsort(rows)
    srows = rows[order]
    brk = np.where(np.diff(srows) != 1)[0] + 1
    chunks = []
    for run_arr in np.split(srows, brk):
        lo, hi = int(run_arr[0]), int(run_arr[-1]) + 1
        p = np.array(ip[lo:hi + 1], dtype=np.int64)
        p0 = int(p[0])
        p1 = int(p[-1])
        c_ind = np.array(ind[p0:p1], dtype=np.int32)
        c_dat = np.array(dat[p0:p1], dtype=np.float32)
        chunks.append(sp.csr_matrix((c_dat, c_ind, p - p0), shape=(hi - lo, n_panel)))
    M_sorted = sp.vstack(chunks, format="csr")
    # Restore original requested row order
    inv = np.empty_like(order)
    inv[order] = np.arange(len(order))
    return M_sorted[inv]


def run_worker(run: Path, prep: Path, genepos_txt: Path, out: Path, task_idx: int, n_tasks: int):
    import infercnvpy as cnv
    import scanpy as sc

    t0 = time.time()
    say = lambda *m: print(f"[task {task_idx}/{n_tasks} {time.time()-t0:6.1f}s]", *m, flush=True)
    unit_dir = out / "units"
    unit_dir.mkdir(parents=True, exist_ok=True)

    # Load panel + gene positions + G-33 shard measurement mask
    panel = pd.read_csv(prep / "v2_candidate" / "tables" / "gene_panel_v2.tsv", sep="\t")
    n_panel = len(panel)
    panel_ids = panel["stable_gene_id"].astype(str).to_numpy()
    panel_syms = panel["gene_symbol"].astype(str).to_numpy()
    m_shard = pd.read_csv(run / "tables" / "panel_v2_measured_in_shard.tsv.gz", sep="\t", index_col=0)
    m_shard = m_shard.reindex(panel_ids).fillna(0).astype(np.uint8)

    gp = pd.read_csv(genepos_txt, sep="\t", header=None, usecols=[0, 1, 2, 3], names=["g", "chromosome", "start", "end"])
    gp = gp.drop_duplicates("g").set_index("g")
    gp = gp[gp["chromosome"].isin([f"chr{c}" for c in CEN])].copy()
    for c_, a_, b_, _ in MASK_LOCI:
        gp = gp[~((gp["chromosome"] == c_) & (gp["start"] / 1e6 > a_) & (gp["start"] / 1e6 < b_))]

    # Map panel genes uniquely to hg38 autosomal non-masked positions
    seen_sym = set()
    base_keep_idx = []
    base_keep_syms = []
    for idx, sym in enumerate(panel_syms):
        if sym in gp.index and sym not in seen_sym:
            seen_sym.add(sym)
            base_keep_idx.append(idx)
            base_keep_syms.append(sym)
    base_keep_idx = np.array(base_keep_idx, dtype=np.int32)
    base_keep_syms = np.array(base_keep_syms)
    say(f"Panel autosomal non-masked genes: {len(base_keep_idx)} / {n_panel}")

    C = build_base_table(run)
    counts_dir = prep / "v2_candidate" / "counts_panel"
    epi_units = sorted(C.loc[C["is_obs"], "unit_id"].unique())
    mine = [u for i, u in enumerate(epi_units) if i % n_tasks == task_idx]
    say(f"Total epithelial units: {len(epi_units)}; assigned to task {task_idx}: {len(mine)}")

    # Pre-index unit -> cell index positions for fast lookup
    C_pos = np.arange(len(C), dtype=np.int64)
    C["pos"] = C_pos
    unit_groups = C.groupby("unit_id", sort=False)["pos"].apply(np.asarray).to_dict()
    is_obs_arr = C["is_obs"].to_numpy()
    is_ref_arr = C["is_ref"].to_numpy()
    src_arr = C["source"].to_numpy()
    pat_arr = C["patient_key"].to_numpy()
    ptr_arr = C["pointer"].to_numpy()
    rip_arr = C["row_in_pointer"].to_numpy(dtype=np.int64)
    cid_arr = C.index.to_numpy()

    ref_by_pat = C[C["is_ref"]].groupby("patient_key", sort=False)["pos"].apply(np.asarray).to_dict()
    ref_by_src = C[C["is_ref"]].groupby("source", sort=False)["pos"].apply(np.asarray).to_dict()

    rng = np.random.default_rng(20261223 + task_idx)
    unit_meta_rows = []

    for ui, u in enumerate(mine):
        safe_u = u.replace("/", "_").replace("|", "__").replace(":", "_")
        f_out = unit_dir / f"{safe_u}.tsv.gz"
        f_meta = unit_dir / f"{safe_u}.meta.json"
        if f_out.exists() and f_meta.exists():
            unit_meta_rows.append(json.loads(f_meta.read_text()))
            continue

        pos_u = unit_groups[u]
        obs_pos = pos_u[is_obs_arr[pos_u]]
        ref_pos = pos_u[is_ref_arr[pos_u]]
        src_u = str(src_arr[obs_pos[0]])
        pat_u = str(pat_arr[obs_pos[0]])
        info = {
            "unit_id": u, "source": src_u,
            "tissue_class": u.split("|")[-1],
            "obs_cells": int(len(obs_pos)),
            "own_ref_cells": int(len(ref_pos)),
            "ref_source": "own",
        }

        if len(ref_pos) < 100:
            # Borrow from same patient first, then same source (excluding current unit)
            cand_p = ref_by_pat.get(pat_u, np.array([], dtype=np.int64))
            cand_p = np.setdiff1d(cand_p, ref_pos, assume_unique=False)
            if len(cand_p) >= 100 - len(ref_pos):
                info["ref_source"] = "patient"
                take = rng.choice(cand_p, min(600, len(cand_p)), replace=False)
                ref_pos = np.r_[ref_pos, take]
            else:
                cand_s = ref_by_src.get(src_u, np.array([], dtype=np.int64))
                cand_s = np.setdiff1d(cand_s, ref_pos, assume_unique=False)
                if len(cand_s):
                    info["ref_source"] = "source"
                    take = rng.choice(cand_s, min(600, len(cand_s)), replace=False)
                    ref_pos = np.r_[ref_pos, take]
                else:
                    info["ref_source"] = "none"

        info["ref_cells_used"] = int(len(ref_pos))
        if len(obs_pos) < 20 or len(ref_pos) < 100:
            info["status"] = "not_evaluable"
            R = pd.DataFrame({
                "cell_id": cid_arr[obs_pos],
                "unit_id": u,
                "n_arms": -1,
                "cnv_cluster": "NA",
                "cluster_n_sig": 0,
                "carried_sig": 0,
                "cluster_signature": "",
                "call": "not_evaluable",
                "ref_source": info["ref_source"],
            })
            R.to_csv(f_out, sep="\t", index=False)
            f_meta.write_text(json.dumps(info))
            unit_meta_rows.append(info)
            continue

        if len(ref_pos) > 2000:
            ref_pos = rng.choice(ref_pos, 2000, replace=False)
            info["ref_cells_used"] = 2000

        all_pos = np.r_[obs_pos, ref_pos]
        is_ref_flag = np.r_[np.zeros(len(obs_pos), dtype=bool), np.ones(len(ref_pos), dtype=bool)]

        # G-33: intersect genes measured across ALL shards contributing to all_pos
        unit_ptrs = sorted(set(ptr_arr[all_pos].tolist()))
        valid_ptrs = [pt for pt in unit_ptrs if pt in m_shard.columns]
        if valid_ptrs:
            meas_ok = (m_shard[valid_ptrs].min(axis=1).to_numpy() == 1)
            keep_mask = meas_ok[base_keep_idx]
        else:
            keep_mask = np.ones(len(base_keep_idx), dtype=bool)
        g_idx = base_keep_idx[keep_mask]
        g_syms = base_keep_syms[keep_mask]
        info["n_measured_autosomal_genes"] = int(len(g_idx))

        # Load sparse counts grouped by pointer
        X_parts = []
        sub_cids = []
        sub_isref = []
        for pt in unit_ptrs:
            m_pt = ptr_arr[all_pos] == pt
            pos_pt = all_pos[m_pt]
            X_pt = load_pointer_csr(counts_dir, pt, rip_arr[pos_pt], n_panel)[:, g_idx]
            X_parts.append(X_pt)
            sub_cids.append(cid_arr[pos_pt])
            sub_isref.append(is_ref_flag[m_pt])
        X = sp.vstack(X_parts, format="csr").astype(np.float32)
        cids_all = np.concatenate(sub_cids)
        isref_all = np.concatenate(sub_isref)

        A = ad.AnnData(X, obs=pd.DataFrame(index=pd.Index(cids_all).astype(str)))
        A.var_names = pd.Index(g_syms)
        A.var = gp.loc[A.var_names, ["chromosome", "start", "end"]].copy()

        sc.pp.filter_genes(A, min_cells=10)
        sc.pp.normalize_total(A, target_sum=1e4)
        sc.pp.log1p(A)

        # Hold out 25% of reference cells as empirical controls
        ctl = isref_all & (rng.random(len(A)) < 0.25)
        if ctl.sum() < 20:
            # Ensure at least 20 control cells
            r_idx = np.flatnonzero(isref_all)
            ctl = np.zeros(len(A), dtype=bool)
            ctl[rng.choice(r_idx, min(max(20, len(r_idx) // 4), len(r_idx) // 2), replace=False)] = True
        A.obs["grp"] = np.where(ctl, "control", np.where(isref_all, "reference", "obs"))

        try:
            cnv.tl.infercnv(A, reference_key="grp", reference_cat=["reference"], window_size=WIN, step=STEP, n_jobs=1)
            M = A.obsm["X_cnv"]
            M = M.toarray() if sp.issparse(M) else np.asarray(M)
            chpos = A.uns["cnv"]["chr_pos"]
            keys = sorted(chpos, key=lambda k: chpos[k])
            bnd = [chpos[k] for k in keys] + [M.shape[1]]
            arms, cols = [], []
            for k, s, e in zip(keys, bnd[:-1], bnd[1:]):
                c = k.replace("chr", "")
                gg = np.sort(A.var.start[A.var.chromosome == k].values) / 1e6
                if len(gg) == 0 or e <= s:
                    continue
                mid = np.minimum(np.arange(e - s) * STEP + WIN // 2, len(gg) - 1)
                pos = gg[mid]
                for arm, m in (("p", pos < CEN[c]), ("q", pos >= CEN[c])):
                    if (c in ACRO and arm == "p") or m.sum() < 3:
                        continue
                    arms.append(c + arm)
                    cols.append(M[:, s:e][:, m].mean(1))
            V = np.column_stack(cols)
            C_ctl = V[A.obs.grp.values == "control"]
            lo, hi = np.quantile(C_ctl, 0.005, axis=0), np.quantile(C_ctl, 0.995, axis=0)
            alt = (V > hi) | (V < lo)
            na = alt.sum(axis=1)
            k_thr = int(max(2, np.quantile(na[A.obs.grp.values == "control"], 0.99) + 1))

            cnv.tl.pca(A)
            cnv.pp.neighbors(A)
            cnv.tl.leiden(A, resolution=1.0)
            cl = A.obs.cnv_leiden.astype(str).values
            isobs = A.obs.grp.values == "obs"

            gain, loss = V > hi, V < lo
            up = pd.DataFrame(gain).groupby(cl).mean()
            dn = pd.DataFrame(loss).groupby(cl).mean()
            refc = pd.Series(~isobs).groupby(cl).mean()
            ncl = pd.Series(cl).value_counts()

            sig, nsig, sigm = {}, {}, {}
            for c_ in up.index:
                ok = (refc[c_] < 0.2) and (ncl[c_] >= 10)
                su = [j for j in range(len(arms)) if up.loc[c_, j] >= 0.5] if ok else []
                sd_ = [j for j in range(len(arms)) if dn.loc[c_, j] >= 0.5] if ok else []
                sig[c_] = ",".join([arms[j] + "+" for j in su] + [arms[j] + "-" for j in sd_])
                nsig[c_] = len(su) + len(sd_)
                sigm[c_] = (su, sd_)

            carried = np.zeros(len(cl), dtype=int)
            for c_, (su, sd_) in sigm.items():
                m = cl == c_
                if su:
                    carried[m] += gain[m][:, su].sum(1)
                if sd_:
                    carried[m] += loss[m][:, sd_].sum(1)

            cn = pd.Series(cl).map(nsig).values.astype(int)
            call = np.select(
                [
                    (cn >= 1) & (carried >= np.maximum(1, np.ceil(cn / 2))),
                    (cn >= 1) | (na >= k_thr),
                    na < max(1, k_thr - 1),
                ],
                ["cnv_high", "cnv_low", "cnv_negative"],
                default="indeterminate",
            )
            R = pd.DataFrame({
                "cell_id": A.obs_names.to_numpy(),
                "unit_id": u,
                "n_arms": na,
                "cnv_cluster": cl,
                "cluster_n_sig": cn,
                "carried_sig": carried,
                "cluster_signature": pd.Series(cl).map(sig).values,
                "call": call,
                "ref_source": info["ref_source"],
            })[isobs]
            R.to_csv(f_out, sep="\t", index=False)
            info.update(
                status="done",
                k=k_thr,
                n_arms_evaluated=len(arms),
                control_cells=int(ctl.sum()),
                control_fpr=round(float((na[A.obs.grp.values == "control"] >= k_thr).mean()), 4),
                clusters_altered=int((pd.Series(nsig) >= 1).sum()),
                calls=R["call"].value_counts().to_dict(),
            )
        except Exception as e:
            info.update(status=f"error:{type(e).__name__}:{e}")
            R = pd.DataFrame({
                "cell_id": cid_arr[obs_pos],
                "unit_id": u,
                "n_arms": -1,
                "cnv_cluster": "NA",
                "cluster_n_sig": 0,
                "carried_sig": 0,
                "cluster_signature": "",
                "call": "not_evaluable",
                "ref_source": info["ref_source"],
            })
            R.to_csv(f_out, sep="\t", index=False)

        f_meta.write_text(json.dumps(info))
        unit_meta_rows.append(info)
        if (ui + 1) % 10 == 0 or (ui + 1) == len(mine):
            say(f"Progress {ui+1}/{len(mine)} units (last: {info['status']} obs={info['obs_cells']})")

    say(f"Worker {task_idx} DONE: {len(unit_meta_rows)} units processed.")


def run_aggregate(run: Path, prep: Path, out: Path):
    t0 = time.time()
    say = lambda *m: print(f"[agg {time.time()-t0:6.1f}s]", *m, flush=True)
    C = build_base_table(run)
    epi = C[C["L1_broad"].eq("Epithelial_malignant")].copy()
    say("Total Epithelial_malignant cells in atlas:", len(epi), "v1_dbl:", int(epi["is_v1_dbl"].sum()))

    unit_dir = out / "units"
    dfs = []
    metas = []
    for f in sorted(unit_dir.glob("*.tsv.gz")):
        dfs.append(pd.read_csv(f, sep="\t", dtype={"cell_id": str, "cnv_cluster": str, "cluster_signature": str}))
    for fm in sorted(unit_dir.glob("*.meta.json")):
        metas.append(json.loads(fm.read_text()))

    all_calls = pd.concat(dfs, ignore_index=True).set_index("cell_id")
    assert all_calls.index.is_unique, "Duplicate cell_ids in CNV calls!"

    epi_out = epi[["source", "tissue_use", "tp_use", "unit_id", "is_v1_dbl"]].copy()
    if "author_major" in epi.columns:
        epi_out["author_major"] = epi["author_major"]
    if "author_fine" in epi.columns:
        epi_out["author_fine"] = epi["author_fine"]
    epi_out = epi_out.join(all_calls[["n_arms", "cnv_cluster", "cluster_n_sig", "carried_sig", "cluster_signature", "call", "ref_source"]], how="left")
    epi_out.loc[epi_out["is_v1_dbl"], "call"] = "Q_residual_doublet"
    epi_out["call"] = epi_out["call"].fillna("not_evaluable")

    # Map CNV call to Atlas31-style epithelial state label
    state_map = {
        "cnv_high": "Epi_malignant_cnv_high",
        "cnv_low": "Epi_uncertain_cnv_low",
        "indeterminate": "Epi_uncertain_indeterminate",
        "cnv_negative": "Epi_nonmalignant_cnv_neg",
        "not_evaluable": "Epi_not_evaluable",
        "Q_residual_doublet": "Q_residual_doublet",
    }
    epi_out["epi_cnv_state"] = epi_out["call"].map(state_map).fillna("Epi_not_evaluable")
    epi_out.to_csv(out / "epithelial_cnv_calls_private.tsv.gz", sep="\t")

    meta_df = pd.DataFrame(metas)
    meta_df.to_csv(out / "epithelial_cnv_unit_meta_private.tsv.gz", sep="\t", index=False)

    # Sanitized cohort x tissue_class validation summary (highlighting normal_adjacent FPR!)
    ct = pd.crosstab([epi_out["source"], epi_out["tissue_use"]], epi_out["call"])
    ct["total_epi"] = ct.sum(axis=1)
    for c in ("cnv_high", "cnv_low", "indeterminate", "cnv_negative", "not_evaluable", "Q_residual_doublet"):
        if c not in ct.columns:
            ct[c] = 0
    eval_n = (ct["cnv_high"] + ct["cnv_low"] + ct["indeterminate"] + ct["cnv_negative"]).clip(lower=1)
    ct["frac_cnv_high_of_eval"] = (ct["cnv_high"] / eval_n).round(4)
    ct["frac_cnv_neg_of_eval"] = (ct["cnv_negative"] / eval_n).round(4)
    ct = ct.reset_index().sort_values(["tissue_use", "total_epi"], ascending=[True, False])
    ct.to_csv(out / "epithelial_cnv_cohort_and_normal_validation.tsv", sep="\t", index=False)

    # Also sanitized aggregate by tissue_class overall
    t_agg = pd.crosstab(epi_out["tissue_use"], epi_out["call"])
    t_agg["total_epi"] = t_agg.sum(axis=1)
    ev = (t_agg.get("cnv_high", 0) + t_agg.get("cnv_low", 0) + t_agg.get("indeterminate", 0) + t_agg.get("cnv_negative", 0)).clip(lower=1)
    t_agg["frac_cnv_high_of_eval"] = (t_agg.get("cnv_high", 0) / ev).round(4)
    t_agg["frac_cnv_neg_of_eval"] = (t_agg.get("cnv_negative", 0) / ev).round(4)
    t_agg.to_csv(out / "epithelial_cnv_by_tissue_summary.tsv", sep="\t")
    print(t_agg.to_string(), flush=True)
    say("AGGREGATION DONE.")


def main():
    os.umask(0o077)
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="cmd", required=True)
    pw = sub.add_parser("worker")
    pw.add_argument("run_dir")
    pw.add_argument("prep_dir")
    pw.add_argument("genepos_txt")
    pw.add_argument("out_dir")
    pw.add_argument("task_idx", type=int)
    pw.add_argument("n_tasks", type=int)

    pa = sub.add_parser("aggregate")
    pa.add_argument("run_dir")
    pa.add_argument("prep_dir")
    pa.add_argument("out_dir")

    a = p.parse_args()
    if a.cmd == "worker":
        run_worker(Path(a.run_dir), Path(a.prep_dir), Path(a.genepos_txt), Path(a.out_dir), a.task_idx, a.n_tasks)
    else:
        run_aggregate(Path(a.run_dir), Path(a.prep_dir), Path(a.out_dir))


if __name__ == "__main__":
    main()
