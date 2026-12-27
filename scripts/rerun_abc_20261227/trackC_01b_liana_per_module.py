#!/usr/bin/env python3
"""Track C2 (Fast Per-Module LIANA+ Consensus): Run LIANA+ rank_aggregate within each of the 13 Atlas31 modules
+ G-41 two-sided matched random gene-pair null sensitivity + G-42 cell-count/UMI covariate adj + G-44 ECM flagging.
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import json
import re
import time
import warnings
from pathlib import Path

import anndata as ad
import liana as li
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats

warnings.filterwarnings("ignore")

ATLAS_DIR = Path("${PANCANCER_ROOT}/atlas31_v14_downstream_20261222")
OUT_DIR = Path("${PANCANCER_ROOT}/Pan-cancer/python/PanCancer/Project_v5/runs/20261227_rerun_trackC_atlas31_liana_bulk_v1")
OUT_DIR.mkdir(parents=True, exist_ok=True)

ECM_PAT = re.compile(r"^(COL\d|FN1$|LAMA|LAMB|LAMC|THBS|TNC$|POSTN$|VCAN$|HSPG2$|AGRN$|NID\d|FBN\d|COMP$|SPP1$)")
STROMAL_LINEAGES = {"FibMural", "EC"}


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


def is_ecm_non_stromal(ligand, sender_lineage):
    lig_parts = re.split(r"[_\+:]", str(ligand))
    return bool(any(bool(ECM_PAT.match(g)) for g in lig_parts) and (sender_lineage not in STROMAL_LINEAGES))


def main():
    t0 = time.time()
    act = pd.read_csv(ATLAS_DIR / "cluster/assemble/sample_CM_activity.tsv", sep="\t", dtype={0: str})
    act = act.rename(columns={act.columns[0]: "unit"})
    cm_cols = [c for c in act.columns if c.startswith("CM")]
    units = pd.read_csv(ATLAS_DIR / "units_private.tsv", sep="\t", dtype={"unit": str})
    act_map = act.set_index("unit")
    unit_src = units.set_index("unit")["source"].to_dict()

    print("[C2] Loading pb_cluster.npz (20,186 cols x 16,048 genes)...", flush=True)
    pb_npz = np.load(ATLAS_DIR / "comm/pb_cluster.npz", allow_pickle=True)
    X_cnt = pb_npz["counts"]
    genes = [str(g) for g in pb_npz["genes"]]
    pb_cols = pd.read_csv(ATLAS_DIR / "comm/pb_columns_cluster.tsv", sep="\t", dtype={"unit": str})
    assert X_cnt.shape == (len(pb_cols), len(genes))

    row_sums = X_cnt.sum(axis=1).astype(np.float64)
    scale = 10000.0 / np.maximum(1.0, row_sums)
    X_norm = np.log1p(X_cnt * scale[:, None]).astype(np.float32)

    mem = pd.read_csv(ATLAS_DIR / "cluster/members.tsv", sep="\t")
    cm_k = "cm" if "cm" in mem.columns else mem.columns[0]
    nd_k = "node" if "node" in mem.columns else mem.columns[1]
    avail_nodes = set(pb_cols["node"].unique())
    node_to_lin = pb_cols.drop_duplicates("node").set_index("node")["lineage"].to_dict()

    # Load consensus resource once to know non-LR genes for G-41
    res_df = li.rs.select_resource("consensus")
    lr_gene_set = set(res_df["ligand"].str.split("_").explode()) | set(res_df["receptor"].str.split("_").explode())
    g2i = {g: i for i, g in enumerate(genes)}
    non_lr_gene_idxs = np.array([i for i, g in enumerate(genes) if g not in lr_gene_set], dtype=int)

    obs_units = pb_cols["unit"].values
    obs_log_cells = np.log10(pb_cols["cells"].values.astype(float) + 1.0)
    obs_log_umi = np.log10(pb_cols["total_umi"].values.astype(float) + 1.0)
    node_pb_idx = {nd: np.where(pb_cols["node"].values == nd)[0] for nd in avail_nodes}
    node_gene_mean = {nd: X_norm[idxs].mean(axis=0) for nd, idxs in node_pb_idx.items()}

    def get_expr_vec(row_idxs, gene_complex):
        parts = [g for g in str(gene_complex).split("_") if g in g2i]
        if not parts:
            return None
        if len(parts) == 1:
            return X_norm[row_idxs, g2i[parts[0]]]
        return np.min(np.vstack([X_norm[row_idxs, g2i[g]] for g in parts]), axis=0)

    def g42_covar_corr(s_idx, r_idx, cm_name, lig, rec, do_perm=True, B=400, seed=20261227):
        map_s = {u: i for u, i in zip(obs_units[s_idx], s_idx)}
        map_r = {u: i for u, i in zip(obs_units[r_idx], r_idx)}
        common_u = sorted(set(map_s) & set(map_r) & set(act_map.index))
        if len(common_u) < 20:
            return None
        si = np.array([map_s[u] for u in common_u])
        ri = np.array([map_r[u] for u in common_u])
        el = get_expr_vec(si, lig)
        er = get_expr_vec(ri, rec)
        if el is None or er is None:
            return None
        score = np.minimum(el, er)
        y_cm = act_map.loc[common_u, cm_name].values.astype(float)
        srcs = np.array([unit_src.get(u, "UNK") for u in common_u])
        u_df = pd.DataFrame(dict(
            src=srcs, score=score, y=y_cm,
            lc_s=obs_log_cells[si], lu_s=obs_log_umi[si],
            lc_r=obs_log_cells[ri], lu_r=obs_log_umi[ri]
        ))
        sc_c = u_df["src"].value_counts()
        vsrcs = sc_c[sc_c >= 3].index.tolist()
        u_df = u_df[u_df["src"].isin(vsrcs)].copy()
        if len(u_df) < 20 or len(vsrcs) < 2:
            return None
        for c in ["score", "y", "lc_s", "lu_s", "lc_r", "lu_r"]:
            u_df[c + "_r"] = u_df.groupby("src")[c].rank(pct=True) - 0.5
        s_vec = u_df["score_r"].values
        y_vec = u_df["y_r"].values
        rho_raw = float(stats.pearsonr(s_vec, y_vec).statistic) if (s_vec.std() > 0 and y_vec.std() > 0) else 0.0
        C = np.column_stack([u_df["lc_s_r"].values, u_df["lu_s_r"].values, u_df["lc_r_r"].values, u_df["lu_r_r"].values])
        Qc, _ = np.linalg.qr(C)
        sr = s_vec - Qc @ (Qc.T @ s_vec)
        yr = y_vec - Qc @ (Qc.T @ y_vec)
        denom = np.linalg.norm(sr) * np.linalg.norm(yr)
        rho_adj = float((sr @ yr) / denom) if denom > 1e-12 else 0.0
        p_perm = np.nan
        if do_perm:
            rng = np.random.default_rng(seed)
            sgrps = [np.where(u_df["src"].values == s)[0] for s in vsrcs]
            ge = 0
            yn = max(1e-12, np.linalg.norm(yr))
            for _ in range(B):
                sp_v = s_vec.copy()
                for sg in sgrps:
                    sp_v[sg] = rng.permutation(sp_v[sg])
                spr = sp_v - Qc @ (Qc.T @ sp_v)
                rp = float((spr @ yr) / (max(1e-12, np.linalg.norm(spr)) * yn))
                if abs(rp) >= abs(rho_adj) - 1e-12:
                    ge += 1
            p_perm = float((ge + 1) / (B + 1))
        return dict(n_units_cov=len(u_df), n_sources_cov=len(vsrcs), rho_raw_g42=rho_raw, rho_adj_g42=rho_adj, p_perm_g42=p_perm)

    mod_lr_rows = []
    mod_g41_summary = []
    rng_null = np.random.default_rng(20261227)

    for cm in cm_cols:
        tm0 = time.time()
        raw_nodes = list(mem.loc[mem[cm_k] == cm, nd_k].unique())
        kept = [n for n in raw_nodes if n in avail_nodes]
        # Require >= 5 pseudobulk columns per node so CellPhoneDB/LIANA doesn't exclude tiny nodes silently
        kept_min5 = [n for n in kept if len(node_pb_idx[n]) >= 5]
        keep_mask = pb_cols["node"].isin(kept_min5).values
        obs_m = pb_cols.loc[keep_mask].reset_index(drop=True)
        adata_m = ad.AnnData(
            X=sp.csr_matrix(X_norm[keep_mask]),
            obs=obs_m,
            var=pd.DataFrame(index=pd.Index(genes, name="gene"))
        )
        adata_m.obs["node"] = pd.Categorical(adata_m.obs["node"])
        li.mt.rank_aggregate(
            adata_m, groupby="node", resource_name="consensus",
            expr_prop=0.10, use_raw=False, verbose=False, n_perms=100, key_added="liana_res"
        )
        sub_lr = adata_m.uns["liana_res"].copy()
        sub_lr["sender_lineage"] = sub_lr["source"].map(node_to_lin)
        sub_lr["receiver_lineage"] = sub_lr["target"].map(node_to_lin)
        sub_lr = sub_lr[sub_lr["sender_lineage"] != sub_lr["receiver_lineage"]].copy()
        sub_lr["is_ecm_non_stromal"] = [is_ecm_non_stromal(l, sl) for l, sl in zip(sub_lr["ligand_complex"], sub_lr["sender_lineage"])]
        sub_lr = sub_lr.sort_values("magnitude_rank", ascending=True).reset_index(drop=True)
        sub_lr["liana_rank_in_cm"] = np.arange(1, len(sub_lr) + 1)

        top_eval = pd.concat([
            sub_lr[~sub_lr["is_ecm_non_stromal"]].head(40),
            sub_lr[sub_lr["is_ecm_non_stromal"]].head(10)
        ]).drop_duplicates(subset=["source", "target", "ligand_complex", "receptor_complex"]).copy()

        real_rhos = []
        null_rhos = []
        for idx_r, row in top_eval.iterrows():
            snd, rcv = str(row["source"]), str(row["target"])
            lig, rec = str(row["ligand_complex"]), str(row["receptor_complex"])
            cv = g42_covar_corr(node_pb_idx[snd], node_pb_idx[rcv], cm, lig, rec, do_perm=True, B=400, seed=20261227 + int(idx_r))
            mod_lr_rows.append(dict(
                cm=cm, liana_rank_in_cm=int(row["liana_rank_in_cm"]),
                sender=snd, receiver=rcv,
                sender_lineage=row["sender_lineage"], receiver_lineage=row["receiver_lineage"],
                ligand=lig, receptor=rec,
                magnitude_rank=float(row["magnitude_rank"]),
                specificity_rank=float(row["specificity_rank"]),
                lr_means=float(row["lr_means"]) if "lr_means" in row else np.nan,
                cellphone_pvals=float(row["cellphone_pvals"]) if "cellphone_pvals" in row else np.nan,
                expr_prod=float(row["expr_prod"]) if "expr_prod" in row else np.nan,
                is_ecm_non_stromal=bool(row["is_ecm_non_stromal"]),
                n_units_cov=cv["n_units_cov"] if cv else 0,
                n_sources_cov=cv["n_sources_cov"] if cv else 0,
                rho_raw_g42=cv["rho_raw_g42"] if cv else np.nan,
                rho_adj_g42=cv["rho_adj_g42"] if cv else np.nan,
                p_perm_g42=cv["p_perm_g42"] if cv else np.nan,
            ))
            if cv is not None and not row["is_ecm_non_stromal"]:
                real_rhos.append(cv["rho_adj_g42"])
                lig0, rec0 = lig.split("_")[0], rec.split("_")[0]
                if lig0 in g2i and rec0 in g2i:
                    ms, mr = node_gene_mean[snd], node_gene_mean[rcv]
                    ml_v, mr_v = ms[g2i[lig0]], mr[g2i[rec0]]
                    s_pool = non_lr_gene_idxs[np.abs(ms[non_lr_gene_idxs] - ml_v) <= max(0.15, 0.25 * ml_v)]
                    r_pool = non_lr_gene_idxs[np.abs(mr[non_lr_gene_idxs] - mr_v) <= max(0.15, 0.25 * mr_v)]
                    if len(s_pool) >= 10 and len(r_pool) >= 10:
                        for _ in range(8):
                            gl = genes[int(rng_null.choice(s_pool))]
                            gr = genes[int(rng_null.choice(r_pool))]
                            cv_n = g42_covar_corr(node_pb_idx[snd], node_pb_idx[rcv], cm, gl, gr, do_perm=False)
                            if cv_n is not None:
                                null_rhos.append(cv_n["rho_adj_g42"])

        rr_arr = np.array(real_rhos, dtype=float)
        nr_arr = np.array(null_rhos, dtype=float)
        if len(rr_arr) > 0 and len(nr_arr) > 0:
            q95_abs = float(np.quantile(np.abs(nr_arr), 0.95))
            q95_pos = float(np.quantile(nr_arr, 0.95))
            med_r = float(np.median(rr_arr))
            med_n = float(np.median(nr_arr))
            mwu_p = float(stats.mannwhitneyu(rr_arr, nr_arr, alternative="greater").pvalue)
            n_gt = int(np.sum(rr_arr > q95_pos))
        else:
            q95_abs = q95_pos = med_r = med_n = mwu_p = np.nan
            n_gt = 0
        mod_g41_summary.append(dict(
            cm=cm, n_nodes_liana=len(kept_min5), n_liana_cross_lineage_total=len(sub_lr),
            n_liana_sig_mag05=int((sub_lr["magnitude_rank"] <= 0.05).sum()),
            n_ecm_non_stromal_in_top50=int(sub_lr.head(50)["is_ecm_non_stromal"].sum()),
            n_eval_real_non_ecm=len(rr_arr), n_eval_random_pairs=len(nr_arr),
            med_rho_real=med_r, med_rho_random=med_n,
            q95_pos_random=q95_pos, q95_abs_random=q95_abs,
            n_real_above_q95_random=n_gt, p_mwu_real_gt_random=mwu_p
        ))
        print(f"[C2] {cm} done in {time.time()-tm0:.1f}s: liana_rows={len(sub_lr)}, eval_real={len(rr_arr)}, med_real={med_r:.3f} vs med_rand={med_n:.3f}", flush=True)

    df_lr = pd.DataFrame(mod_lr_rows)
    if len(df_lr):
        df_lr["q_bh_g42_in_cm"] = df_lr.groupby("cm")["p_perm_g42"].transform(lambda x: bh_fdr(x.values))
    df_lr.to_csv(OUT_DIR / "c2_liana_consensus_top_axes_all13.tsv", sep="\t", index=False)
    df_g41 = pd.DataFrame(mod_g41_summary)
    df_g41.to_csv(OUT_DIR / "c2_liana_g41_random_null_sensitivity_all13.tsv", sep="\t", index=False)

    receipt = dict(status="COMPLETE", elapsed_sec=round(time.time() - t0, 1), n_lr_rows=len(df_lr))
    (OUT_DIR / "COMPLETED_C2.json").write_text(json.dumps(receipt, indent=2))
    print(f"[C2] ALL 13 MODULES DONE in {receipt['elapsed_sec']}s!", flush=True)


if __name__ == "__main__":
    main()
