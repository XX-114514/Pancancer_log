#!/usr/bin/env python3
"""Track C1 & C2: Atlas31 L4 v1.4 All-13-Modules Pan-Cancer Biology + LIANA+ Consensus Communication.

Protocol: docs/EXPLORATORY_FULL_RERUN_ABC_PROTOCOL_20261227.md (Post-hoc Exploratory Full Rerun)
Guardrails: G-06 (L4 v1.4), G-10 (within-source perm primary), G-14 (cov_PC, seed, LOSO, r>0.5),
            G-20 (BLAS=1), G-30 (no patient rows in public), G-32/G-33/G-34 (HGNC 16,616 & measured mask),
            G-41 (matched random gene-pair null sensitivity), G-42 (cell-count/UMI covariate adj),
            G-44 (non-stromal ECM ligand flag), G-45 (signed confounding rho), G-46 (zero-col member log).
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
CL13_DIR = Path("${PANCANCER_ROOT}/atlas31_v14_cluster13_20261223")
OUT_DIR = Path("${PANCANCER_ROOT}/Pan-cancer/python/PanCancer/Project_v5/runs/20261227_rerun_trackC_atlas31_liana_bulk_v1")
OUT_DIR.mkdir(parents=True, exist_ok=True)

# Gavish et al. Nature 2023 canonical malignant/parenchymal meta-programs
MAL_PROGRAMS = {
    "Mal_CellCycle": ["MKI67", "TOP2A", "CDK1", "PCNA", "UBE2C", "BIRC5", "CCNB1", "CCNB2", "NUSAP1", "CENPF", "TPX2", "AURKB"],
    "Mal_Hypoxia": ["VEGFA", "LDHA", "PGK1", "SLC2A1", "BNIP3", "NDRG1", "CA9", "ADM", "P4HA1", "ENO1", "HK2", "PDK1"],
    "Mal_pEMT": ["SNAI2", "SERPINE1", "LAMC2", "ITGA5", "MMP14", "VIM", "FN1", "TGFBI", "PDPN", "PMEPA1", "EMP3", "SNAI1"],
    "Mal_IFN_ISG": ["STAT1", "GBP1", "IFIT1", "IFIT2", "IFIT3", "MX1", "OAS1", "ISG15", "IFI6", "IRF7", "BST2", "CXCL10"],
    "Mal_Stress_UPR": ["HSPA1A", "HSPA1B", "DNAJB1", "DDIT3", "ATF3", "FOS", "JUN", "EGR1", "XBP1", "HSPA5", "BAG3", "PPP1R15A"],
    "Mal_OxPhos": ["NDUFA4", "COX6C", "COX7C", "ATP5F1E", "UQCRQ", "NDUFB2", "COX5B", "ATP5MC3", "UQCRB", "CYC1", "NDUFS5", "ATP5PF"],
    "Mal_MHC_I_II": ["HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "TAP2", "HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "CD74", "CIITA"],
    "Mal_Inflam_TNF": ["NFKBIA", "TNFAIP3", "CCL2", "CXCL8", "IL6", "PTGS2", "ICAM1", "RELB", "NFKB2", "BIRC3", "SOD2", "CXCL1"],
}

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


def run_c1_pan_cancer_biology():
    print("[C1] Loading Atlas31 L4 v1.4 13 modules, metadata, and parenchyma...", flush=True)
    act = pd.read_csv(ATLAS_DIR / "cluster/assemble/sample_CM_activity.tsv", sep="\t", dtype={0: str})
    # Normalize unit id column name
    unit_col = act.columns[0]
    act = act.rename(columns={unit_col: "unit"})
    cm_cols = [c for c in act.columns if c.startswith("CM")]
    print(f"[C1] Activity table: {act.shape}, modules: {cm_cols}", flush=True)

    units = pd.read_csv(ATLAS_DIR / "units_private.tsv", sep="\t", dtype={"unit": str})
    gate = pd.read_csv(ATLAS_DIR / "cluster/gate.tsv", sep="\t")
    ov = pd.read_csv(CL13_DIR / "module_overview.tsv", sep="\t")
    conf_assoc = pd.read_csv(CL13_DIR / "confound_association13.tsv", sep="\t") if (CL13_DIR / "confound_association13.tsv").exists() else pd.DataFrame()

    # Compute exact loso_min from cluster/loso if available
    loso_min_map = {}
    loso_dir = ATLAS_DIR / "cluster/loso"
    if loso_dir.is_dir():
        for fp in loso_dir.glob("*.tsv"):
            try:
                ld = pd.read_csv(fp, sep="\t")
                if "cm" in ld.columns and "cos" in ld.columns:
                    for cm, g in ld.groupby("cm"):
                        loso_min_map[cm] = float(g["cos"].min())
            except Exception:
                pass

    # Merge unit metadata
    df = act.merge(units, on="unit", how="inner")
    print(f"[C1] Merged units={len(df)}, sources={df['source'].nunique()}, oncotree={df['oncotree'].nunique()}", flush=True)
    print(f"[C1] Site counts: {df['site'].value_counts(dropna=False).to_dict()}", flush=True)
    print(f"[C1] Capture scope counts: {df['capture_scope'].value_counts(dropna=False).to_dict()}", flush=True)

    # 1. Unified Tier & Quality Card for all 13 modules (preserving G-14 / G-45 flags!)
    tier_df = gate.merge(ov, how="left", on=[c for c in ["cm", "module"] if c in gate.columns and c in ov.columns] or gate.columns[0])
    cm_key_col = "cm" if "cm" in tier_df.columns else tier_df.columns[0]
    if loso_min_map:
        tier_df["loso_min_rechecked"] = tier_df[cm_key_col].map(loso_min_map)
    # Add signed confounding rhos (G-45)
    if len(conf_assoc) > 0:
        c_col = "cm" if "cm" in conf_assoc.columns else conf_assoc.columns[0]
        m_col = "metric" if "metric" in conf_assoc.columns else conf_assoc.columns[1]
        r_col = "rho" if "rho" in conf_assoc.columns else [c for c in conf_assoc.columns if "rho" in c][0]
        piv_c = conf_assoc.pivot_table(index=c_col, columns=m_col, values=r_col, aggfunc="first")
        piv_c.columns = [f"conf_signed_rho_{c}" for c in piv_c.columns]
        tier_df = tier_df.merge(piv_c, left_on=cm_key_col, right_index=True, how="left")
    tier_df.to_csv(OUT_DIR / "c1_all13_modules_tier_and_confound_card.tsv", sep="\t", index=False)

    # 2. Cancer-type (OncoTree) distribution + variance decomposition (R2_oncotree, R2_source, R2_capture_scope)
    cancer_rows = []
    vdecomp_rows = []
    # Keep oncotree types with >= 10 units
    ot_counts = df["oncotree"].value_counts()
    valid_ots = ot_counts[ot_counts >= 10].index.tolist()
    df_ot = df[df["oncotree"].isin(valid_ots)].copy()

    def ols_r2(y, design_df):
        X = np.column_stack([np.ones(len(y)), design_df.values])
        b = np.linalg.lstsq(X, y, rcond=None)[0]
        yhat = X @ b
        sst = float(np.sum((y - y.mean()) ** 2))
        return float(1.0 - np.sum((y - yhat) ** 2) / sst) if sst > 0 else 0.0

    D_ot = pd.get_dummies(df_ot["oncotree"], drop_first=True, dtype=float)
    D_src = pd.get_dummies(df_ot["source"], drop_first=True, dtype=float)
    D_cap = pd.get_dummies(df_ot["capture_scope"].fillna("unknown"), drop_first=True, dtype=float)
    D_src_cap = pd.concat([D_src, D_cap], axis=1)
    D_all = pd.concat([D_src, D_cap, D_ot], axis=1)

    for cm in cm_cols:
        yv = df_ot[cm].values.astype(float)
        r2_ot = ols_r2(yv, D_ot)
        r2_src = ols_r2(yv, D_src)
        r2_cap = ols_r2(yv, D_cap)
        r2_sc = ols_r2(yv, D_src_cap)
        r2_full = ols_r2(yv, D_all)
        # Top 3 enriched cancers by median
        med_by_ot = df_ot.groupby("oncotree")[cm].agg(["count", "median", "mean", lambda s: s.quantile(0.75) - s.quantile(0.25)])
        med_by_ot.columns = ["n_units", "median", "mean", "iqr"]
        med_by_ot = med_by_ot.sort_values("median", ascending=False)
        top3 = "; ".join(f"{ot}({r['median']:.3f},n={int(r['n_units'])})" for ot, r in med_by_ot.head(3).iterrows())
        vdecomp_rows.append(dict(
            cm=cm, n_units=len(df_ot), n_oncotree_ge10=len(valid_ots),
            R2_oncotree=r2_ot, R2_source=r2_src, R2_capture_scope=r2_cap,
            R2_oncotree_incremental_over_source_cap=max(0.0, r2_full - r2_sc),
            top3_cancers=top3
        ))
        for ot, r in med_by_ot.iterrows():
            cancer_rows.append(dict(cm=cm, oncotree=ot, n_units=int(r["n_units"]), median=float(r["median"]), mean=float(r["mean"]), iqr=float(r["iqr"])))
    pd.DataFrame(vdecomp_rows).to_csv(OUT_DIR / "c1_variance_decomposition_cancer_source_capture.tsv", sep="\t", index=False)
    pd.DataFrame(cancer_rows).to_csv(OUT_DIR / "c1_oncotree_distribution_all13.tsv", sep="\t", index=False)

    # 3. Primary vs Metastasis contrast (unadjusted vs source+oncotree+capture_scope adjusted + within-stratum perm!)
    def map_site(x):
        s = str(x).lower()
        if "primary" in s:
            return 0
        if "metasta" in s or "lymph_node" in s or "distant" in s:
            return 1
        return np.nan

    df["is_met"] = df["site"].map(map_site)
    # Patient-level collapse per (source, oncotree, patient, is_met) to avoid pseudoreplication!
    df_pm = df.dropna(subset=["is_met"]).copy()
    pm_pat = df_pm.groupby(["source", "oncotree", "patient", "capture_scope", "is_met"], as_index=False)[cm_cols].mean()
    # Keep oncotree types having both primary and met (>=2 each)
    ot_pm = pm_pat.groupby("oncotree")["is_met"].agg(nP=lambda s: int((s == 0).sum()), nM=lambda s: int((s == 1).sum()))
    valid_pm_ots = ot_pm[(ot_pm["nP"] >= 2) & (ot_pm["nM"] >= 2)].index.tolist()
    pm_v = pm_pat[pm_pat["oncotree"].isin(valid_pm_ots)].copy()
    print(f"[C1] Primary vs Met: {len(pm_v)} patient-site obs ({int((pm_v['is_met']==0).sum())} pri, {int((pm_v['is_met']==1).sum())} met) across {len(valid_pm_ots)} cancers: {valid_pm_ots}", flush=True)

    # Also check strictly within-source paired/nested (sources that themselves have both primary & met!)
    src_pm = pm_v.groupby("source")["is_met"].agg(nP=lambda s: int((s == 0).sum()), nM=lambda s: int((s == 1).sum()))
    within_src_pm = src_pm[(src_pm["nP"] >= 1) & (src_pm["nM"] >= 1)].index.tolist()
    pm_ws = pm_v[pm_v["source"].isin(within_src_pm)].copy()
    print(f"[C1] Strictly within-source Pri vs Met: {len(pm_ws)} obs across {len(within_src_pm)} sources", flush=True)

    pm_rows = []
    if len(pm_v) >= 10:
        rng = np.random.default_rng(20261227)
        B = 2000
        # Unadjusted (only oncotree stratified)
        Z_ot = np.column_stack([np.ones(len(pm_v)), pd.get_dummies(pm_v["oncotree"], drop_first=True, dtype=float).values])
        Q_ot, _ = np.linalg.qr(Z_ot)
        # Adjusted for oncotree + source + capture_scope
        Z_adj = np.column_stack([
            np.ones(len(pm_v)),
            pd.get_dummies(pm_v["oncotree"], drop_first=True, dtype=float).values,
            pd.get_dummies(pm_v["source"], drop_first=True, dtype=float).values,
            pd.get_dummies(pm_v["capture_scope"].fillna("unknown"), drop_first=True, dtype=float).values,
        ])
        Q_adj, _ = np.linalg.qr(Z_adj)
        m_vec = pm_v["is_met"].values.astype(float)
        m_res_ot = m_vec - Q_ot @ (Q_ot.T @ m_vec)
        m_res_adj = m_vec - Q_adj @ (Q_adj.T @ m_vec)
        ot_grps = [np.where(pm_v["oncotree"].values == ot)[0] for ot in valid_pm_ots]
        # Within-source x oncotree permutation groups for adjusted test (only strata with both pri & met permute!)
        pm_v["stratum"] = pm_v["source"].astype(str) + "|" + pm_v["oncotree"].astype(str)
        st_grps = [np.where(pm_v["stratum"].values == st)[0] for st in pm_v["stratum"].unique()]

        for cm in cm_cols:
            y = pm_v[cm].values.astype(float)
            # Raw diff
            diff_raw = float(y[m_vec == 1].mean() - y[m_vec == 0].mean())
            # Oncotree-adjusted beta + within-oncotree perm
            y_ot = y - Q_ot @ (Q_ot.T @ y)
            b_ot = float((m_res_ot @ y_ot) / (m_res_ot @ m_res_ot)) if (m_res_ot @ m_res_ot) > 1e-12 else np.nan
            ge_ot = 0
            for _ in range(B):
                mp = m_vec.copy()
                for g in ot_grps:
                    mp[g] = rng.permutation(mp[g])
                mr = mp - Q_ot @ (Q_ot.T @ mp)
                bp = float((mr @ y_ot) / (mr @ mr)) if (mr @ mr) > 1e-12 else 0.0
                if abs(bp) >= abs(b_ot) - 1e-12:
                    ge_ot += 1
            p_ot = float((ge_ot + 1) / (B + 1))

            # Full source+oncotree+capture_scope adjusted beta + within-source x oncotree perm
            y_adj = y - Q_adj @ (Q_adj.T @ y)
            b_adj = float((m_res_adj @ y_adj) / (m_res_adj @ m_res_adj)) if (m_res_adj @ m_res_adj) > 1e-12 else np.nan
            ge_adj = 0
            for _ in range(B):
                mp = m_vec.copy()
                for g in st_grps:
                    if len(g) > 1:
                        mp[g] = rng.permutation(mp[g])
                mr = mp - Q_adj @ (Q_adj.T @ mp)
                bp = float((mr @ y_adj) / (mr @ mr)) if (mr @ mr) > 1e-12 else 0.0
                if abs(bp) >= abs(b_adj) - 1e-12:
                    ge_adj += 1
            p_adj = float((ge_adj + 1) / (B + 1))

            pm_rows.append(dict(
                cm=cm, n_pri=int((m_vec == 0).sum()), n_met=int((m_vec == 1).sum()),
                n_cancers=len(valid_pm_ots), n_within_src_both=len(within_src_pm),
                mean_pri=float(y[m_vec == 0].mean()), mean_met=float(y[m_vec == 1].mean()),
                diff_met_minus_pri_raw=diff_raw,
                beta_oncotree_adj=b_ot, p_perm_oncotree=p_ot,
                beta_src_ot_cap_adj=b_adj, p_perm_src_ot_cap=p_adj,
                confound_warning_vanishes_after_adj=bool((p_ot < 0.05) and (p_adj >= 0.05))
            ))
    pm_df = pd.DataFrame(pm_rows)
    if len(pm_df):
        pm_df["q_bh_oncotree"] = bh_fdr(pm_df["p_perm_oncotree"].values)
        pm_df["q_bh_src_ot_cap"] = bh_fdr(pm_df["p_perm_src_ot_cap"].values)
    pm_df.to_csv(OUT_DIR / "c1_primary_vs_metastasis_all13.tsv", sep="\t", index=False)

    # 4. Malignant/Parenchymal state coupling (Gavish 2023 meta-programs respecting G-33 measured mask!)
    par_npz = np.load(ATLAS_DIR / "confound/parenchyma.npz", allow_pickle=True)
    lib_df = pd.read_csv(ATLAS_DIR / "confound/libraries.tsv", sep="\t", index_col=0)
    par_genes = [str(g) for g in par_npz["genes"]]
    assert par_npz["counts"].shape[0] == len(lib_df), f"parenchyma rows {par_npz['counts'].shape[0]} != libraries {len(lib_df)}"
    # Index parenchyma strictly by units['lib'].values (matching confound13.py!)
    u_lib = units.copy()
    u_lib["lib_int"] = u_lib["lib"].astype(int)
    u_lib["par_cells"] = u_lib["lib_int"].map(lib_df["cells"]).fillna(0)
    u_lib["par_umi"] = u_lib["lib_int"].map(lib_df["umi"]).fillna(0)
    u_lib = u_lib[(u_lib["par_cells"] >= 50) & (u_lib["par_umi"] >= 1000)].reset_index(drop=True)
    L_idx = u_lib["lib_int"].values
    par_counts = par_npz["counts"][L_idx].astype(np.float64)
    par_meas = par_npz["measured"][L_idx].astype(bool)
    par_umi = u_lib["par_umi"].values.astype(np.float64)
    # log2(CPM + 1) per unit using library parenchyma UMI (identical to confound13.py)
    par_norm = np.log2(par_counts * 1e6 / np.maximum(1.0, par_umi[:, None]) + 1.0)
    g2i = {g: i for i, g in enumerate(par_genes)}

    # Score each program per unit strictly over MEASURED genes (G-33)
    prog_scores = pd.DataFrame({"unit": u_lib["unit"].astype(str), "par_cells": u_lib["par_cells"].values, "par_umi": par_umi, "log10_par_umi": np.log10(par_umi + 1.0)})
    for pname, glist in MAL_PROGRAMS.items():
        idxs = [g2i[g] for g in glist if g in g2i]
        if not idxs:
            continue
        sub_x = par_norm[:, idxs]
        sub_m = par_meas[:, idxs]
        # Z-score each gene strictly across units where it is MEASURED!
        sub_z = np.full_like(sub_x, np.nan)
        for j in range(len(idxs)):
            mj = sub_m[:, j]
            if mj.sum() >= 20:
                mu = sub_x[mj, j].mean()
                sd = sub_x[mj, j].std()
                if sd > 1e-8:
                    sub_z[mj, j] = (sub_x[mj, j] - mu) / sd
        # Require >= 50% of program genes measured in the unit
        n_meas = np.isfinite(sub_z).sum(axis=1)
        sc = np.nanmean(sub_z, axis=1)
        sc[n_meas < max(3, int(0.5 * len(idxs)))] = np.nan
        prog_scores[pname] = sc

    df_mal = df.merge(prog_scores, on="unit", how="inner")
    print(f"[C1] Malignant-program eligible units (par_cells>=50, par_umi>=1000): {len(df_mal)}, sources={df_mal['source'].nunique()}", flush=True)

    mal_rows = []
    rng = np.random.default_rng(20261227)
    B = 2000
    for pname in MAL_PROGRAMS.keys():
        if pname not in df_mal.columns:
            continue
        sub = df_mal.dropna(subset=[pname]).copy()
        # Keep sources with >= 5 units for within-source partial correlation
        sc_u = sub["source"].value_counts()
        vs = sc_u[sc_u >= 5].index.tolist()
        sub = sub[sub["source"].isin(vs)].copy()
        if len(sub) < 30:
            continue
        # Covariates: source + oncotree + capture_scope + log10_par_umi
        Z = np.column_stack([
            np.ones(len(sub)),
            pd.get_dummies(sub["source"], drop_first=True, dtype=float).values,
            pd.get_dummies(sub["oncotree"], drop_first=True, dtype=float).values,
            pd.get_dummies(sub["capture_scope"].fillna("unknown"), drop_first=True, dtype=float).values,
            (sub["log10_par_umi"].values - sub["log10_par_umi"].mean()) / max(1e-8, sub["log10_par_umi"].std()),
        ])
        Qz, _ = np.linalg.qr(Z)
        # Rank-transform within source for Spearman-style partial correlation
        p_rank = sub.groupby("source")[pname].rank(pct=True).values
        p_res = p_rank - Qz @ (Qz.T @ p_rank)
        p_res_norm = np.linalg.norm(p_res)
        sgrps = [np.where(sub["source"].values == s)[0] for s in vs]

        for cm in cm_cols:
            c_rank = sub.groupby("source")[cm].rank(pct=True).values
            c_res = c_rank - Qz @ (Qz.T @ c_rank)
            obs_r = float((p_res @ c_res) / (p_res_norm * max(1e-12, np.linalg.norm(c_res))))
            # Also count same-sign sources
            src_rs = []
            for s, g in sub.groupby("source"):
                if g[cm].std() > 0 and g[pname].std() > 0:
                    src_rs.append(stats.spearmanr(g[cm], g[pname]).statistic)
            n_same = int(np.sum(np.sign(src_rs) == np.sign(obs_r))) if obs_r != 0 else 0
            # Within-source permutation of CM ranks
            ge = 0
            for _ in range(B):
                cp = c_rank.copy()
                for sg in sgrps:
                    cp[sg] = rng.permutation(cp[sg])
                cpr = cp - Qz @ (Qz.T @ cp)
                rp = float((p_res @ cpr) / (p_res_norm * max(1e-12, np.linalg.norm(cpr))))
                if abs(rp) >= abs(obs_r) - 1e-12:
                    ge += 1
            mal_rows.append(dict(
                cm=cm, malignant_program=pname, n_units=len(sub), n_sources=len(vs),
                partial_rho_adj=obs_r, p_perm=float((ge + 1) / (B + 1)),
                n_sources_same_sign=n_same, n_sources_tested=len(src_rs)
            ))
    mal_df = pd.DataFrame(mal_rows)
    if len(mal_df):
        mal_df["q_bh_all"] = bh_fdr(mal_df["p_perm"].values)
    mal_df.to_csv(OUT_DIR / "c1_malignant_state_coupling_all13.tsv", sep="\t", index=False)
    print(f"[C1] Done. Significant Pri/Met (q<0.05 adj): {int((pm_df['q_bh_src_ot_cap'] < 0.05).sum()) if len(pm_df) else 0}; Mal-state hits (q<0.05): {int((mal_df['q_bh_all'] < 0.05).sum()) if len(mal_df) else 0}", flush=True)
    return act, units, cm_cols


def run_c2_liana_consensus(act, units, cm_cols):
    """Run genuine LIANA+ (v1.10.0) rank_aggregate across all 13 Atlas31 modules on HGNC 16,616 gene space
    + G-41 matched random gene-pair sensitivity + G-42 cell-count/UMI adj + G-44 ECM flagging + G-46 audit."""
    print("\n[C2] Loading Atlas31 pb_cluster.npz (HGNC 16,616 space) for LIANA+ consensus...", flush=True)
    pb_npz = np.load(ATLAS_DIR / "comm/pb_cluster.npz", allow_pickle=True)
    print(f"[C2] pb_cluster keys: {list(pb_npz.keys())}", flush=True)
    # Inspect structure dynamically (handles sparse or dense storage cleanly)
    if "counts" in pb_npz:
        mat = pb_npz["counts"]
    elif "data" in pb_npz and "indices" in pb_npz and "indptr" in pb_npz:
        mat = sp.csr_matrix((pb_npz["data"], pb_npz["indices"], pb_npz["indptr"]), shape=tuple(pb_npz["shape"]))
    else:
        # fallback: first 2D array
        k2 = [k for k in pb_npz.keys() if pb_npz[k].ndim == 2][0]
        mat = pb_npz[k2]
    genes = [str(g) for g in pb_npz["genes"]] if "genes" in pb_npz else [str(g) for g in pd.read_csv(ATLAS_DIR / "mofa_input/genes.tsv", sep="\t", header=None)[0]]
    pb_cols = pd.read_csv(ATLAS_DIR / "comm/pb_columns_cluster.tsv", sep="\t", dtype={"unit": str})
    print(f"[C2] pb mat shape={mat.shape}, len(genes)={len(genes)}, len(pb_cols)={len(pb_cols)}", flush=True)

    # Orient matrix as (n_cols, n_genes)
    if mat.shape[0] == len(genes) and mat.shape[1] == len(pb_cols):
        X_cnt = mat.T.tocsr() if sp.issparse(mat) else mat.T
    else:
        X_cnt = mat.tocsr() if sp.issparse(mat) else mat
    assert X_cnt.shape == (len(pb_cols), len(genes)), f"Shape mismatch: {X_cnt.shape}"

    # Normalize each pseudobulk column to log1p(CP10K)
    row_sums = np.asarray(X_cnt.sum(axis=1)).ravel().astype(np.float64)
    scale = 10000.0 / np.maximum(1.0, row_sums)
    if sp.issparse(X_cnt):
        X_norm = X_cnt.multiply(scale[:, None]).tocsr()
        X_norm.data = np.log1p(X_norm.data).astype(np.float32)
    else:
        X_norm = np.log1p(X_cnt * scale[:, None]).astype(np.float32)

    mem = pd.read_csv(ATLAS_DIR / "cluster/members.tsv", sep="\t")
    cm_k = "cm" if "cm" in mem.columns else mem.columns[0]
    nd_k = "node" if "node" in mem.columns else mem.columns[1]
    avail_nodes = set(pb_cols["node"].unique())
    node_to_lin = pb_cols.drop_duplicates("node").set_index("node")["lineage"].to_dict()

    # G-46 audit: check members with zero pseudobulk columns
    g46_rows = []
    cm_members = {}
    all_mod_nodes = set()
    for cm, g in mem.groupby(cm_k):
        raw_nodes = list(g[nd_k].unique())
        kept = [n for n in raw_nodes if n in avail_nodes]
        dropped = [n for n in raw_nodes if n not in avail_nodes]
        cm_members[str(cm)] = kept
        all_mod_nodes.update(kept)
        g46_rows.append(dict(cm=str(cm), n_members_raw=len(raw_nodes), n_members_with_pb=len(kept), dropped_zero_col_members=",".join(dropped)))
    pd.DataFrame(g46_rows).to_csv(OUT_DIR / "c2_g46_member_coverage_audit.tsv", sep="\t", index=False)

    # Subset AnnData to columns belonging to any of the 13 modules' member clusters
    keep_mask = pb_cols["node"].isin(all_mod_nodes).values
    obs_sub = pb_cols.loc[keep_mask].reset_index(drop=True)
    X_sub = X_norm[keep_mask]
    adata = ad.AnnData(X=X_sub, obs=obs_sub, var=pd.DataFrame(index=pd.Index(genes, name="gene")))
    adata.obs["node"] = pd.Categorical(adata.obs["node"])

    print(f"[C2] Running LIANA+ rank_aggregate on {adata.shape[0]} pseudobulk profiles x {adata.shape[1]} genes ({adata.obs['node'].nunique()} nodes)...", flush=True)
    li.mt.rank_aggregate(
        adata, groupby="node", resource_name="consensus",
        expr_prop=0.10, use_raw=False, verbose=True, n_perms=100, key_added="liana_res"
    )
    lres = adata.uns["liana_res"].copy()
    print(f"[C2] LIANA+ total rows={len(lres)}, cols={list(lres.columns)}", flush=True)

    # Map each LIANA interaction to the 13 modules (cross-lineage member pairs only)
    g2i = {g: i for i, g in enumerate(genes)}
    act_map = act.set_index("unit")
    unit_src = units.set_index("unit")["source"].to_dict()

    # Pre-index pb columns by node for fast unit-level G-42 covariation & G-41 random gene-null check!
    node_pb_idx = {nd: np.where(obs_sub["node"].values == nd)[0] for nd in all_mod_nodes}
    obs_units = obs_sub["unit"].values
    obs_log_cells = np.log10(obs_sub["cells"].values.astype(float) + 1.0)
    obs_log_umi = np.log10(obs_sub["total_umi"].values.astype(float) + 1.0)
    X_sub_csc = X_sub.tocsc() if sp.issparse(X_sub) else X_sub

    # Precompute gene expression mean per node (for two-sided decile matching in G-41!)
    node_gene_mean = {}
    for nd, idxs in node_pb_idx.items():
        if sp.issparse(X_sub):
            node_gene_mean[nd] = np.asarray(X_sub[idxs].mean(axis=0)).ravel()
        else:
            node_gene_mean[nd] = X_sub[idxs].mean(axis=0)
    lr_gene_set = set(lres["ligand_complex"].astype(str)) | set(lres["receptor_complex"].astype(str))
    non_lr_gene_idxs = np.array([i for i, g in enumerate(genes) if g not in lr_gene_set], dtype=int)

    def get_expr_vec(row_idxs, gene_complex):
        parts = [g for g in str(gene_complex).split("_") if g in g2i]
        if not parts:
            return None
        mats = []
        for g in parts:
            col = X_sub_csc[row_idxs, g2i[g]]
            mats.append(col.toarray().ravel() if sp.issparse(col) else np.asarray(col).ravel())
        return np.min(np.vstack(mats), axis=0) if len(mats) > 1 else mats[0]

    def g42_covar_corr(s_idx, r_idx, cm_name, lig, rec, do_perm=True, B=400, seed=20261227):
        """Compute G-42 cell-count & UMI covariate-adjusted correlation between min(L,R) and CM activity."""
        u_s = obs_units[s_idx]
        u_r = obs_units[r_idx]
        map_s = {u: i for u, i in zip(u_s, s_idx)}
        map_r = {u: i for u, i in zip(u_r, r_idx)}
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
        # Keep sources with >= 3 units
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
        # Within-source centered ranks (G-42!)
        for c in ["score", "y", "lc_s", "lu_s", "lc_r", "lu_r"]:
            u_df[c + "_r"] = u_df.groupby("src")[c].rank(pct=True) - 0.5
        s_vec = u_df["score_r"].values
        y_vec = u_df["y_r"].values
        rho_raw = float(stats.pearsonr(s_vec, y_vec).statistic) if (s_vec.std() > 0 and y_vec.std() > 0) else 0.0
        # Residualize 4 G-42 covariates from BOTH score and module activity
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
        members = set(cm_members.get(cm, []))
        sub_lr = lres[lres["source"].isin(members) & lres["target"].isin(members)].copy()
        sub_lr["sender_lineage"] = sub_lr["source"].map(node_to_lin)
        sub_lr["receiver_lineage"] = sub_lr["target"].map(node_to_lin)
        # Cross-lineage only
        sub_lr = sub_lr[sub_lr["sender_lineage"] != sub_lr["receiver_lineage"]].copy()
        if len(sub_lr) == 0:
            continue
        sub_lr["is_ecm_non_stromal"] = [is_ecm_non_stromal(l, sl) for l, sl in zip(sub_lr["ligand_complex"], sub_lr["sender_lineage"])]
        sub_lr = sub_lr.sort_values("magnitude_rank", ascending=True).reset_index(drop=True)
        sub_lr["cm"] = cm
        sub_lr["liana_rank_in_cm"] = np.arange(1, len(sub_lr) + 1)

        # Evaluate G-42 covariation + G-41 random gene-null sensitivity on top 40 non-ECM + top 10 ECM consensus axes per CM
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
            rec_out = dict(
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
            )
            mod_lr_rows.append(rec_out)
            if cv is not None and not row["is_ecm_non_stromal"]:
                real_rhos.append(cv["rho_adj_g42"])
                # Draw 10 two-sided expression-decile matched random gene pairs per real axis -> ~300-400 random pairs per CM (G-41)
                lig0 = lig.split("_")[0]
                rec0 = rec.split("_")[0]
                if lig0 in g2i and rec0 in g2i:
                    ms = node_gene_mean[snd]
                    mr = node_gene_mean[rcv]
                    ml_val = ms[g2i[lig0]]
                    mr_val = mr[g2i[rec0]]
                    # Pool within +-15% expression quantile window on non-LR genes
                    s_pool = non_lr_gene_idxs[np.abs(ms[non_lr_gene_idxs] - ml_val) <= max(0.15, 0.25 * ml_val)]
                    r_pool = non_lr_gene_idxs[np.abs(mr[non_lr_gene_idxs] - mr_val) <= max(0.15, 0.25 * mr_val)]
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
            q95_abs_null = float(np.quantile(np.abs(nr_arr), 0.95))
            q95_pos_null = float(np.quantile(nr_arr, 0.95))
            med_real = float(np.median(rr_arr))
            med_null = float(np.median(nr_arr))
            mwu_p = float(stats.mannwhitneyu(rr_arr, nr_arr, alternative="greater").pvalue)
            n_above_q95 = int(np.sum(rr_arr > q95_pos_null))
        else:
            q95_abs_null = q95_pos_null = med_real = med_null = mwu_p = np.nan
            n_above_q95 = 0
        mod_g41_summary.append(dict(
            cm=cm, n_liana_cross_lineage_total=len(sub_lr),
            n_liana_sig_mag05=int((sub_lr["magnitude_rank"] <= 0.05).sum()),
            n_ecm_non_stromal_in_top50=int(sub_lr.head(50)["is_ecm_non_stromal"].sum()),
            n_eval_real_non_ecm=len(rr_arr), n_eval_random_pairs=len(nr_arr),
            med_rho_real=med_real, med_rho_random=med_null,
            q95_pos_random=q95_pos_null, q95_abs_random=q95_abs_null,
            n_real_above_q95_random=n_above_q95, p_mwu_real_gt_random=mwu_p
        ))

    df_lr = pd.DataFrame(mod_lr_rows)
    if len(df_lr):
        df_lr["q_bh_g42_in_cm"] = np.nan
        for cm, g in df_lr.groupby("cm"):
            df_lr.loc[g.index, "q_bh_g42_in_cm"] = bh_fdr(g["p_perm_g42"].values)
    df_lr.to_csv(OUT_DIR / "c2_liana_consensus_top_axes_all13.tsv", sep="\t", index=False)
    df_g41 = pd.DataFrame(mod_g41_summary)
    df_g41.to_csv(OUT_DIR / "c2_liana_g41_random_null_sensitivity_all13.tsv", sep="\t", index=False)
    print("[C2] LIANA+ G-41 sensitivity summary:\n" + df_g41.to_string(index=False), flush=True)


def main():
    t0 = time.time()
    act, units, cm_cols = run_c1_pan_cancer_biology()
    run_c2_liana_consensus(act, units, cm_cols)
    receipt = dict(status="COMPLETE", elapsed_sec=round(time.time() - t0, 1))
    (OUT_DIR / "COMPLETED_C1_C2.json").write_text(json.dumps(receipt, indent=2))
    print(f"[TrackC C1+C2] DONE in {receipt['elapsed_sec']}s.", flush=True)


if __name__ == "__main__":
    main()
