#!/usr/bin/env python3
"""Comprehensive P0/P1/P2 gap-verification audit for ICI Atlas v2 (Option A + Stage 6)
aligned with GUARDRAILS (G-01..G-40) and Atlas31 L4 v1.4 (ADR-0009).

Strictly read-only on all prior runs. Exports ONLY sanitized aggregate tables (zero patient IDs, zero cell rows).
Usage:
  70_p0_p2_full_audit.py RUN_DIR PREP_DIR OUT_DIR
"""
import argparse, json, os, re, time
from pathlib import Path

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad

# Expanded G-35 stress / chaperone / IEG / cell-cycle / technical / sex blacklist
G35_STRESS_REGEX = re.compile(
    r"^(HSP[ABDEH]|HSP90|DNAJ[ABC]|BAG3$|HSPA|HSPB|HSPD1$|HSPE1$|HSPH1$|SERPINH1$|STIP1$|CRYAB$|"
    r"FOS$|FOSB$|FOSL[12]$|JUN$|JUNB$|JUND$|IER[235]$|EGR[1234]$|ATF3$|DUSP1$|NR4A[123]$|"
    r"KLF[246]$|ZFP36|UB[BC]$|SOCS3$|BTG[12]$|CHORDC1$|CACYBP$|GADD45[ABG]$|PPP1R15A$|NFKBIA$|TNFAIP3$|RHOB$|CREM$|LMNA$)"
)
G35_CC_CORE = {
    "MCM5","PCNA","TYMS","FEN1","MCM2","MCM4","RRM1","UNG","GINS2","MCM6","CDCA7","DTL","PRIM1",
    "UHRF1","MLF1IP","CENPU","HELLS","RFC2","RPA2","NASP","RAD51AP1","GMNN","WDR76","SLBP","CCNE2",
    "UBR7","POLD3","MSH2","ATAD2","RAD51","RRM2","CDC45","CDC6","EXO1","TIPIN","DSCC1","BLM",
    "CASP8AP2","USP1","CLSPN","POLA1","CHAF1B","BRIP1","E2F8","HMGB2","CDK1","NUSAP1","UBE2C",
    "BIRC5","TPX2","TOP2A","NDC80","CKS2","NUF2","CKS1B","MKI67","TMPO","CENPF","TACC3","FAM64A",
    "PIMREG","SMC4","CCNB2","CKAP2L","CKAP2","AURKB","BUB1","KIF11","ANP32E","TUBB4B","GTSE1",
    "KIF20B","HJURP","CDCA3","HN1","JPT1","CDC20","TTK","CDC25C","KIF2C","RANGAP1","NCAPD2",
    "DLGAP5","CDCA2","CDCA8","ECT2","KIF23","HMMR","AURKA","PSRC1","ANLN","LBR","CKAP5","CENPE",
    "CTCF","NEK2","G2E3","GAS2L3","CBX5","CENPA","STMN1","CCNB1","CCNA2","ASPM","PTTG1","TUBA1B",
    "TUBB","H2AFZ","H2AZ1","HMGB1","PCNA","CDK2","CDK4","CCND1","CCND2","CCND3","E2F1","MYBL2",
    "FOXM1","PLK1","BUB1B","MAD2L1","ZWINT","KIF4A","KIF15","KIF22","KNL1","PRC1","RACGAP1",
    "TK1","DHFR","DUT","ESCO2","FANCI","KIF14","MELK","NCAPG","NCAPH","OIP5","PBK","SHCBP1","SPC25","TRIP13","UHRF1"
}
G35_TECH_REGEX = re.compile(r"^(MT-|RP[SL]\d|TR[ABDG][VDJC]|IG[HKL][VDJC]|HB[ABDEGMQZ]\d?$|MALAT1$|NEAT1$|ERCC-)")
G35_SEX = {"XIST","TSIX","DDX3Y","UTY","KDM5D","EIF1AY","USP9Y","ZFY","RPS4Y1","NLGN4Y","KDM6A","RPS4X","EIF1AX"}


def inv_simpson(counts_arr):
    s = float(np.sum(counts_arr))
    if s <= 0:
        return 0.0
    p = counts_arr / s
    return float(1.0 / np.sum(p * p))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run_dir")
    ap.add_argument("prep_dir")
    ap.add_argument("out_dir")
    a = ap.parse_args()

    t0 = time.time()
    run = Path(a.run_dir)
    prep = Path(a.prep_dir)
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    say = lambda *m: print(f"[{time.time()-t0:6.1f}s]", *m, flush=True)

    # ---- Load cell_scope_v3 + merged fine atlas ----
    sc_path = run / "cell_scope_v3_private.tsv.gz"
    sc_hdr = set(pd.read_csv(sc_path, sep="\t", nrows=0).columns)
    want_sc = [
        "cell_uid", "source", "shard", "library_key", "pointer", "n_genes", "total_counts",
        "pct_mt_13", "doublet_score", "doublet_call_v3", "doublet_call_0p20",
        "v1_residual_doublet", "decontx_contam", "decontx_status", "fail_ambient_high_contam",
        "patient_key", "patient_verified", "reconciliation_applied", "anatomical_site_verified",
        "capture_scope", "capture_verified", "timepoint", "timepoint_verified",
        "ici_administered_before_sample", "treatment_or_group", "stage_verified",
        "response", "response_verified", "tissue", "tissue_class", "author_major", "author_fine", "scope"
    ]
    C = pd.read_csv(
        sc_path, sep="\t", dtype={"cell_uid": str}, keep_default_na=False, na_values=[""],
        usecols=[c for c in want_sc if c in sc_hdr], low_memory=False
    )
    C = C[C["scope"].ne("excluded")].copy()
    C.index = (C["source"] + "::" + C["shard"] + "::" + C["cell_uid"]).to_numpy()

    M = pd.read_csv(
        run / "stage6_fine" / "merged_atlas_v1" / "cell_atlas_fine_private.tsv.gz",
        sep="\t", index_col=0, low_memory=False
    )
    assert len(C) == len(M), f"Row mismatch: scope={len(C)} vs merged={len(M)}"
    C = C.join(M[["final_broad", "L1_broad", "L2_compartment", "L3_state", "confidence", "stability_tier", "loso_passed", "label_source"]], how="inner")
    say("Loaded merged atlas + scope:", len(C), "cells")

    # =========================================================================
    # P0-1: Per-patient treatment arm, timepoint, response, pairing & overlap
    # =========================================================================
    say("=== P0-1: Clinical / treatment / timepoint / response audit ===")
    p01_rows = []
    pat_sets = {}
    for src, d in C.groupby("source", sort=True):
        pv = d["patient_verified"].astype(str).str.lower().isin({"true", "1", "1.0"})
        pats = sorted(set(d.loc[pv, "patient_key"].dropna().astype(str)))
        # bare patient suffix for cross-cohort overlap check
        pat_sets[src] = {p.split("::")[-1] for p in pats if p and not p.endswith("unmatched")}
        def top_vals(col, lim=8):
            if col not in d.columns:
                return ""
            vc = d[col].fillna("").astype(str).replace("", "<empty>").value_counts()
            return "; ".join(f"{k}({v})" for k, v in list(vc.items())[:lim])
        # Count distinct patients per treatment_or_group & response_verified/response
        n_pat_tot = int(d["patient_key"].nunique())
        n_pat_ver = int(d.loc[pv, "patient_key"].nunique())
        n_pat_trt = int(d.loc[d["treatment_or_group"].fillna("").astype(str).ne(""), "patient_key"].nunique())
        n_pat_ici_flag = int(d.loc[d["ici_administered_before_sample"].fillna("").astype(str).ne(""), "patient_key"].nunique())
        n_pat_resp_raw = int(d.loc[d["response"].fillna("").astype(str).ne(""), "patient_key"].nunique())
        n_pat_resp_ver = int(d.loc[d["response_verified"].fillna("").astype(str).ne(""), "patient_key"].nunique())
        n_pat_tp_raw = int(d.loc[d["timepoint"].fillna("").astype(str).ne(""), "patient_key"].nunique())
        n_pat_tp_ver = int(d.loc[d["timepoint_verified"].fillna("").astype(str).ne(""), "patient_key"].nunique())
        # Check if any patient has multiple conflicting response or treatment_or_group values
        pat_g = d[pv].groupby("patient_key")
        multi_resp = int((pat_g["response"].nunique() > 1).sum()) if len(d[pv]) else 0
        multi_trt = int((pat_g["treatment_or_group"].nunique() > 1).sum()) if len(d[pv]) else 0
        p01_rows.append(dict(
            source=src,
            cells=int(len(d)),
            n_pat_total=n_pat_tot,
            n_pat_verified=n_pat_ver,
            n_pat_with_treatment_field=n_pat_trt,
            n_pat_with_ici_flag=n_pat_ici_flag,
            n_pat_with_tp_raw=n_pat_tp_raw,
            n_pat_with_tp_ver=n_pat_tp_ver,
            n_pat_with_resp_raw=n_pat_resp_raw,
            n_pat_with_resp_ver=n_pat_resp_ver,
            pat_multi_resp=multi_resp,
            pat_multi_trt=multi_trt,
            treatment_vals=top_vals("treatment_or_group", 6),
            ici_before_vals=top_vals("ici_administered_before_sample", 4),
            tp_raw_vals=top_vals("timepoint", 6),
            tp_ver_vals=top_vals("timepoint_verified", 6),
            resp_raw_vals=top_vals("response", 5),
            resp_ver_vals=top_vals("response_verified", 5),
            tissue_class_vals=top_vals("tissue_class", 5),
            capture_vals=top_vals("capture_scope", 4),
        ))
    p01_df = pd.DataFrame(p01_rows)
    p01_df.to_csv(out / "p0_1_clinical_reconciliation_audit.tsv", sep="\t", index=False)

    # Check raw patient-ID suffix overlaps across all cohort pairs (esp. GSE266919 vs GSE169246)
    ov_rows = []
    srcs_sorted = sorted(pat_sets.keys())
    for i, s1 in enumerate(srcs_sorted):
        for s2 in srcs_sorted[i+1:]:
            inter = sorted(pat_sets[s1] & pat_sets[s2])
            if inter:
                ov_rows.append(dict(source_a=s1, source_b=s2, n_shared_id_suffixes=len(inter), example_count_a=len(pat_sets[s1]), example_count_b=len(pat_sets[s2])))
    pd.DataFrame(ov_rows).to_csv(out / "p0_1_patient_id_suffix_overlap.tsv", sep="\t", index=False)
    say("P0-1 done; ID suffix overlap pairs:", len(ov_rows))

    # =========================================================================
    # P0-2: Gene measurement masks & zero-fill impact (G-33)
    # =========================================================================
    say("=== P0-2: Gene measurement mask & zero-fill audit ===")
    m_shard = pd.read_csv(run / "tables" / "panel_v2_measured_in_shard.tsv.gz", sep="\t", index_col=0)
    m_src = pd.read_csv(run / "tables" / "panel_v2_measured_in_source.tsv.gz", sep="\t", index_col=0)
    panel = pd.read_csv(prep / "v2_candidate" / "tables" / "gene_panel_v2.tsv", sep="\t")
    id_to_sym = dict(zip(panel["stable_gene_id"].astype(str), panel["gene_symbol"].astype(str)))
    sym_to_id = {}
    for gid, gsym in zip(panel["stable_gene_id"].astype(str), panel["gene_symbol"].astype(str)):
        if gsym not in sym_to_id:
            sym_to_id[gsym] = gid

    # Align masks to gene_symbol
    shard_cols = list(m_shard.columns)
    src_cols = list(m_src.columns)
    n_sh_meas = m_shard.sum(axis=1)
    n_sr_meas = m_src.sum(axis=1)

    # Compute exact cell-weighted measurement fraction across 4.76M admitted cells per gene
    ptr_counts = C["pointer"].value_counts()
    # Map m_shard columns (which are pointer names) to cell counts
    ptr_weights = np.array([ptr_counts.get(col, 0) for col in shard_cols], dtype=float)
    total_w = float(ptr_weights.sum())
    cell_meas_frac = (m_shard.to_numpy(dtype=float) @ ptr_weights) / max(total_w, 1.0)
    mask_summary = pd.DataFrame({
        "stable_gene_id": m_shard.index.astype(str),
        "gene_symbol": [id_to_sym.get(g, g) for g in m_shard.index.astype(str)],
        "n_shards_measured": n_sh_meas.to_numpy(dtype=int),
        "n_shards_total": len(shard_cols),
        "n_sources_measured": n_sr_meas.reindex(m_shard.index).fillna(0).to_numpy(dtype=int),
        "n_sources_total": len(src_cols),
        "cell_measured_frac": np.round(cell_meas_frac, 5),
    })
    mask_summary.to_csv(out / "p0_2_panel_gene_measurement_summary.tsv", sep="\t", index=False)

    # Audit lineage_specs.json markers + continuous program genes against measurement masks!
    specs = json.loads((run / "scripts" / "stage6_hardened" / "lineage_specs.json").read_text())
    ms_by_sym = mask_summary.drop_duplicates("gene_symbol").set_index("gene_symbol")
    m_src_sym = m_src.copy()
    m_src_sym.index = [id_to_sym.get(g, g) for g in m_src_sym.index.astype(str)]
    m_src_sym = m_src_sym[~m_src_sym.index.duplicated(keep="first")]

    m_shard_sym = m_shard.copy()
    m_shard_sym.index = [id_to_sym.get(g, g) for g in m_shard_sym.index.astype(str)]
    m_shard_sym = m_shard_sym[~m_shard_sym.index.duplicated(keep="first")]

    p02_gene_rows = []
    for lin, spc in specs.items():
        # Check whether counts_<lineage>.h5ad has varm masks
        lin_h5 = ad.read_h5ad(run / "stage6_fine" / f"v4_{lin}" / "assemble" / f"counts_{lin}.h5ad", backed="r")
        has_varm_mask = ("measured_in_shard" in lin_h5.varm.keys())
        # Lineage-specific cell weights per pointer
        lin_cells = C[C["label_source"].eq(f"fine_{lin}")]
        l_pw = np.array([lin_cells["pointer"].value_counts().get(col, 0) for col in shard_cols], dtype=float)
        l_tot = max(float(l_pw.sum()), 1.0)
        prog_set = {g for gs in spc["continuous_programs"].values() for g in gs}
        all_gs = sorted(set(spc["markers"]) | prog_set)
        for g in all_gs:
            if g in m_shard_sym.index:
                sh_vec = m_shard_sym.loc[g].to_numpy(dtype=float)
                sr_vec = m_src_sym.loc[g]
                unmeas_srcs = [s for s in src_cols if sr_vec[s] == 0]
                lin_frac = float((sh_vec @ l_pw) / l_tot)
                n_sh = int(sh_vec.sum())
                n_sr = int(sr_vec.sum())
            else:
                unmeas_srcs = ["NOT_IN_PANEL"]
                lin_frac, n_sh, n_sr = 0.0, 0, 0
            if n_sh < len(shard_cols) or n_sr < len(src_cols):
                p02_gene_rows.append(dict(
                    lineage=lin, gene=g,
                    is_marker=(g in spc["markers"]),
                    is_program=(g in prog_set),
                    n_shards_measured=n_sh,
                    n_sources_measured=n_sr,
                    lineage_cell_measured_frac=round(lin_frac, 5),
                    unmeasured_sources=",".join(unmeas_srcs),
                    h5ad_has_mask=has_varm_mask,
                ))
    p02_g_df = pd.DataFrame(p02_gene_rows)
    p02_g_df.to_csv(out / "p0_2_unmeasured_markers_and_programs.tsv", sep="\t", index=False)

    # Quantify raw vs mask-corrected detection rates across biological states for ANY unmeasured marker!
    p02_impact_rows = []
    if len(p02_g_df):
        for lin, subg in p02_g_df.groupby("lineage"):
            gs = sorted(subg["gene"].unique())
            lin_h5 = ad.read_h5ad(run / "stage6_fine" / f"v4_{lin}" / "assemble" / f"counts_{lin}.h5ad", backed="r")
            vsym = pd.Index(lin_h5.var["gene_symbol"].astype(str))
            present_gs = [g for g in gs if g in vsym]
            if not present_gs:
                continue
            cidx = np.array([int(np.flatnonzero(vsym == g)[0]) for g in present_gs], dtype=np.int32)
            obs_names = lin_h5.obs_names
            st_arr = C["L3_state"].reindex(obs_names).fillna("").astype(str).to_numpy()
            ptr_arr = C["pointer"].reindex(obs_names).fillna("").astype(str).to_numpy()
            ptr_to_col = {col: j for j, col in enumerate(shard_cols)}
            p_codes = np.array([ptr_to_col.get(p, -1) for p in ptr_arr], dtype=np.int32)
            # Load only those few columns
            M_sub = sp.vstack([sp.csr_matrix(lin_h5.X[s:min(lin_h5.n_obs, s+400000)])[:, cidx] for s in range(0, lin_h5.n_obs, 400000)], format="csc")
            for k, g in enumerate(present_gs):
                det = np.asarray((M_sub[:, k] > 0).todense()).ravel()
                meas_by_col = m_shard_sym.loc[g].to_numpy(dtype=bool)
                is_meas = np.where(p_codes >= 0, meas_by_col[np.maximum(p_codes, 0)], False)
                for st in sorted(pd.unique(st_arr)):
                    if not st or st.startswith(("Contam", "Unresolved")):
                        continue
                    ms = st_arr == st
                    n_all = int(ms.sum())
                    n_m = int((ms & is_meas).sum())
                    raw_r = float(det[ms].mean()) if n_all else np.nan
                    cor_r = float(det[ms & is_meas].mean()) if n_m else np.nan
                    diff = abs(cor_r - raw_r) if (not np.isnan(raw_r) and not np.isnan(cor_r)) else np.nan
                    if diff >= 0.01 or (n_m < n_all * 0.90):
                        p02_impact_rows.append(dict(
                            lineage=lin, gene=g, state=st, n_cells=n_all, n_measured=n_m,
                            frac_measured=round(n_m / max(n_all, 1), 4),
                            raw_det_rate=round(raw_r, 4), mask_corrected_det_rate=round(cor_r, 4),
                            abs_diff=round(diff, 4) if not np.isnan(diff) else np.nan,
                        ))
    p02_imp_df = pd.DataFrame(p02_impact_rows)
    if len(p02_imp_df):
        p02_imp_df = p02_imp_df.sort_values("abs_diff", ascending=False)
    p02_imp_df.to_csv(out / "p0_2_zerofill_detection_impact.tsv", sep="\t", index=False)
    say("P0-2 done; unmeasured panel genes:", int((mask_summary["n_shards_measured"] < len(shard_cols)).sum()),
        "affected marker/prog entries:", len(p02_g_df), "state impact rows (>=1% diff or <90% meas):", len(p02_imp_df))

    # =========================================================================
    # P0-3: Doublets, Ambient RNA, Mixed Lineages & G-35 HVG Stress/CC Audit
    # =========================================================================
    say("=== P0-3: Doublet, Ambient RNA, Mixed-Lineage & G-35 HVG audit ===")
    v1_res = C["v1_residual_doublet"].astype(str).str.lower().isin({"true", "1", "1.0"}) if "v1_residual_doublet" in C.columns else pd.Series(False, index=C.index)
    C["v1_res_dbl"] = v1_res
    C["dbl_0p20"] = C["doublet_call_0p20"].astype(str).str.lower().isin({"true", "1", "1.0"})
    for num_c in ("n_genes", "total_counts", "pct_mt_13", "doublet_score", "decontx_contam"):
        C[num_c] = pd.to_numeric(C[num_c], errors="coerce")

    qc_rows = []
    for (lsrc, st), d in C.groupby(["label_source", "L3_state"], sort=True):
        s_vc = d["source"].value_counts()
        top_src = str(s_vc.index[0])
        top_frac = float(s_vc.iloc[0] / len(d))
        neff = inv_simpson(s_vc.to_numpy(dtype=float))
        qc_rows.append(dict(
            label_source=lsrc,
            L2_compartment=str(d["L2_compartment"].iloc[0]),
            L3_state=st,
            stability_tier=str(d["stability_tier"].iloc[0]),
            cells=int(len(d)),
            n_sources_ge50=int((s_vc >= 50).sum()),
            top_source=top_src,
            top_source_frac=round(top_frac, 4),
            flag_singlesource_0p50=(top_frac >= 0.50),
            n_eff_sources=round(neff, 2),
            med_genes=round(float(d["n_genes"].median()), 1),
            med_mt13=round(float(d["pct_mt_13"].median()), 2),
            med_decontx=round(float(d["decontx_contam"].median()), 4),
            p90_decontx=round(float(d["decontx_contam"].quantile(0.90)), 4),
            med_dbl_score=round(float(d["doublet_score"].median()), 4),
            frac_dbl_0p20=round(float(d["dbl_0p20"].mean()), 4),
            n_v1_residual_doublet=int(d["v1_res_dbl"].sum()),
        ))
    qc_df = pd.DataFrame(qc_rows).sort_values(["label_source", "cells"], ascending=[True, False])
    qc_df.to_csv(out / "p0_3_state_qc_and_source_bias_audit.tsv", sep="\t", index=False)

    # G-35 HVG blacklist audit across broad + 5 lineages
    hvg_rows = []
    broad_h5 = ad.read_h5ad(run / "counts_hvg_v3.h5ad", backed="r")
    hvg_sets = {"broad_v3": broad_h5.var.loc[broad_h5.var["hvg"].to_numpy(), "gene_symbol"].astype(str).tolist()}
    for lin in ("endothelial", "stromal", "b_plasma", "myeloid", "t_nk"):
        dfh = pd.read_csv(run / "stage6_fine" / f"v4_{lin}" / "assemble" / f"hvg_{lin}.tsv", sep="\t")
        hvg_sets[lin] = dfh["gene_symbol"].astype(str).tolist()
    for name, gs in hvg_sets.items():
        st_hits = sorted([g for g in gs if G35_STRESS_REGEX.match(g)])
        cc_hits = sorted([g for g in gs if g in G35_CC_CORE])
        tc_hits = sorted([g for g in gs if G35_TECH_REGEX.match(g)])
        sx_hits = sorted([g for g in gs if g in G35_SEX])
        # Also check how many HVGs are unmeasured in >=1 shard
        unm_hits = sorted([g for g in gs if (g in ms_by_sym.index and ms_by_sym.loc[g, "n_shards_measured"] < len(shard_cols))])
        hvg_rows.append(dict(
            model=name, n_hvg=len(gs),
            n_stress_ieg=len(st_hits), stress_ieg_genes=",".join(st_hits[:20]),
            n_cell_cycle=len(cc_hits), cc_genes=",".join(cc_hits[:20]),
            n_tech=len(tc_hits), tech_genes=",".join(tc_hits[:20]),
            n_sex=len(sx_hits), sex_genes=",".join(sx_hits[:20]),
            n_hvg_unmeasured_any_shard=len(unm_hits),
        ))
    hvg_df = pd.DataFrame(hvg_rows)
    hvg_df.to_csv(out / "p0_3_g35_hvg_leakage_audit.tsv", sep="\t", index=False)

    # Cross-lineage contamination positivity across all 63 biological states (G-36)
    cross_rows = []
    for lin, spc in specs.items():
        cg = spc.get("contam_groups", {})
        c_genes = sorted({g for gs in cg.values() for g in gs})
        lin_h5 = ad.read_h5ad(run / "stage6_fine" / f"v4_{lin}" / "assemble" / f"counts_{lin}.h5ad", backed="r")
        vsym = pd.Index(lin_h5.var["gene_symbol"].astype(str))
        present = [g for g in c_genes if g in vsym]
        cidx = np.array([int(np.flatnonzero(vsym == g)[0]) for g in present], dtype=np.int32)
        st_arr = C["L3_state"].reindex(lin_h5.obs_names).fillna("").astype(str).to_numpy()
        M_sub = sp.vstack([sp.csr_matrix(lin_h5.X[s:min(lin_h5.n_obs, s+400000)])[:, cidx] for s in range(0, lin_h5.n_obs, 400000)], format="csr")
        for st in sorted(pd.unique(st_arr)):
            if not st or st.startswith(("Contam", "Unresolved")):
                continue
            ms = st_arr == st
            det_vec = np.asarray((M_sub[ms] > 0).mean(axis=0)).ravel()
            row = dict(lineage=lin, state=st, cells=int(ms.sum()))
            hi_hits = []
            for g, dv in zip(present, det_vec):
                if dv >= 0.15:
                    hi_hits.append(f"{g}:{dv:.2f}")
            row["cross_markers_ge15pct"] = "; ".join(hi_hits)
            row["max_cross_det"] = round(float(det_vec.max()), 4) if len(det_vec) else 0.0
            cross_rows.append(row)
    pd.DataFrame(cross_rows).sort_values("max_cross_det", ascending=False).to_csv(out / "p0_3_cross_lineage_positivity_audit.tsv", sep="\t", index=False)
    say("P0-3 done")

    # =========================================================================
    # P1-1: Benchmark label discrepancy audit (legacy broad_lineage vs v3/Stage6)
    # =========================================================================
    say("=== P1-1: scIB benchmark label discrepancy audit ===")
    bm_cells = pd.read_csv(run / "benchmark_v3" / "cells_private.tsv.gz", sep="\t", index_col=0, dtype=str)
    bm_cells = bm_cells.join(C[["final_broad", "L2_compartment", "L3_state", "stability_tier"]], how="left")
    bm_cells["L1_rescued"] = bm_cells["final_broad"].astype(str)
    bm_cells.loc[bm_cells["L2_compartment"].isin(["NK", "ILC"]), "L1_rescued"] = "NK"
    bm_agree_v3 = float((bm_cells["broad_lineage"] == bm_cells["final_broad"]).mean())
    bm_agree_s6 = float((bm_cells["broad_lineage"] == bm_cells["L1_rescued"]).mean())
    bm_qc_frac = float((bm_cells["stability_tier"] == "qc_flag").mean())
    pd.crosstab(bm_cells["broad_lineage"], bm_cells["L1_rescued"]).to_csv(out / "p1_1_benchmark_old_vs_new_broad_crosstab.tsv", sep="\t")
    say(f"P1-1 benchmark subsample n={len(bm_cells)}: legacy vs v3={bm_agree_v3:.4f}, legacy vs Stage6_rescued={bm_agree_s6:.4f}, qc_flag_in_bm={bm_qc_frac:.4f}")

    # =========================================================================
    # P1-2 & P2: Per-cluster G-18 source bias (>=0.50) & Myeloid DC G-36/G-37
    # =========================================================================
    say("=== P1-2 / P1-4 / P2: Cluster-level G-18 source bias & Myeloid DC audit ===")
    cl_bias_rows = []
    for lin, key in (("endothelial", "leiden_r2.5"), ("stromal", "leiden_r2.5"), ("b_plasma", "leiden_r2.5"), ("myeloid", "leiden_r2.5"), ("t_nk", "leiden_r2")):
        df_cl = pd.read_csv(run / "stage6_fine" / f"v4_{lin}" / "clusters" / f"cluster_by_source_{key}.tsv", sep="\t", index_col=0)
        df_lab = pd.read_csv(run / "stage6_fine" / f"v4_{lin}" / "labels_v1" / "cluster_labels.tsv", sep="\t").set_index("cluster")
        for cl_id, row in df_cl.iterrows():
            tot = int(row.sum())
            if tot == 0:
                continue
            top_s = str(row.idxmax())
            top_f = float(row.max() / tot)
            lab = str(df_lab.loc[int(cl_id), "label"]) if int(cl_id) in df_lab.index else "NA"
            cl_bias_rows.append(dict(
                lineage=lin, key=key, cluster=int(cl_id), fine_label=lab, cells=tot,
                top_source=top_s, top_source_frac=round(top_f, 4),
                flag_g18_ge50=(top_f >= 0.50),
                n_eff_sources=round(inv_simpson(row.to_numpy(dtype=float)), 2),
                n_sources_ge50=int((row >= 50).sum()),
            ))
    cl_bias_df = pd.DataFrame(cl_bias_rows)
    cl_bias_df.to_csv(out / "p2_cluster_source_bias_g18.tsv", sep="\t", index=False)

    # Myeloid DC G-36/G-37 check: check every myeloid cluster's absolute positivity of CD1C/FCER1A/CLEC10A/CLEC9A/LAMP3/LILRA4/CD14/C1QA/SPP1
    mye_mk = pd.read_csv(run / "stage6_fine" / "v4_myeloid" / "clusters" / "cluster_marker_detection_leiden_r2.5.tsv", sep="\t", index_col=0)
    mye_mk.index = mye_mk.index.astype(int)
    mye_lab = pd.read_csv(run / "stage6_fine" / "v4_myeloid" / "labels_v1" / "cluster_labels.tsv", sep="\t").set_index("cluster")
    mye_lab.index = mye_lab.index.astype(int)
    mye_rv = pd.read_csv(run / "stage6_fine" / "v4_myeloid" / "clusters" / "cluster_review_leiden_r2.5.tsv", sep="\t").set_index("cluster")
    mye_rv.index = mye_rv.index.astype(int)
    dc_cols = [c for c in ["CD1C", "FCER1A", "CLEC10A", "CLEC9A", "XCR1", "LAMP3", "CCR7", "LILRA4", "CD14", "VCAN", "C1QA", "SPP1", "CD68", "CSF3R"] if c in mye_mk.columns]
    mye_dc = mye_rv[["cells"]].join(mye_lab[["label", "confidence"]]).join(mye_mk[dc_cols])
    mye_dc_flag = mye_dc[(mye_dc["CD1C"] >= 0.20) | (mye_dc["FCER1A"] >= 0.20) | (mye_dc["CLEC10A"] >= 0.35) | (mye_dc["CLEC9A"] >= 0.20) | (mye_dc["LAMP3"] >= 0.25) | (mye_dc["LILRA4"] >= 0.20)]
    mye_dc_flag.round(3).to_csv(out / "p1_2_myeloid_dc_absolute_positivity_g36.tsv", sep="\t")

    # Stromal CAF_ap check (HLA-DRA, CD74, SLPI)
    str_mk = pd.read_csv(run / "stage6_fine" / "v4_stromal" / "clusters" / "cluster_marker_detection_leiden_r2.5.tsv", sep="\t", index_col=0)
    str_mk.index = str_mk.index.astype(int)
    str_lab = pd.read_csv(run / "stage6_fine" / "v4_stromal" / "labels_v1" / "cluster_labels.tsv", sep="\t").set_index("cluster")
    str_lab.index = str_lab.index.astype(int)
    str_rv = pd.read_csv(run / "stage6_fine" / "v4_stromal" / "clusters" / "cluster_review_leiden_r2.5.tsv", sep="\t").set_index("cluster")
    str_rv.index = str_rv.index.astype(int)
    ap_cols = [c for c in ["COL1A1", "DCN", "HLA-DRA", "CD74", "SLPI", "PTPRC", "POSTN", "PI16", "CXCL14", "CCL19", "MYH11", "NOTCH3"] if c in str_mk.columns]
    str_ap = str_rv[["cells"]].join(str_lab[["label", "confidence"]]).join(str_mk[ap_cols])
    str_ap[(str_ap["HLA-DRA"] >= 0.30) & (str_ap["CD74"] >= 0.50)].round(3).to_csv(out / "p1_4_stromal_caf_ap_candidates.tsv", sep="\t")

    # =========================================================================
    # P1-3: T/NK identity purity & collapsed identity-layer Harmony stability
    # =========================================================================
    say("=== P1-3: T/NK identity layer vs continuous state audit ===")
    tnk_h5 = ad.read_h5ad(run / "stage6_fine" / "v4_t_nk" / "assemble" / "counts_t_nk.h5ad", backed="r")
    tsym = pd.Index(tnk_h5.var["gene_symbol"].astype(str))
    id_genes = ["CD3D", "CD3E", "CD4", "CD40LG", "CD8A", "CD8B", "FOXP3", "IL2RA", "SLC4A10", "KLRB1", "TRDC", "TRDV1", "TYROBP", "FCGR3A", "XCL1", "KLRC1", "KIT", "ISG15", "MKI67", "HSPA1A"]
    id_idx = np.array([int(np.flatnonzero(tsym == g)[0]) for g in id_genes], dtype=np.int32)
    t_obs = tnk_h5.obs_names
    t_st = C["L3_state"].reindex(t_obs).astype(str).to_numpy()
    t_comp = C["L2_compartment"].reindex(t_obs).astype(str).to_numpy()
    M_id = sp.vstack([sp.csr_matrix(tnk_h5.X[s:min(tnk_h5.n_obs, s+400000)])[:, id_idx] for s in range(0, tnk_h5.n_obs, 400000)], format="csc")
    # Compute single-cell CD4 vs CD8 co-expression & purity per T/NK biological state
    i_cd4, i_cd8a, i_cd8b = id_genes.index("CD4"), id_genes.index("CD8A"), id_genes.index("CD8B")
    cd4_pos = (M_id[:, i_cd4].toarray().ravel() > 0)
    cd8_pos = (M_id[:, i_cd8a].toarray().ravel() > 0) | (M_id[:, i_cd8b].toarray().ravel() > 0)
    M_id = M_id.tocsr()
    tnk_id_rows = []
    for st in sorted(pd.unique(t_st)):
        if st.startswith(("Contam", "Unresolved")):
            continue
        ms = t_st == st
        n = int(ms.sum())
        c4_only = float((cd4_pos[ms] & ~cd8_pos[ms]).mean())
        c8_only = float((cd8_pos[ms] & ~cd4_pos[ms]).mean())
        dp = float((cd4_pos[ms] & cd8_pos[ms]).mean())
        dn = float((~cd4_pos[ms] & ~cd8_pos[ms]).mean())
        det_all = np.asarray((M_id[ms] > 0).mean(axis=0)).ravel()
        row = dict(
            state=st, L2_compartment=str(t_comp[ms][0]), cells=n,
            cd4_only=round(c4_only, 4), cd8_only=round(c8_only, 4),
            cd4_cd8_dp=round(dp, 4), cd4_cd8_dn=round(dn, 4),
            cd4_vs_cd8_ratio=round(c4_only / max(c4_only + c8_only, 1e-6), 4),
        )
        for g, dv in zip(id_genes, det_all):
            row[g] = round(float(dv), 3)
        tnk_id_rows.append(row)
    pd.DataFrame(tnk_id_rows).sort_values(["L2_compartment", "cells"], ascending=[True, False]).to_csv(out / "p1_3_tnk_identity_purity_audit.tsv", sep="\t", index=False)

    # Also test collapsed L2_identity recall against Harmony alt_leiden_r2!
    harm_tnk = pd.read_csv(run / "stage6_fine" / "v4_t_nk" / "clusters_alt_harmony" / "cell_t_nk_clusters_private.tsv.gz",
                           sep="\t", index_col=0, usecols=lambda c: c in ("", "Unnamed: 0", "leiden_r2", "leiden_r3"))
    harm_tnk = harm_tnk.reindex(t_obs)
    # Collapse biological states into coarse identity layer (CD4_conv, Treg, CD8, MAIT, NK, ILC, Mixed_or_State)
    comp_map_coarse = {
        "CD4": "CD4_conv", "Treg": "CD4_Treg", "CD8": "CD8", "MAIT": "MAIT",
        "NK": "NK", "ILC": "ILC", "T_memory": "Mixed_T_state", "T_ISG": "Mixed_T_state",
        "Prolif": "Mixed_T_state", "contamination": "QC", "unresolved": "QC"
    }
    coarse = pd.Series(t_comp, index=t_obs).map(comp_map_coarse).fillna("QC")
    l2_rec_rows = []
    for hkey in ("leiden_r2", "leiden_r3"):
        d_h = pd.DataFrame({"cl": harm_tnk[hkey].to_numpy(), "id": coarse.to_numpy()})
        maj = d_h.groupby("cl")["id"].agg(lambda s: s.value_counts().idxmax())
        got = maj.reindex(d_h["cl"]).to_numpy()
        for idl in ("CD4_conv", "CD4_Treg", "CD8", "MAIT", "NK", "ILC", "Mixed_T_state"):
            m = d_h["id"].to_numpy() == idl
            if m.sum() == 0:
                continue
            l2_rec_rows.append(dict(harmony_key=hkey, identity_layer=idl, cells=int(m.sum()), harmony_recall=round(float((got[m] == idl).mean()), 4)))
    pd.DataFrame(l2_rec_rows).to_csv(out / "p1_3_tnk_l2_identity_harmony_recall.tsv", sep="\t", index=False)

    # =========================================================================
    # P1-4: Epithelial_malignant CNV readiness audit (295,671 cells)
    # =========================================================================
    say("=== P1-4: Epithelial CNV readiness audit ===")
    C["unit"] = C["source"] + "|" + C["patient_key"].fillna("unk") + "|" + np.where(C["timepoint_verified"].fillna("").ne(""), C["timepoint_verified"], C["timepoint"].fillna("NA")) + "|" + C["tissue_class"].fillna("unverified")
    epi = C[C["final_broad"].eq("Epithelial_malignant")]
    is_ref = C["label_source"].isin(["fine_t_nk", "fine_myeloid", "fine_b_plasma", "fine_stromal", "fine_endothelial"]) & (~C["stability_tier"].eq("qc_flag"))
    u_epi = epi.groupby("unit").size()
    u_ref = C[is_ref].groupby("unit").size()
    u_meta = epi.groupby("unit").agg(source=("source", "first"), tissue_class=("tissue_class", "first"), scope=("scope", "first"))
    u_tab = u_meta.assign(n_epi=u_epi, n_own_ref=u_ref.reindex(u_meta.index).fillna(0).astype(int))
    epi_rows = []
    for (src, tc), d in u_tab.groupby(["source", "tissue_class"]):
        epi_rows.append(dict(
            source=src, tissue_class=tc,
            epi_cells=int(d["n_epi"].sum()),
            n_units_total=int(len(d)),
            n_units_epi_ge20=int((d["n_epi"] >= 20).sum()),
            n_units_epi_ge20_ownref_ge100=int(((d["n_epi"] >= 20) & (d["n_own_ref"] >= 100)).sum()),
            epi_cells_in_ge20_units=int(d.loc[d["n_epi"] >= 20, "n_epi"].sum()),
        ))
    epi_df = pd.DataFrame(epi_rows).sort_values("epi_cells", ascending=False)
    epi_df.to_csv(out / "p1_4_epithelial_cnv_readiness.tsv", sep="\t", index=False)

    # Top-level JSON summary
    bio_qc = qc_df[(~qc_df["stability_tier"].isin(["qc_flag", "pending", "broad_consensus"]))]
    summary = dict(
        total_cells=int(len(C)),
        p0_1_sources_with_treatment_field=int((p01_df["n_pat_with_treatment_field"] > 0).sum()),
        p0_1_sources_total=int(len(p01_df)),
        p0_1_id_suffix_overlap_pairs=int(len(ov_rows)),
        p0_2_panel_genes_total=int(len(mask_summary)),
        p0_2_panel_genes_unmeasured_any_shard=int((mask_summary["n_shards_measured"] < len(shard_cols)).sum()),
        p0_2_panel_genes_unmeasured_any_source=int((mask_summary["n_sources_measured"] < len(src_cols)).sum()),
        p0_2_marker_or_prog_unmeasured_entries=int(len(p02_g_df)),
        p0_2_state_detection_impact_rows=int(len(p02_imp_df)),
        p0_3_leaked_v1_residual_doublets_total=int(C["v1_res_dbl"].sum()),
        p0_3_leaked_v1_residual_doublets_in_bio=int(C.loc[~C["stability_tier"].eq("qc_flag"), "v1_res_dbl"].sum()),
        p0_3_bio_states_with_g18_singlesource_ge50=int(bio_qc["flag_singlesource_0p50"].sum()),
        p0_3_bio_states_med_decontx_ge15=int((bio_qc["med_decontx"] >= 0.15).sum()),
        p0_3_bio_states_dbl0p20_ge15=int((bio_qc["frac_dbl_0p20"] >= 0.15).sum()),
        p0_3_hvg_g35_stress_hits={r["model"]: int(r["n_stress_ieg"]) for _, r in hvg_df.iterrows()},
        p0_3_hvg_g35_cc_hits={r["model"]: int(r["n_cell_cycle"]) for _, r in hvg_df.iterrows()},
        p1_1_bm_legacy_vs_v3_agree=round(bm_agree_v3, 4),
        p1_1_bm_legacy_vs_stage6_rescued_agree=round(bm_agree_s6, 4),
        p1_1_bm_qc_flag_frac=round(bm_qc_frac, 4),
        p1_4_epi_cells_total=int(len(epi)),
        p1_4_epi_normal_adj_cells=int(epi_df.loc[epi_df["tissue_class"].eq("normal_adjacent"), "epi_cells"].sum()),
        p1_4_epi_units_ge20=int(epi_df["n_units_epi_ge20"].sum()),
        p1_4_epi_units_ge20_ownref_ge100=int(epi_df["n_units_epi_ge20_ownref_ge100"].sum()),
        p2_clusters_g18_ge50_count=int(cl_bias_df["flag_g18_ge50"].sum()),
        p2_clusters_total=int(len(cl_bias_df)),
        seconds=round(time.time() - t0, 1),
    )
    json.dump(summary, open(out / "p0_p2_audit_summary.json", "w"), indent=2)
    print("\n=== SUMMARY ===\n" + json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
