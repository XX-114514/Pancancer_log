#!/usr/bin/env python3
"""P0-2 (Gene Measurement Masks & HVG zero-fill audit), P0-3 (Residual doublets,
ambient RNA, G-35 HVG leakage impact), and P1-2 / P1-4 fixed cluster-level G-18/G-36
audits for Myeloid, B/Plasma, Stromal, and Endothelial lineages.

Usage:
  72_p0_2_3_masks_qc_and_p1_2_4_fixes.py RUN_DIR PREP_DIR OUT_DIR
"""
import argparse, json, os, re, time
from pathlib import Path

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[v] = "4"

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

STRESS_IEG_G35 = {
    "FOS", "FOSB", "FOSL1", "FOSL2", "JUN", "JUNB", "JUND", "EGR1", "EGR2", "EGR3", "EGR4",
    "ATF3", "IER2", "IER3", "DUSP1", "DUSP2", "NR4A1", "NR4A2", "NR4A3", "ZFP36", "ZFP36L1",
    "BTG2", "PPP1R15A", "GADD45A", "GADD45B", "GADD45G", "NFKBIA", "TNFAIP3", "RHOB", "CREM",
    "HSPA1A", "HSPA1B", "HSPA5", "HSPA6", "HSPA8", "HSPB1", "HSPH1", "HSP90AA1", "HSP90AB1",
    "HSPD1", "HSPE1", "DNAJB1", "DNAJB4", "DNAJA1", "BAG3", "SERPINH1", "UBB", "UBC", "SQSTM1",
    "CRYAB", "LMNA",
}
CC_EXTENDED_G35 = {
    "MKI67", "TOP2A", "CDK1", "CCNB1", "CCNB2", "CCNA2", "CCNE1", "CCNE2", "CCND1", "CCND2", "CCND3",
    "UBE2C", "BIRC5", "NUSAP1", "TPX2", "AURKA", "AURKB", "PLK1", "CENPF", "CENPA", "CENPE",
    "HMGB1", "HMGB2", "STMN1", "TYMS", "RRM1", "RRM2", "PCNA", "MCM2", "MCM3", "MCM4", "MCM5",
    "MCM6", "MCM7", "FEN1", "CDC20", "CDC6", "CDC45", "CDT1", "CHAF1A", "CHAF1B", "CLSPN",
    "DLGAP5", "E2F1", "ESCO2", "EXO1", "FANCI", "FOXM1", "GINS2", "GMNN", "GTSE1", "HELLS",
    "KIF11", "KIF14", "KIF15", "KIF20B", "KIF22", "KIF23", "KIF2C", "KIF4A", "KPNA2", "LMNB1",
    "MAD2L1", "MELK", "MYBL2", "NCAPG", "NCAPH", "NDC80", "NEK2", "NUF2", "ORC1", "PBK", "POLD3",
    "PRC1", "PRIM1", "PTTG1", "RACGAP1", "RAD51", "RAD51AP1", "RFC2", "RPA2", "SHCBP1", "SLBP",
    "SMC4", "SPC25", "TACC3", "TK1", "TTK", "UHRF1", "UNG", "USP1", "WDR76", "ZWINT", "ASPM",
    "BUB1", "BUB1B", "H2AFZ", "H2AZ1", "HIST1H4C", "H4C3", "TUBA1B", "TUBB", "DUT", "DHFR", "CDK4",
}
TECH_G35 = re.compile(r"^(MT-|RP[SL]|MALAT1$|NEAT1$|IG[HKL][VDJC]|TR[ABDG][VDJC])")
SEX_G35 = {"XIST", "TSIX", "RPS4Y1", "DDX3Y", "UTY", "KDM5D", "EIF1AY", "ZFY", "USP9Y"}


def main():
    os.umask(0o077)
    p = argparse.ArgumentParser()
    p.add_argument("run_dir")
    p.add_argument("prep_dir")
    p.add_argument("out_dir")
    a = p.parse_args()

    t0 = time.time()
    say = lambda *m: print(f"[{time.time()-t0:6.1f}s]", *m, flush=True)
    run = Path(a.run_dir)
    prep = Path(a.prep_dir)
    out = Path(a.out_dir)
    d_p02 = out / "p0_2_masks"
    d_p03 = out / "p0_3_qc"
    d_p12 = out / "p1_2_myeloid_b_audit"
    d_p14 = out / "p1_4_stromal_endo_audit"
    for d in (d_p02, d_p03, d_p12, d_p14):
        d.mkdir(parents=True, exist_ok=True)

    # Load scope + merged fine atlas
    sc_hdr = set(pd.read_csv(run / "cell_scope_v3_private.tsv.gz", sep="\t", nrows=0).columns)
    sc_want = [
        "cell_uid", "source", "shard", "pointer", "row_in_pointer", "scope",
        "doublet_score", "scrublet_score", "decontx_contam", "n_genes", "pct_mt_13", "pct_mt", "v1_residual_doublet",
    ]
    sc_cols = [c for c in sc_want if c in sc_hdr]
    C = pd.read_csv(
        run / "cell_scope_v3_private.tsv.gz", sep="\t", dtype={"cell_uid": str},
        keep_default_na=False, na_values=[""], usecols=sc_cols
    )
    if "scrublet_score" not in C.columns and "doublet_score" in C.columns:
        C["scrublet_score"] = C["doublet_score"]
    if "mt13_pct" not in C.columns:
        C["mt13_pct"] = C["pct_mt_13"] if "pct_mt_13" in C.columns else C.get("pct_mt", np.nan)
    for col in ("scrublet_score", "decontx_contam", "n_genes", "mt13_pct"):
        C[col] = pd.to_numeric(C[col], errors="coerce")
    C = C[C["scope"].ne("excluded")].copy()
    C.index = (C["source"] + "::" + C["shard"] + "::" + C["cell_uid"]).to_numpy()
    M = pd.read_csv(
        run / "stage6_fine" / "merged_atlas_v1" / "cell_atlas_fine_private.tsv.gz",
        sep="\t", index_col=0,
        usecols=lambda c: c in ("", "Unnamed: 0", "L1_broad", "L2_compartment", "L3_state", "confidence", "stability_tier", "label_source")
    )
    C = C.join(M, how="inner")
    assert len(C) == len(M) == 4757021, f"Unexpected cell count: {len(C)}"
    say("Loaded scope+merged:", len(C))

    # =========================================================================
    # P0-2: Export canonical gene measurement masks & audit HVG unmeasured rates
    # =========================================================================
    say("=== P0-2: Exporting gene measurement masks & auditing HVG zero-fill ===")
    m_shard = pd.read_csv(run / "tables" / "panel_v2_measured_in_shard.tsv.gz", sep="\t", index_col=0)
    m_src = pd.read_csv(run / "tables" / "panel_v2_measured_in_source.tsv.gz", sep="\t", index_col=0)
    panel = pd.read_csv(prep / "v2_candidate" / "tables" / "gene_panel_v2.tsv", sep="\t")
    id_to_sym = dict(zip(panel["stable_gene_id"].astype(str), panel["gene_symbol"].astype(str)))
    shard_cols = list(m_shard.columns)
    src_cols = list(m_src.columns)

    ptr_counts = C["pointer"].value_counts()
    ptr_w = np.array([ptr_counts.get(col, 0) for col in shard_cols], dtype=float)
    cell_meas_frac = (m_shard.to_numpy(dtype=float) @ ptr_w) / max(ptr_w.sum(), 1.0)

    np.savez_compressed(
        d_p02 / "panel_v2_gene_masks.npz",
        stable_gene_id=m_shard.index.astype(str).to_numpy(),
        gene_symbol=np.array([id_to_sym.get(g, g) for g in m_shard.index.astype(str)]),
        shards=np.array(shard_cols),
        sources=np.array(src_cols),
        measured_in_shard=m_shard.to_numpy(dtype=np.uint8),
        measured_in_source=m_src.reindex(m_shard.index).fillna(0).to_numpy(dtype=np.uint8),
        cell_measured_frac=cell_meas_frac.astype(np.float32),
    )

    # Export per-lineage aligned mask TSV + audit HVG unmeasured fraction per shard!
    hvg_shard_rows = []
    hvg_gene_g35_rows = []
    models = [("broad_v3", run / "counts_hvg_v3.h5ad")] + [
        (lin, run / "stage6_fine" / f"v4_{lin}" / "assemble" / f"counts_{lin}.h5ad")
        for lin in ("endothelial", "stromal", "b_plasma", "myeloid", "t_nk")
    ]
    for model_name, h5_path in models:
        A = ad.read_h5ad(h5_path, backed="r")
        var = A.var.copy()
        gids = var.index.astype(str)
        syms = var["gene_symbol"].astype(str).to_numpy() if "gene_symbol" in var.columns else np.array([id_to_sym.get(g, g) for g in gids])
        is_hvg = var["hvg"].to_numpy(dtype=bool) if "hvg" in var.columns else np.ones(len(var), dtype=bool)
        sub_sh = m_shard.reindex(gids).fillna(0).astype(np.uint8)
        sub_sr = m_src.reindex(gids).fillna(0).astype(np.uint8)

        # Save per-lineage gene mask metadata table
        lin_mask_df = pd.DataFrame({
            "stable_gene_id": gids,
            "gene_symbol": syms,
            "is_hvg": is_hvg,
            "is_marker": var["marker"].to_numpy(dtype=bool) if "marker" in var.columns else False,
            "is_program": var["program_gene"].to_numpy(dtype=bool) if "program_gene" in var.columns else False,
            "n_shards_measured": sub_sh.sum(axis=1).to_numpy(dtype=int),
            "n_sources_measured": sub_sr.sum(axis=1).to_numpy(dtype=int),
        })
        # Lineage-specific cell-weighted measurement fraction
        if model_name == "broad_v3":
            sub_cells = C
        else:
            sub_cells = C[C["label_source"].eq(f"fine_{model_name}")]
        lw = np.array([sub_cells["pointer"].value_counts().get(col, 0) for col in shard_cols], dtype=float)
        lin_mask_df["lineage_cell_measured_frac"] = np.round((sub_sh.to_numpy(dtype=float) @ lw) / max(lw.sum(), 1.0), 5)
        for col in src_cols:
            lin_mask_df[f"meas_{col}"] = sub_sr[col].to_numpy(dtype=np.uint8)
        lin_mask_df.to_csv(d_p02 / f"gene_mask_{model_name}.tsv.gz", sep="\t", index=False)

        # Audit per-shard HVG measurement coverage
        hvg_sh = sub_sh.loc[is_hvg]
        n_hvg = int(is_hvg.sum())
        for col in shard_cols:
            n_cells_sh = int(sub_cells["pointer"].eq(col).sum())
            n_meas = int(hvg_sh[col].sum())
            hvg_shard_rows.append(dict(
                model=model_name,
                shard=col,
                lineage_cells_in_shard=n_cells_sh,
                n_hvg_total=n_hvg,
                n_hvg_measured=n_meas,
                n_hvg_unmeasured=n_hvg - n_meas,
                frac_hvg_unmeasured=round((n_hvg - n_meas) / max(n_hvg, 1), 4),
            ))

        # G-35 leaked HVG list
        hvg_syms = syms[is_hvg]
        s_leak = sorted([g for g in hvg_syms if g in STRESS_IEG_G35])
        c_leak = sorted([g for g in hvg_syms if g in CC_EXTENDED_G35])
        t_leak = sorted([g for g in hvg_syms if bool(TECH_G35.match(g))])
        x_leak = sorted([g for g in hvg_syms if g in SEX_G35])
        hvg_gene_g35_rows.append(dict(
            model=model_name,
            n_hvg=n_hvg,
            n_stress_ieg=len(s_leak),
            n_cell_cycle=len(c_leak),
            n_tech=len(t_leak),
            n_sex=len(x_leak),
            n_total_g35_leaked=len(set(s_leak) | set(c_leak) | set(t_leak) | set(x_leak)),
            frac_g35_leaked=round(len(set(s_leak) | set(c_leak) | set(t_leak) | set(x_leak)) / max(n_hvg, 1), 4),
            stress_ieg_genes=",".join(s_leak),
            cell_cycle_genes=",".join(c_leak),
            tech_genes=",".join(t_leak),
        ))
    pd.DataFrame(hvg_shard_rows).to_csv(d_p02 / "hvg_unmeasured_by_shard.tsv", sep="\t", index=False)
    pd.DataFrame(hvg_gene_g35_rows).to_csv(d_p03 / "g35_hvg_leakage_full_list.tsv", sep="\t", index=False)
    say("P0-2 masks & HVG shard coverage exported.")

    # =========================================================================
    # P0-3: Residual doublets & cell-level QC audit
    # =========================================================================
    say("=== P0-3: Residual doublet & ambient RNA cell audit ===")
    v1_dbl = C["v1_residual_doublet"].astype(str).str.lower().isin({"true", "1", "1.0"})
    C["is_v1_dbl"] = v1_dbl
    C["is_extreme_qc"] = (C["scrublet_score"].astype(float) >= 0.35) & (C["decontx_contam"].astype(float) >= 0.50)

    dbl_reclass = C[C["is_v1_dbl"] & (~C["stability_tier"].eq("qc_flag"))][
        ["source", "L1_broad", "L2_compartment", "L3_state", "stability_tier", "scrublet_score", "decontx_contam", "is_v1_dbl"]
    ].copy()
    dbl_reclass["reclassified_label"] = "Q_residual_doublet"
    dbl_reclass.to_csv(d_p03 / "residual_doublet_reclassification_private.tsv.gz", sep="\t")

    qc_summary = (
        C.groupby(["label_source", "L2_compartment", "L3_state", "stability_tier"], dropna=False)
        .agg(
            cells=("source", "size"),
            n_v1_residual_doublet=("is_v1_dbl", "sum"),
            n_extreme_dbl_amb=("is_extreme_qc", "sum"),
            med_decontx=("decontx_contam", "median"),
            p90_decontx=("decontx_contam", lambda s: float(np.nanquantile(s, 0.90))),
            frac_decontx_ge0p40=("decontx_contam", lambda s: float((s >= 0.40).mean())),
            med_scrublet=("scrublet_score", "median"),
            frac_dbl_ge0p20=("scrublet_score", lambda s: float((s >= 0.20).mean())),
            med_genes=("n_genes", "median"),
            med_mt13=("mt13_pct", "median"),
        )
        .reset_index()
        .sort_values(["label_source", "cells"], ascending=[True, False])
    )
    for col in ("med_decontx", "p90_decontx", "frac_decontx_ge0p40", "med_scrublet", "frac_dbl_ge0p20"):
        qc_summary[col] = qc_summary[col].round(4)
    qc_summary.to_csv(d_p03 / "state_level_qc_doublet_ambient_audit.tsv", sep="\t", index=False)
    say("P0-3 done. Residual doublets outside qc_flag:", len(dbl_reclass))

    # =========================================================================
    # P1-2 & P1-4: Fixed cluster-level G-18 + G-36 + Harmony + LOSO tables
    # =========================================================================
    say("=== P1-2 & P1-4: Building fixed cluster-level G-18/G-36/stability tables ===")
    lineage_cfg = {
        "myeloid": (
            d_p12 / "myeloid_cluster_full_g18_g36_audit.tsv",
            "leiden_r2.5",
            ["CD1C", "FCER1A", "CLEC10A", "CLEC9A", "XCR1", "LAMP3", "CCR7", "LILRA4",
             "CD14", "VCAN", "FCGR3A", "C1QA", "SPP1", "TREM2", "FOLR2", "MARCO",
             "CXCL9", "IL1B", "ISG15", "MKI67", "CD68", "CSF3R", "FCGR3B", "CD3D", "MS4A1", "EPCAM"],
        ),
        "b_plasma": (
            d_p12 / "b_plasma_cluster_full_g18_g36_audit.tsv",
            "leiden_r2.5",
            ["MS4A1", "CD79A", "TCL1A", "IGHD", "CD27", "AICDA", "BCL6", "ITGAX", "TBX21",
             "MZB1", "SDC1", "JCHAIN", "IGHG1", "IGHA1", "ISG15", "MKI67", "CD3D", "CD68", "LYZ"],
        ),
        "stromal": (
            d_p14 / "stromal_cluster_full_g18_caf_ap_audit.tsv",
            "leiden_r2.5",
            ["DCN", "COL1A1", "FAP", "POSTN", "CTHRC1", "MMP11", "LRRC15", "IL6", "CXCL12",
             "PI16", "CD34", "APOD", "CXCL14", "CCL19", "CCL21", "RGS5", "NOTCH3", "HIGD1B",
             "MYH11", "ACTA2", "HLA-DRA", "CD74", "SLPI", "MKI67", "PTPRC", "CD3D", "LYZ", "EPCAM", "PECAM1"],
        ),
        "endothelial": (
            d_p14 / "endothelial_cluster_full_g18_g36_audit.tsv",
            "leiden_r2.5",
            ["PECAM1", "CDH5", "VWF", "ACKR1", "SELP", "SELE", "GJA5", "GJA4", "SOX17",
             "CA4", "PLVAP", "COL15A1", "ESM1", "APLN", "KDR", "PROX1", "LYVE1", "CCL21",
             "ISG15", "MKI67", "PDGFRB", "NOTCH3", "DCN", "PTPRC", "EPCAM"],
        ),
    }

    for lin, (out_tsv, ckey, marker_cols) in lineage_cfg.items():
        ldir = run / "stage6_fine" / f"v4_{lin}"
        det = pd.read_csv(ldir / "clusters" / f"cluster_marker_detection_{ckey}.tsv", sep="\t")
        det["cluster"] = det["cluster"].astype(str)
        # Load cluster IDs and join directly to merged atlas C (zero redundant file reads!)
        cl_f = ldir / "clusters" / f"cell_{lin}_clusters_private.tsv.gz"
        cl_idx0 = pd.read_csv(cl_f, sep="\t", nrows=0).columns[0]
        cl_df = pd.read_csv(cl_f, sep="\t", index_col=0, usecols=lambda c: c in (cl_idx0, ckey))
        j = cl_df.join(
            C[["L2_compartment", "L3_state", "confidence", "source", "decontx_contam", "scrublet_score", "n_genes", "mt13_pct", "is_v1_dbl"]],
            how="inner"
        ).rename(columns={"L2_compartment": "compartment", "L3_state": "fine_label"})
        j["cluster"] = j[ckey].astype(str)

        # Compute cluster stats + G-18 source bias
        rows = []
        for cid, g in j.groupby("cluster"):
            scnt = g["source"].value_counts()
            n_tot = len(g)
            fracs = scnt.to_numpy(dtype=float) / n_tot
            n_eff = float(1.0 / np.sum(fracs ** 2))
            top_src = str(scnt.index[0])
            top_frac = float(fracs[0])
            n_src50 = int((scnt >= 50).sum())
            rows.append(dict(
                cluster=str(cid),
                cells=int(n_tot),
                compartment=str(g["compartment"].value_counts().index[0]),
                fine_label=str(g["fine_label"].value_counts().index[0]),
                confidence=str(g["confidence"].value_counts().index[0]),
                top_source=top_src,
                top_source_frac=round(top_frac, 4),
                flag_g18_ge50=bool(top_frac >= 0.50),
                n_eff_sources=round(n_eff, 2),
                n_sources_ge50=n_src50,
                med_genes=round(float(g["n_genes"].median()), 1),
                med_mt13=round(float(g["mt13_pct"].median()), 2),
                med_decontx=round(float(g["decontx_contam"].median()), 4),
                p90_decontx=round(float(np.nanquantile(g["decontx_contam"], 0.90)), 4),
                frac_dbl_0p20=round(float((g["scrublet_score"] >= 0.20).mean()), 4),
                n_v1_dbl=int(g["is_v1_dbl"].sum()),
            ))
        st_df = pd.DataFrame(rows)
        keep_m = ["cluster"] + [m for m in marker_cols if m in det.columns]
        merged = st_df.merge(det[keep_m], on="cluster", how="left", validate="1:1")
        # Sort by cluster integer order
        merged["_cid_num"] = pd.to_numeric(merged["cluster"], errors="coerce").fillna(999999)
        merged = merged.sort_values("_cid_num").drop(columns=["_cid_num"])
        merged.to_csv(out_tsv, sep="\t", index=False)
        say(f"Wrote {out_tsv.name}: {len(merged)} clusters, G-18 flagged: {int(merged['flag_g18_ge50'].sum())}")

        # Highlight Myeloid DC clusters specifically
        if lin == "myeloid":
            dc_sub = merged[
                merged["compartment"].isin(["DC", "pDC"])
                | (merged["CD1C"].fillna(0) >= 0.20)
                | (merged["CLEC9A"].fillna(0) >= 0.20)
                | (merged["LAMP3"].fillna(0) >= 0.30)
                | (merged["LILRA4"].fillna(0) >= 0.20)
            ]
            dc_sub.to_csv(d_p12 / "myeloid_dc_candidates_g36_g37_FIXED.tsv", sep="\t", index=False)
        if lin == "stromal":
            caf_ap = merged[(merged["HLA-DRA"].fillna(0) >= 0.30) | (merged["CD74"].fillna(0) >= 0.70)]
            caf_ap.to_csv(d_p14 / "stromal_caf_ap_candidates_FIXED.tsv", sep="\t", index=False)

    # Also compute per-lineage stability summary from existing Stage-6 stability_v1 outputs
    stab_rows = []
    for lin in ("endothelial", "stromal", "b_plasma", "myeloid", "t_nk"):
        sdir = run / "stage6_fine" / f"v4_{lin}" / "stability_v1"
        if (sdir / "harmony_recall_per_label.tsv").exists():
            hr = pd.read_csv(sdir / "harmony_recall_per_label.tsv", sep="\t")
            hr.insert(0, "lineage", lin)
            stab_rows.append(hr)
    if stab_rows:
        pd.concat(stab_rows, ignore_index=True).to_csv(d_p12 / "all_lineages_stage6_harmony_recall.tsv", sep="\t", index=False)

    say("ALL P0-2 / P0-3 / P1-2 / P1-4 FIXED AUDITS DONE")


if __name__ == "__main__":
    main()
