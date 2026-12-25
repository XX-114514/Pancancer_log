#!/usr/bin/env python3
"""P2-1: Build Atlas31-L4-v1.4-style formal tiered release for ICI Atlas v2 (4,757,021 cells).

Integrates ALL verified P0-P1 remediation outputs:
  - P0-1: Canonical per-patient/unit treatment arm, G-38 ICI admission, endpoint family, pairing
  - P0-2: G-33 gene measurement masks (linked & summarized)
  - P0-3: 505 residual v1 doublets cleanly isolated to Q_residual_doublet; decontX/Scrublet audited
  - P1-2: Myeloid DC G-36/G-37 neutral program naming (cDC2/DC3 co-program explicit) & B/Plasma G-18 flags
  - P1-3: Rebuilt G-35-purified T/NK Stable Identity Layer decoupled from orthogonal continuous state scores
  - P1-4: Epithelial infercnvpy CNV malignancy tiers (+ strict >=2 arms sensitivity & GSE206325 liver ref caveat)
          and Stromal/Endothelial G-18 flags

Produces `$OUT_DIR/ici_atlas_v2_L4_v1/`:
  - ici_atlas_v2_L4_v1.tsv                  (sanitized cluster/state master annotation table)
  - ici_atlas_v2_nodes.tsv                  (sanitized 3-view non-additive node directory: identity/state/cluster)
  - cohort_admission_summary.tsv            (sanitized cohort x arm x endpoint x lineage denominator gate table)
  - cell_ici_atlas_v2_L4_v1_private.tsv.gz  (server-private 4,757,021-cell full master table, umask 077)
  - unit_admission_v1_private.tsv.gz        (server-private per-unit downstream admission gate table)
  - verify.py                               (pure stdlib self-verifier mirroring Atlas31 L4 v1.4)
  - SHA256SUMS                              (checksums of all sanitized release artifacts)
  - release_receipt.json

Usage:
  76_p2_atlas31_style_release.py RUN_DIR NEW_DIR TNK_LABELS_TSV DEDUP_DIR
"""
import argparse, hashlib, json, os, time
from pathlib import Path

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[v] = "4"

import numpy as np
import pandas as pd
import zarr
from anndata.io import read_elem


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fmt_markers(row: pd.Series, cols: list) -> str:
    parts = []
    for c in cols:
        if c in row.index and pd.notna(row[c]):
            try:
                v = float(row[c])
                if v >= 0.15:
                    parts.append(f"{c}:{v:.2f}")
            except Exception:
                pass
    return "; ".join(parts[:8])


def main():
    os.umask(0o077)
    p = argparse.ArgumentParser()
    p.add_argument("run_dir")
    p.add_argument("new_dir")
    p.add_argument("tnk_labels_tsv")
    p.add_argument("dedup_dir")
    a = p.parse_args()

    t0 = time.time()
    say = lambda *m: print(f"[76-rel {time.time()-t0:6.1f}s]", *m, flush=True)
    run = Path(a.run_dir)
    new = Path(a.new_dir)
    dedup = Path(a.dedup_dir)
    rel = new / "ici_atlas_v2_L4_v1"
    rel.mkdir(parents=True, exist_ok=True)

    # 1. Load full 4,757,021-cell backbone scope + Stage 6 merged labels
    sc_hdr = set(pd.read_csv(run / "cell_scope_v3_private.tsv.gz", sep="\t", nrows=0).columns)
    sc_use = [c for c in [
        "cell_uid", "source", "shard", "pointer", "row_in_pointer", "patient_key", "patient_verified",
        "timepoint", "timepoint_verified", "tissue_class", "scope", "capture_scope",
        "n_genes", "pct_mt_13", "pct_mt", "decontx_contam", "doublet_score", "v1_residual_doublet",
    ] if c in sc_hdr]
    C = pd.read_csv(
        run / "cell_scope_v3_private.tsv.gz", sep="\t", dtype={"cell_uid": str},
        keep_default_na=False, na_values=[""], usecols=sc_use
    )
    C = C[C["scope"].ne("excluded")].copy()
    C.index = (C["source"] + "::" + C["shard"] + "::" + C["cell_uid"]).to_numpy()
    if "mt13_pct" not in C.columns:
        C["mt13_pct"] = pd.to_numeric(C["pct_mt_13"] if "pct_mt_13" in C.columns else C.get("pct_mt", np.nan), errors="coerce")
    C["scrublet_score"] = pd.to_numeric(C.get("doublet_score", np.nan), errors="coerce")
    C["decontx_contam"] = pd.to_numeric(C.get("decontx_contam", np.nan), errors="coerce")
    C["n_genes"] = pd.to_numeric(C.get("n_genes", np.nan), errors="coerce")
    C["is_v1_dbl"] = C["v1_residual_doublet"].astype(str).str.lower().isin({"true", "1", "1.0"})

    M = pd.read_csv(
        run / "stage6_fine" / "merged_atlas_v1" / "cell_atlas_fine_private.tsv.gz",
        sep="\t", index_col=0,
        usecols=lambda c: c in ("", "Unnamed: 0", "L1_broad", "L2_compartment", "L3_state", "confidence", "stability_tier", "label_source")
    )
    C = C.join(M, how="inner")
    assert len(C) == 4757021, f"Expected 4757021 cells, got {len(C)}"
    say("Loaded 4,757,021 cells.")

    # Build unit_id matching P0-1 v2 canonical clinical table 100% identically (incl. GSE235863 sample-parsed pre/post)
    reg = pd.read_csv(dedup / "manifests" / "combined_source_registry.tsv", sep="\t")
    g235_tp_by_ptr = {}
    for row in reg.itertuples():
        pstr = str(row.count_pointer)
        if row.cohort == "GSE235863" and row.version == "v2_new" and pstr and Path(pstr).exists():
            obs = read_elem(zarr.open_group(pstr, mode="r")["obs"])
            if "sample" in obs.columns:
                samp = obs["sample"].astype(str).to_numpy()
                tp_parsed = np.where(
                    pd.Series(samp).str.contains(r"-pre-", case=False, regex=True), "pre",
                    np.where(pd.Series(samp).str.contains(r"-(post|af)-", case=False, regex=True), "post", "unknown")
                )
                g235_tp_by_ptr[f"GSE235863__{Path(pstr).stem}"] = tp_parsed
    tp_series = C["timepoint"].fillna("").astype(str).copy()
    for ptr_name, arr in g235_tp_by_ptr.items():
        m_ptr = C["pointer"].eq(ptr_name)
        if m_ptr.any():
            rip = C.loc[m_ptr, "row_in_pointer"].to_numpy(dtype=np.int64)
            tp_series.loc[m_ptr] = arr[rip]
    C["timepoint"] = tp_series

    U_clin = pd.read_csv(new / "p0_1_clinical_v2" / "unit_clinical_master_v2_private.tsv.gz", sep="\t", index_col=0, dtype=str, keep_default_na=False)
    tv = C["timepoint_verified"].fillna("").astype(str) if "timepoint_verified" in C.columns else pd.Series("", index=C.index)
    C["tp_use"] = np.where(tv.ne(""), tv, C["timepoint"].fillna("").astype(str))
    C["tissue_use"] = C["tissue_class"].fillna("unverified").replace("", "unverified").astype(str)
    C["patient_key_clean"] = C["patient_key"].fillna(C["source"] + "::unknown").astype(str)
    C["unit_id"] = C["source"] + "|" + C["patient_key_clean"] + "|" + C["tp_use"] + "|" + C["tissue_use"]

    # Map unit-level canonical fields cleanly with ZERO misses asserted!
    u_cols = ["treatment_arm_canonical", "ici_arm_admissible", "ici_exposed_at_sample", "phase_harmonised",
              "response_harmonised", "response_definition_exact", "endpoint_family", "patient_paired_true_ici_tumour"]
    u_map = U_clin[u_cols]
    C = C.join(u_map, on="unit_id", how="left")
    miss = C["treatment_arm_canonical"].isna()
    assert int(miss.sum()) == 0, f"unit_id join missed {int(miss.sum())} cells! Check tp_use/tissue_use alignment with 71b."
    say("Joined U_clin 100% cleanly (0 misses) across", C["unit_id"].nunique(), "units (U_clin has", len(U_clin), ").")

    # 2. Load rebuilt P1-3 T/NK Identity + P1-4 Epithelial CNV + non-T/NK Stage-6 clusters
    tnk_fp = new / "p1_3_tnk_identity" / "final_identity" / "cell_tnk_rebuilt_identity_and_states_private.tsv.gz"
    tnk_idx0 = pd.read_csv(tnk_fp, sep="\t", nrows=0).columns[0]
    tnk_fin = pd.read_csv(
        tnk_fp, sep="\t", index_col=0,
        usecols=[tnk_idx0, "identity_cluster_r2", "identity_node", "identity_evidence_grade", "state_node",
                 "flag_proliferating", "flag_ISG_high", "flag_stress_high",
                 "prog_terminal_exhaustion", "prog_pre_exhaustion_GZMK", "prog_CD4_Tph_CXCL13", "prog_CD4_Treg_activation"]
    )
    assert tnk_fin.index.isin(C.index).all(), "tnk_fin index does not match C.index!"
    tnk_lmap = pd.read_csv(a.tnk_labels_tsv, sep="\t", dtype=str).set_index("cluster")
    tnk_rev = pd.read_csv(new / "p1_3_tnk_identity" / "clusters" / "tnk_identity_cluster_review_r2.0.tsv", sep="\t", dtype={"cluster": str}).set_index("cluster")
    tnk_val = pd.read_csv(new / "p1_3_tnk_identity" / "final_identity" / "tnk_rebuilt_identity_validation.tsv", sep="\t").set_index("identity_node")
    say("Loaded rebuilt P1-3 T/NK identity:", len(tnk_fin), "cells,", tnk_fin["identity_node"].nunique(), "identity nodes")

    epi_fp = new / "p1_4_epithelial_cnv" / "epithelial_cnv_calls_private.tsv.gz"
    epi_idx0 = pd.read_csv(epi_fp, sep="\t", nrows=0).columns[0]
    epi_cnv = pd.read_csv(
        epi_fp, sep="\t", index_col=0,
        usecols=[epi_idx0, "call", "epi_cnv_state", "cluster_n_sig", "carried_sig", "n_arms", "ref_source"]
    )
    assert epi_cnv.index.isin(C.index).all(), "epi_cnv index does not match C.index!"
    epi_cnv["strict_ge2"] = (epi_cnv["call"].eq("cnv_high") & (pd.to_numeric(epi_cnv["cluster_n_sig"], errors="coerce").fillna(0) >= 2))
    say("Loaded P1-4 Epithelial CNV calls:", len(epi_cnv))

    # Load per-cell cluster IDs for Myeloid, B/Plasma, Stromal, Endothelial
    lin_cl = {}
    for lin, ckey in [("myeloid", "leiden_r2.5"), ("b_plasma", "leiden_r2.5"), ("stromal", "leiden_r2.5"), ("endothelial", "leiden_r2.5")]:
        fp = run / "stage6_fine" / f"v4_{lin}" / "clusters" / f"cell_{lin}_clusters_private.tsv.gz"
        idx0 = pd.read_csv(fp, sep="\t", nrows=0).columns[0]
        lin_cl[lin] = pd.read_csv(fp, sep="\t", index_col=0, usecols=lambda c: c in (idx0, ckey))[ckey].astype(str)
        assert lin_cl[lin].index.isin(C.index).all(), f"{lin} cluster index mismatch!"

    # Load P1-2 / P1-4 cluster audit tables for exact G-36 marker positivity
    aud_tables = {
        "myeloid": pd.read_csv(new / "p1_2_myeloid_b_audit" / "myeloid_cluster_full_g18_g36_audit.tsv", sep="\t", dtype={"cluster": str}).set_index("cluster"),
        "b_plasma": pd.read_csv(new / "p1_2_myeloid_b_audit" / "b_plasma_cluster_full_g18_g36_audit.tsv", sep="\t", dtype={"cluster": str}).set_index("cluster"),
        "stromal": pd.read_csv(new / "p1_4_stromal_endo_audit" / "stromal_cluster_full_g18_caf_ap_audit.tsv", sep="\t", dtype={"cluster": str}).set_index("cluster"),
        "endothelial": pd.read_csv(new / "p1_4_stromal_endo_audit" / "endothelial_cluster_full_g18_g36_audit.tsv", sep="\t", dtype={"cluster": str}).set_index("cluster"),
    }
    # Load Stage-6 per-label Harmony recall for non-T/NK lineages
    hrec_map = {}
    for lin in ("myeloid", "b_plasma", "stromal", "endothelial"):
        sdir = run / "stage6_fine" / f"v4_{lin}" / "stability_v1"
        for cand in ("label_stability_tier.tsv", "harmony_recall_per_label.tsv"):
            if (sdir / cand).exists():
                df = pd.read_csv(sdir / cand, sep="\t")
                rc = [c for c in df.columns if "alt" in c.lower() or "harmony" in c.lower() or "recall" in c.lower()]
                if "fine_label" in df.columns and rc:
                    hrec_map[lin] = dict(zip(df["fine_label"].astype(str), pd.to_numeric(df[rc[0]], errors="coerce")))
                    break

    # 3. Assign unified canonical `group`, `cluster`, `cluster_key` to EVERY SINGLE ONE of the 4,757,021 cells!
    group = np.full(len(C), "", dtype=object)
    cluster = np.full(len(C), "", dtype=object)
    raw_lbl = C["L3_state"].astype(str).to_numpy()
    raw_comp = C["L2_compartment"].astype(str).to_numpy()
    lsrc = C["label_source"].astype(str).to_numpy()
    stier = C["stability_tier"].astype(str).to_numpy()
    is_dbl = C["is_v1_dbl"].to_numpy()

    # Map rebuilt T/NK biological cells
    in_tnk_id = C.index.isin(tnk_fin.index)
    tnk_cl_aligned = tnk_fin["identity_cluster_r2"].astype(str).reindex(C.index)
    tnk_id_aligned = tnk_fin["identity_node"].astype(str).reindex(C.index)
    tnk_st_aligned = tnk_fin["state_node"].astype(str).reindex(C.index)

    # First assign non-residual-doublet cells by lineage
    m_tnk_bio = in_tnk_id & (~is_dbl)
    group[m_tnk_bio] = "TNK"
    cluster[m_tnk_bio] = tnk_cl_aligned.loc[C.index[m_tnk_bio]].to_numpy()

    # Stage-6 T/NK qc_flag cells (contamination/unresolved)
    m_tnk_qc = (lsrc == "fine_t_nk") & (~m_tnk_bio) & (~is_dbl)
    group[m_tnk_qc] = "TNK_Q"
    cluster[m_tnk_qc] = raw_lbl[m_tnk_qc]

    # Myeloid, B/Plasma, Stromal, Endothelial
    for lin, grp_name in [("myeloid", "Myeloid"), ("b_plasma", "BPlasma"), ("stromal", "Stromal"), ("endothelial", "Endothelial")]:
        m_lin = (lsrc == f"fine_{lin}") & (~is_dbl)
        group[m_lin] = grp_name
        cluster[m_lin] = lin_cl[lin].reindex(C.index[m_lin]).fillna("NA").to_numpy()

    # Epithelial (classified by P1-4 CNV calls!)
    m_epi = (lsrc == "v3_broad_pending") & (~is_dbl)
    epi_state_aligned = epi_cnv["epi_cnv_state"].reindex(C.index).fillna("Epi_not_evaluable").astype(str)
    group[m_epi] = "Epithelial"
    cluster[m_epi] = epi_state_aligned.loc[C.index[m_epi]].to_numpy()

    # Mast & Broad ambiguous
    m_mast = (lsrc == "v3_broad_mast") & (~is_dbl)
    group[m_mast] = "Mast"
    cluster[m_mast] = "0"

    m_amb = (lsrc == "v3_broad_ambiguous") & (~is_dbl)
    group[m_amb] = "Broad_Q"
    cluster[m_amb] = "Unresolved_broad_ambiguous"

    # Residual v1 doublets (505 cells outside qc_flag + any inside qc_flag) -> Q_residual_doublet!
    group[is_dbl] = "Doublet_Q"
    cluster[is_dbl] = "Q_residual_doublet"

    assert (group != "").all() and (cluster != "").all(), "Unassigned cells remain!"
    ckey = np.array([f"{g}_{c}" for g, c in zip(group, cluster)], dtype=object)
    C["group"] = group
    C["cluster"] = cluster
    C["cluster_key"] = ckey
    say("Assigned cluster_key to all 4,757,021 cells. Unique cluster_keys:", len(np.unique(ckey)))

    # 4. Build cluster-level Atlas31 L4 v1.4 master table (`ici_atlas_v2_L4_v1.tsv`)
    rows_l4 = []
    # Marker lists for G-36 positivity summary
    g36_cols = {
        "Myeloid": ["CD14", "VCAN", "FCGR3A", "C1QA", "SPP1", "TREM2", "FOLR2", "MARCO", "CXCL9", "IL1B", "CD1C", "FCER1A", "CLEC10A", "CLEC9A", "XCR1", "LAMP3", "CCR7", "LILRA4", "CSF3R", "MKI67", "ISG15"],
        "BPlasma": ["MS4A1", "CD79A", "TCL1A", "IGHD", "CD27", "AICDA", "BCL6", "ITGAX", "TBX21", "MZB1", "SDC1", "JCHAIN", "IGHG1", "IGHA1", "MKI67", "ISG15"],
        "Stromal": ["DCN", "COL1A1", "FAP", "POSTN", "CTHRC1", "MMP11", "IL6", "CXCL12", "PI16", "CD34", "APOD", "CXCL14", "CCL19", "NOTCH3", "HIGD1B", "MYH11", "ACTA2", "HLA-DRA", "CD74", "MKI67"],
        "Endothelial": ["PECAM1", "CDH5", "VWF", "ACKR1", "SELP", "GJA5", "GJA4", "CA4", "PLVAP", "COL15A1", "ESM1", "APLN", "PROX1", "LYVE1", "CCL21", "MKI67", "ISG15"],
        "TNK": ["CD3D", "CD4", "CD40LG", "CD8A", "CD8B", "FOXP3", "IL2RA", "SLC4A10", "KLRB1", "TRDC", "TRGC1", "TYROBP", "FCGR3A", "NCAM1", "XCL1", "KLRC1", "KIT", "PDCD1", "HAVCR2", "CXCL13", "GZMK"],
    }

    for ck, g in C.groupby("cluster_key", sort=True):
        grp = str(g["group"].iloc[0])
        cid = str(g["cluster"].iloc[0])
        n = int(len(g))
        scnt = g["source"].value_counts()
        fr = scnt.to_numpy(dtype=float) / n
        top_src = str(scnt.index[0])
        top_frac = float(fr[0])
        n_eff = float(1.0 / np.sum(fr ** 2))
        n_src50 = int((scnt >= 50).sum())
        ss_flag = bool(top_frac >= 0.50)

        # Default fields
        major = grp
        identity = ""
        state = "-"
        ltype = "identity_or_phenotype"
        grade = "B"
        id_node = ""
        st_node = ""
        cl_node = ""
        hrec = np.nan
        mk_str = ""
        rat = ""

        if grp == "TNK":
            lm = tnk_lmap.loc[cid]
            idn = str(lm["identity_node"])
            grade = str(lm["evidence_grade"])
            rat = str(lm["rationale"])
            rv = tnk_rev.loc[cid]
            mk_str = fmt_markers(rv, g36_cols["TNK"])
            hrec = float(tnk_val.loc[idn, "harmony_r20_recall"]) if idn in tnk_val.index else np.nan
            major = "T_NK"
            if idn == "T_ambiguous_identity":
                identity = "Unresolved"
                ltype = "state" if cid in ("4", "6", "7") else "unresolved"
                grade = "C"
                id_node = ""
                if cid == "7":
                    state, st_node, l4_base = "Cycling", "TNK_Prolif", f"TNK_Prolif_c{cid}"
                elif cid in ("4", "6"):
                    state, st_node, l4_base = "HSP_Stress", "TNK_Stress_HSP", f"TNK_Stress_HSP_c{cid}"
                else:
                    state, st_node, l4_base = "-", "", f"TNK_Unresolved_c{cid}"
                cl_node = l4_base
            elif grade == "Q":
                identity = "Contam_or_Q"
                ltype = "quality_Q"
                l4_base = f"TNK_Q_c{cid}"
            else:
                # Enforce identical cross-embedding Harmony >= 0.70 gate for Grade A across ALL lineages
                if grade == "A" and pd.notna(hrec) and hrec < 0.70:
                    grade = "B"
                identity = idn
                id_node = f"TNK_{idn}"
                cl_node = f"TNK_{idn}_c{cid}"
                l4_base = f"TNK_{idn}_c{cid}"
                # State overlay note (prolif/ISG stripped from embedding -> pure identity!)
                state = "identity_purified"

        elif grp in ("Myeloid", "BPlasma", "Stromal", "Endothelial"):
            lin_key = {"Myeloid": "myeloid", "BPlasma": "b_plasma", "Stromal": "stromal", "Endothelial": "endothelial"}[grp]
            ar = aud_tables[lin_key].loc[cid]
            fl = str(ar["fine_label"])
            comp = str(ar["compartment"])
            conf = str(ar["confidence"])
            mk_str = fmt_markers(ar, g36_cols[grp])
            hrec = float(hrec_map.get(lin_key, {}).get(fl, np.nan))
            major = grp

            if comp in ("contamination", "unresolved") or fl.startswith(("Contam", "Unresolved")):
                grade = "Q"
                ltype = "quality_Q"
                identity = "Mixed_or_Unresolved"
                l4_base = f"{grp}_{fl}_c{cid}"
                rat = f"Stage-6 {comp} cluster ({fl}); excluded as Q."
            elif grp == "Myeloid" and fl == "cDC2":
                # Strict G-37 compliance: neutral CD1C program naming (cDC2-like and DC3-like co-program)!
                grade = "B"
                ltype = "program_state"
                identity = "Unresolved_cDC2_DC3_prog"
                state = "CD1Cprog_LAMP3" if float(ar.get("LAMP3", 0)) >= 0.30 else "CD1Cprog_CLEC10A"
                id_node = ""  # G-37: do not report cDC2/DC3 cell counts as fixed identity
                st_node = f"Myeloid_{state}"
                cl_node = f"Myeloid_DC_{state}_c{cid}"
                l4_base = f"Myeloid_DC_{state}_c{cid}"
                rat = f"G-37 neutral program name: CD1C={ar['CD1C']:.2f}, FCER1A={ar['FCER1A']:.2f}, CLEC10A={ar['CLEC10A']:.2f}, CD14={ar['CD14']:.2f}, C1QA={ar['C1QA']:.2f}; cDC2-like & DC3-like co-program."
            elif fl.endswith("_prolif") or fl.endswith("_ISG"):
                # Transient proliferation / ISG state clusters -> state_node ONLY, NOT identity_node!
                grade = "B"
                ltype = "state"
                identity = "State_cluster"
                state = "Cycling" if fl.endswith("_prolif") else "ISG"
                id_node = ""
                st_node = f"{grp}_{fl}"
                cl_node = f"{grp}_{fl}_c{cid}"
                l4_base = f"{grp}_{fl}_c{cid}"
                rat = f"Transient {state} program cluster ({fl}); placed in state_node, excluded from identity_node."
            else:
                # Stable biological identity vs gradient state
                stable_A = {"Mono_CD14", "Mono_CD16", "cDC1", "mregDC_LAMP3", "pDC",
                            "B_naive", "B_mem", "B_GC", "Plasma_other", "Plasma_IgG", "Plasma_IgA",
                            "CAF_matrix", "SMC", "Pericyte", "EC_venous", "EC_capillary", "EC_arterial", "EC_lymphatic"}
                grade = "A" if (fl in stable_A and conf == "high" and (pd.isna(hrec) or hrec >= 0.70)) else ("B" if conf in ("high", "medium") else "C")
                identity = fl
                id_node = f"{grp}_{fl}"
                if fl in ("Mac_SPP1_TREM2", "Mac_C1Q_FOLR2", "Mac_CXCL9_IFN", "Mac_IL1B_inflam", "Mac_MARCO", "CAF_inflam", "EC_tip", "EC_capven_COL15A1", "B_atypical", "Plasmablast"):
                    state = fl
                    st_node = f"{grp}_{fl}"
                cl_node = f"{grp}_{fl}_c{cid}"
                l4_base = f"{grp}_{fl}_c{cid}"
                rat = f"Stage-6 curated {fl} (conf={conf}, n_eff={n_eff:.2f})."

        elif grp == "Epithelial":
            major = "Epithelial"
            if cid == "Epi_malignant_cnv_high":
                grade, identity, state, ltype = "B", "Epi_cnv_high_malignant_like", "CNV_high", "cnv_malignancy"
                id_node, st_node, cl_node = "Epithelial_cnv_high_malignant_like", "Epithelial_CNV_high", "Epithelial_cnv_high_malignant_like"
                l4_base = "Epi_cnv_high_malignant_like"
                rat = "infercnvpy subclone-supported cnv_high (calibrated on 25% held-out ref + 60 normal_adjacent controls; use epi_cnv_strict_ge2 for high specificity; GSE206325 HCC liver ref caveat flagged)."
            elif cid == "Epi_nonmalignant_cnv_neg":
                grade, identity, state, ltype = "B", "Epi_cnv_neg_diploid_or_normal", "CNV_neg", "cnv_malignancy"
                id_node, st_node, cl_node = "Epithelial_cnv_negative", "Epithelial_CNV_neg", "Epithelial_cnv_negative"
                l4_base = "Epi_cnv_negative"
                rat = "infercnvpy cnv_negative (<k-1 altered arms, no altered subclone); NOT standalone proof of normal epithelium (includes diploid/CNV-quiet tumours such as dMMR/MSI-H CRC in GSE236581; combine tissue_class + expression + patient-internal evidence)."
            elif cid in ("Epi_uncertain_cnv_low", "Epi_uncertain_indeterminate"):
                grade, identity, state, ltype = "C", "Unresolved", cid, "uncertain_cnv"
                id_node, st_node, cl_node = "", f"Epithelial_{cid}", f"Epithelial_{cid}"
                l4_base = cid
                rat = "Borderline CNV burden; retained for sensitivity only, not malignant identity."
            else:
                grade, identity, state, ltype = "Q", "Not_evaluable", "not_evaluable", "quality_Q"
                l4_base = cid
                rat = "Unit has <20 epithelial cells or <100 reference cells; not CNV-evaluable."

        elif grp == "Mast":
            major, grade, identity, ltype = "Mast", "A", "Mast_TPSAB1", "identity_or_phenotype"
            id_node, st_node, cl_node = "Mast_TPSAB1", "", "Mast_TPSAB1"
            l4_base = "Mast_TPSAB1"
            rat = "Broad consensus Mast cluster (TPSAB1/CPA3/KIT/CellTypist Mast)."

        else:
            # TNK_Q, Broad_Q, Doublet_Q
            major, grade, identity, ltype = grp, "Q", "Quality_excluded", "quality_Q"
            l4_base = f"{grp}_{cid}" if not cid.startswith("Q_") else cid
            rat = "QC/contamination/residual-doublet excluded from main analysis (G-35/P0-3)."

        # G-18 strict single-source rule (identical to Atlas31 L4 v1.4!)
        l4_name = f"{l4_base}_singlesource" if (ss_flag and grade != "Q") else l4_base
        main_ok = int((grade != "Q") and (not ss_flag))
        if main_ok == 0:
            dec = "Q_excluded" if grade == "Q" else "G18_source_dominant_excluded"
            id_node_eff, st_node_eff, cl_node_eff = "", "", ""
        else:
            dec = "admitted"
            id_node_eff, st_node_eff, cl_node_eff = id_node, st_node, cl_node

        rows_l4.append(dict(
            cluster_key=ck,
            group=grp,
            cluster=cid,
            l4_name=l4_name,
            cells=n,
            major=major,
            identity=identity,
            state=state,
            label_type=ltype,
            evidence_grade=grade,
            l4_main_analysis=main_ok,
            decision=dec,
            cluster_node=cl_node_eff,
            identity_node=id_node_eff,
            state_node=st_node_eff,
            source_dominant=int(ss_flag),
            quality_Q=int(grade == "Q"),
            sensitivity_AB=int(main_ok == 1 and grade in ("A", "B")),
            sensitivity_nonQ=int(grade != "Q"),
            top_source=top_src,
            top_source_share=round(top_frac, 6),
            n_sources_ge50=n_src50,
            eff_sources=round(n_eff, 3),
            med_genes=round(float(g["n_genes"].median()), 1),
            med_mt13=round(float(g["mt13_pct"].median()), 2),
            med_decontx=round(float(g["decontx_contam"].median()), 4),
            frac_dbl_0p20=round(float((g["scrublet_score"] >= 0.20).mean()), 4),
            harmony_recall=round(hrec, 4) if pd.notna(hrec) else "",
            marker_positivity_g36=mk_str,
            rationale=rat,
        ))

    L4 = pd.DataFrame(rows_l4).sort_values(["group", "cluster_key"]).reset_index(drop=True)
    # Ensure unique l4_name
    assert L4["cluster_key"].is_unique, "Duplicate cluster_key!"
    assert L4["l4_name"].is_unique, f"Duplicate l4_name: {L4[L4['l4_name'].duplicated()]['l4_name'].tolist()}"
    assert int(L4["cells"].sum()) == 4757021, f"Cell sum mismatch: {L4['cells'].sum()}"
    L4.to_csv(rel / "ici_atlas_v2_L4_v1.tsv", sep="\t", index=False)
    say(f"Wrote ici_atlas_v2_L4_v1.tsv: {len(L4)} clusters, main_analysis={int(L4['l4_main_analysis'].sum())} ({int(L4.loc[L4['l4_main_analysis']==1, 'cells'].sum()):,} cells)")

    # 5. Build 3-view non-additive node directory (`ici_atlas_v2_nodes.tsv`, exact Atlas31 schema!)
    L4_main = L4[L4["l4_main_analysis"] == 1].copy()
    node_rows = []
    for view in ("identity_node", "state_node", "cluster_node"):
        sub = L4_main[L4_main[view].astype(str).ne("")]
        for node_name, gn in sub.groupby(view, sort=True):
            grps = sorted(gn["group"].unique())
            assert len(grps) == 1, f"Node {node_name} spans multiple groups: {grps}"
            node_rows.append(dict(
                view=view,
                node=str(node_name),
                group=grps[0],
                clusters=int(len(gn)),
                cells=int(gn["cells"].sum()),
                members=",".join(gn["cluster_key"].tolist()),
            ))
    NODES = pd.DataFrame(node_rows)
    NODES.to_csv(rel / "ici_atlas_v2_nodes.tsv", sep="\t", index=False)
    view_counts = NODES.groupby("view")["node"].nunique().to_dict()
    say("Wrote ici_atlas_v2_nodes.tsv:", view_counts)

    # 6. Build full 4,757,021-cell master table (`cell_ici_atlas_v2_L4_v1_private.tsv.gz`)
    l4_idx = L4.set_index("cluster_key")
    cell_out = pd.DataFrame(index=C.index)
    cell_out.index.name = "cell_id"
    for col in ("source", "scope", "tissue_use", "patient_key_clean", "tp_use", "unit_id", "group", "cluster", "cluster_key"):
        cell_out[col] = C[col].to_numpy()
    for col in ("l4_name", "major", "identity", "state", "evidence_grade", "l4_main_analysis", "identity_node", "state_node", "cluster_node", "source_dominant", "quality_Q"):
        cell_out[col] = cell_out["cluster_key"].map(l4_idx[col]).to_numpy()

    # Add rebuilt T/NK continuous state flags & key orthogonal program scores
    for col in ("state_node", "flag_proliferating", "flag_ISG_high", "flag_stress_high",
                "prog_terminal_exhaustion", "prog_pre_exhaustion_GZMK", "prog_CD4_Tph_CXCL13", "prog_CD4_Treg_activation"):
        out_c = "tnk_state_node" if col == "state_node" else col
        cell_out[out_c] = tnk_fin[col].reindex(cell_out.index).to_numpy()

    # Add Epithelial CNV details + GSE206325 liver reference caveat
    cell_out["epi_cnv_call"] = epi_cnv["call"].reindex(cell_out.index).fillna("").to_numpy()
    cell_out["epi_cnv_strict_ge2"] = epi_cnv["strict_ge2"].reindex(cell_out.index).fillna(False).astype(np.uint8).to_numpy()
    cell_out["cnv_liver_ref_caveat"] = ((cell_out["source"] == "GSE206325") & (cell_out["group"] == "Epithelial")).astype(np.uint8)
    assert int((cell_out["group"] == "TNK").sum()) > 3000000, "TNK alignment failed!"
    assert int((cell_out["epi_cnv_call"] == "cnv_high").sum()) > 150000, "Epithelial CNV alignment failed!"

    # Add P0-1 v2 clinical columns
    for col in ("treatment_arm_canonical", "ici_arm_admissible", "ici_exposed_at_sample", "phase_harmonised", "response_harmonised", "response_definition_exact", "endpoint_family", "patient_paired_true_ici_tumour"):
        cell_out[col] = C[col].fillna("").astype(str).to_numpy()

    cell_out.to_csv(rel / "cell_ici_atlas_v2_L4_v1_private.tsv.gz", sep="\t")
    say("Wrote cell_ici_atlas_v2_L4_v1_private.tsv.gz:", len(cell_out))

    # 7. Build Unit-level Downstream Admission Gate Table (`unit_admission_v1_private.tsv.gz` & sanitized `cohort_admission_summary.tsv`)
    is_main = cell_out["l4_main_analysis"] == 1
    is_nonq = cell_out["quality_Q"] == 0
    cell_out["m_CD4_conv"] = is_main & (cell_out["identity_node"] == "TNK_CD4_conv")
    cell_out["m_CD4_Treg"] = is_main & (cell_out["identity_node"] == "TNK_CD4_Treg")
    cell_out["m_CD8_ab"] = is_main & (cell_out["identity_node"] == "TNK_CD8_ab")
    cell_out["m_NK"] = is_main & cell_out["identity_node"].isin(["TNK_NK_CD56dim", "TNK_NK_CD56bright"])
    cell_out["m_Myeloid"] = is_main & (cell_out["group"] == "Myeloid")
    cell_out["m_BPlasma"] = is_main & (cell_out["group"] == "BPlasma")
    cell_out["m_Stromal_main"] = is_main & (cell_out["group"] == "Stromal")
    cell_out["m_Stromal_nonQ"] = is_nonq & (cell_out["group"] == "Stromal")
    cell_out["m_Endo_main"] = is_main & (cell_out["group"] == "Endothelial")
    cell_out["m_Endo_nonQ"] = is_nonq & (cell_out["group"] == "Endothelial")
    cell_out["m_Epi_malig"] = (cell_out["epi_cnv_call"] == "cnv_high")

    gu = cell_out.groupby("unit_id", sort=False)
    UA = pd.DataFrame({
        "source": gu["source"].first(),
        "patient_key": gu["patient_key_clean"].first(),
        "tissue_class": gu["tissue_use"].first(),
        "scope": gu["scope"].agg(lambda s: s.value_counts().index[0]),
        "treatment_arm_canonical": gu["treatment_arm_canonical"].first(),
        "ici_arm_admissible": gu["ici_arm_admissible"].first().isin(["True", "true", "1"]),
        "ici_exposed_at_sample": gu["ici_exposed_at_sample"].first(),
        "phase_harmonised": gu["phase_harmonised"].first(),
        "response_harmonised": gu["response_harmonised"].first(),
        "response_definition_exact": gu["response_definition_exact"].first(),
        "endpoint_family": gu["endpoint_family"].first(),
        "paired_true_ici_tumour": gu["patient_paired_true_ici_tumour"].first().isin(["True", "true", "1"]),
        "total_cells": gu.size(),
        "main_analysis_cells": is_main.groupby(cell_out["unit_id"]).sum().reindex(gu.size().index).fillna(0).astype(int),
        "n_CD4_conv": gu["m_CD4_conv"].sum(),
        "n_CD4_Treg": gu["m_CD4_Treg"].sum(),
        "n_CD8_ab": gu["m_CD8_ab"].sum(),
        "n_NK": gu["m_NK"].sum(),
        "n_Myeloid_main": gu["m_Myeloid"].sum(),
        "n_BPlasma_main": gu["m_BPlasma"].sum(),
        "n_Stromal_main": gu["m_Stromal_main"].sum(),
        "n_Stromal_nonQ": gu["m_Stromal_nonQ"].sum(),
        "n_Endo_main": gu["m_Endo_main"].sum(),
        "n_Endo_nonQ": gu["m_Endo_nonQ"].sum(),
        "n_Epi_malig_cnv_high": gu["m_Epi_malig"].sum(),
    })
    assert len(UA) == len(U_clin), f"UA unit count {len(UA)} != U_clin {len(U_clin)}"
    UA["n_CD4_total"] = UA["n_CD4_conv"] + UA["n_CD4_Treg"]
    UA["n_TNK_main"] = UA["n_CD4_total"] + UA["n_CD8_ab"] + UA["n_NK"]
    UA["gate_tumour"] = UA["tissue_class"].isin(["tumour", "tumour_metastasis"])
    UA["gate_composition_backbone"] = UA["gate_tumour"] & UA["scope"].eq("backbone")
    UA["gate_state_tumour"] = UA["gate_tumour"] & UA["scope"].isin(["backbone", "query_tumour"])
    UA["gate_tnk_ready"] = UA["gate_state_tumour"] & (UA["n_TNK_main"] >= 200) & (UA["n_CD4_total"] >= 100) & (UA["n_CD8_ab"] >= 100)
    UA["gate_true_ici_response_ready"] = UA["gate_tnk_ready"] & UA["ici_arm_admissible"] & UA["response_harmonised"].isin(["R", "NR"])
    # Strict paired readiness: patient must have BOTH a pre-ICI tumour unit AND a post-ICI tumour unit passing gate_tnk_ready!
    tnk_ici = UA[UA["gate_tnk_ready"] & UA["ici_arm_admissible"] & UA["paired_true_ici_tumour"]]
    pre_pats = set(zip(tnk_ici.loc[tnk_ici["phase_harmonised"].isin(["pre", "post_chemo_pre_ici"]), "source"],
                       tnk_ici.loc[tnk_ici["phase_harmonised"].isin(["pre", "post_chemo_pre_ici"]), "patient_key"]))
    post_pats = set(zip(tnk_ici.loc[tnk_ici["phase_harmonised"].eq("post"), "source"],
                        tnk_ici.loc[tnk_ici["phase_harmonised"].eq("post"), "patient_key"]))
    both_paired_pats = pre_pats & post_pats
    UA["gate_true_ici_paired_both_ready"] = [
        ((s, pk) in both_paired_pats) and bool(r)
        for s, pk, r in zip(UA["source"], UA["patient_key"], UA["gate_tnk_ready"])
    ]
    UA["gate_4view_niche_backbone"] = UA["gate_composition_backbone"] & (UA["n_CD8_ab"] >= 20) & (UA["n_CD4_total"] >= 20) & (UA["n_Myeloid_main"] >= 20) & (UA["n_Stromal_nonQ"] >= 20)
    UA["gate_5view_niche_backbone"] = UA["gate_4view_niche_backbone"] & (UA["n_BPlasma_main"] >= 20)
    UA["gate_6view_niche_backbone"] = UA["gate_5view_niche_backbone"] & (UA["n_Endo_nonQ"] >= 20)
    UA["gse266919_non_recist_sd_caveat"] = UA["source"].eq("GSE266919")
    UA.to_csv(rel / "unit_admission_v1_private.tsv.gz", sep="\t")

    # Sanitized cohort admission summary
    csumm = (
        UA[UA["gate_tumour"]]
        .groupby(["source", "scope", "ici_arm_admissible", "endpoint_family"], dropna=False)
        .agg(
            tumour_units=("total_cells", "size"),
            tumour_patients=("patient_key", "nunique"),
            units_tnk_ready=("gate_tnk_ready", "sum"),
            pats_true_ici_resp_ready=("gate_true_ici_response_ready", lambda s: int(UA.loc[s.index[s], "patient_key"].nunique())),
            pats_R_ready=("gate_true_ici_response_ready", lambda s: int(UA.loc[s.index[s & (UA.loc[s.index, "response_harmonised"] == "R")], "patient_key"].nunique())),
            pats_NR_ready=("gate_true_ici_response_ready", lambda s: int(UA.loc[s.index[s & (UA.loc[s.index, "response_harmonised"] == "NR")], "patient_key"].nunique())),
            pats_paired_ici_clinical=("paired_true_ici_tumour", lambda s: int(UA.loc[s.index[s], "patient_key"].nunique())),
            pats_paired_ici_both_tnk_ready=("gate_true_ici_paired_both_ready", lambda s: int(UA.loc[s.index[s], "patient_key"].nunique())),
            units_4view_backbone=("gate_4view_niche_backbone", "sum"),
            units_5view_backbone=("gate_5view_niche_backbone", "sum"),
            units_6view_backbone=("gate_6view_niche_backbone", "sum"),
        )
        .reset_index()
        .sort_values(["ici_arm_admissible", "endpoint_family", "source"], ascending=[False, True, True])
    )
    csumm.to_csv(rel / "cohort_admission_summary.tsv", sep="\t", index=False)

    # 8. Write pure-stdlib verify.py & SHA256SUMS mirroring Atlas31 L4 v1.4!
    n_cl = int(len(L4))
    n_main_cl = int(L4["l4_main_analysis"].sum())
    n_main_cells = int(L4.loc[L4["l4_main_analysis"] == 1, "cells"].sum())
    n_id = int(view_counts.get("identity_node", 0))
    n_st = int(view_counts.get("state_node", 0))
    n_cn = int(view_counts.get("cluster_node", 0))

    verify_code = f'''"""Verify ICI Atlas v2 L4 v1 release with the Python standard library (mirrors Atlas31 L4 v1.4)."""
import csv
import hashlib
from pathlib import Path

root = Path(__file__).resolve().parent
for line in (root / "SHA256SUMS").read_text().splitlines():
    if not line.strip():
        continue
    digest, name = line.split()
    if hashlib.sha256((root / name).read_bytes()).hexdigest() != digest:
        raise ValueError(f"SHA256 mismatch: {{name}}")


def rows(name):
    with (root / name).open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\\t"))


data = rows("ici_atlas_v2_L4_v1.tsv")
nodes = rows("ici_atlas_v2_nodes.tsv")
assert len(data) == len({{(r["group"], r["cluster"]) for r in data}}) == {n_cl}
assert len({{r["l4_name"] for r in data}}) == {n_cl}
assert sum(int(r["cells"]) for r in data) == 4757021
main = [r for r in data if r["l4_main_analysis"] == "1"]
assert len(main) == {n_main_cl} and sum(int(r["cells"]) for r in main) == {n_main_cells}
for r in data:
    assert r["cluster_key"] == r["group"] + "_" + r["cluster"]
    assert (r in main) == (r["evidence_grade"] != "Q" and float(r["top_source_share"]) < 0.5)
for view, size in [("identity_node", {n_id}), ("state_node", {n_st}), ("cluster_node", {n_cn})]:
    table = [n for n in nodes if n["view"] == view]
    assert len(table) == len({{n["node"] for n in table}}) == size
    assert {{n["node"] for n in table}} == {{r[view] for r in main if r[view]}}
    for n in table:
        hits = [r for r in main if r[view] == n["node"]]
        assert n["members"].split(",") == [r["cluster_key"] for r in hits]
        assert int(n["cells"]) == sum(int(r["cells"]) for r in hits)
        assert {{r["group"] for r in hits}} == {{n["group"]}}
print(f"ICI Atlas v2 L4 v1 OK: {n_cl} clusters, {n_main_cl} eligible ({n_main_cells:,} cells), {n_id}/{n_st}/{n_cn} nodes")
'''
    (rel / "verify.py").write_text(verify_code)

    # Write SHA256SUMS for all sanitized public release files
    pub_files = ["ici_atlas_v2_L4_v1.tsv", "ici_atlas_v2_nodes.tsv", "cohort_admission_summary.tsv", "verify.py"]
    sums = [f"{sha256_file(rel / fn)}  {fn}" for fn in pub_files]
    (rel / "SHA256SUMS").write_text("\n".join(sums) + "\n")

    receipt = dict(
        total_cells=4757021,
        total_clusters=n_cl,
        main_analysis_clusters=n_main_cl,
        main_analysis_cells=n_main_cells,
        main_analysis_frac=round(n_main_cells / 4757021, 4),
        excluded_Q_clusters=int((L4["quality_Q"] == 1).sum()),
        excluded_Q_cells=int(L4.loc[L4["quality_Q"] == 1, "cells"].sum()),
        excluded_G18_nonQ_clusters=int(((L4["source_dominant"] == 1) & (L4["quality_Q"] == 0)).sum()),
        excluded_G18_nonQ_cells=int(L4.loc[(L4["source_dominant"] == 1) & (L4["quality_Q"] == 0), "cells"].sum()),
        nodes_by_view=view_counts,
        grade_counts=L4["evidence_grade"].value_counts().to_dict(),
        seconds=round(time.time() - t0, 1),
    )
    (rel / "release_receipt.json").write_text(json.dumps(receipt, indent=2))
    print("\n=== RELEASE RECEIPT ===", json.dumps(receipt, indent=2), flush=True)
    say("P2-1 RELEASE BUILD DONE.")


if __name__ == "__main__":
    main()
