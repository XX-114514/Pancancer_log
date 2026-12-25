#!/usr/bin/env python3
"""Fast companion to 70_p0_p2_full_audit.py: finishes P1-2 DC join, P1-3 T/NK identity purity,
P1-4 Epithelial CNV readiness + Stromal CAF_ap, AND checks GSE169246 vs GSE266919 overlap + raw clinical metadata."""
import argparse, json, os, time
from pathlib import Path
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run_dir")
    ap.add_argument("prep_dir")
    ap.add_argument("out_dir")
    a = ap.parse_args()
    t0 = time.time()
    run, prep, out = Path(a.run_dir), Path(a.prep_dir), Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    say = lambda *m: print(f"[{time.time()-t0:6.1f}s]", *m, flush=True)

    # 1. Fixed P1-2 Myeloid DC G-36/G-37 & P1-4 Stromal CAF_ap
    mye_mk = pd.read_csv(run / "stage6_fine/v4_myeloid/clusters/cluster_marker_detection_leiden_r2.5.tsv", sep="\t", index_col=0)
    mye_mk.index = mye_mk.index.astype(int)
    mye_lab = pd.read_csv(run / "stage6_fine/v4_myeloid/labels_v1/cluster_labels.tsv", sep="\t").set_index("cluster")
    mye_lab.index = mye_lab.index.astype(int)
    mye_rv = pd.read_csv(run / "stage6_fine/v4_myeloid/clusters/cluster_review_leiden_r2.5.tsv", sep="\t").set_index("cluster")
    mye_rv.index = mye_rv.index.astype(int)
    dc_cols = [c for c in ["CD1C", "FCER1A", "CLEC10A", "CLEC9A", "XCR1", "LAMP3", "CCR7", "LILRA4", "CD14", "VCAN", "C1QA", "SPP1", "CD68", "CSF3R"] if c in mye_mk.columns]
    mye_dc = mye_rv[["cells"]].join(mye_lab[["label", "confidence"]]).join(mye_mk[dc_cols])
    mye_dc_flag = mye_dc[(mye_dc["CD1C"] >= 0.20) | (mye_dc["FCER1A"] >= 0.20) | (mye_dc["CLEC10A"] >= 0.35) | (mye_dc["CLEC9A"] >= 0.20) | (mye_dc["LAMP3"] >= 0.25) | (mye_dc["LILRA4"] >= 0.20)]
    mye_dc_flag.round(3).to_csv(out / "p1_2_myeloid_dc_absolute_positivity_g36.tsv", sep="\t")

    str_mk = pd.read_csv(run / "stage6_fine/v4_stromal/clusters/cluster_marker_detection_leiden_r2.5.tsv", sep="\t", index_col=0)
    str_mk.index = str_mk.index.astype(int)
    str_lab = pd.read_csv(run / "stage6_fine/v4_stromal/labels_v1/cluster_labels.tsv", sep="\t").set_index("cluster")
    str_lab.index = str_lab.index.astype(int)
    str_rv = pd.read_csv(run / "stage6_fine/v4_stromal/clusters/cluster_review_leiden_r2.5.tsv", sep="\t").set_index("cluster")
    str_rv.index = str_rv.index.astype(int)
    ap_cols = [c for c in ["COL1A1", "DCN", "HLA-DRA", "CD74", "SLPI", "PTPRC", "POSTN", "PI16", "CXCL14", "CCL19", "MYH11", "NOTCH3"] if c in str_mk.columns]
    str_ap = str_rv[["cells"]].join(str_lab[["label", "confidence"]]).join(str_mk[ap_cols])
    str_ap[(str_ap["HLA-DRA"] >= 0.30) & (str_ap["CD74"] >= 0.50)].round(3).to_csv(out / "p1_4_stromal_caf_ap_candidates.tsv", sep="\t")
    say("Fixed DC & CAF_ap tables")

    # 2. Load scope + merged fine atlas (minimal columns)
    sc_cols = ["cell_uid", "source", "shard", "patient_key", "patient_verified", "timepoint", "timepoint_verified", "tissue_class", "scope", "response", "author_major", "author_fine"]
    C = pd.read_csv(run / "cell_scope_v3_private.tsv.gz", sep="\t", dtype={"cell_uid": str}, keep_default_na=False, na_values=[""], usecols=sc_cols, low_memory=False)
    C = C[C["scope"].ne("excluded")].copy()
    C.index = (C["source"] + "::" + C["shard"] + "::" + C["cell_uid"]).to_numpy()
    M = pd.read_csv(run / "stage6_fine/merged_atlas_v1/cell_atlas_fine_private.tsv.gz", sep="\t", index_col=0,
                    usecols=lambda c: c in ("", "Unnamed: 0", "final_broad", "L2_compartment", "L3_state", "stability_tier", "label_source"), low_memory=False)
    C = C.join(M, how="inner")
    say("Loaded scope+merged:", len(C))

    # 3. Inspect GSE169246 vs GSE266919 exact cell counts for shared patient suffixes (sanitized counts only!)
    d16 = C[C["source"].eq("GSE169246")].copy()
    d26 = C[C["source"].eq("GSE266919")].copy()
    d16["psuf"] = d16["patient_key"].astype(str).str.split("::").str[-1]
    d26["psuf"] = d26["patient_key"].astype(str).str.split("::").str[-1]
    shared_tnbc = sorted(set(d16["psuf"]) & set(d26["psuf"]))
    # Check barcode overlap (strip prefix before last underscore or check exact cell_uid substring)
    b16 = set(d16["cell_uid"].astype(str).str.extract(r"([ACGT]{16})")[0].dropna())
    b26 = set(d26["cell_uid"].astype(str).str.extract(r"([ACGT]{16})")[0].dropna())
    ov_info = dict(
        gse169246_patients=int(d16["psuf"].nunique()),
        gse266919_patients=int(d26["psuf"].nunique()),
        shared_patient_id_count=len(shared_tnbc),
        gse169246_cells_in_shared_ids=int(d16["psuf"].isin(shared_tnbc).sum()),
        gse266919_cells_in_shared_ids=int(d26["psuf"].isin(shared_tnbc).sum()),
        gse169246_unique_16bp_barcodes=len(b16),
        gse266919_unique_16bp_barcodes=len(b26),
        gse169246_tumour_cells_in_shared=int(d16[d16["psuf"].isin(shared_tnbc) & d16["tissue_class"].eq("tumour")].shape[0]),
        gse266919_tumour_cells_in_shared=int(d26[d26["psuf"].isin(shared_tnbc) & d26["tissue_class"].eq("tumour")].shape[0]),
        gse169246_tissues=d16["tissue_class"].value_counts().to_dict(),
        gse266919_tissues=d26["tissue_class"].value_counts().to_dict(),
    )
    json.dump(ov_info, open(out / "p0_1_tnbc_overlap_check.json", "w"), indent=2)
    say("TNBC overlap check:", ov_info)

    # 4. P1-3 T/NK identity purity & collapsed L2 Harmony recall
    tnk_h5 = ad.read_h5ad(run / "stage6_fine/v4_t_nk/assemble/counts_t_nk.h5ad", backed="r")
    tsym = pd.Index(tnk_h5.var["gene_symbol"].astype(str))
    id_genes = ["CD3D", "CD3E", "CD4", "CD40LG", "CD8A", "CD8B", "FOXP3", "IL2RA", "SLC4A10", "KLRB1", "TRDC", "TRDV1", "TYROBP", "FCGR3A", "XCL1", "KLRC1", "KIT", "ISG15", "MKI67", "HSPA1A"]
    id_idx = np.array([int(np.flatnonzero(tsym == g)[0]) for g in id_genes], dtype=np.int32)
    t_obs = tnk_h5.obs_names
    t_st = C["L3_state"].reindex(t_obs).astype(str).to_numpy()
    t_comp = C["L2_compartment"].reindex(t_obs).astype(str).to_numpy()
    M_id = sp.vstack([sp.csr_matrix(tnk_h5.X[s:min(tnk_h5.n_obs, s+400000)])[:, id_idx] for s in range(0, tnk_h5.n_obs, 400000)], format="csc")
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
            cd4_share_of_singlepos=round(c4_only / max(c4_only + c8_only, 1e-6), 4),
        )
        for g, dv in zip(id_genes, det_all):
            row[g] = round(float(dv), 3)
        tnk_id_rows.append(row)
    pd.DataFrame(tnk_id_rows).sort_values(["L2_compartment", "cells"], ascending=[True, False]).to_csv(out / "p1_3_tnk_identity_purity_audit.tsv", sep="\t", index=False)

    harm_tnk = pd.read_csv(run / "stage6_fine/v4_t_nk/clusters_alt_harmony/cell_t_nk_clusters_private.tsv.gz",
                           sep="\t", index_col=0, usecols=lambda c: c in ("", "Unnamed: 0", "leiden_r2", "leiden_r3"))
    harm_tnk = harm_tnk.reindex(t_obs)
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
    say("P1-3 done")

    # 5. P1-4 Epithelial CNV readiness audit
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

    # 6. Check raw object_inspection_private.json for treatment/clinical columns in the 11 unpopulated sources!
    insp_path = prep / "tables" / "object_inspection_private.json"
    if insp_path.exists():
        insp = json.loads(insp_path.read_text())
        raw_cols_summary = []
        if isinstance(insp, list):
            for it in insp:
                cols = it.get("obs_columns", it.get("columns", []))
                clin = [c for c in cols if any(k in c.lower() for k in ("treat", "drug", "arm", "regim", "chemo", "ici", "pd1", "pdl1", "resp", "time", "stage", "grade", "pat", "donor", "clin", "outcom", "group", "therap", "site", "tissue"))]
                raw_cols_summary.append(dict(source=it.get("source", ""), shard=it.get("shard", ""), clin_cols=",".join(clin[:30])))
        elif isinstance(insp, dict):
            for k, it in insp.items():
                if isinstance(it, dict):
                    cols = it.get("obs_columns", it.get("columns", []))
                    clin = [c for c in cols if any(k2 in str(c).lower() for k2 in ("treat", "drug", "arm", "regim", "chemo", "ici", "pd1", "pdl1", "resp", "time", "stage", "grade", "pat", "donor", "clin", "outcom", "group", "therap", "site", "tissue"))]
                    raw_cols_summary.append(dict(key=k, clin_cols=",".join(map(str, clin[:30]))))
        pd.DataFrame(raw_cols_summary).to_csv(out / "p0_1_raw_object_clinical_columns.tsv", sep="\t", index=False)

    say("ALL TAIL AUDITS DONE")


if __name__ == "__main__":
    main()
