#!/usr/bin/env python3
"""Downstream readiness audit (design-only, zero statistical tests, zero patient IDs exported)
on the Option-A remediated + Stage 6 fine-annotated ICI Atlas v2 (ici_v2_remediated_20261217).

Audits exact sample/patient/unit counts for:
  1. Paired timepoint analysis (pre vs post/progression within verified patient_key, tumour)
  2. ICI response association (stratified strictly by imaging_clinical vs pathological endpoints)
  3. Multi-lineage CoVarNet & DIALOGUE multicellular niche discovery across clean Stage 6 views.

Usage:
  69_downstream_readiness_audit.py RUN_DIR OUT_DIR
"""
import argparse, json, time
from pathlib import Path
import numpy as np
import pandas as pd

ENDPOINT = {
    "GSE241934": "pathological",
    "GSE200996": "pathological",
    "GSE206325": "imaging_clinical",
    "GSE246613": "imaging_clinical",
    "GSE266919": "imaging_clinical",
    "GSE315928": "imaging_clinical",
    "GSE294273": "imaging_clinical",
}
PRE = {"pre", "Pre", "Pre-treatment", "Base", "Baseline", "B", "pre_treatment", "Pre_treatment", "pre_any_treatment", "untreated", "post_chemo_pre_ici"}
POST = {"post", "post2", "Post", "Post-treatment", "PD1", "RTPD1", "W2", "W4", "M3", "on_treatment", "post_treatment", "on_or_post", "post_neoadjuvant_resection"}
PROG = {"Progression", "progression"}
STAGE_NOT_TIMEPOINT = {"GSE236581"}


def parse_response(src, raw):
    r = str(raw).strip()
    if not r or r == "NA":
        return "NA"
    if src == "GSE206325":
        return "R" if r == "anti-PD1_R" else ("NR" if r == "anti-PD1_NR" else "NA")
    if src in ("GSE266919", "GSE246613"):
        if r in ("R", "R1", "R2"):
            return "R"
        if r == "NR":
            return "NR"
        return "NA"
    if src == "GSE241934":
        if "non-MPR" in r:
            return "NR"
        if "pCR" in r or "MPR" in r:
            return "R"
        return "NA"
    if src == "GSE200996":
        if "Path_response=High" in r or r == "High":
            return "R"
        if "Path_response=Low" in r or r == "Low":
            return "NR"
        if "Path_response=Medium" in r or r == "Medium":
            return "ordinal_only"
        return "NA"
    if src == "GSE315928":
        if "Nonresponder" in r:
            return "NR"
        if "Responder" in r:
            return "R"
        return "NA"
    if src == "GSE294273":
        if r in ("CMR", "PR"):
            return "R"
        if r == "PD":
            return "NR"
        return "NA"
    return "NA"


def main():
    p = argparse.ArgumentParser()
    p.add_argument("run_dir")
    p.add_argument("out_dir")
    a = p.parse_args()

    t0 = time.time()
    run_dir = Path(a.run_dir)
    out_dir = Path(a.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # Load scope + merged fine atlas
    sc_hdr = set(pd.read_csv(run_dir / "cell_scope_v3_private.tsv.gz", sep="\t", nrows=0).columns)
    use_sc = [c for c in [
        "cell_uid", "source", "shard", "patient_key", "patient_verified",
        "timepoint", "timepoint_verified", "tissue_class", "response",
        "response_verified", "treatment_or_group", "capture_scope", "scope"
    ] if c in sc_hdr]
    C = pd.read_csv(
        run_dir / "cell_scope_v3_private.tsv.gz", sep="\t", dtype={"cell_uid": str},
        keep_default_na=False, na_values=[""], usecols=use_sc
    )
    C = C[C["scope"].ne("excluded")].copy()
    C.index = (C["source"] + "::" + C["shard"] + "::" + C["cell_uid"]).to_numpy()

    M = pd.read_csv(
        run_dir / "stage6_fine" / "merged_atlas_v1" / "cell_atlas_fine_private.tsv.gz",
        sep="\t", index_col=0,
        usecols=lambda c: c in ("", "Unnamed: 0", "L1_broad", "L2_compartment", "L3_state", "stability_tier", "label_source")
    )
    C = C.join(M, how="inner")
    assert len(C) == len(M), f"Alignment mismatch: {len(C)} vs {len(M)}"

    # Resolve verified fields cleanly
    pv = C["patient_verified"].astype(str).str.lower().isin({"true", "1", "1.0"}) if "patient_verified" in C.columns else pd.Series(True, index=C.index)
    C["pv"] = pv
    tv = C["timepoint_verified"].fillna("").astype(str) if "timepoint_verified" in C.columns else pd.Series("", index=C.index)
    C["tp_use"] = np.where(tv.ne(""), tv, C["timepoint"].fillna("NA").astype(str))
    rv = C["response_verified"].fillna("").astype(str) if "response_verified" in C.columns else pd.Series("", index=C.index)
    C["resp_raw"] = np.where(rv.ne(""), rv, C["response"].fillna("NA").astype(str))
    C["tissue_use"] = C["tissue_class"].fillna("unverified").replace("", "unverified").astype(str)
    C["patient_key"] = C["patient_key"].fillna(C["source"] + "::unknown")
    C["unit"] = C["source"] + "|" + C["patient_key"] + "|" + C["tp_use"] + "|" + C["tissue_use"]

    # Clean biological view assignment (excluding qc_flag / Contam_* / Unresolved_*)
    is_clean = ~C["stability_tier"].eq("qc_flag")
    C["view"] = ""
    C.loc[is_clean & C["L2_compartment"].eq("CD8"), "view"] = "CD8T"
    C.loc[is_clean & C["L2_compartment"].isin(["CD4", "Treg"]), "view"] = "CD4T"
    C.loc[is_clean & C["L2_compartment"].isin(["NK", "ILC"]), "view"] = "NK_ILC"
    C.loc[is_clean & C["label_source"].eq("fine_myeloid"), "view"] = "Myeloid"
    C.loc[is_clean & C["label_source"].eq("fine_b_plasma"), "view"] = "B_Plasma"
    C.loc[is_clean & C["label_source"].eq("fine_stromal"), "view"] = "Stromal"
    C.loc[is_clean & C["label_source"].eq("fine_endothelial"), "view"] = "Endothelial"
    C["is_tnk_clean"] = is_clean & C["label_source"].eq("fine_t_nk")

    # Build unit table (kept in memory only; ONLY aggregate cohort summaries written)
    g = C.groupby("unit", sort=False)
    U = pd.DataFrame({
        "source": g["source"].first(),
        "patient_key": g["patient_key"].first(),
        "pv": g["pv"].all(),
        "timepoint": g["tp_use"].first(),
        "tissue_class": g["tissue_use"].first(),
        "scope": g["scope"].agg(lambda s: s.value_counts().idxmax()),
        "resp_raw": g["resp_raw"].first(),
        "total_cells": g.size(),
        "tnk_clean": g["is_tnk_clean"].sum(),
    })
    ct_v = pd.crosstab(C["unit"], C["view"])
    for v in ("CD8T", "CD4T", "NK_ILC", "Myeloid", "B_Plasma", "Stromal", "Endothelial"):
        U[f"n_{v}"] = ct_v[v].reindex(U.index).fillna(0).astype(int) if v in ct_v.columns else 0

    U["phase"] = [
        "NA" if s in STAGE_NOT_TIMEPOINT else (
            "pre" if t in PRE else "post" if t in POST else "progression" if t in PROG else "other"
        )
        for s, t in zip(U["source"], U["timepoint"])
    ]
    U["response"] = [parse_response(s, r) for s, r in zip(U["source"], U["resp_raw"])]
    U["endpoint"] = [ENDPOINT.get(s, "NA") if rr != "NA" else "NA" for s, rr in zip(U["source"], U["response"])]

    # Restrict to verified-patient tumour units (primary tier)
    T = U[U["pv"] & U["tissue_class"].eq("tumour")].copy()
    T["ok_tnk"] = (T["tnk_clean"] >= 200) & (T["n_CD4T"] >= 100) & (T["n_CD8T"] >= 100)
    T["ok_mye"] = T["n_Myeloid"] >= 50
    T["ok_bp"] = T["n_B_Plasma"] >= 50
    T["ok_str"] = T["n_Stromal"] >= 30
    T["ok_endo"] = T["n_Endothelial"] >= 30

    # ---- 1. Paired Timepoint Audit (pre + post within same patient, tumour) ----
    pair_rows = []
    for src, d in T.groupby("source"):
        p_all = d.groupby("patient_key")["phase"].apply(set)
        both_any = [k for k, s in p_all.items() if ("pre" in s and "post" in s)]
        both_tnk = []
        both_mye = []
        both_bp = []
        both_str = []
        both_endo = []
        for col, lst in (("ok_tnk", both_tnk), ("ok_mye", both_mye), ("ok_bp", both_bp), ("ok_str", both_str), ("ok_endo", both_endo)):
            ps = d[d[col]].groupby("patient_key")["phase"].apply(set)
            lst.extend([k for k, s in ps.items() if ("pre" in s and "post" in s)])
        if len(both_any) > 0:
            pair_rows.append(dict(
                source=src,
                paired_patients_any_tumour=len(both_any),
                paired_tnk_ge200=len(both_tnk),
                paired_myeloid_ge50=len(both_mye),
                paired_b_plasma_ge50=len(both_bp),
                paired_stromal_ge30=len(both_str),
                paired_endothelial_ge30=len(both_endo),
                unique_raw_timepoints=",".join(sorted(d["timepoint"].unique())[:8]),
            ))
    pair_df = pd.DataFrame(pair_rows).sort_values("paired_patients_any_tumour", ascending=False)
    pair_df.to_csv(out_dir / "audit_paired_timepoints_by_source.tsv", sep="\t", index=False)

    # ---- 2. Response Association Audit (stratified by endpoint family & phase) ----
    resp_rows = []
    for src, d in U[U["pv"] & U["response"].isin(["R", "NR", "ordinal_only"])].groupby("source"):
        for tc, dt in d.groupby("tissue_class"):
            if tc not in ("tumour", "unverified"):
                continue
            for ph, dp in dt.groupby("phase"):
                ok_t = (dp["tnk_clean"] >= 200) & (dp["n_CD4T"] >= 100) & (dp["n_CD8T"] >= 100)
                ok_m = dp["n_Myeloid"] >= 50
                ok_b = dp["n_B_Plasma"] >= 50
                ok_s = dp["n_Stromal"] >= 30
                ok_e = dp["n_Endothelial"] >= 30
                resp_rows.append(dict(
                    source=src,
                    endpoint_family=dp["endpoint"].iloc[0],
                    tissue_class=tc,
                    phase=ph,
                    n_units_R=int((dp["response"] == "R").sum()),
                    n_units_NR=int((dp["response"] == "NR").sum()),
                    n_units_ord=int((dp["response"] == "ordinal_only").sum()),
                    n_patients_R=int(dp.loc[dp["response"] == "R", "patient_key"].nunique()),
                    n_patients_NR=int(dp.loc[dp["response"] == "NR", "patient_key"].nunique()),
                    ok_tnk_R=int((ok_t & (dp["response"] == "R")).sum()),
                    ok_tnk_NR=int((ok_t & (dp["response"] == "NR")).sum()),
                    ok_mye_units=int(ok_m.sum()),
                    ok_bp_units=int(ok_b.sum()),
                    ok_str_units=int(ok_s.sum()),
                    ok_endo_units=int(ok_e.sum()),
                ))
    resp_df = pd.DataFrame(resp_rows).sort_values(["endpoint_family", "tissue_class", "source", "phase"])
    resp_df.to_csv(out_dir / "audit_response_by_source_phase.tsv", sep="\t", index=False)

    # ---- 3. Multi-Lineage CoVarNet & DIALOGUE Niche Readiness ----
    niche_rows = []
    for scope_name, d in [("backbone_tumour", T[T["scope"].eq("backbone")]), ("all_tumour", T)]:
        for src, ds in d.groupby("source"):
            v4_20 = ((ds["n_CD8T"] >= 20) & (ds["n_CD4T"] >= 20) & (ds["n_Myeloid"] >= 20) & (ds["n_Stromal"] >= 20))
            v5_20 = v4_20 & (ds["n_B_Plasma"] >= 20)
            v6_20 = v5_20 & (ds["n_Endothelial"] >= 20)
            v4_50 = ((ds["n_CD8T"] >= 50) & (ds["n_CD4T"] >= 50) & (ds["n_Myeloid"] >= 50) & (ds["n_Stromal"] >= 50))
            v5_50 = v4_50 & (ds["n_B_Plasma"] >= 50)
            v6_30e = v5_50 & (ds["n_Endothelial"] >= 30)
            niche_rows.append(dict(
                scope_tier=scope_name,
                source=src,
                tumour_units=int(len(ds)),
                tumour_patients=int(ds["patient_key"].nunique()),
                fit_4view_ge20=int(v4_20.sum()),
                fit_5view_ge20=int(v5_20.sum()),
                fit_6view_ge20=int(v6_20.sum()),
                fit_4view_ge50=int(v4_50.sum()),
                fit_5view_ge50=int(v5_50.sum()),
                fit_6view_50_30e=int(v6_30e.sum()),
            ))
    niche_df = pd.DataFrame(niche_rows).sort_values(["scope_tier", "fit_4view_ge20"], ascending=[True, False])
    niche_df.to_csv(out_dir / "audit_covarnet_dialogue_readiness.tsv", sep="\t", index=False)

    # Also log raw timepoint & response values per source for metadata verification
    raw_meta = []
    for src, d in U.groupby("source"):
        raw_meta.append(dict(
            source=src,
            total_units=int(len(d)),
            verified_tumour_units=int((d["pv"] & d["tissue_class"].eq("tumour")).sum()),
            backbone_tumour_units=int((d["pv"] & d["tissue_class"].eq("tumour") & d["scope"].eq("backbone")).sum()),
            raw_responses="|".join(sorted(set(d["resp_raw"]) - {"NA", ""})[:10]),
            raw_timepoints="|".join(sorted(set(d["timepoint"]) - {"NA", ""})[:10]),
        ))
    pd.DataFrame(raw_meta).to_csv(out_dir / "audit_source_metadata_overview.tsv", sep="\t", index=False)

    # Print clean summary
    bb = niche_df[niche_df["scope_tier"] == "backbone_tumour"]
    at = niche_df[niche_df["scope_tier"] == "all_tumour"]
    summary = dict(
        total_cells=int(len(C)),
        verified_tumour_units=int(len(T)),
        verified_tumour_patients=int(T["patient_key"].nunique()),
        paired_sources=int(len(pair_df)),
        paired_patients_any_tumour=int(pair_df["paired_patients_any_tumour"].sum()) if len(pair_df) else 0,
        paired_patients_tnk_ge200=int(pair_df["paired_tnk_ge200"].sum()) if len(pair_df) else 0,
        paired_patients_myeloid_ge50=int(pair_df["paired_myeloid_ge50"].sum()) if len(pair_df) else 0,
        paired_patients_b_plasma_ge50=int(pair_df["paired_b_plasma_ge50"].sum()) if len(pair_df) else 0,
        paired_patients_stromal_ge30=int(pair_df["paired_stromal_ge30"].sum()) if len(pair_df) else 0,
        paired_patients_endothelial_ge30=int(pair_df["paired_endothelial_ge30"].sum()) if len(pair_df) else 0,
        backbone_fit_4view_ge20=int(bb["fit_4view_ge20"].sum()),
        backbone_fit_5view_ge20=int(bb["fit_5view_ge20"].sum()),
        backbone_fit_6view_ge20=int(bb["fit_6view_ge20"].sum()),
        backbone_fit_4view_ge50=int(bb["fit_4view_ge50"].sum()),
        backbone_fit_6view_50_30e=int(bb["fit_6view_50_30e"].sum()),
        all_tumour_fit_4view_ge20=int(at["fit_4view_ge20"].sum()),
        all_tumour_fit_6view_ge20=int(at["fit_6view_ge20"].sum()),
        seconds=round(time.time() - t0, 1),
    )
    json.dump(summary, open(out_dir / "downstream_readiness_summary.json", "w"), indent=2)
    print(json.dumps(summary, indent=2), flush=True)
    print("\n--- PAIRED ---\n" + pair_df.to_string(index=False))
    print("\n--- RESPONSE ---\n" + resp_df.to_string(index=False))
    print("\n--- NICHE (BACKBONE TUMOUR) ---\n" + bb[bb["tumour_units"] > 0].to_string(index=False))


if __name__ == "__main__":
    main()
