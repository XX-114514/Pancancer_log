#!/usr/bin/env python3
"""P0-1 (v2 Final Canonical Reconciliation): Unify per-patient treatment arm, ICI exposure,
timepoint/phase, response definition, endpoint family, and paired status across ALL 16 ICI Atlas v2
cohorts using verified primary sources:
  1. cell_scope_v3_private.tsv.gz (verified keys for GSE200996, GSE241934, GSE294273, GSE305078, GSE315928)
  2. P1_labels/tables/clinical_manifest_v2_unit_v4_private.tsv (verified per-patient arms & responses
     for GSE123813, GSE169246, GSE176021, GSE206325, GSE235863, GSE236581, GSE246613, GSE256326,
     GSE266919, GSE286827, GSE294109)
  3. Exact shard-matched raw zarr `obs` for GSE266919 (Nab-PTX / PTX / Nab-PTX+Anti-PD-L1 / PTX+Anti-PD-L1
     + Efficacy PR/SD/PD) and GSE235863 (sample-encoded pre/post timepoints!)
  4. geo_gsm_characteristics_all_v1.tsv check for GSE236581 (verifying I/II/III/IV meaning per G-12)

Outputs (in OUT_DIR/p0_1_clinical_v2/):
  - patient_clinical_master_v2_private.tsv.gz  (canonical per-patient master table, server-private)
  - unit_clinical_master_v2_private.tsv.gz     (canonical per-unit master table, server-private)
  - cohort_arm_reconciliation_v2_summary.tsv   (sanitized per-cohort x arm x endpoint x pairing table)
  - gse236581_geo_stage_vs_timepoint_audit.txt (sanitized GEO check for I/II/III/IV)
  - clinical_reconciliation_receipt.json

Usage:
  71b_p0_1_canonical_clinical_v2.py RUN_DIR P1_LABELS_DIR DEDUP_DIR OUT_DIR
"""
import argparse, json, os, re, time
from pathlib import Path

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[v] = "4"

import numpy as np
import pandas as pd
import zarr
from anndata.io import read_elem


def clean_pat_id(source: str, pk: str) -> str:
    s = str(pk).strip()
    while s.startswith(source + "::"):
        s = s[len(source) + 2:]
    return s


def norm_join(s: pd.Series) -> str:
    vals = sorted({str(x).strip() for x in s if str(x).strip() not in ("", "nan", "NA", "None")})
    return "|".join(vals[:8])


def main():
    os.umask(0o077)
    p = argparse.ArgumentParser()
    p.add_argument("run_dir")
    p.add_argument("p1_labels_dir")
    p.add_argument("dedup_dir")
    p.add_argument("out_dir")
    a = p.parse_args()

    t0 = time.time()
    say = lambda *m: print(f"[{time.time()-t0:6.1f}s]", *m, flush=True)
    run = Path(a.run_dir)
    p1dir = Path(a.p1_labels_dir)
    dedup = Path(a.dedup_dir)
    out = Path(a.out_dir) / "p0_1_clinical_v2"
    out.mkdir(parents=True, exist_ok=True)

    # 0. Check GSE236581 in geo_gsm_characteristics_all_v1.tsv (G-12: never guess I/II/III/IV!)
    geo_f = p1dir / "tables" / "geo_gsm_characteristics_all_v1.tsv"
    if geo_f.exists():
        geo = pd.read_csv(geo_f, sep="\t", dtype=str, keep_default_na=False)
        g236 = geo[geo["source"].eq("GSE236581")].head(15)
        lines = [f"GSE236581 GEO rows: {int(geo['source'].eq('GSE236581').sum())}"]
        for r in g236.itertuples():
            lines.append(f"  title={r.title} | source_name={r.source_name} | char={r.characteristics[:180]}")
        (out / "gse236581_geo_stage_vs_timepoint_audit.txt").write_text("\n".join(lines) + "\n")
        say("Checked GSE236581 GEO characteristics:", int(geo["source"].eq("GSE236581").sum()), "rows")

    # 1. Load cell_scope_v3 + Stage 6 merged labels
    sc_hdr = set(pd.read_csv(run / "cell_scope_v3_private.tsv.gz", sep="\t", nrows=0).columns)
    use_sc = [c for c in [
        "cell_uid", "source", "shard", "pointer", "row_in_pointer", "library_key",
        "patient_key", "patient_verified", "timepoint", "timepoint_verified",
        "tissue_class", "response", "response_verified", "treatment_or_group",
        "ici_administered_before_sample", "capture_scope", "scope",
    ] if c in sc_hdr]
    C = pd.read_csv(
        run / "cell_scope_v3_private.tsv.gz", sep="\t", dtype={"cell_uid": str},
        keep_default_na=False, na_values=[""], usecols=use_sc
    )
    C = C[C["scope"].ne("excluded")].copy()
    C.index = (C["source"] + "::" + C["shard"] + "::" + C["cell_uid"]).to_numpy()

    M = pd.read_csv(
        run / "stage6_fine" / "merged_atlas_v1" / "cell_atlas_fine_private.tsv.gz",
        sep="\t", index_col=0,
        usecols=lambda c: c in ("", "Unnamed: 0", "L1_broad", "L2_compartment", "L3_state", "stability_tier", "label_source")
    )
    C = C.join(M, how="inner")
    assert len(C) == 4757021
    C["pat_short"] = [clean_pat_id(s, pk) for s, pk in zip(C["source"], C["patient_key"].fillna(""))]
    say("Loaded atlas:", len(C))

    # 2. Extract exact per-patient Treatment / Efficacy / Response for GSE266919 from its 5 raw zarrs,
    #    and exact per-cell sample timepoint for GSE235863 from its 2 raw zarrs!
    reg = pd.read_csv(dedup / "manifests" / "combined_source_registry.tsv", sep="\t")
    g266_frames = []
    g235_tp_by_ptr = {}
    for row in reg.itertuples():
        pstr = str(row.count_pointer)
        if not pstr or not Path(pstr).exists():
            continue
        if row.cohort == "GSE266919" and row.version == "v2_new":
            obs = read_elem(zarr.open_group(pstr, mode="r")["obs"])
            df = obs[["Patient", "Group", "Treatment", "Efficacy", "Response"]].astype(str).drop_duplicates()
            g266_frames.append(df)
        elif row.cohort == "GSE235863" and row.version == "v2_new":
            obs = read_elem(zarr.open_group(pstr, mode="r")["obs"])
            if "sample" in obs.columns:
                samp = obs["sample"].astype(str).to_numpy()
                # Parse pre/post/af from sample names (e.g., P18-pre-T, P11-post-T, P3-af-P-CD8p)
                tp_parsed = np.where(
                    pd.Series(samp).str.contains(r"-pre-", case=False, regex=True), "pre",
                    np.where(pd.Series(samp).str.contains(r"-(post|af)-", case=False, regex=True), "post", "unknown")
                )
                g235_tp_by_ptr[f"GSE235863__{Path(pstr).stem}"] = tp_parsed
    g266_raw = pd.concat(g266_frames, ignore_index=True).drop_duplicates()
    g266_pat = g266_raw.groupby("Patient").agg(
        raw_trt_266=("Treatment", norm_join),
        raw_eff_266=("Efficacy", norm_join),
        raw_resp_266=("Response", norm_join),
    ).to_dict("index")
    say("GSE266919 exact raw patients extracted:", len(g266_pat))

    # Backfill GSE235863 parsed sample timepoints onto C
    if g235_tp_by_ptr:
        tp_series = C["timepoint"].fillna("").astype(str).copy()
        for ptr_name, arr in g235_tp_by_ptr.items():
            m_ptr = C["pointer"].eq(ptr_name)
            if m_ptr.any():
                rip = C.loc[m_ptr, "row_in_pointer"].to_numpy(dtype=np.int64)
                tp_series.loc[m_ptr] = arr[rip]
        C["timepoint"] = tp_series
        say("Backfilled GSE235863 sample-level pre/post:", C.loc[C["source"].eq("GSE235863"), "timepoint"].value_counts().to_dict())

    # 3. Load P1 curated clinical manifest v4 (1,730 units across cohorts) -> per-(source, patient) lookup!
    man = pd.read_csv(p1dir / "tables" / "clinical_manifest_v2_unit_v4_private.tsv", sep="\t", dtype=str, keep_default_na=False)
    man_pat = {}
    for (src, pat), g in man.groupby(["source", "patient"]):
        key = (str(src).strip(), str(pat).strip())
        man_pat[key] = dict(
            man_treatment=norm_join(g["treatment"]),
            man_response=norm_join(g["response"]),
            man_response_raw=norm_join(g["response_raw"]),
            man_endpoint=norm_join(g["endpoint"]),
            man_ici_exposed=norm_join(g["ici_exposed"]),
            man_label_status=norm_join(g["label_status"]),
            man_label_source=norm_join(g["label_source"]),
        )
    # Also create normalized-ID fallback for patient matching (strip leading/trailing whitespace, case, prefixes like "Patient")
    man_pat_norm = {}
    for (src, pat), info in man_pat.items():
        p_norm = re.sub(r"^(patient|pat|pt)[_\-\s]*", "", pat.lower())
        man_pat_norm[(src, p_norm)] = info
    say("Loaded clinical_manifest_v2_unit_v4 patient keys:", len(man_pat))

    def lookup_manifest(src: str, pat_short: str):
        if (src, pat_short) in man_pat:
            return man_pat[(src, pat_short)]
        # Also try stripping tissue/suffix or matching normalized numeric/short form
        p_norm = re.sub(r"^(patient|pat|pt)[_\-\s]*", "", pat_short.lower())
        if (src, p_norm) in man_pat_norm:
            return man_pat_norm[(src, p_norm)]
        # Try stripping leading zeros on numeric suffix (e.g. P001 vs P1)
        m = re.match(r"^([a-z]+)0*(\d+)$", p_norm)
        if m:
            alt = m.group(1) + m.group(2)
            if (src, alt) in man_pat_norm:
                return man_pat_norm[(src, alt)]
        return {}

    # 4. Build Unit-level table first
    pv = C["patient_verified"].astype(str).str.lower().isin({"true", "1", "1.0"})
    C["pv"] = pv
    tv = C["timepoint_verified"].fillna("").astype(str)
    C["tp_use"] = np.where(tv.ne(""), tv, C["timepoint"].fillna("NA").astype(str))
    rv = C["response_verified"].fillna("").astype(str)
    C["resp_scope_use"] = np.where(rv.ne(""), rv, C["response"].fillna("").astype(str))
    C["tissue_use"] = C["tissue_class"].fillna("unverified").replace("", "unverified").astype(str)
    C["patient_key_clean"] = C["patient_key"].fillna(C["source"] + "::unknown").astype(str)
    C["unit_id"] = C["source"] + "|" + C["patient_key_clean"] + "|" + C["tp_use"] + "|" + C["tissue_use"]

    is_bio = ~C["stability_tier"].eq("qc_flag")
    C["is_bio"] = is_bio
    C["is_tnk"] = is_bio & C["label_source"].eq("fine_t_nk")

    g = C.groupby("unit_id", sort=False)
    U = pd.DataFrame({
        "source": g["source"].first(),
        "patient_key": g["patient_key_clean"].first(),
        "pat_short": g["pat_short"].first(),
        "patient_verified": g["pv"].all(),
        "tissue_class": g["tissue_use"].first(),
        "scope": g["scope"].agg(lambda s: s.value_counts().index[0]),
        "capture_scope": g["capture_scope"].agg(lambda s: s.value_counts().index[0]),
        "tp_use": g["tp_use"].first(),
        "trt_scope": g["treatment_or_group"].agg(norm_join),
        "ici_before_scope": g["ici_administered_before_sample"].agg(norm_join),
        "resp_scope": g["resp_scope_use"].agg(norm_join),
        "n_cells": g.size(),
        "n_bio_cells": g["is_bio"].sum(),
        "n_tnk_clean": g["is_tnk"].sum(),
    })

    # 5. Reconcile every unit with exact primary metadata (zero guessing per G-12/G-38!)
    PRE_TP = {"pre", "Pre", "Pre-treatment", "Base", "Baseline", "B", "pre_any_treatment", "untreated", "post_chemo_pre_ici"}
    POST_TP = {"post", "post2", "Post", "Post-treatment", "PD1", "RTPD1", "W2", "W4", "M3", "on_or_post", "post_neoadjuvant_resection"}
    PROG_TP = {"Progression", "progression"}

    recs = []
    match_stats = {}
    for r in U.itertuples():
        src = r.source
        ps = r.pat_short
        tp = (r.tp_use or "").strip()
        mp = lookup_manifest(src, ps)
        match_stats[src] = match_stats.get(src, [0, 0])
        match_stats[src][0] += 1
        if mp:
            match_stats[src][1] += 1

        # Phase harmonization
        if src == "GSE236581":
            # Officially verified from GEO characteristics: I=Pre, II=On, III=On, IV=Post!
            if tp == "I":
                ph = "pre"
            elif tp in ("II", "III", "IV"):
                ph = "post"
            else:
                ph = "unknown"
        elif tp == "post_chemo_pre_ici":
            ph = "post_chemo_pre_ici"
        elif tp in PRE_TP:
            ph = "pre"
        elif tp in POST_TP:
            ph = "post"
        elif tp in PROG_TP:
            ph = "progression"
        else:
            ph = "unknown"

        trt_raw = r.trt_scope or mp.get("man_treatment", "")
        resp_raw = r.resp_scope or mp.get("man_response", "")
        ep_raw = mp.get("man_endpoint", "")
        eff_raw = ""

        # Cohort-by-cohort verified canonical arm, G-38 ICI admission, response, and endpoint family
        arm, ici_adm, ici_exp, resp_h, resp_def, ep_fam = "", False, "unknown", "NA", "none", "NA"

        if src == "GSE266919":
            g266_i = g266_pat.get(ps, {})
            trt_raw = g266_i.get("raw_trt_266", "") or mp.get("man_treatment", "")
            eff_raw = g266_i.get("raw_eff_266", "")
            resp_raw = g266_i.get("raw_resp_266", "") or r.resp_scope or mp.get("man_response", "")
            # Split strictly into 4 exact arms!
            if "Nab-PTX+Anti-PD-L1" in trt_raw:
                arm, ici_adm = "ICI_plus_chemo__NabPTX_AntiPDL1", True
            elif "PTX+Anti-PD-L1" in trt_raw:
                arm, ici_adm = "ICI_plus_chemo__PTX_AntiPDL1", True
            elif trt_raw == "Nab-PTX":
                arm, ici_adm = "Chemo_only_NO_ICI__NabPTX", False
            elif trt_raw == "PTX":
                arm, ici_adm = "Chemo_only_NO_ICI__PTX", False
            else:
                arm, ici_adm = f"GSE266919_mixed_or_unverified:{trt_raw}", False
            ici_exp = ("pre_ici" if ph == "pre" else "on_or_post_ici") if ici_adm else ("chemo_only_pre" if ph == "pre" else "chemo_only_post")
            if resp_raw in ("R", "NR"):
                resp_h = resp_raw
                resp_def = f"author_R_NR_mixed_SD_split_NOT_RECIST(eff={eff_raw})"
                ep_fam = "imaging_clinical"

        elif src == "GSE169246":
            t_l = trt_raw.lower()
            if "pd-l1" in t_l or "pdl1" in t_l:
                arm, ici_adm = "ICI_plus_chemo__Atezo_Paclitaxel", True
                ici_exp = "pre_ici" if ph == "pre" else ("progression_post_ici" if ph == "progression" else "on_or_post_ici")
            elif "chemo" in t_l:
                arm, ici_adm = "Chemo_only_NO_ICI__Paclitaxel", False
                ici_exp = "chemo_only_pre" if ph == "pre" else ("chemo_only_progression" if ph == "progression" else "chemo_only_post")
            else:
                arm, ici_adm = f"GSE169246_unmatched_arm:{trt_raw}", False
            # CancerCell2021 SupplementaryTable1 RECIST: PR vs SD/PD
            if "PR" in resp_raw or "CR" in resp_raw:
                resp_h, resp_def, ep_fam = "R", f"RECIST_ORR_CR_PR_vs_SD_PD(raw={resp_raw})", "imaging_clinical"
            elif "SD" in resp_raw or "PD" in resp_raw:
                resp_h, resp_def, ep_fam = "NR", f"RECIST_ORR_CR_PR_vs_SD_PD(raw={resp_raw})", "imaging_clinical"

        elif src == "GSE246613":
            # Verified: pembrolizumab + radiation neoadjuvant TNBC; endpoint is PATHOLOGIC pCR!
            arm = "ICI_plus_RT__Pembrolizumab_plus_RT" if tp == "RTPD1" else "ICI_neoadj__Pembrolizumab_pre_or_PD1"
            ici_adm = True
            ici_exp = "pre_ici" if tp == "Base" else ("on_or_post_ici" if tp in ("PD1", "RTPD1") else "unknown")
            if any(x in resp_raw.split("|") for x in ("R", "R1", "R2")):
                resp_h = "R"
            elif "NR" in resp_raw.split("|"):
                resp_h = "NR"
            if resp_h != "NA":
                resp_def = "pathological_pCR_author_R_R1_R2_vs_NR"
                ep_fam = "pathological"

        elif src == "GSE286827":
            # Verified: HNSCC neoadjuvant Durvalumab (D) vs Durvalumab+Tremelimumab (D+T), pathologic regression >=50%
            if trt_raw == "D+T":
                arm = "ICI_combo_neoadj__Durvalumab_Tremelimumab"
            elif trt_raw == "D":
                arm = "ICI_mono_neoadj__Durvalumab"
            else:
                arm = f"ICI_neoadj_HNSCC:{trt_raw}"
            ici_adm = True
            ici_exp = "pre_ici" if ph == "pre" else ("on_or_post_ici" if ph == "post" else "unknown")
            if resp_raw == "responder":
                resp_h, resp_def, ep_fam = "R", "pathologic_tumor_regression_ge50pct", "pathological"
            elif resp_raw == "non-responder":
                resp_h, resp_def, ep_fam = "NR", "pathologic_tumor_regression_ge50pct", "pathological"

        elif src == "GSE294109":
            # Verified: RCC neoadjuvant — MIXES ICI, ICI+TKI, TKI-ONLY (Cabozantinib), and Untreated! (G-38!)
            if trt_raw == "Ipilimumab/Nivolumab":
                arm, ici_adm, ici_exp = "ICI_combo_neoadj__Ipi_Nivo", True, "on_or_post_ici"
            elif trt_raw in ("Axitinib/Pembrolizumab", "Lenvatinib/Pembrolizumab"):
                arm, ici_adm, ici_exp = f"ICI_plus_TKI_neoadj__{trt_raw.replace('/', '_')}", True, "on_or_post_ici"
            elif trt_raw == "Cabozantinib":
                arm, ici_adm, ici_exp = "TKI_only_NO_ICI__Cabozantinib", False, "tki_only"
            elif trt_raw == "Untreated":
                arm, ici_adm, ici_exp = "Untreated_NO_ICI", False, "untreated"
            else:
                arm, ici_adm, ici_exp = f"GSE294109_unmatched:{trt_raw}", False, "unknown"
            if any(x in resp_raw for x in ("pathCR", "pathPR")):
                resp_h, resp_def, ep_fam = "R", f"pathologic_response_post_neoadj(raw={resp_raw})", "pathological"
            elif "path_no_effect" in resp_raw:
                resp_h, resp_def, ep_fam = "NR", f"pathologic_response_post_neoadj(raw={resp_raw})", "pathological"

        elif src == "GSE123813":
            arm, ici_adm = "ICI_mono__AntiPD1_BCC_SCC", True
            ici_exp = "pre_ici" if ph == "pre" else ("on_or_post_ici" if ph == "post" else "unknown")
            if resp_raw in ("R", "NR"):
                resp_h, resp_def, ep_fam = resp_raw, "clinical_response_author_table", "imaging_clinical"

        elif src == "GSE176021":
            arm, ici_adm, ici_exp = "ICI_neoadj__Nivolumab_NSCLC", True, "on_or_post_ici"
            if resp_raw == "MPR":
                resp_h, resp_def, ep_fam = "R", "pathological_MPR_GEO", "pathological"
            elif resp_raw == "Non-MPR":
                resp_h, resp_def, ep_fam = "NR", "pathological_MPR_GEO", "pathological"

        elif src == "GSE200996":
            arm = f"ICI_neoadj__{trt_raw}" if trt_raw else "ICI_neoadj__Nivo_or_NivoIpi"
            ici_adm = True
            ici_exp = "pre_ici" if r.ici_before_scope == "no" else "on_or_post_ici"
            if "High" in resp_raw:
                resp_h = "R"
            elif "Low" in resp_raw:
                resp_h = "NR"
            elif "Medium" in resp_raw:
                resp_h = "ordinal_only"
            if resp_h != "NA":
                resp_def, ep_fam = "pathological_3tier_Low_Med_High", "pathological"

        elif src == "GSE206325":
            if "anti-PD1_R" in resp_raw or "anti-PD1_NR" in resp_raw or resp_raw in ("R", "NR"):
                arm, ici_adm, ici_exp = "ICI_neoadj__AntiPD1_HCC", True, "on_or_post_ici_resection"
                resp_h = "R" if (resp_raw == "R" or "anti-PD1_R" in resp_raw) else "NR"
                resp_def, ep_fam = "author_R_NR_neoadjuvant_HCC", "imaging_clinical"
            else:
                arm, ici_adm, ici_exp = "UNVERIFIED_GSE206325_missing_resp_and_tissue", False, "unverified"

        elif src == "GSE235863":
            arm, ici_adm = "ICI_mono_or_combo__AntiPD1_HCC", True
            ici_exp = "pre_ici" if ph == "pre" else ("on_or_post_ici" if ph == "post" else "unknown")
            if resp_raw in ("R", "NR"):
                resp_h, resp_def, ep_fam = resp_raw, "RECIST_binary_GEO", "imaging_clinical"

        elif src == "GSE236581":
            arm, ici_adm = "ICI_mono__AntiPD1_CRC_dMMR", True
            ici_exp = "pre_ici" if tp == "I" else ("on_ici_II" if tp == "II" else ("on_ici_III" if tp == "III" else ("post_ici_IV" if tp == "IV" else "unknown")))
            if resp_raw in ("CR", "PR"):
                resp_h, resp_def, ep_fam = "R", f"CR_PR_vs_SD_publisher_table_S1(raw={resp_raw})", "imaging_clinical"
            elif resp_raw == "SD":
                resp_h, resp_def, ep_fam = "NR", f"CR_PR_vs_SD_publisher_table_S1(raw={resp_raw})", "imaging_clinical"

        elif src == "GSE241934":
            arm, ici_adm, ici_exp = f"ICI_plus_chemo_neoadj__{trt_raw}", True, "on_or_post_ici"
            if "non-MPR" in resp_raw:
                resp_h = "NR"
            elif "pCR" in resp_raw or "MPR" in resp_raw:
                resp_h = "R"
            if resp_h != "NA":
                resp_def, ep_fam = "pathological_pCR_MPR_vs_nonMPR", "pathological"

        elif src == "GSE256326":
            # ALL progressed! Hyperprogression vs no_hyperprogression — NOT standard R/NR!
            arm, ici_adm, ici_exp = "ICI_hyperprogression_cohort_ALL_PROGRESSED_NO_R_NR", False, "hyperprogression_special_endpoint"
            resp_h, resp_def, ep_fam = "NA", f"hyperprogression_all_progressed(raw={resp_raw})", "special_hyperprogression_excluded_from_R_NR"

        elif src == "GSE294273":
            if r.ici_before_scope == "no" or tp == "untreated":
                arm, ici_adm, ici_exp = "Untreated_NO_ICI__Metastatic", False, "untreated"
            else:
                arm, ici_adm, ici_exp = f"ICI_metastatic__{trt_raw}", True, "on_or_post_ici"
                if any(x in resp_raw for x in ("CMR", "PR")) or resp_raw == "R":
                    resp_h, resp_def, ep_fam = "R", "imaging_CMR_PR_vs_PD", "imaging_clinical"
                elif "PD" in resp_raw or resp_raw == "NR":
                    resp_h, resp_def, ep_fam = "NR", "imaging_CMR_PR_vs_PD", "imaging_clinical"

        elif src == "GSE305078":
            arm, ici_adm, ici_exp = "Pre_any_treatment_NO_RESPONSE_LABEL", False, "pre_any_no_response"

        elif src == "GSE315928":
            arm, ici_adm = "ICI_plus_chemo_sequential__5FU_Plat_plus_Pembro", True
            ici_exp = "pre_any" if tp == "pre" else ("post_chemo_pre_ici" if tp == "post_chemo_pre_ici" else "on_or_post_ici")
            if "Nonresponder" in resp_raw or resp_raw == "NR":
                resp_h, resp_def, ep_fam = "NR", "clinical_RECIST_PR_vs_SD_Fast", "imaging_clinical"
            elif "Responder" in resp_raw or resp_raw == "R":
                resp_h, resp_def, ep_fam = "R", "clinical_RECIST_PR_vs_SD_Fast", "imaging_clinical"

        recs.append(dict(
            treatment_arm_canonical=arm,
            ici_arm_admissible=ici_adm,
            ici_exposed_at_sample=ici_exp,
            phase_harmonised=ph,
            response_harmonised=resp_h,
            response_definition_exact=resp_def,
            endpoint_family=ep_fam,
            manifest_matched=bool(mp),
        ))

    rec_df = pd.DataFrame(recs, index=U.index)
    U = pd.concat([U, rec_df], axis=1)

    # Paired pre-post check STRICTLY within verified tumour units AND same patient
    tum_U = U[U["patient_verified"] & U["tissue_class"].isin(["tumour", "tumour_metastasis"])].copy()
    pat_ph = tum_U.groupby(["source", "patient_key"])["phase_harmonised"].apply(set)
    U["patient_paired_tumour_pre_post"] = [
        ("pre" in pat_ph.get((s, pk), set()) and "post" in pat_ph.get((s, pk), set()))
        for s, pk in zip(U["source"], U["patient_key"])
    ]
    U["patient_paired_true_ici_tumour"] = U["patient_paired_tumour_pre_post"] & U["ici_arm_admissible"]
    tum_U = U[U["patient_verified"] & U["tissue_class"].isin(["tumour", "tumour_metastasis"])].copy()

    U.to_csv(out / "unit_clinical_master_v2_private.tsv.gz", sep="\t")

    P = (
        U.groupby(["source", "patient_key"], sort=False)
        .agg(
            patient_verified=("patient_verified", "all"),
            tissues=("tissue_class", norm_join),
            scopes=("scope", norm_join),
            capture_scope=("capture_scope", "first"),
            treatment_arm_canonical=("treatment_arm_canonical", norm_join),
            ici_arm_admissible=("ici_arm_admissible", "any"),
            phases=("phase_harmonised", norm_join),
            paired_tumour_pre_post=("patient_paired_tumour_pre_post", "any"),
            paired_true_ici_tumour=("patient_paired_true_ici_tumour", "any"),
            response_harmonised=("response_harmonised", norm_join),
            response_definition_exact=("response_definition_exact", norm_join),
            endpoint_family=("endpoint_family", norm_join),
            n_units=("n_cells", "size"),
            n_cells=("n_cells", "sum"),
        )
        .reset_index()
    )
    P.to_csv(out / "patient_clinical_master_v2_private.tsv.gz", sep="\t", index=False)

    # Sanitized cohort x arm summary (tumour & metastasis first, then all)
    summ = (
        U.groupby(["source", "treatment_arm_canonical", "ici_arm_admissible", "endpoint_family", "tissue_class"], dropna=False)
        .agg(
            n_units=("n_cells", "size"),
            n_patients=("patient_key", "nunique"),
            n_cells=("n_cells", "sum"),
            n_pre=("phase_harmonised", lambda s: int((s == "pre").sum())),
            n_post=("phase_harmonised", lambda s: int((s == "post").sum())),
            n_post_chemo_pre_ici=("phase_harmonised", lambda s: int((s == "post_chemo_pre_ici").sum())),
            n_prog=("phase_harmonised", lambda s: int((s == "progression").sum())),
            n_pat_paired_tum=("patient_paired_tumour_pre_post", lambda s: int(U.loc[s.index[s], "patient_key"].nunique())),
            n_pat_R=("response_harmonised", lambda s: int(U.loc[s.index[s == "R"], "patient_key"].nunique())),
            n_pat_NR=("response_harmonised", lambda s: int(U.loc[s.index[s == "NR"], "patient_key"].nunique())),
            n_pat_ord=("response_harmonised", lambda s: int(U.loc[s.index[s == "ordinal_only"], "patient_key"].nunique())),
            resp_def=("response_definition_exact", lambda s: "; ".join(sorted(set(s))[:2])),
        )
        .reset_index()
        .sort_values(["source", "ici_arm_admissible", "tissue_class", "n_cells"], ascending=[True, False, True, False])
    )
    summ.to_csv(out / "cohort_arm_reconciliation_v2_summary.tsv", sep="\t", index=False)

    # Tumour-only true-ICI vs non-ICI rollup
    tum_summ = summ[summ["tissue_class"].isin(["tumour", "tumour_metastasis"])].copy()
    tum_summ.to_csv(out / "cohort_arm_reconciliation_v2_tumour_only.tsv", sep="\t", index=False)
    print(tum_summ.to_string(index=False), flush=True)

    receipt = dict(
        total_cells=int(len(C)),
        total_units=int(len(U)),
        total_patients=int(len(P)),
        manifest_match_by_source={k: f"{v[1]}/{v[0]}" for k, v in sorted(match_stats.items())},
        true_ici_tumour_patients_with_R_NR_pathological=int(
            tum_U[tum_U["ici_arm_admissible"] & tum_U["endpoint_family"].eq("pathological") & tum_U["response_harmonised"].isin(["R", "NR"])]["patient_key"].nunique()
        ),
        true_ici_tumour_patients_with_R_NR_imaging=int(
            tum_U[tum_U["ici_arm_admissible"] & tum_U["endpoint_family"].eq("imaging_clinical") & tum_U["response_harmonised"].isin(["R", "NR"])]["patient_key"].nunique()
        ),
        non_ici_chemo_or_tki_or_untreated_tumour_patients=int(
            tum_U[~tum_U["ici_arm_admissible"]]["patient_key"].nunique()
        ),
        paired_true_ici_tumour_patients=int(
            tum_U[tum_U["patient_paired_true_ici_tumour"]]["patient_key"].nunique()
        ),
        seconds=round(time.time() - t0, 1),
    )
    (out / "clinical_reconciliation_receipt.json").write_text(json.dumps(receipt, indent=2))
    print("\n=== RECEIPT ===", json.dumps(receipt, indent=2), flush=True)
    say("P0-1 CANONICAL CLINICAL RECONCILIATION V2 DONE.")


if __name__ == "__main__":
    main()
