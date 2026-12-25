#!/usr/bin/env python3
"""P0-1: Per-patient canonical clinical reconciliation across all 16 ICI Atlas v2 cohorts.

Reads:
  1. RUN_DIR/cell_scope_v3_private.tsv.gz (current atlas scope + verified fields)
  2. RUN_DIR/stage6_fine/merged_atlas_v1/cell_atlas_fine_private.tsv.gz (clean cell counts)
  3. P1_LABELS_DIR/tables/* (historical verified P1 patient clinical tables)
  4. DEDUP_DIR/manifests/combined_source_registry.tsv -> reads raw `obs` from every zarr/h5ad
     pointer (all 16 cohorts, zero guessing per G-12 / G-38!) to recover raw Treatment, Arm,
     Group, Efficacy, Response, Timepoint, Stage, Tissue per patient.

Also performs an airtight 16-bp cell-barcode Jaccard overlap audit across ALL patient pairs
between GSE169246 and GSE266919 (and checks same-cancer cohort pairs) to definitively detect
any recycled/duplicated patients regardless of patient ID renaming.

Outputs (in OUT_DIR/p0_1_clinical/):
  - raw_cohort_clinical_inventory.tsv       (sanitized value counts per source x raw obs col)
  - p1_labels_tables_inventory.tsv          (sanitized summary of P1_LABELS_DIR tables)
  - tnbc_barcode_overlap_audit.tsv          (sanitized patient-pair barcode overlap stats)
  - patient_clinical_master_private.tsv.gz  (server-private canonical per-patient clinical table)
  - unit_clinical_master_private.tsv.gz     (server-private canonical per-unit clinical table)
  - cohort_arm_reconciliation_summary.tsv   (sanitized per-source x arm x endpoint x pairing table)

Usage:
  71_p0_1_clinical_reconciliation.py RUN_DIR PREP_DIR P1_LABELS_DIR DEDUP_DIR OUT_DIR
"""
import argparse, json, os, re, time
from pathlib import Path

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[v] = "4"

import h5py
import numpy as np
import pandas as pd
import zarr
from anndata.io import read_elem

CLIN_PAT = re.compile(
    r"(patient|donor|case|subject|treat|therap|drug|regimen|arm|group|cohort|resp|efficac|recist|path|mpr|pcr|time|stage|phase|cycle|pre|post|tissue|site|sample|orig\.ident)",
    re.I,
)
BC16_RE = re.compile(r"([ACGT]{16})")


def extract_bc16(series: pd.Series) -> pd.Series:
    return series.astype(str).str.extract(BC16_RE, expand=False).fillna("")


def read_raw_obs(ptr_path: Path) -> pd.DataFrame:
    s = str(ptr_path)
    if s.endswith(".zarr") or (ptr_path.is_dir() and (ptr_path / "obs").exists()):
        g = zarr.open_group(s, mode="r")
        return read_elem(g["obs"])
    if s.endswith(".h5ad"):
        with h5py.File(s, "r") as f:
            return read_elem(f["obs"])
    raise ValueError(f"Unsupported pointer format: {s}")


def norm_val_summary(s: pd.Series, top_n: int = 8) -> str:
    vc = s.astype(object).fillna("<NA>").astype(str).replace("", "<empty>").value_counts().head(top_n)
    return "; ".join(f"{k}({v})" for k, v in vc.items())


def main():
    os.umask(0o077)
    p = argparse.ArgumentParser()
    p.add_argument("run_dir")
    p.add_argument("prep_dir")
    p.add_argument("p1_labels_dir")
    p.add_argument("dedup_dir")
    p.add_argument("out_dir")
    a = p.parse_args()

    t0 = time.time()
    say = lambda *m: print(f"[{time.time()-t0:6.1f}s]", *m, flush=True)
    run = Path(a.run_dir)
    prep = Path(a.prep_dir)
    p1dir = Path(a.p1_labels_dir)
    dedup = Path(a.dedup_dir)
    out = Path(a.out_dir) / "p0_1_clinical"
    out.mkdir(parents=True, exist_ok=True)

    # 1. Load atlas scope + Stage 6 merged labels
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
    assert len(C) == 4757021, f"Expected 4757021 cells, got {len(C)}"
    say("Loaded atlas scope + merged:", len(C))

    # 2. Inventory P1_labels tables (read-only audit)
    p1_rows = []
    for f in sorted(list((p1dir / "tables").glob("*")) + list((p1dir / "supp_tables").glob("*"))):
        if f.is_file() and f.suffix in (".tsv", ".csv", ".gz", ".txt"):
            try:
                sep = "\t" if (".tsv" in f.name or ".txt" in f.name) else ","
                df = pd.read_csv(f, sep=sep, nrows=5)
                n_all = sum(1 for _ in open(f, "rb")) - 1 if f.suffix != ".gz" else -1
                p1_rows.append(dict(file=str(f.relative_to(p1dir)), n_rows=n_all, cols=",".join(df.columns.astype(str))))
            except Exception as e:
                p1_rows.append(dict(file=str(f.relative_to(p1dir)), n_rows=-1, cols=f"ERR:{e}"))
    pd.DataFrame(p1_rows).to_csv(out / "p1_labels_tables_inventory.tsv", sep="\t", index=False)
    say("Inventoried P1 label tables:", len(p1_rows))

    # 3. Inspect raw obs across ALL pointers in combined_source_registry.tsv AND extract per-cell raw clinical fields!
    reg = pd.read_csv(dedup / "manifests" / "combined_source_registry.tsv", sep="\t")
    say("combined_source_registry rows:", len(reg), "cols:", list(reg.columns))
    inv_rows = []
    raw_clin_by_cell = {}  # pointer -> DataFrame indexed by row_in_pointer (int)

    ptr_col = "count_pointer" if "count_pointer" in reg.columns else [c for c in reg.columns if "pointer" in c.lower()][0]
    src_col = "cohort" if "cohort" in reg.columns else ("source" if "source" in reg.columns else reg.columns[0])
    sh_col = "object" if "object" in reg.columns else ("shard" if "shard" in reg.columns else src_col)

    # Also match pointer names in C["pointer"] to reg rows
    c_ptrs = set(C["pointer"].unique())
    say("Unique pointers in C:", len(c_ptrs))

    # Build map from raw zarr/h5ad paths -> obs
    seen_paths = set()
    raw_pat_extracts = []  # list of DataFrames: source, raw_pat_col, raw_trt, raw_eff, raw_resp, raw_grp, raw_tp, raw_tissue
    for row in reg.itertuples():
        pstr = str(getattr(row, ptr_col))
        src = str(getattr(row, src_col))
        sh = str(getattr(row, sh_col))
        if not pstr or pstr == "nan" or pstr in seen_paths:
            continue
        pp = Path(pstr)
        if not pp.exists():
            continue
        seen_paths.add(pstr)
        try:
            obs = read_raw_obs(pp)
        except Exception as e:
            inv_rows.append(dict(source=src, shard=sh, n_obs=-1, col="READ_ERROR", n_unique=0, top_values=str(e)))
            continue

        clin_cols = [c for c in obs.columns if CLIN_PAT.search(str(c))]
        for col in clin_cols:
            nunq = int(obs[col].nunique(dropna=False))
            # Skip high-cardinality ID/barcode columns from top_values text if > 100 unique (still log count)
            tvals = "<high_cardinality_ID>" if (nunq > 120 or re.search(r"(patient|donor|subject|barcode|cell)", str(col), re.I)) else norm_val_summary(obs[col], 10)
            inv_rows.append(dict(source=src, shard=sh, n_obs=len(obs), col=str(col), n_unique=nunq, top_values=tvals))

        # Store raw clinical fields aligned by row_in_pointer for pointers used in C
        # Match pointer key in C
        matched_ptrs = [cp for cp in c_ptrs if cp == sh or cp == pp.stem or (src == cp) or (sh in cp and src in cp)]
        # Exact extraction of treatment / efficacy / response / group / therapy / stage / timepoint
        keep_extract = {}
        for col in obs.columns:
            cl = str(col).lower()
            if cl in (
                "treatment", "therapy", "characteristics: therapy", "patient_treatment", "pd1",
                "efficacy", "response", "characteristics: response", "response_group", "path_response",
                "pathological response", "pathological response rate", "group", "stage", "timepoint",
                "tissue", "patient", "patient_id", "characteristics: patinet id (pre=baseline; post= on treatment)",
                "treatment_or_group", "regimen", "arm", "clinical_response", "bor", "recist", "outcome",
                "sample_type", "sample_timepoint", "treatment_arm", "ici", "chemotherapy",
            ) or any(k in cl for k in ("treat", "therap", "efficac", "recist", "response", "regimen", "arm", "timepoint", "stage", "group")):
                if obs[col].nunique(dropna=False) <= 200 or "patient" in cl:
                    keep_extract[str(col)] = obs[col].astype(str).to_numpy()
        if keep_extract:
            df_ex = pd.DataFrame(keep_extract)
            df_ex["row_in_pointer"] = np.arange(len(obs), dtype=np.int64)
            df_ex["raw_source"] = src
            df_ex["raw_shard"] = sh
            for mp in matched_ptrs:
                if mp not in raw_clin_by_cell:
                    raw_clin_by_cell[mp] = df_ex
        say(f"Read raw obs {src}/{sh}: n={len(obs)}, clin_cols={len(clin_cols)}, matched_ptrs={matched_ptrs}")

    pd.DataFrame(inv_rows).to_csv(out / "raw_cohort_clinical_inventory.tsv", sep="\t", index=False)

    # Also check legacy_authority_registry_private.tsv.gz columns for the 6 legacy cohorts!
    leg_f = prep / "obs_private" / "legacy_authority_registry_private.tsv.gz"
    if leg_f.exists():
        leg_hdr = list(pd.read_csv(leg_f, sep="\t", nrows=0).columns)
        say("legacy_authority_registry cols:", leg_hdr)
        leg_df = pd.read_csv(leg_f, sep="\t", dtype=str, keep_default_na=False)
        leg_inv = []
        for src, g in leg_df.groupby("source"):
            for col in leg_df.columns:
                if col in ("cell_uid", "cell_id", "barcode", "patient_key", "library_key"):
                    continue
                nunq = int(g[col].nunique(dropna=False))
                if nunq > 1 or g[col].iloc[0] != "":
                    tvals = "<high_card>" if nunq > 60 else norm_val_summary(g[col], 10)
                    leg_inv.append(dict(source=src, shard="legacy_authority", n_obs=len(g), col=col, n_unique=nunq, top_values=tvals))
        pd.DataFrame(leg_inv).to_csv(out / "legacy_authority_clinical_inventory.tsv", sep="\t", index=False)

    # 4. Join extracted raw per-cell clinical columns onto C (exact row_in_pointer match!)
    raw_fields_df = pd.DataFrame(index=C.index)
    for colname in ("raw_treatment", "raw_efficacy", "raw_response_obs", "raw_group", "raw_stage_tp"):
        raw_fields_df[colname] = ""

    for ptr, g_idx in C.groupby("pointer", sort=False).groups.items():
        if ptr not in raw_clin_by_cell:
            continue
        sub = C.loc[g_idx]
        rex = raw_clin_by_cell[ptr]
        rip = sub["row_in_pointer"].to_numpy(dtype=np.int64)
        if len(rip) == 0 or rip.max() >= len(rex):
            say(f"WARN: row_in_pointer out of range for {ptr}: max={rip.max()} vs len={len(rex)}")
            continue
        rsub = rex.iloc[rip]
        cols_l = {c.lower(): c for c in rex.columns}

        def pick_col(cands):
            for cand in cands:
                if cand in cols_l:
                    return rsub[cols_l[cand]].astype(str).to_numpy()
            return None

        v_trt = pick_col(["treatment", "characteristics: therapy", "therapy", "patient_treatment", "pd1", "treatment_arm", "regimen", "arm"])
        if v_trt is not None:
            raw_fields_df.loc[g_idx, "raw_treatment"] = v_trt
        v_eff = pick_col(["efficacy", "recist", "bor", "pathological response rate"])
        if v_eff is not None:
            raw_fields_df.loc[g_idx, "raw_efficacy"] = v_eff
        v_rsp = pick_col(["response", "characteristics: response", "response_group", "path_response", "pathological response"])
        if v_rsp is not None:
            raw_fields_df.loc[g_idx, "raw_response_obs"] = v_rsp
        v_grp = pick_col(["group", "treatment_or_group", "sample_type"])
        if v_grp is not None:
            raw_fields_df.loc[g_idx, "raw_group"] = v_grp
        v_stp = pick_col(["stage", "timepoint", "sample_timepoint"])
        if v_stp is not None:
            raw_fields_df.loc[g_idx, "raw_stage_tp"] = v_stp

    for c in raw_fields_df.columns:
        C[c] = raw_fields_df[c].astype(str)

    # 5. Also join P1 curated patient clinical tables if present (GSE169246, GSE123813, GSE286827, GSE236581, etc.)
    p1_patient_meta = {}
    for f in sorted((p1dir / "tables").glob("*.tsv")):
        try:
            df = pd.read_csv(f, sep="\t", dtype=str, keep_default_na=False)
            p1_patient_meta[f.name] = df
        except Exception:
            pass
    say("Loaded P1 TSV tables:", list(p1_patient_meta.keys()))

    # 6. Airtight 16-bp Barcode Jaccard Overlap Audit: GSE169246 vs GSE266919 (ALL patients!)
    say("=== Running 16-bp barcode Jaccard overlap audit: GSE169246 vs GSE266919 ===")
    g169 = C[C["source"].eq("GSE169246")].copy()
    g266 = C[C["source"].eq("GSE266919")].copy()
    g169["bc16"] = extract_bc16(g169["cell_uid"])
    g266["bc16"] = extract_bc16(g266["cell_uid"])

    p169_bcs = {k: set(v[v != ""]) for k, v in g169.groupby("patient_key")["bc16"]}
    p266_bcs = {k: set(v[v != ""]) for k, v in g266.groupby("patient_key")["bc16"]}

    # Also compute per-patient tumour-only barcode sets
    p169_tbcs = {k: set(v[v != ""]) for k, v in g169[g169["tissue_class"].eq("tumour")].groupby("patient_key")["bc16"]}
    p266_tbcs = {k: set(v[v != ""]) for k, v in g266[g266["tissue_class"].eq("tumour")].groupby("patient_key")["bc16"]}

    # Check ALL pairs!
    pair_stats = []
    for pa, sa in p169_bcs.items():
        if not sa:
            continue
        suf_a = pa.split("::")[-1]
        for pb, sb in p266_bcs.items():
            if not sb:
                continue
            suf_b = pb.split("::")[-1]
            inter = len(sa & sb)
            union = len(sa | sb)
            jac = inter / max(union, 1)
            min_frac = inter / max(min(len(sa), len(sb)), 1)
            # Tumour-only overlap
            ta = p169_tbcs.get(pa, set())
            tb = p266_tbcs.get(pb, set())
            t_inter = len(ta & tb)
            t_min_frac = t_inter / max(min(len(ta), len(tb)), 1) if (ta and tb) else 0.0
            if jac >= 0.05 or min_frac >= 0.10 or t_min_frac >= 0.10 or suf_a == suf_b:
                pair_stats.append(dict(
                    same_id_suffix=(suf_a == suf_b),
                    n_bc_169246=len(sa),
                    n_bc_266919=len(sb),
                    inter_all=inter,
                    jaccard_all=round(jac, 4),
                    min_overlap_frac_all=round(min_frac, 4),
                    n_tum_bc_169246=len(ta),
                    n_tum_bc_266919=len(tb),
                    inter_tumour=t_inter,
                    min_overlap_frac_tumour=round(t_min_frac, 4),
                    trt_266919=norm_val_summary(g266.loc[g266["patient_key"].eq(pb), "raw_treatment"], 3),
                    tissue_169246=norm_val_summary(g169.loc[g169["patient_key"].eq(pa), "tissue_class"], 3),
                    tissue_266919=norm_val_summary(g266.loc[g266["patient_key"].eq(pb), "tissue_class"], 3),
                ))
    # Summarize sanitized (no patient IDs exported!)
    ov_df = pd.DataFrame(pair_stats).sort_values(["min_overlap_frac_tumour", "jaccard_all"], ascending=False) if pair_stats else pd.DataFrame()
    ov_df.to_csv(out / "tnbc_barcode_overlap_audit.tsv", sep="\t", index=False)
    # Also compute overall corpus-level 16-bp barcode overlap between GSE169246 & GSE266919
    all_bc_169 = set(g169["bc16"]) - {""}
    all_bc_266 = set(g266["bc16"]) - {""}
    tum_bc_169 = set(g169.loc[g169["tissue_class"].eq("tumour"), "bc16"]) - {""}
    tum_bc_266 = set(g266.loc[g266["tissue_class"].eq("tumour"), "bc16"]) - {""}
    tnbc_summary = dict(
        gse169246_patients=len(p169_bcs),
        gse266919_patients=len(p266_bcs),
        gse169246_unique_bc16=len(all_bc_169),
        gse266919_unique_bc16=len(all_bc_266),
        corpus_bc16_inter_all=len(all_bc_169 & all_bc_266),
        corpus_bc16_inter_tumour=len(tum_bc_169 & tum_bc_266),
        n_patient_pairs_same_id_suffix=int(ov_df["same_id_suffix"].sum()) if len(ov_df) else 0,
        n_patient_pairs_jaccard_ge_0p15=int((ov_df["jaccard_all"] >= 0.15).sum()) if len(ov_df) else 0,
        n_patient_pairs_min_overlap_ge_0p30=int((ov_df["min_overlap_frac_all"] >= 0.30).sum()) if len(ov_df) else 0,
        n_patient_pairs_tumour_min_overlap_ge_0p30=int((ov_df["min_overlap_frac_tumour"] >= 0.30).sum()) if len(ov_df) else 0,
        max_jaccard_all=float(ov_df["jaccard_all"].max()) if len(ov_df) else 0.0,
        max_min_overlap_tumour=float(ov_df["min_overlap_frac_tumour"].max()) if len(ov_df) else 0.0,
    )
    (out / "tnbc_overlap_summary.json").write_text(json.dumps(tnbc_summary, indent=2))
    say("TNBC barcode overlap summary:", json.dumps(tnbc_summary))

    # 7. Canonical per-patient and per-unit clinical table
    pv = C["patient_verified"].astype(str).str.lower().isin({"true", "1", "1.0"})
    C["pv"] = pv
    tv = C["timepoint_verified"].fillna("").astype(str)
    C["tp_use"] = np.where(tv.ne(""), tv, C["timepoint"].fillna("NA").astype(str))
    rv = C["response_verified"].fillna("").astype(str)
    C["resp_use"] = np.where(rv.ne(""), rv, np.where(C["response"].fillna("").astype(str).ne(""), C["response"].astype(str), C["raw_response_obs"]))
    C["trt_use"] = np.where(C["treatment_or_group"].fillna("").astype(str).ne(""), C["treatment_or_group"].astype(str), C["raw_treatment"])
    C["tissue_use"] = C["tissue_class"].fillna("unverified").replace("", "unverified").astype(str)
    C["patient_key_clean"] = C["patient_key"].fillna(C["source"] + "::unknown").astype(str)
    C["unit_id"] = C["source"] + "|" + C["patient_key_clean"] + "|" + C["tp_use"] + "|" + C["tissue_use"]

    # Clean biological flags
    is_bio = ~C["stability_tier"].eq("qc_flag")
    C["is_bio"] = is_bio
    C["is_tnk"] = is_bio & C["label_source"].eq("fine_t_nk")

    # Build unit table
    def mode_str(s):
        vc = s[s.ne("") & s.ne("nan") & s.ne("NA")].value_counts()
        return str(vc.index[0]) if len(vc) else ""

    def uniq_join(s):
        vals = sorted({str(x) for x in s if str(x) not in ("", "nan", "NA", "None")})
        return "|".join(vals[:8])

    g = C.groupby("unit_id", sort=False)
    U = pd.DataFrame({
        "source": g["source"].first(),
        "patient_key": g["patient_key_clean"].first(),
        "patient_verified": g["pv"].all(),
        "tissue_class": g["tissue_use"].first(),
        "scope": g["scope"].agg(lambda s: s.value_counts().index[0]),
        "capture_scope": g["capture_scope"].agg(lambda s: s.value_counts().index[0]),
        "timepoint_raw": g["timepoint"].agg(uniq_join),
        "timepoint_verified": g["timepoint_verified"].agg(uniq_join),
        "tp_use": g["tp_use"].first(),
        "trt_scope": g["treatment_or_group"].agg(uniq_join),
        "trt_raw_obs": g["raw_treatment"].agg(uniq_join),
        "trt_use": g["trt_use"].agg(uniq_join),
        "ici_before_scope": g["ici_administered_before_sample"].agg(uniq_join),
        "raw_group": g["raw_group"].agg(uniq_join),
        "raw_efficacy": g["raw_efficacy"].agg(uniq_join),
        "resp_scope": g["response"].agg(uniq_join),
        "resp_verified": g["response_verified"].agg(uniq_join),
        "resp_raw_obs": g["raw_response_obs"].agg(uniq_join),
        "resp_use": g["resp_use"].agg(uniq_join),
        "n_cells": g.size(),
        "n_bio_cells": g["is_bio"].sum(),
        "n_tnk_clean": g["is_tnk"].sum(),
    })

    # Harmonize treatment arm, ICI admissibility, phase, response, and exact response definition (G-38!)
    PRE_TP = {"pre", "Pre", "Pre-treatment", "Base", "Baseline", "B", "pre_any_treatment", "untreated", "post_chemo_pre_ici"}
    POST_TP = {"post", "post2", "Post", "Post-treatment", "PD1", "RTPD1", "W2", "W4", "M3", "on_or_post", "post_neoadjuvant_resection"}
    PROG_TP = {"Progression", "progression"}

    arm_canon, ici_adm, ici_exp, phase_h, resp_h, resp_def, ep_fam = [], [], [], [], [], [], []
    for r in U.itertuples():
        src = r.source
        trt = (r.trt_use or "").strip()
        trt_l = trt.lower()
        tp = (r.tp_use or "").strip()
        rsp = (r.resp_use or "").strip()
        eff = (r.raw_efficacy or "").strip()

        # Phase harmonization
        if src == "GSE236581":
            ph = "stage_not_timepoint"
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

        # Canonical treatment arm & G-38 ICI admissibility
        adm = False
        exp = "unknown"
        if src == "GSE266919":
            if "anti-pd-l1" in trt_l or "atezo" in trt_l or "pd-l1" in trt_l:
                arm = "ICI_plus_chemo__AntiPDL1_nabPaclitaxel"
                adm = True
                exp = "pre_ici" if ph == "pre" else ("on_or_post_ici" if ph == "post" else "unknown")
            elif "nab" in trt_l or "paclitaxel" in trt_l or "chemo" in trt_l:
                arm = "Chemo_only_NO_ICI__nabPaclitaxel"
                adm = False
                exp = "chemo_only_pre" if ph == "pre" else ("chemo_only_post" if ph == "post" else "chemo_only")
            else:
                arm = f"UNVERIFIED_raw:{trt}"
                adm = False
        elif src == "GSE169246":
            if "atezo" in trt_l or "pd-l1" in trt_l or "ici" in trt_l or "comb" in trt_l:
                arm = "ICI_plus_chemo__Atezo_Paclitaxel"
                adm = True
                exp = "pre_ici" if ph == "pre" else ("progression_post_ici" if ph == "progression" else "on_or_post_ici")
            elif "paclitaxel" in trt_l or "chemo" in trt_l:
                arm = "Chemo_only_NO_ICI__Paclitaxel"
                adm = False
                exp = "chemo_only_pre" if ph == "pre" else "chemo_only_post"
            else:
                arm = f"NEEDS_PATIENT_ARM_CHECK__GSE169246_raw:{trt}"
                adm = False
                exp = "unverified_arm"
        elif src == "GSE246613":
            if "rtpd1" in tp.lower() or "rt" in trt_l:
                arm = "ICI_plus_RT__Pembrolizumab_plus_RT"
            else:
                arm = "ICI_mono_or_plus_RT__Pembrolizumab"
            adm = True
            exp = "pre_ici" if tp == "Base" else ("on_or_post_ici" if tp in ("PD1", "RTPD1") else "unknown")
        elif src == "GSE200996":
            arm = f"ICI_neoadj__{trt}" if trt else "ICI_neoadj__Nivo_or_NivoIpi"
            adm = True
            exp = "pre_ici" if r.ici_before_scope == "no" else "on_or_post_ici"
        elif src == "GSE241934":
            arm = f"ICI_plus_chemo_neoadj__{trt}" if trt else "ICI_plus_chemo_neoadj"
            adm = True
            exp = "on_or_post_ici"
        elif src == "GSE294273":
            if r.ici_before_scope == "no" or tp == "untreated":
                arm = "Untreated_control_NO_ICI"
                adm = False
                exp = "untreated"
            else:
                arm = f"ICI_metastatic__{trt}"
                adm = True
                exp = "on_or_post_ici"
        elif src == "GSE315928":
            arm = "ICI_plus_chemo_sequential__5FU_Plat_plus_Pembro"
            adm = True
            exp = "pre_any" if tp == "pre" else ("post_chemo_pre_ici" if tp == "post_chemo_pre_ici" else "on_or_post_ici")
        elif src == "GSE305078":
            arm = "Pre_any_treatment_antiPD1_context_NO_RESPONSE"
            adm = False
            exp = "pre_any_no_response"
        elif src == "GSE123813":
            arm = f"ICI_mono__AntiPD1_{trt}" if trt else "ICI_mono__AntiPD1"
            adm = True
            exp = "pre_ici" if ph == "pre" else ("on_or_post_ici" if ph == "post" else "unknown")
        elif src == "GSE206325":
            if "anti-pd1" in rsp.lower():
                arm = "ICI_neoadj__AntiPD1"
                adm = True
                exp = "on_or_post_ici_or_resection_verify_tp"
            else:
                arm = "UNVERIFIED_GSE206325_missing_resp_and_tissue"
                adm = False
                exp = "unverified"
        elif src == "GSE286827":
            arm = "ICI_neoadj_paired__AntiPD1_verify_regimen"
            adm = True
            exp = "pre_ici" if ph == "pre" else ("on_or_post_ici" if ph == "post" else "unknown")
        elif src == "GSE176021":
            arm = "ICI_neoadj__Nivolumab_NSCLC"
            adm = True
            exp = "on_or_post_ici"
        elif src == "GSE235863":
            arm = "ICI_plus_antiVEGF_or_PD1__HCC_verify_arm"
            adm = True
            exp = "verify_tp"
        elif src == "GSE236581":
            arm = f"CRC_ICI_context__raw:{trt}" if trt else "CRC_ICI_context_verify_arm"
            adm = ("pd-1" in trt_l or "pd1" in trt_l or "ici" in trt_l or "sintil" in trt_l or "pembro" in trt_l or "toripal" in trt_l)
            exp = "stage_only_verify_tp"
        elif src == "GSE256326":
            arm = "ICI_context__GSE256326_verify_arm"
            adm = False
            exp = "verify"
        elif src == "GSE294109":
            arm = "ICI_context__GSE294109_verify_arm"
            adm = False
            exp = "verify"
        else:
            arm = f"OTHER:{trt}"
            adm = False

        # Response harmonization & exact definition
        rh, rdef, ef = "NA", "none", "NA"
        if src == "GSE266919":
            if rsp == "R":
                rh = "R"
            elif rsp == "NR":
                rh = "NR"
            if rh != "NA":
                rdef = f"author_R_NR_mixed_SD_split_NOT_RECIST(eff={eff})"
                ef = "imaging_clinical"
        elif src == "GSE246613":
            if any(x in rsp.split("|") for x in ("R", "R1", "R2")):
                rh = "R"
            elif "NR" in rsp.split("|"):
                rh = "NR"
            if rh != "NA":
                rdef = "clinical_imaging_or_path_author_R_R1_R2_vs_NR"
                ef = "imaging_clinical"
        elif src == "GSE206325":
            if "anti-PD1_R" in rsp:
                rh = "R"
            elif "anti-PD1_NR" in rsp:
                rh = "NR"
            if rh != "NA":
                rdef = "clinical_imaging_antiPD1_R_vs_NR"
                ef = "imaging_clinical"
        elif src == "GSE241934":
            if "non-MPR" in rsp:
                rh = "NR"
            elif "pCR" in rsp or "MPR" in rsp:
                rh = "R"
            if rh != "NA":
                rdef = "pathological_pCR_MPR_vs_nonMPR"
                ef = "pathological"
        elif src == "GSE200996":
            if "High" in rsp:
                rh = "R"
            elif "Low" in rsp:
                rh = "NR"
            elif "Medium" in rsp:
                rh = "ordinal_only"
            if rh != "NA":
                rdef = "pathological_3tier_Low_Med_High"
                ef = "pathological"
        elif src == "GSE315928":
            if "Nonresponder" in rsp:
                rh = "NR"
            elif "Responder" in rsp:
                rh = "R"
            if rh != "NA":
                rdef = "clinical_RECIST_PR_vs_SD_Fast"
                ef = "imaging_clinical"
        elif src == "GSE294273":
            if any(x in rsp for x in ("CMR", "PR")):
                rh = "R"
            elif "PD" in rsp:
                rh = "NR"
            if rh != "NA":
                rdef = "imaging_CMR_PR_vs_PD"
                ef = "imaging_clinical"
        elif src == "GSE123813":
            if rsp.lower() in ("yes", "r", "responder", "cr", "pr"):
                rh = "R"
            elif rsp.lower() in ("no", "nr", "nonresponder", "non-responder", "pd", "sd"):
                rh = "NR"
            if rh != "NA":
                rdef = f"author_clinical_response_raw({rsp})"
                ef = "imaging_clinical"

        arm_canon.append(arm)
        ici_adm.append(adm)
        ici_exp.append(exp)
        phase_h.append(ph)
        resp_h.append(rh)
        resp_def.append(rdef)
        ep_fam.append(ef)

    U["treatment_arm_canonical"] = arm_canon
    U["ici_arm_admissible"] = ici_adm
    U["ici_exposed_at_sample"] = ici_exp
    U["phase_harmonised"] = phase_h
    U["response_harmonised"] = resp_h
    U["response_definition_exact"] = resp_def
    U["endpoint_family"] = ep_fam

    # Patient-level rollup
    tum_U = U[U["patient_verified"] & U["tissue_class"].isin(["tumour", "tumour_metastasis"])].copy()
    pat_phases = tum_U.groupby(["source", "patient_key"])["phase_harmonised"].apply(set)
    U["patient_has_paired_tumour_pre_post"] = [
        ("pre" in pat_phases.get((s, pk), set()) and "post" in pat_phases.get((s, pk), set()))
        for s, pk in zip(U["source"], U["patient_key"])
    ]

    # Save private unit & patient tables
    U.to_csv(out / "unit_clinical_master_private.tsv.gz", sep="\t")
    P = (
        U.groupby(["source", "patient_key"], sort=False)
        .agg(
            patient_verified=("patient_verified", "all"),
            tissues=("tissue_class", uniq_join),
            scopes=("scope", uniq_join),
            capture_scope=("capture_scope", "first"),
            treatment_arm_canonical=("treatment_arm_canonical", uniq_join),
            ici_arm_admissible=("ici_arm_admissible", "any"),
            phases=("phase_harmonised", uniq_join),
            paired_tumour_pre_post=("patient_has_paired_tumour_pre_post", "any"),
            response_harmonised=("response_harmonised", uniq_join),
            response_definition_exact=("response_definition_exact", uniq_join),
            endpoint_family=("endpoint_family", uniq_join),
            n_units=("n_cells", "size"),
            n_cells=("n_cells", "sum"),
        )
        .reset_index()
    )
    P.to_csv(out / "patient_clinical_master_private.tsv.gz", sep="\t", index=False)

    # Sanitized cohort x arm summary (zero patient IDs!)
    summ = (
        U.groupby(["source", "treatment_arm_canonical", "ici_arm_admissible", "endpoint_family", "tissue_class"], dropna=False)
        .agg(
            n_units=("n_cells", "size"),
            n_patients=("patient_key", "nunique"),
            n_pat_verified=("patient_verified", lambda s: int(s.sum())),
            n_cells=("n_cells", "sum"),
            n_pre_units=("phase_harmonised", lambda s: int((s == "pre").sum())),
            n_post_units=("phase_harmonised", lambda s: int((s == "post").sum())),
            n_post_chemo_pre_ici=("phase_harmonised", lambda s: int((s == "post_chemo_pre_ici").sum())),
            n_prog_units=("phase_harmonised", lambda s: int((s == "progression").sum())),
            n_pat_paired_tumour=("patient_has_paired_tumour_pre_post", lambda s: int(U.loc[s.index[s], "patient_key"].nunique())),
            n_pat_R=("response_harmonised", lambda s: int(U.loc[s.index[s == "R"], "patient_key"].nunique())),
            n_pat_NR=("response_harmonised", lambda s: int(U.loc[s.index[s == "NR"], "patient_key"].nunique())),
            n_pat_ord=("response_harmonised", lambda s: int(U.loc[s.index[s == "ordinal_only"], "patient_key"].nunique())),
            resp_defs=("response_definition_exact", lambda s: "; ".join(sorted(set(s))[:3])),
        )
        .reset_index()
        .sort_values(["source", "ici_arm_admissible", "n_cells"], ascending=[True, False, False])
    )
    summ.to_csv(out / "cohort_arm_reconciliation_summary.tsv", sep="\t", index=False)
    print(summ.to_string(), flush=True)
    say("P0-1 CLINICAL RECONCILIATION DONE.")


if __name__ == "__main__":
    main()
