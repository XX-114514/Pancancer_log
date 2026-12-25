"""Stage A3: Clean scope admission, 2026-12-10 clinical/specimen reconciliation writeback,
GSE206325 unmatched quarantine, and strictly leak-free HVG + raw int32 count assembly.

Fixes:
  - P0-1: Excludes MARKERS (74) and SEX (13) genes from HVG with hard assertions.
  - P0-3 / P1-1: Uses unified pct_mt_13, recalibrated Scrublet (cap 0.25), and per-library decontX gate;
                 retains 5xMAD adaptive flags and decontX metrics in obs.
  - P1-2: Writes back 2026-12-10 reconciliation (GSE305078 32 specimens, GSE241934 S14 IDs,
          GSE294273 tumour_metastasis, GSE315928 primary_tumour, GSE286827 capture_verified),
          quarantines GSE206325 unmatched cells instead of collapsing to 'GSE206325::'.
  - P1-3: Stores varm/measured_in_shard and varm/measured_in_source provenance masks in h5ad.
"""
import argparse
import json
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

QC = dict(min_genes=500, max_genes=8000, min_counts=1000, max_counts=100000, max_pct_mt_13=20.0)
WHOLE_BACKBONE = {
    "whole_tissue",
    "whole_tumor",
    "whole_tumor_patient_mapping_pending",
    "CD45_pos_fraction",
    "CD45_neg_fraction",
}
TUM, TUM_MET, BLD, NRM, LN, UNV = "tumour", "tumour_metastasis", "blood", "normal_adjacent", "lymph_node", "unverified"

TISSUE = {
    "GSE123813": ({"*": TUM}, "GEO source_name: BCC / SCC tumor"),
    "GSE200996": ({"tumor": TUM}, "object tissue field"),
    "GSE206325": ({"tumor": TUM, "normal": NRM}, "author sample table joined on sample id"),
    "GSE235863": ({"t": TUM, "p": BLD, "n": NRM}, "object codes T/P/N; GEO lists liver tumor, blood, adjacent normal liver (P = blood is inferred)"),
    "GSE236581": ({"tumor": TUM, "blood": BLD, "normal": NRM, "ln": LN}, "object tissue field; TN left unverified"),
    "GSE241934": ({"*": TUM}, "GEO tissue: lung, resected after neoadjuvant therapy (assumed tumour)"),
    "GSE246613": ({"*": TUM}, "GEO tissue: breast biopsies (assumed tumour)"),
    "GSE266919": ({"breast": TUM, "chest_wall": TUM, "liver": TUM, "lung": TUM, "lymph_node": LN}, "object tissue field"),
    "GSE294273": ({"*": LN}, "GEO tissue: lymph node (updated to tumour_metastasis by 2026-12-10 reconciliation)"),
    "GSE315928": ({"*": UNV}, "updated to primary_tumour/tumour by 2026-12-10 reconciliation"),
    "GSE169246": ({"blood": BLD, "lymph_node": LN, "breast": TUM, "liver": TUM, "chest_wall": TUM, "brain": TUM, "lung": TUM}, "object tissue field"),
    "GSE176021": ({"tumor": TUM, "brain metastases": TUM, "adjacent normal lung": NRM, "blood": BLD, "ln": LN}, "object tissue field"),
    "GSE256326": ({"*": TUM}, "GEO tissue: metastatic sites (assumed tumour lesions)"),
    "GSE286827": ({"*": TUM}, "object tissue field (head and neck subsites)"),
    "GSE294109": ({"*": TUM}, "object tissue field"),
    "GSE305078": ({"*": TUM}, "GEO tissue: breast cancer"),
}

S_GENES = (
    "MCM5 PCNA TYMS FEN1 MCM2 MCM4 RRM1 UNG GINS2 MCM6 CDCA7 DTL PRIM1 UHRF1 MLF1IP CENPU HELLS RFC2 RPA2 NASP "
    "RAD51AP1 GMNN WDR76 SLBP CCNE2 UBR7 POLD3 MSH2 ATAD2 RAD51 RRM2 CDC45 CDC6 EXO1 TIPIN DSCC1 BLM CASP8AP2 "
    "USP1 CLSPN POLA1 CHAF1B BRIP1 E2F8"
).split()
G2M_GENES = (
    "HMGB2 CDK1 NUSAP1 UBE2C BIRC5 TPX2 TOP2A NDC80 CKS2 NUF2 CKS1B MKI67 TMPO CENPF TACC3 FAM64A PIMREG SMC4 "
    "CCNB2 CKAP2L CKAP2 AURKB BUB1 KIF11 ANP32E TUBB4B GTSE1 KIF20B HJURP CDCA3 HN1 JPT1 CDC20 TTK CDC25C KIF2C "
    "RANGAP1 NCAPD2 DLGAP5 CDCA2 CDCA8 ECT2 KIF23 HMMR AURKA PSRC1 ANLN LBR CKAP5 CENPE CTCF NEK2 G2E3 GAS2L3 "
    "CBX5 CENPA"
).split()
STRESS = (
    r"^(HSP[ABDEH]\d|HSP90|DNAJ[ABC]\d|FOS$|FOSB$|FOSL[12]$|JUN$|JUNB$|JUND$|IER[235]$|EGR[123]$|ATF3$|DUSP1$|"
    r"NR4A[123]$|KLF[246]$|ZFP36|BAG3$|UBC$|SOCS3$|BTG[12]$|CHORDC1$|CACYBP$)"
)
TECH = r"^(MT-|RP[SL]\d|TR[ABDG][VDJ]|IG[HKL][VDJ]|HB[ABDEGMQZ]\d?$|MALAT1$|ERCC-)"
SEX_GENES = [
    "XIST", "TSIX", "DDX3Y", "UTY", "KDM5D", "EIF1AY", "USP9Y",
    "ZFY", "RPS4Y1", "NLGN4Y", "KDM6A", "RPS4X", "EIF1AX",
]
MARKERS = (
    "PTPRC CD3D CD3E CD4 CD8A CD8B FOXP3 IL2RA CTLA4 PDCD1 HAVCR2 LAG3 TIGIT TOX ENTPD1 CXCL13 TCF7 IL7R CCR7 "
    "SELL GZMK GZMB PRF1 NKG7 KLRD1 NCAM1 FCGR3A MKI67 TOP2A CD19 MS4A1 CD79A JCHAIN MZB1 CD68 CD14 LYZ CD163 "
    "SPP1 C1QA CXCL9 CXCL10 LAMP3 CLEC9A CD1C LILRA4 S100A8 FCGR3B CSF3R TPSAB1 KIT EPCAM KRT8 KRT18 KRT19 "
    "COL1A1 DCN ACTA2 RGS5 PECAM1 VWF ESM1 ACKR1 IFNG TNFRSF9 TNFRSF4 ICOS BCL6 CXCR5 MAF ZNF683 ITGAE CXCR6 "
    "HLA-DRA TRDC"
).split()


def build_hvg_exclusion_mask(gene_symbols: pd.Series) -> pd.Series:
    """Strictly exclude technical, stress, cell-cycle, lineage/state MARKERS, and SEX genes from HVG."""
    sym = gene_symbols.astype(str)
    return (
        sym.str.match(TECH)
        | sym.str.match(STRESS)
        | sym.isin(S_GENES + G2M_GENES)
        | sym.isin(MARKERS)
        | sym.isin(SEX_GENES)
    )


def apply_reconciliation_and_quarantine(
    C: pd.DataFrame,
    s206: pd.DataFrame,
    recon: pd.DataFrame,
) -> pd.DataFrame:
    """Apply GSE206325 sample join (quarantining unmatched) and 2026-12-10 verified sample corrections."""
    C = C.copy()
    C["patient_verified"] = True
    C["reconciliation_applied"] = False
    C["anatomical_site_verified"] = ""
    C["capture_verified"] = ""
    C["timepoint_verified"] = ""
    C["ici_administered_before_sample"] = ""
    C["treatment_or_group"] = ""
    C["stage_verified"] = ""
    C["response_verified"] = ""

    # 1. GSE206325 sample table join + unmatched quarantine
    m206 = C["source"].eq("GSE206325")
    if m206.any():
        sid = C.loc[m206, "library_key"].str.split("::").str[1]
        matched_tissue = sid.map(s206["tissue"]).fillna("")
        matched_pat = sid.map(s206["patient_ID"]).fillna("")
        matched_resp = sid.map(s206["treatment_Resp"]).fillna("")
        is_matched = matched_pat.ne("") & matched_tissue.ne("")
        pat_key = np.where(is_matched, "GSE206325::" + matched_pat, "GSE206325::unmatched::" + sid)
        C.loc[m206, "tissue"] = matched_tissue.to_numpy()
        C.loc[m206, "patient_key"] = pat_key
        C.loc[m206, "response"] = matched_resp.to_numpy()
        C.loc[m206, "patient_verified"] = is_matched.to_numpy()

    # 2. Initial tissue_class from TISSUE rules
    tl = C["tissue"].astype(str).str.lower().str.strip()
    cls = pd.Series(UNV, index=C.index, dtype=object)
    for src, (mp, _) in TISSUE.items():
        k = C["source"].eq(src)
        if k.any():
            cls.loc[k] = tl.loc[k].map(mp).fillna(mp.get("*", UNV)).to_numpy()
    C["tissue_class"] = cls.astype(str)
    C["tissue_evidence"] = C["source"].map({s: e for s, (_, e) in TISSUE.items()}).fillna("")

    # 3. 2026-12-10 cohort reconciliation writeback by candidate_library_key
    rec = recon.drop_duplicates("candidate_library_key").set_index("candidate_library_key")
    has_rec = C["library_key"].isin(rec.index)
    if has_rec.any():
        lk_rec = C.loc[has_rec, "library_key"]
        C.loc[has_rec, "reconciliation_applied"] = True

        # Update patient_key only where verified non-empty patient_workspace_key is provided
        new_pat = lk_rec.map(rec["patient_workspace_key"]).fillna("")
        upd_pat = new_pat.ne("")
        if upd_pat.any():
            idx_upd = lk_rec.index[upd_pat.to_numpy()]
            C.loc[idx_upd, "patient_key"] = new_pat.loc[idx_upd].to_numpy()

        # Update tissue_class from tissue_class_verified
        new_tc_raw = lk_rec.map(rec["tissue_class_verified"]).fillna("")
        tc_map = {"primary_tumour": TUM, "tumour": TUM, "tumour_metastasis": TUM_MET}
        new_tc = new_tc_raw.map(tc_map).fillna("")
        upd_tc = new_tc.ne("")
        if upd_tc.any():
            idx_tc = lk_rec.index[upd_tc.to_numpy()]
            C.loc[idx_tc, "tissue_class"] = new_tc.loc[idx_tc].to_numpy()
            C.loc[idx_tc, "tissue_evidence"] = "2026-12-10 verified cohort reconciliation"

        for src_col, dst_col in [
            ("anatomical_site_verified", "anatomical_site_verified"),
            ("capture_verified", "capture_verified"),
            ("timepoint_verified", "timepoint_verified"),
            ("ici_administered_before_sample", "ici_administered_before_sample"),
            ("treatment_or_group", "treatment_or_group"),
            ("stage_verified", "stage_verified"),
            ("response_original", "response_verified"),
        ]:
            if src_col in rec.columns:
                vals = lk_rec.map(rec[src_col]).fillna("")
                C.loc[has_rec, dst_col] = vals.to_numpy()

    # Catch any remaining empty patient_key defensively so no source collapses to 'SRC::'
    empty_pat = C["patient_key"].astype(str).eq("") | C["patient_key"].astype(str).str.endswith("::")
    if empty_pat.any():
        C.loc[empty_pat, "patient_key"] = (
            C.loc[empty_pat, "source"].astype(str) + "::unmatched::" + C.loc[empty_pat, "library_key"].astype(str)
        )
        C.loc[empty_pat, "patient_verified"] = False

    # Composition caveat flags for non-pure-whole-tissue backbone cohorts
    C["composition_fraction_caveat"] = np.where(
        C["source"].eq("GSE246613"),
        "CD45_pos_neg_separate_lanes",
        np.where(
            C["source"].eq("GSE286827"),
            "Ficoll_enriched_TIL_per_20261210_recon",
            "",
        ),
    )

    assert not C["patient_key"].astype(str).str.endswith("::").any(), "Found bare 'SOURCE::' patient_key!"
    assert not C["patient_key"].astype(str).eq("").any(), "Found empty patient_key!"
    return C


def assign_scope(C: pd.DataFrame) -> pd.DataFrame:
    """Assign 4-tier admission scope with unified MT-13, recalibrated Scrublet, and per-library decontX gate."""
    C = C.copy()
    tb = lambda s: s.astype(str).str.strip().str.lower().isin({"true", "1", "1.0"})
    C["fail_first_pass"] = ~tb(C["preliminary_screen_pass"])
    C["fail_qc_uniform"] = ~(
        C["n_genes"].between(QC["min_genes"], QC["max_genes"])
        & C["total_counts"].between(QC["min_counts"], QC["max_counts"])
        & (C["pct_mt_13"] < QC["max_pct_mt_13"])
    )
    C["fail_doublet"] = tb(C["doublet_call_v3"])
    C["fail_ambient_high_contam"] = tb(C["fail_ambient_high_contam"])
    C["fail_legacy_doublet_or_excl"] = C["shard"].eq("legacy_authority") & (
        tb(C["v1_residual_doublet"]) | tb(C["v1_annotation_exclude"])
    )
    C["fail_ex_vivo"] = C["capture_scope"].eq("ex_vivo_antigen_stimulated_lymphocytes") | tb(C["v1_ex_vivo"])

    bad = C[
        [
            "fail_first_pass",
            "fail_qc_uniform",
            "fail_doublet",
            "fail_ambient_high_contam",
            "fail_legacy_doublet_or_excl",
            "fail_ex_vivo",
        ]
    ].any(axis=1)

    # Tumour admission: primary 'tumour' in WHOLE_BACKBONE -> backbone;
    # sorted/enriched primary 'tumour' OR 'tumour_metastasis' (e.g. GSE294273 LN met) -> query_tumour;
    # blood / normal_adjacent / lymph_node / unverified -> reference_nontumour
    is_primary_tum = C["tissue_class"].eq(TUM)
    is_met_tum = C["tissue_class"].eq(TUM_MET)
    is_whole = C["capture_scope"].isin(WHOLE_BACKBONE)

    C["scope"] = np.select(
        [
            bad,
            ~(is_primary_tum | is_met_tum),
            is_primary_tum & is_whole,
            is_primary_tum | is_met_tum,
        ],
        ["excluded", "reference_nontumour", "backbone", "query_tumour"],
        default="reference_nontumour",
    )
    return C


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("prep_dir")
    ap.add_argument("remed_dir")
    ap.add_argument("s206325_tsv")
    ap.add_argument("recon_tsv")
    ap.add_argument("--hvg", type=int, default=4000)
    ap.add_argument("--hvg-cells", type=int, default=30000)
    ap.add_argument("--seed", type=int, default=20261217)
    ap.add_argument("--scope-only", action="store_true")
    args = ap.parse_args()

    t0 = time.time()
    rng = np.random.default_rng(args.seed)
    prep = Path(args.prep_dir)
    old_qc = prep / "v2_candidate"
    rem = Path(args.remed_dir)
    tables = rem / "tables"
    tables.mkdir(parents=True, exist_ok=True)

    print("[A3] Loading registry, qc_v3, and decontx_v3 tables...", flush=True)
    R = pd.concat(
        [pd.read_csv(f, sep="\t", dtype=str, keep_default_na=False) for f in sorted((prep / "obs_private").glob("*_registry_private.tsv.gz"))],
        ignore_index=True,
    )
    Q_parts = []
    for f in sorted((rem / "qc_v3_private").glob("*_qc_v3_private.tsv.gz")):
        ptr = f.name.replace("_qc_v3_private.tsv.gz", "")
        q = pd.read_csv(f, sep="\t", dtype={"cell_uid": str, "source": str, "shard": str, "library_key": str})
        dx = pd.read_csv(rem / "decontx_v3_private" / f"{ptr}_decontx_private.tsv.gz", sep="\t", dtype={"cell_uid": str, "source": str, "library_key": str, "decontx_status": str})
        assert len(q) == len(dx) and (q["cell_uid"].to_numpy() == dx["cell_uid"].to_numpy()).all(), f"decontX mismatch in {ptr}"
        q["pointer"] = ptr
        q["row_in_pointer"] = np.arange(len(q), dtype=np.int64)
        for col in [
            "single_lineage_capture", "decontx_contam", "decontx_retention",
            "decontx_umi_after", "decontx_genes_after", "decontx_mt13_after",
            "decontx_status", "fail_ambient_high_contam",
        ]:
            q[col] = dx[col].to_numpy()
        Q_parts.append(q)
    Q = pd.concat(Q_parts, ignore_index=True)

    C = Q.merge(R.drop(columns=["library_key"]), on=["source", "shard", "cell_uid"], how="left", validate="one_to_one")
    assert not C["broad_lineage"].isna().any(), "Unmatched registry rows after merge"

    s206 = pd.read_csv(args.s206325_tsv, sep="\t", dtype=str, keep_default_na=False).drop_duplicates("sample_ID").set_index("sample_ID")
    recon = pd.read_csv(args.recon_tsv, sep="\t", dtype=str, keep_default_na=False)

    print("[A3] Applying 2026-12-10 reconciliation and scope admission...", flush=True)
    C = apply_reconciliation_and_quarantine(C, s206, recon)
    C = assign_scope(C)
    C.to_csv(rem / "cell_scope_v3_private.tsv.gz", sep="\t", index=False)

    # Summary tables
    g = C.groupby("source")
    S = pd.crosstab(C["source"], C["scope"])
    for col in [
        "fail_first_pass", "fail_qc_uniform", "fail_doublet",
        "fail_ambient_high_contam", "fail_legacy_doublet_or_excl", "fail_ex_vivo",
    ]:
        S[col] = g[col].sum()
    S["cells"] = g.size()
    S["unique_patients"] = g["patient_key"].nunique()
    S["median_genes"] = g["n_genes"].median()
    S["median_pct_mt_13"] = g["pct_mt_13"].median().round(2)
    S.loc["TOTAL"] = S.sum(numeric_only=True)
    S.loc["TOTAL", ["median_genes", "median_pct_mt_13"]] = np.nan
    S.to_csv(tables / "scope_v3_by_source.tsv", sep="\t")
    print(S.to_string(), flush=True)

    pd.crosstab([C["source"], C["tissue_class"]], C["scope"]).to_csv(tables / "scope_v3_by_source_tissue.tsv", sep="\t")
    pd.crosstab(C["scope"], C["broad_lineage"]).to_csv(tables / "scope_v3_by_lineage.tsv", sep="\t")

    scope_receipt = dict(
        qc=QC,
        whole_backbone=sorted(WHOLE_BACKBONE),
        cells_total=int(len(C)),
        cells_admitted=int((C["scope"] != "excluded").sum()),
        scope=C["scope"].value_counts().to_dict(),
        gse305078_unique_patients=int(C.loc[C["source"].eq("GSE305078"), "patient_key"].nunique()),
        gse206325_unmatched_quarantined=int((C["source"].eq("GSE206325") & ~C["patient_verified"]).sum()),
        bare_patient_keys=int(C["patient_key"].astype(str).str.endswith("::").sum()),
        seconds=round(time.time() - t0, 1),
    )
    (tables / "scope_v3_receipt.json").write_text(json.dumps(scope_receipt, indent=2) + "\n")
    if args.scope_only:
        return

    # ---- 2. Leak-free HVG selection on backbone + int32 count assembly
    P = pd.read_csv(old_qc / "tables" / "gene_panel_v2.tsv", sep="\t")
    sym = P["gene_symbol"].astype(str)
    n_panel = len(P)
    excl = build_hvg_exclusion_mask(sym)
    print(f"[A3] Panel={n_panel}, excluded from HVG={int(excl.sum())}, candidate genes={int((~excl).sum())}", flush=True)

    def load_csr(ptr: str) -> sp.csr_matrix:
        d = old_qc / "counts_panel" / ptr
        ip = np.load(d / "indptr.npy")
        return sp.csr_matrix(
            (np.load(d / "data.npy", mmap_mode="r"), np.load(d / "indices.npy", mmap_mode="r").astype(np.int32), ip),
            shape=(len(ip) - 1, n_panel),
        )

    K = C[C["scope"].ne("excluded")].copy()
    Xs, src_list = [], []
    for ptr, d in K[K["scope"].eq("backbone")].groupby("pointer", sort=False):
        r = d["row_in_pointer"].to_numpy()
        r = np.sort(r if len(r) <= args.hvg_cells else rng.choice(r, args.hvg_cells, replace=False))
        Xs.append(load_csr(ptr)[r])
        src_list += [str(d["source"].iloc[0])] * len(r)

    h = ad.AnnData(
        sp.vstack(Xs, format="csr").astype(np.float32),
        obs=pd.DataFrame({"source": pd.Categorical(src_list)}),
        var=pd.DataFrame({"gene_symbol": sym.to_numpy()}, index=P["stable_gene_id"].astype(str).to_numpy()),
    )
    del Xs
    h = h[:, ~excl.to_numpy()].copy()
    sc.pp.filter_genes(h, min_cells=10)
    sc.pp.highly_variable_genes(h, n_top_genes=args.hvg, batch_key="source", flavor="seurat_v3")
    hv = set(h.var_names[h.var["highly_variable"]])
    nb = h.var["highly_variable_nbatches"]
    print(
        f"[A3] Selected {len(hv)} leak-free HVGs across {h.obs['source'].nunique()} backbone sources "
        f"(median batches={float(nb.loc[list(hv)].median())}, cells={h.n_obs}) at {round(time.time() - t0, 1)}s",
        flush=True,
    )
    del h

    keepg = P["stable_gene_id"].isin(hv) | sym.isin(MARKERS)
    gpos = np.flatnonzero(keepg.to_numpy())
    var = pd.DataFrame(
        {
            "gene_symbol": sym[keepg].to_numpy(),
            "hvg": P["stable_gene_id"][keepg].isin(hv).to_numpy(),
            "marker": sym[keepg].isin(MARKERS).to_numpy(),
        },
        index=P["stable_gene_id"][keepg].astype(str).to_numpy(),
    )
    var["hvg_nbatches"] = nb.reindex(var.index).fillna(0).astype(int).to_numpy()

    # HARD LEAKAGE ASSERTIONS (P0-1)
    assert not (var["hvg"] & var["marker"]).any(), f"HVG-marker leakage detected: {var.loc[var['hvg'] & var['marker'], 'gene_symbol'].tolist()}"
    assert not (var["hvg"] & var["gene_symbol"].isin(SEX_GENES)).any(), f"SEX gene leakage detected: {var.loc[var['hvg'] & var['gene_symbol'].isin(SEX_GENES), 'gene_symbol'].tolist()}"
    assert int(var["hvg"].sum()) == args.hvg, f"Expected {args.hvg} HVGs, got {int(var['hvg'].sum())}"

    # Load provenance masks aligned to var.index
    ms_shard = pd.read_csv(tables / "panel_v2_measured_in_shard.tsv.gz", sep="\t", index_col=0).reindex(var.index)
    ms_source = pd.read_csv(tables / "panel_v2_measured_in_source.tsv.gz", sep="\t", index_col=0).reindex(var.index)
    assert not ms_shard.isna().any().any() and not ms_source.isna().any().any()

    Xs, ob = [], []
    for ptr, d in K.groupby("pointer", sort=False):
        X_sub = load_csr(ptr)[d["row_in_pointer"].to_numpy()][:, gpos].tocsr().astype(np.int32)
        if X_sub.nnz:
            assert X_sub.data.min() >= 0, f"Negative count in {ptr}"
        Xs.append(X_sub)
        ob.append(d)
        print(f"[A3] assembled {ptr}: {len(d)} cells ({round(time.time() - t0, 1)}s)", flush=True)

    obs = pd.concat(ob, ignore_index=True)
    obs.index = (obs["source"].astype(str) + "::" + obs["shard"].astype(str) + "::" + obs["cell_uid"].astype(str)).to_numpy()
    assert obs.index.is_unique, "Duplicate composite cell IDs in assembled obs"

    keep_obs = [
        "cell_uid", "source", "shard", "library_key", "patient_key", "patient_verified",
        "reconciliation_applied", "timepoint", "timepoint_verified", "ici_administered_before_sample",
        "tissue", "tissue_class", "anatomical_site_verified", "response", "response_verified",
        "treatment_or_group", "stage_verified", "author_major", "author_fine", "broad_lineage",
        "capture_scope", "capture_verified", "composition_tier", "composition_fraction_caveat",
        "scope", "n_genes", "total_counts", "pct_mt_native", "pct_mt_13",
        "mad_low_umi", "mad_high_umi", "mad_low_genes", "mad_high_mt13",
        "doublet_score", "doublet_threshold_v3", "doublet_call_v2", "doublet_call_0p20",
        "decontx_contam", "decontx_retention", "decontx_status", "single_lineage_capture",
    ]
    X_all = sp.vstack(Xs, format="csr")
    del Xs
    assert np.issubdtype(X_all.dtype, np.integer) and (X_all.nnz == 0 or X_all.data.min() >= 0)

    obs_out = obs[keep_obs].copy()
    str_cols = [
        "cell_uid", "source", "shard", "library_key", "patient_key",
        "timepoint", "timepoint_verified", "ici_administered_before_sample",
        "tissue", "tissue_class", "anatomical_site_verified", "response", "response_verified",
        "treatment_or_group", "stage_verified", "author_major", "author_fine", "broad_lineage",
        "capture_scope", "capture_verified", "composition_tier", "composition_fraction_caveat",
        "scope", "decontx_status",
    ]
    for col in str_cols:
        obs_out[col] = obs_out[col].fillna("").astype(str)
    for col in ["patient_verified", "reconciliation_applied", "doublet_call_v2", "doublet_call_0p20", "single_lineage_capture"]:
        obs_out[col] = obs_out[col].astype(bool)

    A = ad.AnnData(X_all, obs=obs_out, var=var)
    A.varm["measured_in_shard"] = ms_shard.to_numpy(dtype=np.int8)
    A.varm["measured_in_source"] = ms_source.to_numpy(dtype=np.int8)
    A.uns["measured_shard_names"] = ms_shard.columns.tolist()
    A.uns["measured_source_names"] = ms_source.columns.tolist()
    A.uns["assembly"] = json.dumps(
        dict(
            qc=QC,
            hvg=int(var["hvg"].sum()),
            markers_kept=int(var["marker"].sum()),
            hvg_marker_overlap=int((var["hvg"] & var["marker"]).sum()),
            hvg_sex_overlap=int((var["hvg"] & var["gene_symbol"].isin(SEX_GENES)).sum()),
            seed=args.seed,
            cells=int(A.n_obs),
            panel=n_panel,
            hvg_from="backbone",
            excluded_gene_classes=["technical", "stress_heat_shock", "cell_cycle_Tirosh", "markers_74", "sex_genes_13"],
            reconciliation_applied=True,
        )
    )
    out_h5ad = rem / "counts_hvg_v3.h5ad"
    A.write_h5ad(out_h5ad)
    assembly_receipt = json.loads(A.uns["assembly"])
    assembly_receipt["shape"] = [int(A.n_obs), int(A.n_vars)]
    assembly_receipt["nnz"] = int(A.X.nnz)
    assembly_receipt["dtype"] = str(A.X.dtype)
    assembly_receipt["seconds"] = round(time.time() - t0, 1)
    (tables / "assembly_v3_receipt.json").write_text(json.dumps(assembly_receipt, indent=2) + "\n")
    print("[A3] WROTE", out_h5ad, json.dumps(assembly_receipt), flush=True)


if __name__ == "__main__":
    main()
