"""Freeze-candidate input: admission scope per cell + HVG count matrix assembled from the cached panel-v2 counts.
usage: 06_scope_and_assemble_v2.py PREP_RUN QC_DIR GSE206325_SAMPLE_TSV OUT_DIR [--hvg 4000] [--hvg-cells 30000] [--scope-only]

Admission (literature-aligned; see docs/ICI_ATLAS_V2_INTEGRATION_PIPELINE_REVIEW_20261209.md):
  excluded            fails uniform QC (500-8,000 genes, 1,000-100,000 counts, mito < 20 %; Shi 2025), Scrublet call,
                      legacy review flags (residual doublet, ambient high loss, annotation exclusion), ex-vivo stimulation
  backbone            tumour tissue from whole-tissue / whole-tumour captures (non-enriched "seed" libraries; Salcher 2022, Kang 2024)
  query_tumour        tumour tissue from sorted / enriched / lineage-split captures -> mapped onto the backbone
  reference_nontumour blood, normal / adjacent, lymph node or tissue not verified -> mapped, never in the main embedding
HVG: seurat_v3 on raw counts of BACKBONE cells, batch_key = source; technical, stress / heat-shock and cell-cycle genes excluded."""
import sys, json, argparse, time
from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad, scanpy as sc
p = argparse.ArgumentParser(); p.add_argument("prep"); p.add_argument("qc"); p.add_argument("s206325"); p.add_argument("out")
p.add_argument("--hvg", type=int, default=4000); p.add_argument("--hvg-cells", type=int, default=30000); p.add_argument("--seed", type=int, default=20261209)
p.add_argument("--scope-only", action="store_true")
a = p.parse_args(); prep, qc, out = Path(a.prep), Path(a.qc), Path(a.out); out.mkdir(parents=True, exist_ok=True); (out/"tables").mkdir(exist_ok=True)
rng = np.random.default_rng(a.seed); t0 = time.time()
QC = dict(min_genes=500, max_genes=8000, min_counts=1000, max_counts=100000, max_pct_mt=20.0)
WHOLE = {"whole_tissue", "whole_tumor", "whole_tumor_patient_mapping_pending", "CD45_pos_fraction", "CD45_neg_fraction"}  # GSE246613: both fractions of the same tumours are present
TUM, BLD, NRM, LN, UNV = "tumour", "blood", "normal_adjacent", "lymph_node", "unverified"
# source -> {recorded tissue value (lower case): class}; "*" = every cell of the source. Evidence column says where the class comes from.
TISSUE = {
 "GSE123813": ({"*": TUM}, "GEO source_name: BCC / SCC tumor"),
 "GSE200996": ({"tumor": TUM}, "object tissue field"),
 "GSE206325": ({"tumor": TUM, "normal": NRM}, "author sample table joined on sample id"),
 "GSE235863": ({"t": TUM, "p": BLD, "n": NRM}, "object codes T/P/N; GEO lists liver tumor, blood, adjacent normal liver (P = blood is inferred)"),
 "GSE236581": ({"tumor": TUM, "blood": BLD, "normal": NRM, "ln": LN}, "object tissue field; TN left unverified"),
 "GSE241934": ({"*": TUM}, "GEO tissue: lung, resected after neoadjuvant therapy (assumed tumour)"),
 "GSE246613": ({"*": TUM}, "GEO tissue: breast biopsies (assumed tumour)"),
 "GSE266919": ({"breast": TUM, "chest_wall": TUM, "liver": TUM, "lung": TUM, "lymph_node": LN}, "object tissue field"),
 "GSE294273": ({"*": LN}, "GEO tissue: lymph node"),
 "GSE315928": ({"*": UNV}, "no tissue information found"),
 "GSE169246": ({"blood": BLD, "lymph_node": LN, "breast": TUM, "liver": TUM, "chest_wall": TUM, "brain": TUM, "lung": TUM}, "object tissue field"),
 "GSE176021": ({"tumor": TUM, "brain metastases": TUM, "adjacent normal lung": NRM, "blood": BLD, "ln": LN}, "object tissue field"),
 "GSE256326": ({"*": TUM}, "GEO tissue: metastatic sites (assumed tumour lesions)"),
 "GSE286827": ({"*": TUM}, "object tissue field (head and neck subsites)"),
 "GSE294109": ({"*": TUM}, "object tissue field"),
 "GSE305078": ({"*": TUM}, "GEO tissue: breast cancer"),
}
S_GENES = "MCM5 PCNA TYMS FEN1 MCM2 MCM4 RRM1 UNG GINS2 MCM6 CDCA7 DTL PRIM1 UHRF1 MLF1IP CENPU HELLS RFC2 RPA2 NASP RAD51AP1 GMNN WDR76 SLBP CCNE2 UBR7 POLD3 MSH2 ATAD2 RAD51 RRM2 CDC45 CDC6 EXO1 TIPIN DSCC1 BLM CASP8AP2 USP1 CLSPN POLA1 CHAF1B BRIP1 E2F8".split()
G2M_GENES = "HMGB2 CDK1 NUSAP1 UBE2C BIRC5 TPX2 TOP2A NDC80 CKS2 NUF2 CKS1B MKI67 TMPO CENPF TACC3 FAM64A PIMREG SMC4 CCNB2 CKAP2L CKAP2 AURKB BUB1 KIF11 ANP32E TUBB4B GTSE1 KIF20B HJURP CDCA3 HN1 JPT1 CDC20 TTK CDC25C KIF2C RANGAP1 NCAPD2 DLGAP5 CDCA2 CDCA8 ECT2 KIF23 HMMR AURKA PSRC1 ANLN LBR CKAP5 CENPE CTCF NEK2 G2E3 GAS2L3 CBX5 CENPA".split()
STRESS = r"^(HSP[ABDEH]\d|HSP90|DNAJ[ABC]\d|FOS$|FOSB$|FOSL[12]$|JUN$|JUNB$|JUND$|IER[235]$|EGR[123]$|ATF3$|DUSP1$|NR4A[123]$|KLF[246]$|ZFP36|BAG3$|UBC$|SOCS3$|BTG[12]$|CHORDC1$|CACYBP$)"
TECH = r"^(MT-|RP[SL]\d|TR[ABDG][VDJ]|IG[HKL][VDJ]|HB[ABDEGMQZ]\d?$|MALAT1$|ERCC-)"
MARKERS = "PTPRC CD3D CD3E CD4 CD8A CD8B FOXP3 IL2RA CTLA4 PDCD1 HAVCR2 LAG3 TIGIT TOX ENTPD1 CXCL13 TCF7 IL7R CCR7 SELL GZMK GZMB PRF1 NKG7 KLRD1 NCAM1 FCGR3A MKI67 TOP2A CD19 MS4A1 CD79A JCHAIN MZB1 CD68 CD14 LYZ CD163 SPP1 C1QA CXCL9 CXCL10 LAMP3 CLEC9A CD1C LILRA4 S100A8 FCGR3B CSF3R TPSAB1 KIT EPCAM KRT8 KRT18 KRT19 COL1A1 DCN ACTA2 RGS5 PECAM1 VWF ESM1 ACKR1 IFNG TNFRSF9 TNFRSF4 ICOS BCL6 CXCR5 MAF ZNF683 ITGAE CXCR6 HLA-DRA TRDC".split()

# ---- 1. per-cell table: registry + uniform QC + scope
R = pd.concat([pd.read_csv(f, sep="\t", dtype=str, keep_default_na=False) for f in sorted((prep/"obs_private").glob("*_registry_private.tsv.gz"))], ignore_index=True)
Q = pd.concat([pd.read_csv(f, sep="\t", dtype={"cell_uid": str}) for f in sorted((qc/"qc_private").glob("*_qc_private.tsv.gz"))], ignore_index=True)
Q["pointer"] = Q.source + "__" + Q.shard; Q["row_in_pointer"] = Q.groupby("pointer", sort=False).cumcount()
C = Q.merge(R.drop(columns=["library_key"]), on=["source", "shard", "cell_uid"], how="left", validate="one_to_one"); assert not C.broad_lineage.isna().any()
s206 = pd.read_csv(a.s206325, sep="\t", dtype=str, keep_default_na=False).drop_duplicates("sample_ID").set_index("sample_ID")
m = C.source.eq("GSE206325"); sid = C.loc[m, "library_key"].str.split("::").str[1]
C.loc[m, "tissue"] = sid.map(s206.tissue).fillna("").to_numpy(); C.loc[m, "patient_key"] = ("GSE206325::" + sid.map(s206.patient_ID).fillna("")).to_numpy()
C.loc[m, "response"] = sid.map(s206.treatment_Resp).fillna("").to_numpy()
print("GSE206325 cells with sample-table tissue:", round(float(C.loc[m, "tissue"].ne("").mean()), 4), flush=True)
tl = C.tissue.str.lower().str.strip(); cls = pd.Series(UNV, index=C.index)
for s, (mp, _) in TISSUE.items():
    k = C.source.eq(s); cls[k] = tl[k].map(mp).fillna(mp.get("*", UNV)).to_numpy()
C["tissue_class"] = cls; C["tissue_evidence"] = C.source.map({s: e for s, (_, e) in TISSUE.items()})
tb = lambda x: x.astype(str).str.lower().eq("true")
C["fail_first_pass"] = ~tb(C.preliminary_screen_pass)
C["fail_qc_uniform"] = ~(C.n_genes.between(QC["min_genes"], QC["max_genes"]) & C.total_counts.between(QC["min_counts"], QC["max_counts"]) & (C.pct_mt < QC["max_pct_mt"]))
C["fail_doublet"] = C.doublet_call.astype(bool)
C["fail_legacy_flag"] = C.shard.eq("legacy_authority") & ~tb(C.qc_ready)
C["fail_ex_vivo"] = C.capture_scope.eq("ex_vivo_antigen_stimulated_lymphocytes")
bad = C[["fail_first_pass", "fail_qc_uniform", "fail_doublet", "fail_legacy_flag", "fail_ex_vivo"]].any(axis=1)
C["scope"] = np.select([bad, C.tissue_class.ne(TUM), C.capture_scope.isin(WHOLE)], ["excluded", "reference_nontumour", "backbone"], "query_tumour")
C["qc_loose_pass_chu2023"] = C.n_genes.between(200, 6500) & (C.pct_mt <= 15)
C.to_csv(out/"cell_scope_private.tsv.gz", sep="\t", index=False)
g = C.groupby("source"); S = pd.crosstab(C.source, C.scope)
for c in ["fail_first_pass", "fail_qc_uniform", "fail_doublet", "fail_legacy_flag", "fail_ex_vivo", "qc_loose_pass_chu2023"]: S[c] = g[c].sum()
S["cells"] = g.size(); S["median_genes"] = g.n_genes.median(); S["median_pct_mt"] = g.pct_mt.median().round(2); S.loc["TOTAL"] = S.sum(); S.loc["TOTAL", ["median_genes", "median_pct_mt"]] = np.nan
S.to_csv(out/"tables"/"scope_by_source.tsv", sep="\t"); print(S.to_string(), flush=True)
pd.crosstab([C.source, C.tissue_class], C.scope).to_csv(out/"tables"/"scope_by_source_tissue.tsv", sep="\t")
pd.crosstab(C.scope, C.broad_lineage).to_csv(out/"tables"/"scope_by_lineage.tsv", sep="\t")
pd.DataFrame([dict(source=s, evidence=e, mapping=json.dumps(mp)) for s, (mp, e) in TISSUE.items()]).to_csv(out/"tables"/"tissue_class_rules.tsv", sep="\t", index=False)
json.dump(dict(qc=QC, whole_captures=sorted(WHOLE), cells=int(len(C)), scope=C.scope.value_counts().to_dict()), open(out/"tables"/"scope_receipt.json", "w"), indent=1)
if a.scope_only: sys.exit(0)

# ---- 2. counts from the cache
P = pd.read_csv(qc/"tables"/"gene_panel_v2.tsv", sep="\t"); sym = P.gene_symbol.astype(str); n_panel = len(P)
def load(ptr):
    d = qc/"counts_panel"/ptr; ip = np.load(d/"indptr.npy")
    return sp.csr_matrix((np.load(d/"data.npy", mmap_mode="r"), np.load(d/"indices.npy", mmap_mode="r").astype(np.int32), ip), shape=(len(ip) - 1, n_panel))
K = C[C.scope.ne("excluded")]
excl = sym.str.match(TECH) | sym.str.match(STRESS) | sym.isin(S_GENES + G2M_GENES)
Xs, src = [], []
for ptr, d in K[K.scope.eq("backbone")].groupby("pointer", sort=False):
    r = d.row_in_pointer.to_numpy(); r = np.sort(r if len(r) <= a.hvg_cells else rng.choice(r, a.hvg_cells, replace=False))
    Xs.append(load(ptr)[r]); src += [d.source.iloc[0]] * len(r)
h = ad.AnnData(sp.vstack(Xs, format="csr").astype(np.float32), obs=pd.DataFrame({"source": pd.Categorical(src)}), var=pd.DataFrame(index=P.stable_gene_id)); del Xs
h = h[:, ~excl.to_numpy()].copy(); sc.pp.filter_genes(h, min_cells=10)
sc.pp.highly_variable_genes(h, n_top_genes=a.hvg, batch_key="source", flavor="seurat_v3")
hv = set(h.var_names[h.var.highly_variable]); nb = h.var.highly_variable_nbatches
print("HVG", len(hv), "backbone sources", h.obs.source.nunique(), "median batches", float(nb[list(hv)].median()), "cells", h.n_obs, round(time.time() - t0), "s", flush=True)
keepg = P.stable_gene_id.isin(hv) | sym.isin(MARKERS); gpos = np.flatnonzero(keepg.to_numpy())
var = pd.DataFrame({"gene_symbol": sym[keepg].to_numpy(), "hvg": P.stable_gene_id[keepg].isin(hv).to_numpy(), "marker": sym[keepg].isin(MARKERS).to_numpy()}, index=P.stable_gene_id[keepg].to_numpy())
var["hvg_nbatches"] = nb.reindex(var.index).fillna(0).astype(int).to_numpy(); del h
Xs, ob = [], []
for ptr, d in K.groupby("pointer", sort=False):
    Xs.append(load(ptr)[d.row_in_pointer.to_numpy()][:, gpos].tocsr().astype(np.int32)); ob.append(d); print("read", ptr, len(d), round(time.time() - t0), "s", flush=True)
obs = pd.concat(ob); obs.index = (obs.source + "::" + obs.shard + "::" + obs.cell_uid).to_numpy(); assert obs.index.is_unique
keep = ["cell_uid", "source", "shard", "library_key", "patient_key", "timepoint", "tissue", "tissue_class", "response", "author_major", "author_fine", "broad_lineage", "capture_scope", "composition_tier",
        "scope", "n_genes", "total_counts", "pct_mt", "doublet_score"]
A = ad.AnnData(sp.vstack(Xs, format="csr"), obs=obs[keep].copy(), var=var)
A.uns["assembly"] = json.dumps(dict(qc=QC, hvg=a.hvg, seed=a.seed, cells=A.n_obs, panel=n_panel, hvg_from="backbone", excluded_gene_classes=["technical", "stress_heat_shock", "cell_cycle_Tirosh"]))
A.write_h5ad(out/"counts_hvg_v2.h5ad"); print("WROTE", A.shape, "nnz", A.X.nnz, "hvg", int(var.hvg.sum()), "markers kept", int(var.marker.sum()), round(time.time() - t0), "s")
