"""T/NK subset for fine annotation (plan: docs/ICI_ATLAS_V2_TNK_FINE_ANNOTATION_PLAN_20261212.md).
Cells: v3 consensus final_broad in {T, NK}. HVG re-selected on T/NK cells only (seurat_v3, batch = source, <= --hvg-cells per pointer);
technical, stress / heat-shock, Tirosh cell-cycle and sex-chromosome genes excluded. T/NK marker genes kept outside the model.
usage: 40_tnk_assemble.py QC_DIR CELL_SCOPE CONSENSUS OUT_DIR [--hvg 3000] [--hvg-cells 30000] [--max-per-pointer 0]"""
import sys, os, json, argparse, time
from pathlib import Path
p = argparse.ArgumentParser(); p.add_argument("qc"); p.add_argument("scope"); p.add_argument("cons"); p.add_argument("out")
p.add_argument("--hvg", type=int, default=3000); p.add_argument("--hvg-cells", type=int, default=30000); p.add_argument("--max-per-pointer", type=int, default=0)
p.add_argument("--seed", type=int, default=20261212)
a = p.parse_args()
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"): os.environ[v] = "8"
import numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad, scanpy as sc
qc, out = Path(a.qc), Path(a.out); out.mkdir(parents=True, exist_ok=True); rng = np.random.default_rng(a.seed); t0 = time.time()
say = lambda *m: print(*m, round(time.time() - t0), "s", flush=True)
S_GENES = "MCM5 PCNA TYMS FEN1 MCM2 MCM4 RRM1 UNG GINS2 MCM6 CDCA7 DTL PRIM1 UHRF1 MLF1IP CENPU HELLS RFC2 RPA2 NASP RAD51AP1 GMNN WDR76 SLBP CCNE2 UBR7 POLD3 MSH2 ATAD2 RAD51 RRM2 CDC45 CDC6 EXO1 TIPIN DSCC1 BLM CASP8AP2 USP1 CLSPN POLA1 CHAF1B BRIP1 E2F8".split()
G2M_GENES = "HMGB2 CDK1 NUSAP1 UBE2C BIRC5 TPX2 TOP2A NDC80 CKS2 NUF2 CKS1B MKI67 TMPO CENPF TACC3 FAM64A PIMREG SMC4 CCNB2 CKAP2L CKAP2 AURKB BUB1 KIF11 ANP32E TUBB4B GTSE1 KIF20B HJURP CDCA3 HN1 JPT1 CDC20 TTK CDC25C KIF2C RANGAP1 NCAPD2 DLGAP5 CDCA2 CDCA8 ECT2 KIF23 HMMR AURKA PSRC1 ANLN LBR CKAP5 CENPE CTCF NEK2 G2E3 GAS2L3 CBX5 CENPA".split()
STRESS = r"^(HSP[ABDEH]\d|HSP90|DNAJ[ABC]\d|FOS$|FOSB$|FOSL[12]$|JUN$|JUNB$|JUND$|IER[235]$|EGR[123]$|ATF3$|DUSP1$|NR4A[123]$|KLF[246]$|ZFP36|BAG3$|UBC$|SOCS3$|BTG[12]$|CHORDC1$|CACYBP$)"
TECH = r"^(MT-|RP[SL]\d|TR[ABDG][VDJ]|IG[HKL][VDJ]|HB[ABDEGMQZ]\d?$|MALAT1$|ERCC-)"
SEX = ["XIST", "TSIX", "DDX3Y", "UTY", "KDM5D", "EIF1AY", "USP9Y", "ZFY", "RPS4Y1", "NLGN4Y"]
MARKERS = """PTPRC CD3D CD3E CD3G CD4 CD40LG CD8A CD8B CCR7 SELL LEF1 TCF7 IL7R ANXA1 GPR183 CXCR4 GZMK GZMH GZMB GZMA GNLY PRF1 NKG7 CCL5 CCL4
CX3CR1 FGFBP2 KLRG1 ZNF683 ITGAE CXCR6 PDCD1 HAVCR2 LAG3 TIGIT CTLA4 ENTPD1 LAYN TOX CXCL13 BHLHE40 IFNG TNF IL2 CXCR5 BCL6 ICOS MAF
FOXP3 IL2RA TNFRSF9 TNFRSF18 TNFRSF4 IKZF2 RORC IL17A IL23R CCR6 KLRB1 SLC4A10 ZBTB16 TRDC TRGC1 TRGC2 TRDV1 TRDV2 TRGV9
NCAM1 FCGR3A XCL1 XCL2 KLRC1 KLRC2 KLRD1 KLRF1 KIR2DL1 KIR2DL4 KIR3DL1 TYROBP KIT IL1R1 ID2 MKI67 TOP2A ISG15 IFIT1 IFIT3 IFI6 MX1
CD27 CD28 B3GAT1 HLA-DRA CD38 CREM AREG HSPA1A MS4A1 CD79A JCHAIN LYZ CD68 CD14 S100A8 EPCAM KRT18 COL1A1 PECAM1 TPSAB1""".split()

# ---- cells
C = pd.read_csv(a.scope, sep="\t", dtype={"cell_uid": str}, usecols=["cell_uid", "source", "shard", "library_key", "pointer", "row_in_pointer", "patient_key", "timepoint",
                "tissue", "tissue_class", "response", "author_major", "author_fine", "capture_scope", "scope", "n_genes", "total_counts", "pct_mt"], keep_default_na=False, na_values=[""])
C = C[C.scope.ne("excluded")]; C.index = (C.source + "::" + C.shard + "::" + C.cell_uid).to_numpy()
K = pd.read_csv(a.cons, sep="\t", index_col=0, usecols=[0, 3, 5, 9, 10, 13]).rename(columns={"leiden_r2": "broad_cluster"})
K = K[K.final_broad.isin(["T", "NK"])]; C = C.loc[K.index.intersection(C.index)].join(K); assert len(C) == len(K), (len(C), len(K))
if a.max_per_pointer:  # smoke
    C = C.groupby("pointer", group_keys=False).apply(lambda d: d.sample(min(len(d), a.max_per_pointer), random_state=a.seed))
say("T/NK cells", len(C), C.final_broad.value_counts().to_dict())

# ---- counts
P = pd.read_csv(qc / "tables" / "gene_panel_v2.tsv", sep="\t"); sym = P.gene_symbol.astype(str); n_panel = len(P)
def load(ptr):
    d = qc / "counts_panel" / ptr; ip = np.load(d / "indptr.npy")
    return sp.csr_matrix((np.load(d / "data.npy", mmap_mode="r"), np.load(d / "indices.npy", mmap_mode="r").astype(np.int32), ip), shape=(len(ip) - 1, n_panel))
excl = sym.str.match(TECH) | sym.str.match(STRESS) | sym.isin(S_GENES + G2M_GENES + SEX)
Xs, src = [], []
for ptr, d in C.groupby("pointer", sort=False):
    r = d.row_in_pointer.to_numpy(); r = np.sort(r if len(r) <= a.hvg_cells else rng.choice(r, a.hvg_cells, replace=False))
    Xs.append(load(ptr)[r]); src += [d.source.iloc[0]] * len(r)
h = ad.AnnData(sp.vstack(Xs, format="csr").astype(np.float32), obs=pd.DataFrame({"source": pd.Categorical(src)}), var=pd.DataFrame(index=P.stable_gene_id)); del Xs
h = h[:, ~excl.to_numpy()].copy(); sc.pp.filter_genes(h, min_cells=20)
sc.pp.highly_variable_genes(h, n_top_genes=a.hvg, batch_key="source", flavor="seurat_v3")
hv = set(h.var_names[h.var.highly_variable]); nb = h.var.highly_variable_nbatches
say("HVG", len(hv), "sources", h.obs.source.nunique(), "median batches", float(nb[list(hv)].median()), "cells", h.n_obs)
missing = sorted(set(MARKERS) - set(sym)); say("markers missing from panel:", missing)
keepg = P.stable_gene_id.isin(hv) | sym.isin(MARKERS); keepg &= ~(sym.duplicated(keep="first") & sym.isin(MARKERS) & ~P.stable_gene_id.isin(hv)); gpos = np.flatnonzero(keepg.to_numpy())
var = pd.DataFrame({"gene_symbol": sym[keepg].to_numpy(), "hvg": P.stable_gene_id[keepg].isin(hv).to_numpy(), "marker": sym[keepg].isin(MARKERS).to_numpy()}, index=P.stable_gene_id[keepg].to_numpy())
var["hvg_nbatches"] = nb.reindex(var.index).fillna(0).astype(int).to_numpy(); del h
pd.DataFrame({"gene_symbol": var.gene_symbol[var.hvg]}).to_csv(out / "hvg_tnk.tsv", sep="\t")
Xs, ob = [], []
for ptr, d in C.groupby("pointer", sort=False):
    Xs.append(load(ptr)[d.row_in_pointer.to_numpy()][:, gpos].tocsr().astype(np.int32)); ob.append(d); say("read", ptr, len(d))
obs = pd.concat(ob)
for c in obs.columns:
    if obs[c].dtype == object: obs[c] = obs[c].fillna("").astype(str)
A = ad.AnnData(sp.vstack(Xs, format="csr"), obs=obs, var=var)
A.uns["assembly"] = json.dumps(dict(hvg=a.hvg, hvg_cells_per_pointer=a.hvg_cells, seed=a.seed, cells=A.n_obs, hvg_from="T/NK cells, batch=source",
                                    excluded_gene_classes=["technical incl. TCR/BCR V(D)J", "stress_heat_shock", "cell_cycle_Tirosh", "sex_chromosome"], markers_missing=missing))
A.write_h5ad(out / "counts_tnk.h5ad")
json.dump(dict(cells=int(A.n_obs), genes=int(A.n_vars), hvg=int(var.hvg.sum()), markers=int(var.marker.sum()), markers_missing=missing,
               by_broad=obs.final_broad.value_counts().to_dict(), by_scope=obs.scope.value_counts().to_dict(), seconds=int(time.time() - t0)), open(out / "receipt.json", "w"), indent=1)
say("WROTE", A.shape, "nnz", A.X.nnz)
