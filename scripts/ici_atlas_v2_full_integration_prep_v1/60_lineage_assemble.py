"""Config-driven lineage subset assembly for ICI atlas v2 fine annotation
(plan: docs/ICI_ATLAS_V2_FULL_LINEAGE_FINE_ANNOTATION_PLAN_20261216.md).

Selects cells whose v3 consensus final_broad is in spec[lineage]["broad_values"], re-selects HVG on that lineage only
(seurat_v3, batch = source, <= --hvg-cells per pointer) excluding technical (incl. TCR/BCR V(D)J), stress/heat-shock,
Tirosh cell-cycle and sex-chromosome genes, while retaining lineage marker genes outside the HVG model.

usage: 60_lineage_assemble.py --lineage NAME QC_DIR CELL_SCOPE CONSENSUS OUT_DIR
       [--spec lineage_specs.json] [--hvg 0] [--hvg-cells 30000] [--max-per-pointer 0] [--strict-markers]"""
import os, json, argparse, time
from pathlib import Path

p = argparse.ArgumentParser()
p.add_argument("--lineage", required=True)
p.add_argument("qc"); p.add_argument("scope"); p.add_argument("cons"); p.add_argument("out")
p.add_argument("--spec", default=str(Path(__file__).with_name("lineage_specs.json")))
p.add_argument("--hvg", type=int, default=0, help="Override HVG count from spec when > 0")
p.add_argument("--hvg-cells", type=int, default=30000)
p.add_argument("--min-hvg-source-cells", type=int, default=200, help="Exclude tiny sources from seurat_v3 HVG batch estimation (all cells still kept in output)")
p.add_argument("--min-cells-gene", type=int, default=20)
p.add_argument("--max-per-pointer", type=int, default=0)
p.add_argument("--seed", type=int, default=20261216)
p.add_argument("--strict-markers", action="store_true")
a = p.parse_args()

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[v] = "8"
import numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad, scanpy as sc

specs = json.loads(Path(a.spec).read_text())
assert a.lineage in specs, f"Unknown lineage {a.lineage}; choices: {sorted(specs)}"
spec = specs[a.lineage]
n_hvg = a.hvg if a.hvg > 0 else int(spec["hvg"])
qc, out = Path(a.qc), Path(a.out)
out.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(a.seed)
t0 = time.time()
say = lambda *m: print(f"[{a.lineage}]", *m, round(time.time() - t0), "s", flush=True)

S_GENES = "MCM5 PCNA TYMS FEN1 MCM2 MCM4 RRM1 UNG GINS2 MCM6 CDCA7 DTL PRIM1 UHRF1 MLF1IP CENPU HELLS RFC2 RPA2 NASP RAD51AP1 GMNN WDR76 SLBP CCNE2 UBR7 POLD3 MSH2 ATAD2 RAD51 RRM2 CDC45 CDC6 EXO1 TIPIN DSCC1 BLM CASP8AP2 USP1 CLSPN POLA1 CHAF1B BRIP1 E2F8".split()
G2M_GENES = "HMGB2 CDK1 NUSAP1 UBE2C BIRC5 TPX2 TOP2A NDC80 CKS2 NUF2 CKS1B MKI67 TMPO CENPF TACC3 FAM64A PIMREG SMC4 CCNB2 CKAP2L CKAP2 AURKB BUB1 KIF11 ANP32E TUBB4B GTSE1 KIF20B HJURP CDCA3 HN1 JPT1 CDC20 TTK CDC25C KIF2C RANGAP1 NCAPD2 DLGAP5 CDCA2 CDCA8 ECT2 KIF23 HMMR AURKA PSRC1 ANLN LBR CKAP5 CENPE CTCF NEK2 G2E3 GAS2L3 CBX5 CENPA".split()
STRESS = r"^(HSP[ABDEH]\d|HSP90|DNAJ[ABC]\d|FOS$|FOSB$|FOSL[12]$|JUN$|JUNB$|JUND$|IER[235]$|EGR[123]$|ATF3$|DUSP1$|NR4A[123]$|KLF[246]$|ZFP36|BAG3$|UBC$|SOCS3$|BTG[12]$|CHORDC1$|CACYBP$)"
TECH = r"^(MT-|RP[SL]\d|TR[ABDG][VDJ]|IG[HKL][VDJ]|HB[ABDEGMQZ]\d?$|MALAT1$|ERCC-)"
SEX = ["XIST", "TSIX", "DDX3Y", "UTY", "KDM5D", "EIF1AY", "USP9Y", "ZFY", "RPS4Y1", "NLGN4Y"]
MARKERS = list(dict.fromkeys(spec["markers"]))
PROG_GENES = sorted({g for gs in spec.get("continuous_programs", {}).values() for g in gs})

# ---- cells (supports both v2 pct_mt and remediated v3 pct_mt_13 / decontx / reconciliation columns)
scope_cols = set(pd.read_csv(a.scope, sep="\t", nrows=0).columns)
want_cols = [
    "cell_uid", "source", "shard", "library_key", "pointer", "row_in_pointer", "patient_key", "patient_verified",
    "timepoint", "timepoint_verified", "tissue", "tissue_class", "anatomical_site_verified",
    "response", "response_verified", "author_major", "author_fine", "capture_scope", "capture_verified",
    "composition_fraction_caveat", "scope", "n_genes", "total_counts", "pct_mt", "pct_mt_13",
    "decontx_contam", "doublet_score",
]
use_cols = [c for c in want_cols if c in scope_cols]
C = pd.read_csv(
    a.scope, sep="\t", dtype={"cell_uid": str},
    usecols=use_cols,
    keep_default_na=False, na_values=[""]
)
if "pct_mt" not in C.columns and "pct_mt_13" in C.columns:
    C["pct_mt"] = C["pct_mt_13"]
C = C[C.scope.ne("excluded")].copy()
C.index = (C.source + "::" + C.shard + "::" + C.cell_uid).to_numpy()
idx0 = pd.read_csv(a.cons, sep="\t", nrows=0).columns[0]
K = pd.read_csv(a.cons, sep="\t", index_col=0,
                usecols=lambda c: c in (idx0, "leiden_r2", "final_broad", "Immune_All_Low", "Immune_All_Low_prob", "author_broad"))
K = K.rename(columns={"leiden_r2": "broad_cluster"})
K = K[K.final_broad.isin(spec["broad_values"])]
C = C.loc[K.index.intersection(C.index)].join(K)
assert len(C) == len(K), (len(C), len(K))
if a.max_per_pointer:
    parts = [d.sample(min(len(d), a.max_per_pointer), random_state=a.seed) for _, d in C.groupby("pointer", sort=False)]
    C = pd.concat(parts)
say("selected cells", len(C), C.final_broad.value_counts().to_dict())

# ---- panel + HVG
P = pd.read_csv(qc / "tables" / "gene_panel_v2.tsv", sep="\t")
sym = P.gene_symbol.astype(str)
n_panel = len(P)
missing_markers = sorted(set(MARKERS) - set(sym))
missing_progs = sorted(set(PROG_GENES) - set(sym))
say("markers missing:", missing_markers, "program genes missing:", missing_progs)
if a.strict_markers:
    assert not missing_markers and not missing_progs, (missing_markers, missing_progs)

def load_rows(ptr, rows):
    """Zero-copy mmap row slicer so assembly RSS stays tiny even on 1M-cell pointers."""
    d = qc / "counts_panel" / ptr
    data_mm = np.load(d / "data.npy", mmap_mode="r")
    idx_mm = np.load(d / "indices.npy", mmap_mode="r")
    ip = np.load(d / "indptr.npy")
    starts = ip[rows]
    ends = ip[rows + 1]
    lengths = ends - starts
    total_nnz = int(lengths.sum())
    out_ip = np.empty(len(rows) + 1, dtype=np.int64)
    out_ip[0] = 0
    np.cumsum(lengths, out=out_ip[1:])
    out_data = np.empty(total_nnz, dtype=np.int32)
    out_idx = np.empty(total_nnz, dtype=np.int32)
    pos = 0
    for s, e, ln in zip(starts, ends, lengths):
        if ln:
            out_data[pos : pos + ln] = data_mm[s:e]
            out_idx[pos : pos + ln] = idx_mm[s:e]
            pos += ln
    return sp.csr_matrix((out_data, out_idx, out_ip), shape=(len(rows), n_panel))

# Codex P0-1 fix: strictly exclude lineage MARKERS and PROG_GENES (plus expanded SEX set) from HVG training
SEX_FULL = list(dict.fromkeys(SEX + ["KDM6A", "RPS4X", "EIF1AX"]))
excl = (
    sym.str.match(TECH)
    | sym.str.match(STRESS)
    | sym.isin(S_GENES + G2M_GENES + SEX_FULL)
    | sym.isin(MARKERS)
    | sym.isin(PROG_GENES)
)
src_counts = C.source.value_counts()
hvg_sources = set(src_counts[src_counts >= a.min_hvg_source_cells].index)
if not hvg_sources:
    hvg_sources = set(src_counts.index)
skipped_hvg_sources = sorted(set(src_counts.index) - hvg_sources)
say("HVG sources kept:", len(hvg_sources), "skipped (<min_hvg_source_cells):", {s: int(src_counts[s]) for s in skipped_hvg_sources})
Xs, src = [], []
for ptr, d in C[C.source.isin(hvg_sources)].groupby("pointer", sort=False):
    r = d.row_in_pointer.to_numpy()
    r = np.sort(r if len(r) <= a.hvg_cells else rng.choice(r, a.hvg_cells, replace=False))
    Xs.append(load_rows(ptr, r))
    src += [d.source.iloc[0]] * len(r)
h = ad.AnnData(sp.vstack(Xs, format="csr").astype(np.float32),
               obs=pd.DataFrame({"source": pd.Categorical(src)}),
               var=pd.DataFrame(index=P.stable_gene_id.astype(str)))
del Xs
h = h[:, ~excl.to_numpy()].copy()
sc.pp.filter_genes(h, min_cells=min(a.min_cells_gene, max(1, h.n_obs // 20)))
n_hvg_eff = min(n_hvg, h.n_vars)
batch_key = "source" if h.obs.source.nunique() > 1 else None
sc.pp.highly_variable_genes(h, n_top_genes=n_hvg_eff, batch_key=batch_key, flavor="seurat_v3")
hv = set(h.var_names[h.var.highly_variable])
nb = h.var["highly_variable_nbatches"] if "highly_variable_nbatches" in h.var else pd.Series(1, index=h.var_names)
say("HVG", len(hv), "sources", h.obs.source.nunique(), "median batches", float(nb.loc[list(hv)].median()), "cells", h.n_obs)

keepg = P.stable_gene_id.astype(str).isin(hv) | sym.isin(MARKERS) | sym.isin(PROG_GENES)
keepg &= ~(sym.duplicated(keep="first") & (sym.isin(MARKERS) | sym.isin(PROG_GENES)) & ~P.stable_gene_id.astype(str).isin(hv))
gpos = np.flatnonzero(keepg.to_numpy())
var = pd.DataFrame({
    "gene_symbol": sym[keepg].to_numpy(),
    "hvg": P.stable_gene_id.astype(str)[keepg].isin(hv).to_numpy(),
    "marker": sym[keepg].isin(MARKERS).to_numpy(),
    "program_gene": sym[keepg].isin(PROG_GENES).to_numpy(),
}, index=P.stable_gene_id.astype(str)[keepg].to_numpy())
var["hvg_nbatches"] = nb.reindex(var.index).fillna(0).astype(int).to_numpy()
assert not (var.hvg & var.marker).any(), f"HVG-marker leakage detected: {var.loc[var.hvg & var.marker, 'gene_symbol'].tolist()}"
assert not (var.hvg & var.program_gene).any(), "HVG-program gene leakage detected"
assert not (var.hvg & var.gene_symbol.isin(SEX_FULL)).any(), "HVG-SEX gene leakage detected"
del h
pd.DataFrame({"gene_symbol": var.gene_symbol[var.hvg]}).to_csv(out / f"hvg_{a.lineage}.tsv", sep="\t")

Xs, ob = [], []
for ptr, d in C.groupby("pointer", sort=False):
    Xs.append(load_rows(ptr, d.row_in_pointer.to_numpy())[:, gpos].tocsr().astype(np.int32))
    ob.append(d)
    say("read", ptr, len(d))
obs = pd.concat(ob)
for c in obs.columns:
    if obs[c].dtype == object:
        obs[c] = obs[c].fillna("").astype(str)

A = ad.AnnData(sp.vstack(Xs, format="csr"), obs=obs, var=var)
A.uns["assembly"] = json.dumps(dict(
    lineage=a.lineage, broad_values=spec["broad_values"], hvg=int(var.hvg.sum()),
    hvg_cells_per_pointer=a.hvg_cells, seed=a.seed, cells=int(A.n_obs),
    hvg_from=f"{a.lineage} cells, batch=source",
    excluded_gene_classes=["technical incl. TCR/BCR V(D)J", "stress_heat_shock", "cell_cycle_Tirosh", "sex_chromosome", "lineage_markers", "program_genes"],
    markers_missing=missing_markers, program_genes_missing=missing_progs
))
A.write_h5ad(out / f"counts_{a.lineage}.h5ad")
pd.Series(A.obs_names).to_csv(out / "cell_ids_private.txt.gz", index=False, header=False)
json.dump(dict(
    lineage=a.lineage, cells=int(A.n_obs), genes=int(A.n_vars),
    hvg=int(var.hvg.sum()), markers=int(var.marker.sum()),
    markers_missing=missing_markers, program_genes_missing=missing_progs,
    by_broad=obs.final_broad.value_counts().to_dict(),
    by_scope=obs.scope.value_counts().to_dict(),
    seconds=int(time.time() - t0)
), open(out / "receipt.json", "w"), indent=1)
say("WROTE", A.shape, "nnz", A.X.nnz)
