"""Unit-level non-overlapping continuous gene program expression for a lineage
(plan: docs/ICI_ATLAS_V2_FULL_LINEAGE_FINE_ANNOTATION_PLAN_20261216.md; mirrors 53_tex_unit_expression.py).

For every qualifying unit (default: tissue_class == tumour, lineage cells >= min_unit_cells):
  1. Per cell: shared 16,788-gene panel counts normalized to CP10K, then log1p.
  2. Per unit: arithmetic mean of log expression AND detection rate across the unit's cells of this lineage
     (excluding Contam_* cells when --fine-labels is supplied).
  3. Per gene: standardize (mean 0, sd 1) across qualifying units.
  4. Per program: arithmetic mean of standardized genes in spec[lineage]["continuous_programs"].

Outputs unit x gene mean/detection NPZ (for matched-gene null distributions in downstream pre-registered tests),
standardized unit x program score table (private), and panel/null-pool audit table. No significance test is run here.

usage: 66_lineage_unit_programs.py --lineage NAME QC_DIR CELL_SCOPE CONSENSUS OUT_DIR
       [--spec lineage_specs.json] [--fine-labels CELL_FINE_TSV] [--tissue-class tumour] [--min-cells 0]"""
import os, json, argparse, time
from pathlib import Path

p = argparse.ArgumentParser()
p.add_argument("--lineage", required=True)
p.add_argument("qc"); p.add_argument("scope"); p.add_argument("cons"); p.add_argument("out")
p.add_argument("--spec", default=str(Path(__file__).with_name("lineage_specs.json")))
p.add_argument("--fine-labels", default="", help="Optional cell_<lineage>_fine_private.tsv.gz; excludes Contam_* cells when given")
p.add_argument("--tissue-class", default="tumour")
p.add_argument("--min-cells", type=int, default=0, help="Override min_unit_cells from spec when > 0")
p.add_argument("--min-program-genes", type=int, default=2)
p.add_argument("--threads", type=int, default=8)
a = p.parse_args()

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[v] = str(a.threads)
import numpy as np, pandas as pd, scipy.sparse as sp

specs = json.loads(Path(a.spec).read_text())
assert a.lineage in specs, f"Unknown lineage {a.lineage}"
spec = specs[a.lineage]
min_cells = a.min_cells if a.min_cells > 0 else int(spec.get("min_unit_cells", 50))
progs = spec["continuous_programs"]
# Hard constraint: programs within a lineage must be strictly mutually non-overlapping
seen = {}
for pname, gs in progs.items():
    for g in gs:
        assert g not in seen, f"Program gene overlap: {g} in {seen[g]} and {pname}"
        seen[g] = pname

qc, out = Path(a.qc), Path(a.out)
out.mkdir(parents=True, exist_ok=True)
t0 = time.time()
say = lambda *m: print(f"[{a.lineage}]", *m, round(time.time() - t0), "s", flush=True)

scope_hdr = set(pd.read_csv(a.scope, sep="\t", nrows=0).columns)
ucols = [c for c in ["cell_uid", "source", "shard", "pointer", "row_in_pointer", "patient_key", "patient_verified", "timepoint", "timepoint_verified", "tissue_class", "scope"] if c in scope_hdr]
C = pd.read_csv(
    a.scope, sep="\t", dtype={"cell_uid": str}, keep_default_na=False, na_values=[""],
    usecols=ucols
)
C = C[C.scope.ne("excluded")].copy()
if "patient_verified" in C.columns:
    C = C[C.patient_verified.astype(str).str.lower().isin({"true", "1", "1.0"})].copy()
if "timepoint_verified" in C.columns:
    tv = C.timepoint_verified.fillna("").astype(str)
    C["timepoint"] = np.where(tv.ne(""), tv, C.timepoint.fillna("NA").astype(str))
C.index = (C.source + "::" + C.shard + "::" + C.cell_uid).to_numpy()
k_idx0 = pd.read_csv(a.cons, sep="\t", nrows=0).columns[0]
K = pd.read_csv(a.cons, sep="\t", index_col=0, usecols=lambda c: c in (k_idx0, "final_broad"))
K = K[K.final_broad.isin(spec["broad_values"])]
C = C.loc[K.index.intersection(C.index)].copy()

excluded_contam = 0
if a.fine_labels:
    f_idx0 = pd.read_csv(a.fine_labels, sep="\t", nrows=0).columns[0]
    F = pd.read_csv(a.fine_labels, sep="\t", index_col=0, usecols=lambda c: c in (f_idx0, "fine_label", "compartment"))
    F = F.reindex(C.index)
    keep = ~F.fine_label.fillna("").astype(str).str.startswith("Contam")
    excluded_contam = int((~keep).sum())
    C = C[keep.to_numpy()].copy()

if a.tissue_class and a.tissue_class != "all":
    tc_allow = set(a.tissue_class.split(","))
    C = C[C.tissue_class.fillna("").isin(tc_allow)].copy()

C["patient_key"] = C.patient_key.fillna(C.source + "::unknown_patient")
C["unit"] = C.source + "|" + C.patient_key + "|" + C.timepoint.fillna("NA") + "|" + C.tissue_class.fillna("unverified")
ucounts = C.unit.value_counts()
elig_units = sorted(ucounts[ucounts >= min_cells].index.tolist())
assert len(elig_units) >= 2, f"Need >=2 qualifying units with >= {min_cells} cells, got {len(elig_units)}"
code = {u: i for i, u in enumerate(elig_units)}
nU = len(elig_units)
C = C[C.unit.isin(code)].copy()
C["ucode"] = C.unit.map(code).astype(int)
unit_source = C.groupby("unit").source.first().reindex(elig_units).to_numpy()
say("qualifying units", nU, "cells", len(C), "excluded_contam", excluded_contam)

P = pd.read_csv(qc / "tables" / "gene_panel_v2.tsv", sep="\t")
genes = P.gene_symbol.astype(str).to_numpy()
nG = len(P)
SUM = np.zeros((nU, nG), dtype=np.float64)
DET = np.zeros((nU, nG), dtype=np.float64)
NC = np.zeros(nU, dtype=np.int64)

def load(ptr):
    d = qc / "counts_panel" / ptr
    ip = np.load(d / "indptr.npy")
    return sp.csr_matrix(
        (np.load(d / "data.npy", mmap_mode="r"), np.load(d / "indices.npy", mmap_mode="r").astype(np.int32), ip),
        shape=(len(ip) - 1, nG)
    )

for k, (ptr, d) in enumerate(C.groupby("pointer", sort=False), 1):
    M = load(ptr)[d.row_in_pointer.to_numpy()]
    tot = np.asarray(M.sum(1)).ravel()
    X = sp.diags(np.where(tot > 0, 1e4 / np.maximum(tot, 1), 0.0)) @ M
    X = X.tocsr(); X.data = np.log1p(X.data)
    uc = d.ucode.to_numpy()
    I = sp.csr_matrix((np.ones(len(uc)), (uc, np.arange(len(uc)))), shape=(nU, len(uc)))
    SUM += (I @ X).toarray()
    B = X.copy(); B.data = np.ones_like(B.data)
    DET += (I @ B).toarray()
    NC += np.bincount(uc, minlength=nU)
    say("pointer", k, ptr, "cells", len(d))

MEAN = (SUM / np.maximum(NC, 1)[:, None]).astype(np.float32)
DET_RATE = (DET / np.maximum(NC, 1)[:, None]).astype(np.float32)
np.savez_compressed(
    out / f"unit_{a.lineage}_expression_private.npz",
    units=np.array(elig_units), sources=unit_source, genes=genes,
    mean=MEAN, det=DET_RATE, ncells=NC
)

# Standardize per gene across qualifying units, then average genes per program
gene_to_idx = {}
for idx, g in enumerate(genes):
    if g not in gene_to_idx:
        gene_to_idx[g] = idx
mean_det_all = DET_RATE.mean(0)
all_prog_idx = {gene_to_idx[g] for g in seen if g in gene_to_idx}

scores = pd.DataFrame({"source": unit_source, "n_cells": NC}, index=pd.Index(elig_units, name="unit"))
audit_rows = []
for pname, gs in progs.items():
    present = [g for g in gs if g in gene_to_idx]
    missing = [g for g in gs if g not in gene_to_idx]
    pidx = [gene_to_idx[g] for g in present]
    if len(pidx) >= a.min_program_genes:
        subM = MEAN[:, pidx].astype(np.float64)
        mu = subM.mean(0)
        sd = subM.std(0, ddof=0)
        valid = sd > 0
        if valid.any():
            Z = (subM[:, valid] - mu[valid]) / sd[valid]
            scores[pname] = Z.mean(1).round(5)
        else:
            scores[pname] = np.nan
    else:
        scores[pname] = np.nan
    med_det = float(np.median(mean_det_all[pidx])) if pidx else np.nan
    if not np.isnan(med_det):
        lo, hi = med_det * 0.7, med_det * 1.3
        pool = [i for i in range(nG) if i not in all_prog_idx and lo <= mean_det_all[i] <= hi]
        pool_n = len(pool)
    else:
        pool_n = 0
    audit_rows.append(dict(
        program=pname, n_defined=len(gs), n_present=len(present),
        missing=",".join(missing), median_gene_det=round(med_det, 4) if not np.isnan(med_det) else np.nan,
        matched_null_pool_30pct=pool_n, computable=bool(len(pidx) >= a.min_program_genes)
    ))

scores.to_csv(out / f"unit_{a.lineage}_program_scores_private.tsv.gz", sep="\t")
pd.DataFrame({"source": unit_source, "n_cells": NC}).to_csv(out / f"unit_{a.lineage}_cells_summary.tsv", sep="\t", index=False)
audit_df = pd.DataFrame(audit_rows)
audit_df.to_csv(out / "program_panel_audit.tsv", sep="\t", index=False)
print(audit_df.to_string(index=False), flush=True)

json.dump(dict(
    lineage=a.lineage, tissue_class=a.tissue_class, min_cells=min_cells,
    qualifying_units=int(nU), sources=int(pd.Series(unit_source).nunique()),
    cells_used=int(len(C)), excluded_contam_cells=excluded_contam,
    programs=progs, seconds=int(time.time() - t0)
), open(out / "receipt.json", "w"), indent=1)
say("DONE")
