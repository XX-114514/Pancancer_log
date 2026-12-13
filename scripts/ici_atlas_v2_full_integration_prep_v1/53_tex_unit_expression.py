"""Per-unit, per-compartment mean log expression over the shared panel, for the continuous exhaustion scores.

Spec: docs/ICI_ATLAS_V2_TEX_CONTINUOUS_SPEC_20261213.md, section 2 steps 1-2.
For every eligible unit of the Tex analysis (393, unchanged) and every compartment in {CD4, CD8}:
  per cell  -> counts over the 16,788-gene panel normalised to CP10K, then log1p
  per unit  -> the arithmetic mean of that value over the unit's cells of this compartment
Also the detection rate (fraction of the unit's cells of this compartment with a non-zero count), used later to
match the random gene sets of the null. No score, no program and no test is computed here.
usage: 53_tex_unit_expression.py QC_DIR CELL_SCOPE FINE_LABELS UNIT_DIR OUT_DIR"""
import os, json, argparse, time
from pathlib import Path
p = argparse.ArgumentParser()
for k in ("qc", "scope", "fine", "units", "out"): p.add_argument(k)
p.add_argument("--threads", type=int, default=8)
a = p.parse_args()
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = str(a.threads)
import numpy as np, pandas as pd, scipy.sparse as sp
qc, out = Path(a.qc), Path(a.out); out.mkdir(parents=True, exist_ok=True); t0 = time.time()
say = lambda *m: print(*m, round(time.time() - t0), "s", flush=True)
COMPS = ("CD4", "CD8")

truthy = lambda s: s.map({True: True, False: False, "True": True, "False": False, 1: True, 0: False}).fillna(False).astype(bool)
U = pd.read_csv(Path(a.units) / "tex_units_private.tsv.gz", sep="\t", index_col=0, low_memory=False)
U = U[truthy(U.eligible_primary)]
unit_order = U.index.to_numpy(); code = {u: i for i, u in enumerate(unit_order)}; nU = len(unit_order)
say("eligible units", nU)

C = pd.read_csv(a.scope, sep="\t", dtype={"cell_uid": str}, keep_default_na=False, na_values=[""],
                usecols=["cell_uid", "source", "shard", "pointer", "row_in_pointer", "patient_key", "timepoint", "tissue_class", "scope"])
C = C[C.scope.ne("excluded")].copy(); C.index = (C.source + "::" + C.shard + "::" + C.cell_uid).to_numpy()
C["patient_key"] = C.patient_key.fillna(C.source + "::unknown_patient")
C["unit"] = C.source + "|" + C.patient_key + "|" + C.timepoint.fillna("NA") + "|" + C.tissue_class.fillna("unverified")
C = C[C.unit.isin(code)]
F = pd.read_csv(a.fine, sep="\t", index_col=0, usecols=lambda c: c in ("", "Unnamed: 0", "compartment"))
C["compartment"] = F.compartment.reindex(C.index).to_numpy()
C = C[C.compartment.isin(COMPS)]
C["ucode"] = C.unit.map(code).astype(int)
say("cells in eligible units, CD4+CD8", len(C), dict(C.compartment.value_counts()))

P = pd.read_csv(qc / "tables" / "gene_panel_v2.tsv", sep="\t"); nG = len(P)
SUM = {c: np.zeros((nU, nG)) for c in COMPS}; DET = {c: np.zeros((nU, nG)) for c in COMPS}
NC = {c: np.zeros(nU, dtype=np.int64) for c in COMPS}

def load(ptr):
    d = qc / "counts_panel" / ptr; ip = np.load(d / "indptr.npy")
    return sp.csr_matrix((np.load(d / "data.npy", mmap_mode="r"), np.load(d / "indices.npy", mmap_mode="r").astype(np.int32), ip),
                         shape=(len(ip) - 1, nG))

for k, (ptr, d) in enumerate(C.groupby("pointer", sort=False), 1):
    M = load(ptr)[d.row_in_pointer.to_numpy()]
    tot = np.asarray(M.sum(1)).ravel()
    X = sp.diags(np.where(tot > 0, 1e4 / np.maximum(tot, 1), 0.0)) @ M
    X = X.tocsr(); X.data = np.log1p(X.data)
    comp = d.compartment.to_numpy(); uc = d.ucode.to_numpy()
    for c in COMPS:
        m = np.flatnonzero(comp == c)
        if not len(m): continue
        I = sp.csr_matrix((np.ones(len(m)), (uc[m], np.arange(len(m)))), shape=(nU, len(m)))
        Xi = X[m]
        SUM[c] += (I @ Xi).toarray()
        B = Xi.copy(); B.data = np.ones_like(B.data)
        DET[c] += (I @ B).toarray()
        NC[c] += np.bincount(uc[m], minlength=nU)
    say("pointer", k, ptr, "cells", len(d))

Z = {}
for c in COMPS:
    n = np.maximum(NC[c], 1)[:, None]
    Z["mean_" + c] = (SUM[c] / n).astype(np.float32)
    Z["det_" + c] = (DET[c] / n).astype(np.float32)
    Z["ncells_" + c] = NC[c]
np.savez_compressed(out / "unit_compartment_expression_private.npz", units=unit_order, genes=P.gene_symbol.astype(str).to_numpy(), **Z)
pd.DataFrame({"unit": unit_order, "source": U.source.to_numpy(), "n_cells_CD4": NC["CD4"], "n_cells_CD8": NC["CD8"]}
             ).to_csv(out / "unit_compartment_cells.tsv", sep="\t", index=False)
json.dump(dict(units=int(nU), genes=int(nG), compartments=list(COMPS), pointers=int(C.pointer.nunique()),
               cells_used=int(len(C)), cells_by_compartment={k: int(v) for k, v in C.compartment.value_counts().items()},
               normalisation="panel CP10K then log1p, per cell; unit value is the arithmetic mean over the unit's cells of that compartment",
               seconds=int(time.time() - t0)), open(out / "receipt.json", "w"), indent=1)
say("DONE")
