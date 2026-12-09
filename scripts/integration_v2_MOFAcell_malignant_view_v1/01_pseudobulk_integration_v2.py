"""Pseudobulk integration_v2.zarr per (unit_id, view). Read-only on all inputs.

Views: the five TME compartments exactly as in the tme_v1 pilot (tme_v1 obs: compartment, covarnet_v1_include),
joined to integration_v2 by cell_id, plus `malignant` = malignancy_v1 call "malignant".
Writes groups.tsv, genes.txt, sums_<layer>.npy (float32, groups x genes), pseudobulk_summary.json.

  python 01_pseudobulk_integration_v2.py INT_ZARR TME_ZARR MALDIR OUT NPROC
"""
import sys, os, glob, json, time
import numpy as np, pandas as pd, scipy.sparse as sp, zarr
from anndata.io import read_elem
from multiprocessing import Pool
INT, TME, MALDIR, OUT, NPROC = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5])
TME_VIEWS = ["T_NK", "myeloid", "B_plasma", "stromal", "endothelial"]
BLOCK = 50_000

def s(x):
    return pd.Series(x).astype(str).values if hasattr(x, "categories") else np.asarray(x, dtype=object).astype(str)

g = zarr.open(INT, mode="r"); go = g["obs"]
obs = pd.DataFrame({c: s(read_elem(go[c])) for c in ["cell_id", "unit_id", "source", "patient_id", "analysis_main", "treatment_status", "sampling_site", "capture_scope"]})
for c in ["pct_mt", "decontX_contamination", "total_counts"]:
    obs[c] = np.asarray(read_elem(go[c]), dtype=float)
genes = np.asarray(read_elem(g["var"]["_index"]), dtype=object).astype(str)
n = len(obs); assert obs.cell_id.is_unique

t = zarr.open(TME, mode="r")["obs"]
tme = pd.DataFrame({"cell_id": s(read_elem(t["cell_id"])), "compartment": s(read_elem(t["compartment"])), "inc": np.asarray(read_elem(t["covarnet_v1_include"])).astype(bool)})
tme = tme[tme.inc & tme.compartment.isin(TME_VIEWS)].set_index("cell_id").compartment
mal = pd.concat([pd.read_csv(f, sep="\t", usecols=["cell_id", "malignancy_call"]) for f in sorted(glob.glob(os.path.join(MALDIR, "*.tsv.gz")))]).drop_duplicates("cell_id").set_index("cell_id").malignancy_call
view = tme.reindex(obs.cell_id.values).values.astype(object)
is_mal = (mal.reindex(obs.cell_id.values) == "malignant").values
assert int(tme.index.isin(obs.cell_id.values).sum()) == len(tme), "tme_v1 view cells missing from integration_v2"
both = int((is_mal & pd.notna(view)).sum())
view[is_mal & pd.isna(view)] = "malignant"
use = pd.notna(view)
obs["view"] = view
key = obs.unit_id + "\t" + obs.view.astype(str)
codes = np.full(n, -1, dtype=np.int64); codes[use], uniq = pd.factorize(key[use]); G = len(uniq)
sub = obs.loc[use].assign(_c=codes[use]); first = sub.groupby("_c").first()
groups = pd.DataFrame({
    "unit_id": first.unit_id.values, "view": first["view"].values, "source": first.source.values, "patient_id": first.patient_id.values,
    "n_cells": sub.groupby("_c").size().values, "meta_cancer": first.analysis_main.values, "meta_treatment": first.treatment_status.values,
    "meta_site": first.sampling_site.values, "meta_capture": first.capture_scope.values,
    "tech_pct_mt": sub.groupby("_c").pct_mt.mean().values, "tech_decontx": sub.groupby("_c").decontX_contamination.mean().values,
    "tech_log_counts": np.log1p(sub.total_counts).groupby(sub._c).mean().values})
os.makedirs(OUT, exist_ok=True)
groups.to_csv(os.path.join(OUT, "groups.tsv"), sep="\t", index=False)
open(os.path.join(OUT, "genes.txt"), "w").write("\n".join(genes) + "\n")
print(f"cells {n:,} used {int(use.sum()):,} | by view {pd.Series(view[use]).value_counts().to_dict()} | malignant-and-TME overlap (kept as TME) {both:,} | groups {G:,} genes {len(genes):,}", flush=True)

def work(a):
    layer, lo, hi = a
    L = zarr.open(INT, mode="r")["layers"][layer]
    c = codes[lo:hi]; keep = np.nonzero(c >= 0)[0]
    if len(keep) == 0: return None
    p0, p1 = int(IP[lo]), int(IP[hi])
    M = sp.csr_matrix((L["data"][p0:p1], L["indices"][p0:p1], IP[lo:hi + 1] - p0), shape=(hi - lo, len(genes)))
    present, inv = np.unique(c[keep], return_inverse=True)
    A = sp.csr_matrix((np.ones(len(keep)), (inv, keep)), shape=(len(present), hi - lo))
    return present, (A @ M.astype(np.float64)).tocsr()

if __name__ == "__main__":
    summary = {"cells_total": int(n), "cells_used": int(use.sum()), "groups": int(G), "cells_by_view": pd.Series(view[use]).value_counts().to_dict(), "layers": {}}
    for layer in ["decontx", "counts"]:
        IP = g["layers"][layer]["indptr"][:]
        out = np.zeros((G, len(genes)), dtype=np.float64); t0 = time.time()
        with Pool(NPROC) as p:
            for i, r in enumerate(p.imap_unordered(work, [(layer, lo, min(lo + BLOCK, n)) for lo in range(0, n, BLOCK)])):
                if r is not None: out[r[0]] += r[1].toarray()
                if i % 10 == 0: print(f"{layer} block {i} {time.time()-t0:.0f}s", flush=True)
        np.save(os.path.join(OUT, f"sums_{layer}.npy"), out.astype(np.float32))
        summary["layers"][layer] = {"total": float(out.sum()), "min": float(out.min())}
    json.dump(summary, open(os.path.join(OUT, "pseudobulk_summary.json"), "w"), indent=1)
    print("PSEUDOBULK_DONE", flush=True)
