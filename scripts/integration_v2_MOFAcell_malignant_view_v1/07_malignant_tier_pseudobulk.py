"""Pseudobulk malignant cells of integration_v2 by CNV-confidence tier (decontX layer). Read-only on inputs.
Tiers among malignancy_v1 'malignant' cells:
  hc     = cell-level cnv_cell_positive true AND scATOMIC_tumour == 'tumour'
  strict = hc AND cnv_score >= median cnv_score of hc cells in the same source
  lc     = malignant but not hc
Writes OUT/tiers/{groups.tsv,sums_decontx.npy} (rows = unit x tier; strict rows are a subset of hc cells),
and OUT/pb_strict/{groups.tsv,genes.txt,sums_decontx.npy} = main pseudobulk with the malignant rows replaced by strict rows.
  python 07_malignant_tier_pseudobulk.py INT_ZARR MALDIR MAIN_PB OUT NPROC"""
import sys, os, glob, json, time
import numpy as np, pandas as pd, scipy.sparse as sp, zarr
from anndata.io import read_elem
from multiprocessing import Pool
INT, MALDIR, PB, OUT, NPROC = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5])
BLOCK = 50_000
def s(x): return pd.Series(x).astype(str).values if hasattr(x, "categories") else np.asarray(x, dtype=object).astype(str)
g = zarr.open(INT, mode="r"); go = g["obs"]
obs = pd.DataFrame({c: s(read_elem(go[c])) for c in ["cell_id", "unit_id", "source", "patient_id", "analysis_main", "treatment_status", "sampling_site", "capture_scope"]})
for c in ["pct_mt", "decontX_contamination", "total_counts"]: obs[c] = np.asarray(read_elem(go[c]), dtype=float)
genes = np.asarray(read_elem(g["var"]["_index"]), dtype=object).astype(str); n = len(obs)
cols = ["cell_id", "malignancy_call", "cnv_cell_positive", "scATOMIC_tumour", "cnv_score"]
mal = pd.concat([pd.read_csv(f, sep="\t", usecols=lambda c: c in cols, dtype=str) for f in sorted(glob.glob(os.path.join(MALDIR, "*.tsv.gz")))]).drop_duplicates("cell_id")
mal = mal[mal.malignancy_call == "malignant"].set_index("cell_id")
mal["hc"] = mal.cnv_cell_positive.isin(["True", "1.0", "1", "true"]) & (mal.scATOMIC_tumour == "tumour")
mal["cnv_score"] = pd.to_numeric(mal.cnv_score, errors="coerce")
m = obs.set_index("cell_id").reindex(mal.index); mal["source"] = m.source.values
assert mal.source.notna().all(), "malignant cells missing from integration_v2"
med = mal[mal.hc].groupby("source").cnv_score.median()
mal["strict"] = mal.hc & (mal.cnv_score >= mal.source.map(med))
print("malignant", len(mal), "hc", int(mal.hc.sum()), "strict", int(mal.strict.sum()), "lc", int((~mal.hc).sum()), flush=True)
cid = obs.cell_id.values
tiers = {"hc": mal.index[mal.hc], "strict": mal.index[mal.strict], "lc": mal.index[~mal.hc]}
# a cell can be in hc and strict: build two code arrays (primary: hc/lc ; secondary: strict)
prim = np.full(n, None, dtype=object); sec = np.full(n, None, dtype=object)
pos = pd.Series(np.arange(n), index=cid)
prim[pos[tiers["hc"]].values] = "hc"; prim[pos[tiers["lc"]].values] = "lc"; sec[pos[tiers["strict"]].values] = "strict"
rows = []
for arr in (prim, sec):
    u = pd.notna(arr); rows.append(pd.DataFrame({"i": np.nonzero(u)[0], "tier": arr[u]}))
cells = pd.concat(rows, ignore_index=True)
cells = cells.join(obs, on="i")
key = cells.unit_id + "\t" + cells.tier
cells["_c"], uniq = pd.factorize(key); G = len(uniq)
first = cells.groupby("_c").first()
groups = pd.DataFrame({"unit_id": first.unit_id.values, "view": "malignant", "tier": first.tier.values, "source": first.source.values,
    "patient_id": first.patient_id.values, "n_cells": cells.groupby("_c").size().values, "meta_cancer": first.analysis_main.values,
    "meta_treatment": first.treatment_status.values, "meta_site": first.sampling_site.values, "meta_capture": first.capture_scope.values,
    "tech_pct_mt": cells.groupby("_c").pct_mt.mean().values, "tech_decontx": cells.groupby("_c").decontX_contamination.mean().values,
    "tech_log_counts": np.log1p(cells.total_counts).groupby(cells._c).mean().values})
# per-cell list of (cell index -> group code), cells may have 2 codes
ci = cells.i.values; cc = cells._c.values
IP = g["layers"]["decontx"]["indptr"][:]
def work(a):
    lo, hi = a
    sel = (ci >= lo) & (ci < hi)
    if not sel.any(): return None
    L = zarr.open(INT, mode="r")["layers"]["decontx"]
    p0, p1 = int(IP[lo]), int(IP[hi])
    M = sp.csr_matrix((L["data"][p0:p1], L["indices"][p0:p1], IP[lo:hi + 1] - p0), shape=(hi - lo, len(genes)))
    r, c = cc[sel], ci[sel] - lo
    present, inv = np.unique(r, return_inverse=True)
    A = sp.csr_matrix((np.ones(len(c)), (inv, c)), shape=(len(present), hi - lo))
    return present, (A @ M.astype(np.float64)).toarray()
if __name__ == "__main__":
    out = np.zeros((G, len(genes))); t0 = time.time()
    with Pool(NPROC) as p:
        for i, res in enumerate(p.imap_unordered(work, [(lo, min(lo + BLOCK, n)) for lo in range(0, n, BLOCK)])):
            if res is not None: out[res[0]] += res[1]
            if i % 20 == 0: print(f"block {i} {time.time()-t0:.0f}s", flush=True)
    T = os.path.join(OUT, "tiers"); os.makedirs(T, exist_ok=True)
    groups.to_csv(os.path.join(T, "groups.tsv"), sep="\t", index=False); np.save(os.path.join(T, "sums_decontx.npy"), out.astype(np.float32))
    # consistency: hc + lc == main malignant rows
    G0 = pd.read_csv(os.path.join(PB, "groups.tsv"), sep="\t", dtype={"unit_id": str, "patient_id": str})
    S0 = np.load(os.path.join(PB, "sums_decontx.npy"), mmap_mode="r")
    mrow = G0.index[G0.view == "malignant"]
    chk = pd.DataFrame(out, index=groups.unit_id + "|" + groups.tier)
    diffs = []
    for k in mrow[:200]:
        u = G0.unit_id[k]; tot = sum(chk.loc[f"{u}|{t}"].values for t in ("hc", "lc") if f"{u}|{t}" in chk.index)
        diffs.append(np.abs(tot - S0[k]).max())
    print("max abs diff hc+lc vs main malignant (200 units):", float(np.max(diffs)), flush=True)
    # pb_strict
    P = os.path.join(OUT, "pb_strict"); os.makedirs(P, exist_ok=True)
    keep = np.nonzero((G0.view != "malignant").values)[0]; st = np.nonzero((groups.tier == "strict").values)[0]
    G1 = pd.concat([G0.iloc[keep], groups.iloc[st].drop(columns="tier")], ignore_index=True)
    S1 = np.vstack([np.asarray(S0[keep]), out[st].astype(np.float32)])
    G1.to_csv(os.path.join(P, "groups.tsv"), sep="\t", index=False); np.save(os.path.join(P, "sums_decontx.npy"), S1)
    os.symlink(os.path.join(PB, "genes.txt"), os.path.join(P, "genes.txt"))
    json.dump({"malignant": int(len(mal)), "hc": int(mal.hc.sum()), "strict": int(mal.strict.sum()), "lc": int((~mal.hc).sum()),
               "groups_by_tier": groups.tier.value_counts().to_dict(), "pb_strict_groups": int(len(G1))},
              open(os.path.join(T, "summary.json"), "w"), indent=1)
    print("TIERS_DONE", flush=True)
