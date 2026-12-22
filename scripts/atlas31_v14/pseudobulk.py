"""P1: ten-view HGNC pseudobulk on v1.4 admitted cells; adapted from atlas31_v13/hgnc.py.
Run from the v3.1 root. usage: pseudobulk.py ROOT OUT"""
import gzip
import json
import multiprocessing as mp
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.io import mmwrite

R, base = [Path(p).resolve() for p in sys.argv[1:]]
out = base/"mofa_input"
sys.path[:0] = [str(R/"atlas31_l3_identity_v12"), str(base/"code")]
import base3 as b
import mofa_input as old

genes = np.load(R/"atlas31_l3_identity_v12/gene_space.npy", allow_pickle=True)
assert len(genes) == len(set(genes)) == 16048
offset = np.load(b.O/"offset.npy")
umi = pd.read_pickle(b.O/"meta.pkl").umi.values
m = pd.read_pickle(base/"master_v14_private.pkl")
m = m.loc[m.admit, ["row", "group", "unit"]].astype({"group": str, "unit": str})
assert len(m) == 2152883
m["col"] = m.group + "@@" + m.unit
cd = m.groupby("col").agg(cell_type=("group", "first"), donor_id=("unit", "first"), cell_counts=("row", "size"))
cd = cd[cd.cell_counts >= 20].sort_values(["cell_type", "donor_id"]).reset_index()
assert cd.cell_type.value_counts().min() >= 40
u = pd.read_csv(base/"units_private.tsv", sep="\t", index_col=0, dtype=str)
cd = cd.join(u[["source", "patient", "oncotree", "site", "treatment"]], on="donor_id")
cd["n_views"] = cd.groupby("donor_id").cell_type.transform("nunique")
codes = np.full(len(umi), -1, dtype=int)
codes[m.row] = pd.Index(cd.col).get_indexer(m.col)
np.testing.assert_array_equal(np.bincount(codes[codes >= 0], minlength=len(cd)), cd.cell_counts)
del m


def aggregate(i):
    lo, hi = offset[i:i+2]
    ids = codes[lo:hi]
    rows = np.flatnonzero(ids >= 0)
    if not len(rows):
        return
    symbols = b.symbols(i)
    keep = pd.read_table(b.path(i)/"qc.tsv.gz", usecols=["base"]).base.astype(str).eq("True")
    with gzip.open(Path(b.a.corrected_rds[i]).parent/"csr.bin.gz") as stream:
        raw = np.frombuffer(stream.read(), "<i4")
    ptr = raw[:len(keep)+1]
    idx, data = np.split(raw[len(ptr):], [ptr[-1]])
    x = sp.csr_matrix((data, idx, ptr), shape=(len(keep), len(symbols)))[keep.values]
    np.testing.assert_array_equal(np.asarray(x.sum(1)).ravel(), umi[lo:hi])
    keys, inv = np.unique(ids[rows], return_inverse=True)
    pool = sp.csr_matrix((np.ones(len(rows), dtype=np.int64), (inv, rows)), shape=(len(keys), len(ids)))
    target = pd.Index(genes).get_indexer(symbols)
    t = np.flatnonzero(target >= 0)
    mapping = sp.csr_matrix((np.ones(len(t), dtype=np.int64), (t, target[t])), shape=(len(target), len(genes)))
    return keys, (pool @ x @ mapping).toarray(), np.isin(genes, symbols)


if __name__ == "__main__":
    out.mkdir()
    counts = np.zeros((len(cd), len(genes)), np.int64)
    mask = np.ones_like(counts, bool)
    with mp.get_context("fork").Pool(12) as workers:
        for n, result in enumerate(workers.imap_unordered(aggregate, range(len(b.a)))):
            if result is not None:
                keys, block, measured = result
                counts[keys] += block
                mask[keys] &= measured
            if n % 200 == 0:
                print(n, flush=True)
    np.savez_compressed(out/"aggregate.npz", counts=counts.astype(np.int32), mask=mask)
    assert counts.max() < 2**31
    summary = {}
    for view, ids in cd.groupby("cell_type").indices.items():
        complete = mask[ids].all(axis=0)
        summary[view] = dict(columns=len(ids), measured_genes=int(complete.sum()))
        counts[np.ix_(ids, ~complete)] = 0
    cd["total_umi"] = counts.sum(1)
    assert cd.total_umi.min() > 0
    cd["umi_per_cell"] = cd.total_umi / cd.cell_counts
    cd["genes_detected"] = (counts > 0).sum(1)
    cd.to_csv(out/"coldata.tsv", sep="\t", index=False)
    old.PANELS = b.L2/"panels.json"
    panels = json.loads(old.PANELS.read_text())
    markers = {s for route in panels.values() for group in route.values() for s in group}
    ambient = old.ambient(np.array(sorted(markers)))
    (out/"ambient_genes.json").write_text(json.dumps({v: sorted(set(map(b.canon, g)) & set(genes)) for v, g in ambient.items()}))
    pd.Series(genes).to_csv(out/"genes.tsv", header=False, index=False)
    mmwrite(str(out/"counts.mtx"), sp.csr_matrix(counts).T, field="integer")
    rep = dict(columns=len(cd), units=int(cd.donor_id.nunique()), sources=int(cd.source.nunique()), cells=int(cd.cell_counts.sum()), views=summary)
    (out/"summary.json").write_text(json.dumps(rep, indent=1))
    print(json.dumps(rep, indent=1)); print("PASS pseudobulk")
