"""Run from v3.1 root with figures directory and output directory arguments (Linux fork)."""
import gzip
import json
import multiprocessing as mp
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.io import mmwrite

fig, out = [Path(x).resolve() for x in sys.argv[1:]]
l3 = fig.parent / "atlas31_l3_identity_v12"
sys.path[:0] = [str(l3), str(fig/"mofacell/code")]
import base3 as b
import mofa_input as old

genes = np.load(l3/"gene_space.npy", allow_pickle=True)
assert len(genes) == len(set(genes)) == 16048
offset = np.load(b.O/"offset.npy")
umi = pd.read_pickle(b.O/"meta.pkl").umi.values
cd = pd.read_table(fig/"mofacell/input_min20/coldata.tsv", keep_default_na=False)
m = pd.read_pickle(fig.parent/"atlas31_l3_v1_1_20261220/atlas31_v2e1_l3_v1_1_private.pkl")
m = m.loc[m.l3_main_analysis.eq(True) & m.l3_name_v1_1.ne(""), ["row","l3_group"]]
j = pd.read_table(b.L2/"tissue_join_private.tsv.gz", usecols=["row","source","sample_id","patient_id"], dtype=str).dropna()
j["row"] = j.row.astype(int)
m = m.merge(j, on="row", validate="1:1")
assert len(m) == 2173181
codes = np.full(len(umi), -1, dtype=int)
codes[m.row] = pd.Index(cd.col).get_indexer(m.l3_group.astype(str)+"@@"+m.source+"|"+m.sample_id)
np.testing.assert_array_equal(np.bincount(codes[codes >= 0]), cd.cell_counts)
del m, j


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
    x = sp.csr_matrix((data,idx,ptr), shape=(len(keep),len(symbols)))[keep.values]
    np.testing.assert_array_equal(x.sum(1).A1, umi[lo:hi])
    keys, inv = np.unique(ids[rows], return_inverse=True)
    pool = sp.csr_matrix((np.ones(len(rows), dtype=np.int64),(inv,rows)), shape=(len(keys),len(ids)))
    target = pd.Index(genes).get_indexer(symbols)
    t = np.flatnonzero(target >= 0)
    mapping = sp.csr_matrix((np.ones(len(t), dtype=np.int64),(t,target[t])), shape=(len(target),len(genes)))
    return keys, (pool @ x @ mapping).toarray(), np.isin(genes,symbols)


if __name__ == "__main__":
    counts = np.zeros((len(cd),len(genes)), np.int64)
    mask = np.ones_like(counts, bool)
    with mp.get_context("fork").Pool(8) as workers:
        for i, result in enumerate(workers.imap_unordered(aggregate,range(len(b.a)))):
            if result is not None:
                keys, block, measured = result
                counts[keys] += block
                mask[keys] &= measured
            if i % 100 == 0:
                print(i, flush=True)
    np.savez(out/"aggregate.npz", counts=counts, mask=mask)
    # Complete measurement within a view, including every contributing library.
    summary = {}
    for view, ids in cd.groupby("cell_type").indices.items():
        complete = mask[ids].all(axis=0)
        summary[view] = int(complete.sum())
        counts[np.ix_(ids, ~complete)] = 0
    print(summary, flush=True)
    cd["total_umi"] = counts.sum(1)
    assert cd.total_umi.min() > 0
    cd["umi_per_cell"] = cd.total_umi / cd.cell_counts
    cd["genes_detected"] = (counts > 0).sum(1)
    cd.to_csv(out/"coldata.tsv", sep="\t", index=False)
    old.PANELS = b.L2/"panels.json"
    panels = json.loads(old.PANELS.read_text())
    markers = {s for route in panels.values() for group in route.values() for s in group}
    ambient = old.ambient(np.array(sorted(markers)))
    (out/"ambient_genes.json").write_text(json.dumps({v: sorted(set(map(b.canon,g)) & set(genes)) for v,g in ambient.items()}))
    pd.Series(genes).to_csv(out/"genes.tsv", header=False, index=False)
    mmwrite(str(out/"counts.mtx"), sp.csr_matrix(counts).T, field="integer")
