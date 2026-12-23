"""P3: pseudobulk per state node and unit, raw UMI, for the module communication preregs.
Run from the v3.1 root. usage: comm_pb.py ROOT BASE [MIN_CELLS] [state|cluster]"""
import gzip
import json
import multiprocessing as mp
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import scipy.sparse as sp

R, B = [Path(p).resolve() for p in sys.argv[1:3]]
MIN = int(sys.argv[3]) if len(sys.argv) > 3 else 20
LEVEL = sys.argv[4] if len(sys.argv) > 4 else "state"
NODE = f"{LEVEL}_node"
sfx = ("" if LEVEL == "state" else f"_{LEVEL}") + ("" if MIN == 20 else f"_min{MIN}")
out = B/"comm"
sys.path[:0] = [str(R/"atlas31_l3_identity_v12")]
import base3 as b
genes = np.load(R/"atlas31_l3_identity_v12/gene_space.npy", allow_pickle=True)
assert len(genes) == len(set(genes)) == 16048
offset = np.load(b.O/"offset.npy")
umi = pd.read_pickle(b.O/"meta.pkl").umi.values
m = pd.read_pickle(B/"master_v14_private.pkl")
m = m.loc[m.admit, ["row", "group", NODE, "unit"]].astype({"group": str, NODE: str, "unit": str})
m = m[m[NODE].ne("") & m[NODE].ne("nan") & m.unit.ne("nan")]
m["col"] = m[NODE] + "@@" + m.unit
cd = m.groupby("col").agg(node=(NODE, "first"), lineage=("group", "first"), unit=("unit", "first"), cells=("row", "size"))
cd = cd[cd.cells >= MIN].sort_values(["node", "unit"]).reset_index()
codes = np.full(len(umi), -1, dtype=int)
codes[m.row] = pd.Index(cd.col).get_indexer(m.col)
np.testing.assert_array_equal(np.bincount(codes[codes >= 0], minlength=len(cd)), cd.cells)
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
    out.mkdir(exist_ok=True)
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
    assert counts.max() < 2**31
    cd["total_umi"] = counts.sum(1)
    assert cd.total_umi.min() > 0
    cd.to_csv(out/f"pb_columns{sfx}.tsv", sep="\t", index=False)
    np.savez_compressed(out/f"pb{sfx}.npz", counts=counts.astype(np.int32), measured=mask, genes=genes.astype(str))
    rep = dict(level=LEVEL, min_cells=MIN, columns=len(cd), nodes=int(cd.node.nunique()), units=int(cd.unit.nunique()), cells=int(cd.cells.sum()),
               columns_per_node=cd.node.value_counts().to_dict())
    (out/f"pb_summary{sfx}.json").write_text(json.dumps(rep, indent=1))
    print(json.dumps(rep, indent=1)); print("PASS comm_pb")
