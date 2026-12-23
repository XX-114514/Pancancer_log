"""One chunked pass over a spatial h5ad: per-cell positivity for a random 400-gene subset, used to build the
matched marker controls the proximity prereg requires. Cell order matches cells_layered_PRIVATE.pkl, which the
annotator writes in h5ad order. usage: spatial_control_genes.py OUT_DIR H5AD [N_GENES]"""
import sys
from pathlib import Path
import h5py
import numpy as np
import pandas as pd

OUT = Path(sys.argv[1]); H5 = sys.argv[2]
NG = int(sys.argv[3]) if len(sys.argv) > 3 else 400
rng = np.random.default_rng(20261223)
CHUNK = 100_000

with h5py.File(H5, "r") as f:
    vg = f["var"]
    genes = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in vg[vg.attrs["_index"]][:]])
    n_cells = f["obs"][f["obs"].attrs["_index"]].shape[0]
    pick = np.sort(rng.choice(len(genes), min(NG, len(genes)), replace=False))
    print("cells", n_cells, "genes", len(genes), "picked", len(pick), flush=True)
    X = f["X"]
    enc = X.attrs.get("encoding-type", "array") if hasattr(X, "attrs") else "array"
    pos = np.zeros((n_cells, len(pick)), dtype=bool)
    if enc in ("csr_matrix", "csc_matrix"):
        import scipy.sparse as sp
        assert enc == "csr_matrix", f"{enc} not supported; transpose first"
        indptr = X["indptr"][:]; want = np.zeros(len(genes), bool); want[pick] = True
        col_of = -np.ones(len(genes), int); col_of[pick] = np.arange(len(pick))
        for s in range(0, n_cells, CHUNK):
            e = min(s + CHUNK, n_cells)
            lo, hi = indptr[s], indptr[e]
            idx = X["indices"][lo:hi]; dat = X["data"][lo:hi]
            row = np.repeat(np.arange(s, e), np.diff(indptr[s:e + 1]))
            m = want[idx] & (dat > 0)
            pos[row[m], col_of[idx[m]]] = True
            if s % (CHUNK * 10) == 0:
                print("  rows", e, flush=True)
    else:
        for s in range(0, n_cells, CHUNK):
            e = min(s + CHUNK, n_cells)
            pos[s:e] = X[s:e][:, pick] > 0
            if s % (CHUNK * 10) == 0:
                print("  rows", e, flush=True)

np.savez_compressed(OUT/"control_positivity.npz", pos=pos, genes=genes[pick])
print("saved", pos.shape, "mean positive frac", round(float(pos.mean()), 5))
print("PASS spatial_control_genes")
