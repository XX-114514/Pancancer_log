"""Independent read-back of the DIALOGUE pilot inputs: shapes, finiteness, IDs, fit flags, and log expression of 200 random cells per view
recomputed from the cached panel counts. usage: 21_dialogue_readback.py SCOPE QC_DIR INPUT_DIR"""
import sys, json, numpy as np, pandas as pd, scipy.sparse as sp, h5py
from pathlib import Path
scope, qc, inp = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3]); rng = np.random.default_rng(1)
C = pd.read_csv(scope, sep="\t", dtype=str, keep_default_na=False, usecols=["source", "shard", "cell_uid"])
C["pointer"] = C.source + "__" + C.shard; C["row"] = C.groupby("pointer", sort=False).cumcount(); C.index = (C.source + "::" + C.shard + "::" + C.cell_uid).to_numpy()
P = pd.read_csv(qc/"tables/gene_panel_v2.tsv", sep="\t", dtype=str); sym = pd.Index(P.gene_symbol.fillna(P.stable_gene_id))
U = pd.read_csv(inp/"unit_view_counts.tsv", sep="\t", index_col=0); fit_units = set(U.index[U.fit]); res = {}
for v in ["CD8T", "CD4T", "Myeloid", "Fibroblast"]:
    h = h5py.File(inp/f"{v}.h5", "r"); cells = h["cells"][:].astype(str); unit = h["unit"][:].astype(str); fit = h["fit"][:].astype(bool); genes = h["genes"][:].astype(str)
    E = h["tpm_raw"]; n = len(cells)
    chk = dict(cells=n, unique=len(set(cells)) == n, fit_flag_ok=bool((fit == np.isin(unit, list(fit_units))).all()),
               finite=all(np.isfinite(h[k][:]).all() for k in ("tpm_raw", "tpm_centered", "X_raw", "X_centered")),
               max_per_unit=int(pd.Series(unit).value_counts().max()), fit_units=int(len(set(unit[fit]))))
    gi = sym.get_indexer(genes); chk["genes_found"] = bool((gi >= 0).all()); err = 0.0
    for i in np.sort(rng.choice(n, 200, replace=False)):
        r = C.loc[cells[i]]; dd = qc/"counts_panel"/r.pointer; ip = np.load(dd/"indptr.npy"); k = int(r.row)
        row = np.zeros(len(P), np.float64); s, e = ip[k], ip[k + 1]
        row[np.load(dd/"indices.npy", mmap_mode="r")[s:e]] = np.load(dd/"data.npy", mmap_mode="r")[s:e]
        err = max(err, float(np.abs(np.log1p(row[gi] * 1e4 / row.sum()) - E[i]).max()))
    chk["max_abs_expr_error"] = err; chk["pass"] = chk["unique"] and chk["fit_flag_ok"] and chk["finite"] and chk["genes_found"] and err < 1e-4 and chk["max_per_unit"] <= 200
    res[v] = chk; print(v, chk, flush=True)
json.dump(res, open(inp/"readback.json", "w"), indent=1); print("READBACK", "PASS" if all(r["pass"] for r in res.values()) else "FAIL")
