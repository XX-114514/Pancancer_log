"""Transfer the project's R4 TME node labels onto ICI atlas v2 cells with a CellTypist model (pilot nodes for CoVarNet).
stage train:   10_r4_transfer.py train R4_DIR TME_ZARR PANEL_TSV OUT_DIR [--per-node 3000] [--workers 8]
stage predict: 10_r4_transfer.py predict OUT_DIR QC_DIR CELL_SCOPE SCANVI_PRED [--scopes backbone] [--min-prob 0.5]
Training cells: R4 tier A/B/B2/C1 with is_node True, label = R4 node name (as in node_mapping.tsv), <= per-node cells drawn with
equal weight per source. Genes: tme_v1 genes shared with the ICI panel v2. Both sides: normalize_total 1e4 + log1p.
A call is kept only if the R4 parent class agrees with the scANVI broad lineage and the predicted probability >= min-prob."""
import sys, os, json, argparse, time
from pathlib import Path
p = argparse.ArgumentParser(); p.add_argument("stage"); p.add_argument("a1"); p.add_argument("a2"); p.add_argument("a3"); p.add_argument("a4")
p.add_argument("a5", nargs="?"); p.add_argument("--per-node", type=int, default=3000); p.add_argument("--workers", type=int, default=8)
p.add_argument("--scopes", default="backbone"); p.add_argument("--min-prob", type=float, default=0.5); p.add_argument("--seed", type=int, default=20261210)
a = p.parse_args()
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "NUMBA_NUM_THREADS"): os.environ[v] = "1"
import numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad, scanpy as sc, zarr
from anndata.io import read_elem, sparse_dataset
t0 = time.time(); say = lambda *m: print(*m, round(time.time() - t0), "s", flush=True)
# R4 class -> scANVI broad lineage (nodes listed explicitly where the class spans two lineages)
CLASS2BROAD = {"CD4T": "T", "CD8T": "T", "ILC": "NK", "B": "B", "Plasma": "Plasma", "Myeloid": "Myeloid", "Endothelial": "Endothelial", "Stromal": "Fibroblast"}
NODE2BROAD = {"Mye_Mast_TPSAB1": "Mast", "Str_Pericyte_RGS5": "Pericyte_SMC", "Str_SMC_MYH11": "Pericyte_SMC"}

def read_rows(path, layer, rows, cols, block=100000):
    M = sparse_dataset(zarr.open_group(path, mode="r")[layer]); parts = []
    for b in np.unique(rows // block):
        r = rows[(rows // block) == b]; lo, hi = int(r[0]), int(r[-1]) + 1
        parts.append(M[lo:hi][r - lo][:, cols].tocsr())
    return sp.vstack(parts, format="csr")

if a.stage == "train":
    import celltypist
    from concurrent.futures import ProcessPoolExecutor
    r4, tme, panel, out = Path(a.a1), a.a2, a.a3, Path(a.a4); out.mkdir(parents=True, exist_ok=True); rng = np.random.default_rng(a.seed)
    L = pd.read_csv(r4/"annotation/cell_labels_r4.tsv.gz", sep="\t", dtype=str, keep_default_na=False, usecols=["cell_id", "source", "class8", "name", "tier", "is_node"])
    L = L[L.tier.isin(["A", "B", "B2", "C1"]) & L.is_node.str.lower().eq("true")]
    mapping = pd.read_csv(r4/"covarnet/node_mapping.tsv", sep="\t", dtype=str); L = L[L.name.isin(mapping.node)]
    say("eligible R4 cells", len(L), "labels", L.name.nunique())
    pick = []
    for nm, d in L.groupby("name"):
        w = 1.0 / d.source.map(d.source.value_counts()).to_numpy(); w /= w.sum()
        pick.append(d.iloc[rng.choice(len(d), min(len(d), a.per_node), replace=False, p=w)])
    T = pd.concat(pick); z = zarr.open_group(tme, mode="r"); o = z["obs"]
    cid = pd.Index(np.asarray(read_elem(o["cell_id"])).astype(str)); pos = cid.get_indexer(T.cell_id); say("training cells", len(T), "found", float((pos >= 0).mean()))
    T = T[pos >= 0].assign(row=pos[pos >= 0]).sort_values("row")
    vz = z["var"]; vid = pd.Index(np.asarray(read_elem(vz[vz.attrs["_index"]])).astype(str))
    P = pd.read_csv(panel, sep="\t", dtype=str)
    by_id = vid.str.startswith("ENSG").mean() > 0.5
    key = P.stable_gene_id if by_id else P.gene_symbol
    uv = vid[~vid.duplicated(keep=False)]; keep = key.isin(uv) & ~key.duplicated(keep=False); P = P[keep]; cols = vid.get_indexer(key[keep]); assert (cols >= 0).all()
    say("shared genes", len(P), "by", "ensembl" if by_id else "symbol")
    rows = T.row.to_numpy(); chunks = np.array_split(rows, a.workers * 4)
    with ProcessPoolExecutor(a.workers) as ex: X = sp.vstack(list(ex.map(read_rows, [tme] * len(chunks), ["layers/counts"] * len(chunks), chunks, [cols] * len(chunks))), format="csr")
    say("read", X.shape)
    A = ad.AnnData(X.astype(np.float32), obs=T.set_index("cell_id")[["source", "class8", "name"]], var=pd.DataFrame(index=P.stable_gene_id.to_numpy()))
    sc.pp.normalize_total(A, target_sum=1e4); sc.pp.log1p(A)
    m = celltypist.train(A, labels="name", feature_selection=True, n_jobs=a.workers, use_SGD=False, max_iter=200, check_expression=False)
    m.write(str(out/"r4_celltypist.pkl")); A.obs.to_csv(out/"training_cells_private.tsv.gz", sep="\t")
    json.dump(dict(cells=int(A.n_obs), genes=int(A.n_vars), labels=int(A.obs.name.nunique()), model_features=int(len(m.features)), per_node=a.per_node, seed=a.seed,
                   label_cells=A.obs.name.value_counts().to_dict()), open(out/"train_receipt.json", "w"), indent=1); say("model saved")
else:
    import celltypist
    out, qc, scope_f, scanvi = Path(a.a1), Path(a.a2), a.a3, a.a4
    m = celltypist.models.Model.load(str(out/"r4_celltypist.pkl")); feats = pd.Index(m.features)
    P = pd.read_csv(qc/"tables/gene_panel_v2.tsv", sep="\t"); gidx = pd.Index(P.stable_gene_id).get_indexer(feats); assert (gidx >= 0).all()
    C = pd.read_csv(scope_f, sep="\t", dtype=str, keep_default_na=False, usecols=["source", "shard", "cell_uid", "scope"])
    C["pointer"] = C.source + "__" + C.shard; C["row"] = C.groupby("pointer", sort=False).cumcount()   # same order as the cached counts (05)
    C = C[C.scope.isin(a.scopes.split(","))]
    S = pd.read_csv(scanvi, sep="\t", index_col=0, usecols=[0, "pred_lineage"], dtype=str)
    res = []
    for ptr, d in C.groupby("pointer", sort=False):
        dd = qc/"counts_panel"/ptr; ip = np.load(dd/"indptr.npy")
        X = sp.csr_matrix((np.load(dd/"data.npy", mmap_mode="r"), np.load(dd/"indices.npy", mmap_mode="r").astype(np.int32), ip), shape=(len(ip) - 1, len(P)))
        X = X[d.row.to_numpy()][:, gidx].astype(np.float32)
        A = ad.AnnData(X, obs=pd.DataFrame(index=(d.source + "::" + d.shard + "::" + d.cell_uid).to_numpy()), var=pd.DataFrame(index=feats))
        sc.pp.normalize_total(A, target_sum=1e4); sc.pp.log1p(A)
        for s0 in range(0, A.n_obs, 200000):
            r = celltypist.annotate(A[s0:s0 + 200000], model=m, majority_voting=False)
            pl = r.predicted_labels["predicted_labels"].astype(str); pr = r.probability_matrix.max(1)
            res.append(pd.DataFrame({"obs_name": pl.index, "pred_node": pl.to_numpy(), "prob": pr.to_numpy().round(4)}))
        say("predicted", ptr, A.n_obs)
    R = pd.concat(res, ignore_index=True)
    cls = pd.read_csv(out/"training_cells_private.tsv.gz", sep="\t", usecols=["class8", "name"]).drop_duplicates("name").set_index("name").class8
    R["class8"] = R.pred_node.map(cls).to_numpy()
    R["expected_lineage"] = [NODE2BROAD.get(n, CLASS2BROAD.get(c, "")) for n, c in zip(R.pred_node, R.class8)]
    R["scanvi_lineage"] = S.pred_lineage.reindex(R.obs_name).to_numpy()
    R["consistent"] = R.expected_lineage.eq(R.scanvi_lineage)
    R["node"] = np.where(R.consistent & (R.prob >= a.min_prob), R.pred_node, "Unassigned")
    R.to_csv(out/"node_calls_private.tsv.gz", sep="\t", index=False)
    summ = dict(cells=int(len(R)), assigned_fraction=round(float(R.node.ne("Unassigned").mean()), 4), lineage_consistent=round(float(R.consistent.mean()), 4),
                prob_ge_min=round(float((R.prob >= a.min_prob).mean()), 4))
    pd.crosstab(R.scanvi_lineage, R.expected_lineage).to_csv(out/"lineage_agreement_scanvi_vs_r4.tsv", sep="\t")
    R.groupby("pred_node").agg(cells=("prob", "size"), median_prob=("prob", "median"), consistent=("consistent", "mean")).round(3).to_csv(out/"node_call_summary.tsv", sep="\t")
    json.dump(summ, open(out/"predict_receipt.json", "w"), indent=1); say(json.dumps(summ))
