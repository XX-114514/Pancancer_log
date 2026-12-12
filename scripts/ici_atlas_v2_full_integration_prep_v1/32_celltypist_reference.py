"""Published-reference annotation with CellTypist (Immune_All_High / Immune_All_Low; Dominguez Conde et al. 2022 Science)
on every admitted cell, from the panel-v2 count cache (16,788 genes): normalize_total 1e4 + log1p, no majority voting
(cluster-level voting is done later against the step-31 clusters).
usage: 32_celltypist_reference.py QC_DIR CELL_SCOPE OUT_DIR [--models Immune_All_High,Immune_All_Low] [--workers 8] [--only PTR] [--max-rows N] [--keep-ids TSV]
--models also takes .pkl paths (column = file stem); --keep-ids: one-column file of cell keys source::shard::cell_uid to restrict to."""
import sys, os, json, argparse, time
from pathlib import Path
p = argparse.ArgumentParser(); p.add_argument("qc"); p.add_argument("scope"); p.add_argument("out"); p.add_argument("--models", default="Immune_All_High,Immune_All_Low")
p.add_argument("--workers", type=int, default=8); p.add_argument("--only", default=""); p.add_argument("--max-rows", type=int, default=0); p.add_argument("--chunk", type=int, default=200000); p.add_argument("--keep-ids", default="")
a = p.parse_args()
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[v] = "4"
import numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad, scanpy as sc
from concurrent.futures import ProcessPoolExecutor, as_completed
qc, out = Path(a.qc), Path(a.out); (out / "calls_private").mkdir(parents=True, exist_ok=True)
P = pd.read_csv(qc / "tables" / "gene_panel_v2.tsv", sep="\t"); sym = P.gene_symbol.astype(str)
keepg = ~sym.duplicated(keep="first") & sym.ne("nan"); gpos = np.flatnonzero(keepg.to_numpy()); names = sym[keepg].to_numpy(); ids = P.stable_gene_id[keepg].astype(str).to_numpy()

def work(ptr, rows, uids):
    import celltypist
    d = qc / "counts_panel" / ptr; ip = np.load(d / "indptr.npy")
    M = sp.csr_matrix((np.load(d / "data.npy", mmap_mode="r"), np.load(d / "indices.npy", mmap_mode="r").astype(np.int32), ip), shape=(len(ip) - 1, len(P)))
    res = []
    for s in range(0, len(rows), a.chunk):
        r = rows[s:s + a.chunk]; A = ad.AnnData(M[r][:, gpos].astype(np.float32).tocsr(), var=pd.DataFrame(index=names)); A.obs_names = uids[s:s + a.chunk]
        sc.pp.normalize_total(A, target_sum=1e4); sc.pp.log1p(A); o = pd.DataFrame(index=A.obs_names)
        for m in a.models.split(","):
            mod = celltypist.models.Model.load(m if m.endswith(".pkl") else m + ".pkl")
            Ai = A if not str(mod.features[0]).startswith("ENSG") else ad.AnnData(A.X, obs=A.obs, var=pd.DataFrame(index=ids))  # models keyed on stable gene IDs
            pr = celltypist.annotate(Ai, model=mod, majority_voting=False); m = Path(m).stem
            o[m] = pr.predicted_labels.predicted_labels.astype(str).to_numpy(); o[m + "_prob"] = pr.probability_matrix.max(1).astype(np.float32).round(4).to_numpy()
        res.append(o)
    R = pd.concat(res); R.index.name = "cell_uid"; R.to_csv(out / "calls_private" / f"{ptr}_celltypist_private.tsv.gz", sep="\t")
    return ptr, len(R)

if __name__ == "__main__":
    t0 = time.time(); C = pd.read_csv(a.scope, sep="\t", usecols=["cell_uid", "source", "shard", "pointer", "row_in_pointer", "scope"], dtype={"cell_uid": str})
    C = C[C.scope.ne("excluded")]
    if a.keep_ids:
        keep = set(pd.read_csv(a.keep_ids, header=None)[0].astype(str)); C = C[(C.source + "::" + C.shard + "::" + C.cell_uid).isin(keep)]; print("kept", len(C), "of", len(keep), flush=True)
    if a.only: C = C[C.pointer.isin(a.only.split(","))]
    jobs = []
    for ptr, d in C.groupby("pointer"):
        d = d.sort_values("row_in_pointer")
        if a.max_rows: d = d.head(a.max_rows)
        jobs.append((ptr, d.row_in_pointer.to_numpy(), d.cell_uid.to_numpy()))
    jobs.sort(key=lambda j: -len(j[1]))
    with ProcessPoolExecutor(a.workers) as ex:
        for f in as_completed([ex.submit(work, *j) for j in jobs]): print(*f.result(), round(time.time() - t0), "s", flush=True)
    json.dump(dict(models=a.models.split(","), keep_ids=bool(a.keep_ids), genes_used=int(len(names)), pointers=len(jobs), cells=int(sum(len(j[1]) for j in jobs)), majority_voting=False,
                   seconds=round(time.time() - t0)), open(out / ("receipt.json" if not (a.only or a.max_rows) else "receipt_partial.json"), "w"), indent=1)
    print("DONE", len(jobs), flush=True)
