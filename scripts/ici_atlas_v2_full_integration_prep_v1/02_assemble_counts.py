"""Assemble an integer-count AnnData on a batch-aware HVG set for scVI.
usage: 02_assemble_counts.py DEDUP_RUN PREP_RUN OUT_H5AD --mode first_pass|qc_ready|active [--cap N] [--hvg 4000] [--hvg-cells 20000] [--seed 20261209]
--cap N keeps at most N random eligible cells per registry pointer (smoke test); 0 keeps all."""
import sys, json, argparse, time
from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad, scanpy as sc
sys.path.insert(0, str(Path(__file__).parent))
from ici_reader import Reader

p = argparse.ArgumentParser(); p.add_argument("dedup"); p.add_argument("prep"); p.add_argument("out")
p.add_argument("--mode", default="first_pass"); p.add_argument("--cap", type=int, default=0); p.add_argument("--hvg", type=int, default=4000)
p.add_argument("--hvg-cells", type=int, default=20000); p.add_argument("--seed", type=int, default=20261209)
a = p.parse_args(); rng = np.random.default_rng(a.seed); prep = Path(a.prep); t0 = time.time()
R = Reader(a.dedup)
# technical genes never enter the HVG set: mitochondrial, ribosomal, TCR/BCR variable segments, haemoglobin
tech = pd.Series(R.symbols).str.match(r"^(MT-|RP[SL]\d|TR[ABDG][VDJ]|IG[HKL][VDJ]|HB[ABDEGMQZ]\d?$|MALAT1$|ERCC-)").to_numpy()
sel = []  # (source, shard, uid_all, rows, matrix, cols)
for source, shard in R.pointers():
    uid, rows, M, cols = R.select(source, shard, a.mode)
    if a.cap and len(rows) > a.cap: rows = np.sort(rng.choice(rows, a.cap, replace=False))
    sel.append((source, shard, uid, rows, M, cols)); print("select", source, shard, len(rows), flush=True)
# pass A: HVG on a pointer-balanced subsample of the full panel
Xs, src = [], []
for source, shard, uid, rows, M, cols in sel:
    r = rows if len(rows) <= a.hvg_cells else np.sort(rng.choice(rows, a.hvg_cells, replace=False))
    if len(r) == 0: continue
    Xs.append(R.read(M, r, cols)); src += [source] * len(r)
h = ad.AnnData(sp.vstack(Xs, format="csr").astype(np.float32), obs=pd.DataFrame({"source": pd.Categorical(src)}), var=pd.DataFrame(index=R.panel))
del Xs
h = h[:, ~tech].copy()
# skill default: seurat_v3 on raw counts, ranked per source and merged (scanpy batch_key does the merge)
sc.pp.highly_variable_genes(h, n_top_genes=a.hvg, batch_key="source", flavor="seurat_v3")
hv = pd.Index(h.var_names[h.var.highly_variable]); nb = h.var.loc[hv, "highly_variable_nbatches"]
gpos = R.panel.get_indexer(hv); assert len(hv) == a.hvg
print("HVG", len(hv), "median batches", float(nb.median()), "hvg cells", h.n_obs, round(time.time() - t0), "s", flush=True); del h
# pass B: all selected cells on the HVG columns
Xs, ob = [], []
for source, shard, uid, rows, M, cols in sel:
    if len(rows) == 0: continue
    x = R.read(M, rows, cols[gpos]); assert np.issubdtype(x.dtype, np.integer) or np.all(np.mod(x.data, 1) == 0)
    Xs.append(x.astype(np.int32)); ob.append(pd.DataFrame({"cell_uid": uid[rows], "source": source, "shard": shard or "legacy_authority"}))
    print("read", source, shard, x.shape, round(time.time() - t0), "s", flush=True)
obs = pd.concat(ob, ignore_index=True)
reg = pd.concat([pd.read_csv(f, sep="\t", dtype=str, keep_default_na=False) for f in sorted((prep/"obs_private").glob("*_registry_private.tsv.gz"))], ignore_index=True)
reg = reg.drop_duplicates(["source","shard","cell_uid"]).set_index(["source","shard","cell_uid"])
j = reg.reindex(pd.MultiIndex.from_frame(obs[["source","shard","cell_uid"]]))
assert not j["library_key"].isna().any(), "cells missing from registry"
for c in ["library_key","patient_key","timepoint","tissue","response","author_major","author_fine","broad_lineage","capture_scope","composition_tier","qc_ready"]:
    obs[c] = j[c].to_numpy()
obs.index = (obs.source + "::" + obs.shard + "::" + obs.cell_uid).to_numpy(); assert obs.index.is_unique
A = ad.AnnData(sp.vstack(Xs, format="csr"), obs=obs, var=pd.DataFrame({"gene_symbol": R.symbols[gpos], "hvg_nbatches": nb.to_numpy()}, index=hv))
A.uns["assembly"] = json.dumps(dict(mode=a.mode, cap=a.cap, hvg=a.hvg, seed=a.seed, cells=A.n_obs, sources=int(obs.source.nunique())))
A.write_h5ad(a.out)
print("WROTE", a.out, A.shape, "nnz", A.X.nnz, round(time.time() - t0), "s")
