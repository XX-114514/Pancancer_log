"""Uniform per-cell QC metrics + per-library Scrublet + cached counts on a source-level gene panel (v2).
usage: 05_qc_doublet_pass.py DEDUP_RUN PREP_RUN OUT_DIR [--workers 8] [--only PTR[,PTR]] [--max-rows N] [--min-lib 200]

Changes against the first pass, following published pan-cancer workflows:
  * gene panel v2: a gene is kept when every SOURCE measures it in at least one of its shards; native features
    that map to the same stable id are summed, and a shard that lacks the gene is zero-filled (panel v1 required a
    unique mapping in every shard, which dropped CD4, CD1C, LILRA4, ACKR1);
  * QC metrics (genes, counts, mitochondrial fraction) are computed on ALL native features of every active cell;
  * Scrublet is run per capture library on the panel counts.
All active cells are read sequentially in row slices; nothing is filtered here. Outputs are private (cell level)."""
import sys, os, json, argparse, time, re
from pathlib import Path
p = argparse.ArgumentParser(); p.add_argument("dedup"); p.add_argument("prep"); p.add_argument("out")
p.add_argument("--workers", type=int, default=8); p.add_argument("--only", default=""); p.add_argument("--max-rows", type=int, default=0)
p.add_argument("--min-lib", type=int, default=200); p.add_argument("--chunk", type=int, default=50000)
a = p.parse_args()
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[v] = "4"
import numpy as np, pandas as pd, scipy.sparse as sp, zarr
from anndata.io import read_elem, sparse_dataset
from concurrent.futures import ProcessPoolExecutor, as_completed

DEDUP, PREP, OUT = Path(a.dedup), Path(a.prep), Path(a.out)
NATIVE = DEDUP.parent / "20261207_immune_atlas_v2_integration_input_v1"
REG = pd.read_csv(DEDUP / "manifests/combined_source_registry.tsv", sep="\t")
MT_IDS = {"ENSG00000198888", "ENSG00000198763", "ENSG00000198804", "ENSG00000198712", "ENSG00000228253", "ENSG00000198899", "ENSG00000198938",
          "ENSG00000198840", "ENSG00000212907", "ENSG00000198886", "ENSG00000198786", "ENSG00000198695", "ENSG00000198727"}
LEGACY_PTR = REG[REG.version.eq("v1_authority")].count_pointer.iloc[0]

def alignment(shard):
    v = pd.read_csv(NATIVE / "var" / f"{shard}_feature_alignment.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
    v["pos"] = v.native_feature_position.astype(int)
    mt = v.native_feature.str.match(r"(?i)^MT-") | v.native_feature_label.str.match(r"(?i)^MT-") | v.stable_id.isin(MT_IDS) | v.native_feature.str.split(".").str[0].isin(MT_IDS)
    return v, v.pos[mt].to_numpy()

def legacy_var():
    v = read_elem(zarr.open_group(LEGACY_PTR, mode="r")["var"])
    return pd.Index(v.index.astype(str)), v["gene_symbol"].astype(str).to_numpy()

def build_panel():
    per_source = {}
    for r in REG[REG.version.eq("v2_new")].itertuples():
        v, _ = alignment(r.shard); per_source.setdefault(r.cohort, set()).update(v.stable_id[v.stable_id.ne("")])
    idx, sym = legacy_var(); leg = set(idx[idx.str.startswith("ENSG")])
    panel = set.intersection(leg, *per_source.values())
    panel = pd.Index(sorted(panel)); s = pd.Series(sym, index=idx)
    return pd.DataFrame({"stable_gene_id": panel, "gene_symbol": s.reindex(panel).to_numpy()})

def projector(n_native, positions, panel_idx, n_panel):
    return sp.csr_matrix((np.ones(len(positions), dtype=np.int32), (positions, panel_idx)), shape=(n_native, n_panel))

def worker(source, shard, panel_ids):
    t0 = time.time(); panel = pd.Index(panel_ids); ptr = f"{source}__{shard or 'legacy_authority'}"
    od = OUT / "counts_panel" / ptr; od.mkdir(parents=True, exist_ok=True)
    if shard is None:
        z = zarr.open_group(LEGACY_PTR, mode="r"); M = sparse_dataset(z["layers/counts"]); o = z["obs"]
        ds = np.asarray(read_elem(o["dataset"])).astype(str); rows = np.flatnonzero(ds == source); lo, hi = rows[0], rows[-1] + 1
        assert hi - lo == len(rows); uid_all = np.asarray(read_elem(o[o.attrs["_index"]])).astype(str)[lo:hi]; keep = np.ones(hi - lo, dtype=bool)
        idx, sym = legacy_var(); pos = idx.get_indexer(panel); assert pos.min() >= 0
        S = projector(len(idx), pos, np.arange(len(panel)), len(panel)); mt = np.flatnonzero(pd.Series(sym).str.match(r"^MT-").to_numpy())
        regfile = "legacy_authority"
    else:
        m = REG[(REG.version == "v2_new") & REG.cohort.eq(source) & REG.shard.eq(shard)].iloc[0]
        M = sparse_dataset(zarr.open_group(m.count_pointer, mode="r")["X"]); lo, hi = 0, int(m.cells)
        q = pd.read_csv(DEDUP / "obs_private" / f"{shard}_active_qc_private.tsv.gz", sep="\t", usecols=["cell_uid", "active_after_dedup"], dtype=str, keep_default_na=False)
        assert len(q) == hi; uid_all = q.cell_uid.to_numpy(); keep = q.active_after_dedup.str.lower().eq("true").to_numpy()
        v, mt = alignment(shard); v = v[v.stable_id.isin(panel)]
        S = projector(M.shape[1], v.pos.to_numpy(), panel.get_indexer(v.stable_id), len(panel)); regfile = shard
    if a.max_rows: hi = min(hi, lo + a.max_rows)
    parts, met = [], []
    for s in range(lo, hi, a.chunk):
        e = min(hi, s + a.chunk); x = M[s:e].tocsr(); k = keep[s - lo:e - lo]; x = x[k]
        if x.nnz: assert np.all(np.mod(x.data[:200000], 1) == 0), "non-integer counts"
        tot = np.asarray(x.sum(1)).ravel(); ng = x.getnnz(1); mtc = np.asarray(x[:, mt].sum(1)).ravel() if len(mt) else np.zeros(len(tot))
        met.append(np.c_[ng, tot, mtc]); parts.append((x @ S).astype(np.int32).tocsr())
    X = sp.vstack(parts, format="csr"); del parts; X.sort_indices(); met = np.vstack(met)
    uid = uid_all[:hi - lo][keep[:hi - lo]]
    np.save(od / "data.npy", X.data); np.save(od / "indices.npy", X.indices.astype(np.int16 if len(panel) < 32767 else np.int32)); np.save(od / "indptr.npy", X.indptr.astype(np.int64))
    pd.Series(uid).to_csv(od / "cell_uid.txt.gz", index=False, header=False)
    reg = pd.read_csv(PREP / "obs_private" / f"{regfile}_registry_private.tsv.gz", sep="\t", dtype=str, keep_default_na=False, usecols=["cell_uid", "source", "library_key"])
    reg = reg[reg.source == source].drop_duplicates("cell_uid").set_index("cell_uid"); lib = reg.library_key.reindex(uid).to_numpy(); assert not pd.isna(lib).any()
    d = pd.DataFrame({"cell_uid": uid, "source": source, "shard": shard or "legacy_authority", "library_key": lib, "n_genes": met[:, 0].astype(int), "total_counts": met[:, 1].astype(np.int64),
                      "pct_mt": np.round(100 * met[:, 2] / np.maximum(met[:, 1], 1), 3), "n_mt_features": len(mt), "panel_counts": np.asarray(X.sum(1)).ravel().astype(np.int64)})
    d["doublet_score"] = np.nan; d["doublet_threshold"] = np.nan; d["doublet_call"] = False; d["doublet_method"] = "not_run_small_library"
    import scrublet, warnings; warnings.filterwarnings("ignore")
    for L, ix in d.groupby("library_key", sort=False).indices.items():
        if len(ix) < a.min_lib: continue
        try:
            scr = scrublet.Scrublet(X[ix], expected_doublet_rate=0.06, random_state=0)
            sc_, pred = scr.scrub_doublets(min_counts=2, min_cells=3, min_gene_variability_pctl=85, n_prin_comps=30, verbose=False)
            thr = getattr(scr, "threshold_", None); how = "scrublet_auto"
            if pred is None or thr is None: thr, how = 0.25, "scrublet_fixed_0p25"
            d.iloc[ix, d.columns.get_loc("doublet_score")] = sc_; d.iloc[ix, d.columns.get_loc("doublet_threshold")] = thr
            d.iloc[ix, d.columns.get_loc("doublet_call")] = sc_ > thr; d.iloc[ix, d.columns.get_loc("doublet_method")] = how
        except Exception as ex:
            d.iloc[ix, d.columns.get_loc("doublet_method")] = "scrublet_failed_" + type(ex).__name__
    (OUT / "qc_private").mkdir(exist_ok=True); d.to_csv(OUT / "qc_private" / f"{ptr}_qc_private.tsv.gz", sep="\t", index=False)
    return dict(pointer=ptr, source=source, cells=len(d), nnz=int(X.nnz), libraries=int(d.library_key.nunique()), libraries_scrubbed=int(d[d.doublet_method.str.startswith("scrublet_auto") | d.doublet_method.str.startswith("scrublet_fixed")].library_key.nunique()),
                n_mt_features=len(mt), median_genes=float(d.n_genes.median()), median_counts=float(d.total_counts.median()), median_pct_mt=float(d.pct_mt.median()),
                doublet_call_fraction=round(float(d.doublet_call.mean()), 4), seconds=round(time.time() - t0))

if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True); (OUT / "tables").mkdir(exist_ok=True)
    pf = OUT / "tables" / "gene_panel_v2.tsv"
    if pf.exists(): P = pd.read_csv(pf, sep="\t")
    else: P = build_panel(); P.to_csv(pf, sep="\t", index=False)
    old = set(pd.read_csv(DEDUP / "manifests/shared_measured_stable_genes.tsv", sep="\t").stable_gene_id)
    print("panel v2", len(P), "| in v1", len(old), "| gained", len(set(P.stable_gene_id) - old), "| lost", len(old - set(P.stable_gene_id)), flush=True)
    print("markers", {g: bool((P.gene_symbol == g).any()) for g in ["CD4", "CD1C", "LILRA4", "RGS5", "ACKR1", "CD8A", "FOXP3"]}, flush=True)
    jobs = [(r.cohort, None if r.version == "v1_authority" else r.shard) for r in REG.itertuples()]
    if a.only: jobs = [j for j in jobs if f"{j[0]}__{j[1] or 'legacy_authority'}" in a.only.split(",")]
    jobs.sort(key=lambda j: -int(REG[(REG.cohort == j[0]) & ((REG.shard == j[1]) if j[1] else REG.version.eq("v1_authority"))].cells.iloc[0]))
    res = []
    with ProcessPoolExecutor(a.workers) as ex:
        fut = {ex.submit(worker, s, sh, P.stable_gene_id.tolist()): (s, sh) for s, sh in jobs}
        for f in as_completed(fut):
            r = f.result(); res.append(r); print(json.dumps(r), flush=True)
            pd.DataFrame(res).sort_values("pointer").to_csv(OUT / "tables" / ("pointer_qc_summary.tsv" if not (a.only or a.max_rows) else "pointer_qc_summary_partial.tsv"), sep="\t", index=False)
    print("DONE", len(res), flush=True)
