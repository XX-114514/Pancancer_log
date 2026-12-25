"""Second-level subclustering of mixed / low-specificity parent clusters on a lineage's scVI latent
(plan: docs/ICI_ATLAS_V2_FULL_LINEAGE_FINE_ANNOTATION_PLAN_20261216.md).

usage: 63_lineage_subcluster.py --lineage NAME IN_H5AD LATENT_DIR CLUSTER_DIR OUT_DIR --parents 2,7
       [--spec lineage_specs.json] [--latent-file X_scVI_myeloid.npy] [--key leiden_r2.5] [--res 1.0] [--sub 150000]"""
import os, json, argparse, time
from pathlib import Path

p = argparse.ArgumentParser()
p.add_argument("--lineage", required=True)
p.add_argument("inp"); p.add_argument("lat"); p.add_argument("cl"); p.add_argument("out")
p.add_argument("--parents", required=True)
p.add_argument("--spec", default=str(Path(__file__).with_name("lineage_specs.json")))
p.add_argument("--latent-file", default="")
p.add_argument("--key", default="leiden_r2.5")
p.add_argument("--res", type=float, default=1.0)
p.add_argument("--sub", type=int, default=150000)
p.add_argument("--threads", type=int, default=24)
p.add_argument("--seed", type=int, default=20261216)
a = p.parse_args()

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[v] = str(a.threads)
import numpy as np, pandas as pd, anndata as ad, scanpy as sc, pynndescent, scipy.sparse as sp

specs = json.loads(Path(a.spec).read_text())
assert a.lineage in specs, f"Unknown lineage {a.lineage}"
spec = specs[a.lineage]
lat_name = a.latent_file if a.latent_file else f"X_scVI_{a.lineage}.npy"

out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
t0 = time.time(); rng = np.random.default_rng(a.seed)
say = lambda *m: print(f"[{a.lineage}]", *m, round(time.time() - t0), "s", flush=True)

Z = np.load(Path(a.lat) / lat_name)
order = pd.read_csv(Path(a.lat) / "cell_order_private.txt.gz", header=None)[0].astype(str).to_numpy()
cl_path = Path(a.cl) / f"cell_{a.lineage}_clusters_private.tsv.gz"
idx0 = pd.read_csv(cl_path, sep="\t", nrows=0).columns[0]
Cl = pd.read_csv(cl_path, sep="\t", index_col=0, usecols=lambda c: c in (idx0, a.key, "r4_node"))
Cl = Cl.reindex(order)
assert Cl[a.key].notna().all(), "Cluster file does not cover cell_order_private"

B = ad.read_h5ad(a.inp, backed="r")
pos = B.obs_names.get_indexer(order)
obs = B.obs.iloc[pos][["source", "scope", "Immune_All_Low", "author_fine", "n_genes", "total_counts"]].copy()
obs["r4_node"] = Cl["r4_node"].to_numpy() if "r4_node" in Cl else "NA"
mk = B.var.index[B.var.marker.to_numpy()]
msym = B.var.loc[mk, "gene_symbol"].astype(str).to_numpy()
mcol = B.var_names.get_indexer(mk)
M = sp.vstack([sp.csr_matrix(B.X[s:min(B.n_obs, s + 500000)])[:, mcol] for s in range(0, B.n_obs, 500000)], format="csr")[pos]
D = (M > 0).astype(np.float32).tocsr()
say("markers", D.shape)

CONTAM = spec.get("contam_groups", {})
KEY_SUM = spec.get("key_summary_markers", {})
rows, cells = [], []
for par in [int(x) for x in a.parents.split(",") if x.strip()]:
    ix = np.flatnonzero(Cl[a.key].to_numpy() == par)
    assert len(ix) > 0, f"Parent cluster {par} has 0 cells in {a.key}"
    use_sub = len(ix) > a.sub
    sub = np.sort(rng.choice(ix, a.sub, replace=False) if use_sub else ix)
    S = ad.AnnData(obs=pd.DataFrame(index=obs.index[sub]))
    S.obsm["X"] = Z[sub]
    k_nn = min(15, max(2, len(sub) - 1))
    sc.pp.neighbors(S, n_neighbors=k_nn, use_rep="X", random_state=a.seed)
    sc.tl.leiden(S, resolution=a.res, key_added="s", flavor="igraph", n_iterations=2, directed=False, random_state=a.seed)
    lab = S.obs.s.astype(int).to_numpy()
    if not use_sub:
        sl = lab
        svote = np.ones(len(ix), dtype=np.float32)
    else:
        nn = pynndescent.NNDescent(Z[sub], n_neighbors=min(30, len(sub) - 1), random_state=a.seed, n_jobs=a.threads)
        nn.prepare()
        nb = nn.query(Z[ix], k=k_nn)[0]
        votes = np.zeros((len(ix), lab.max() + 1), np.int16)
        for j in range(k_nn):
            np.add.at(votes, (np.arange(len(ix)), lab[nb[:, j]]), 1)
        sl = votes.argmax(1)
        svote = (votes.max(1) / k_nn).astype(np.float32)
    say("parent", par, len(ix), "cells ->", int(lab.max() + 1), "subclusters")
    cells.append(pd.DataFrame({"parent": par, "sub": sl, "sub_vote": svote}, index=obs.index[ix]))
    for k in range(int(lab.max() + 1)):
        m = ix[sl == k]
        if len(m) == 0:
            continue
        f = pd.Series(np.asarray(D[m].mean(0)).ravel(), index=msym)
        g = lambda gs: float(f[[x for x in gs if x in f.index]].mean()) if any(x in f.index for x in gs) else 0.0
        top = lambda col: "; ".join(f"{i} {v:.2f}" for i, v in obs[col].iloc[m].astype(str).value_counts(normalize=True).head(3).items())
        contam_scores = {cg: g(gs) for cg, gs in CONTAM.items()}
        r = dict(
            parent=par, sub=k, cells=int(len(m)),
            non_lineage_max=round(max(contam_scores.values()) if contam_scores else 0.0, 3),
            median_genes=float(obs.n_genes.iloc[m].median()),
            celltypist_low_top3=top("Immune_All_Low"), r4_top3=top("r4_node"),
            source_top3=top("source"), author_fine_top3=top("author_fine")
        )
        for col_name, gs in KEY_SUM.items():
            r[col_name] = round(g(gs), 3)
        r.update({"d_" + x: round(float(f[x]), 3) for x in msym})
        rows.append(r)

R = pd.DataFrame(rows)
R.round(3).to_csv(out / "subcluster_review.tsv", sep="\t", index=False)
pd.concat(cells).to_csv(out / "cell_subclusters_private.tsv.gz", sep="\t")
json.dump(dict(
    lineage=a.lineage, parents=a.parents, key=a.key, res=a.res, sub=a.sub,
    subclusters=int(len(R)), seconds=int(time.time() - t0)
), open(out / "receipt.json", "w"), indent=1)
say("DONE")
