"""DIALOGUE pilot input (plan 2026-12-11). Views: CD8T, CD4T, Myeloid (Mac/Mono/cDC/mregDC), Fibroblast (CAF/Fib) from the pilot R4 node calls.
Units = the CoVarNet pilot units (columns of its H). Fit units: all four views with >= --min-cells cells. Score units per view: that view >= --min-cells.
Per unit and view at most --max-cells cells (seeded). Expression: panel counts -> CP10k -> log1p.
Genes per view: drop MT-/RPL/RPS/IG[HKL]/HB[AB]/KRT, drop the top --marker-n markers of every other view (mean log difference on fit cells),
keep genes detected in >= 1% of fit cells, then top --n-genes by variance after within-source centring (fit cells).
Two variants: 'centered' (log expression minus the fit-cell source mean) and 'raw'. PCA (--n-pcs) fitted on fit cells of each variant, applied to all cells.
usage: 20_dialogue_prepare.py SCOPE NODE_CALLS COVARNET_H QC_DIR OUT [options]"""
import argparse, json, re, time
from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp, h5py
p = argparse.ArgumentParser(); [p.add_argument(x) for x in ("scope", "calls", "H", "qc", "out")]
p.add_argument("--min-cells", type=int, default=20); p.add_argument("--max-cells", type=int, default=200); p.add_argument("--n-genes", type=int, default=2000)
p.add_argument("--n-pcs", type=int, default=20); p.add_argument("--marker-n", type=int, default=200); p.add_argument("--seed", type=int, default=20261211); a = p.parse_args()
out = Path(a.out); out.mkdir(parents=True, exist_ok=True); rng = np.random.default_rng(a.seed); t0 = time.time()
say = lambda *x: print(f"[{time.time() - t0:7.0f}s]", *x, flush=True)
def view(n):
    if n.startswith("CD8T_"): return "CD8T"
    if n.startswith("CD4T_"): return "CD4T"
    if re.match(r"Mye_(Mac|Mono|cDC|mregDC)", n): return "Myeloid"
    if re.match(r"Str_(CAF|Fib)", n): return "Fibroblast"
    return ""
VIEWS = ["CD8T", "CD4T", "Myeloid", "Fibroblast"]
C = pd.read_csv(a.scope, sep="\t", dtype=str, keep_default_na=False, usecols=["source", "shard", "cell_uid", "patient_key", "timepoint", "scope", "n_genes", "total_counts"])
C["pointer"] = C.source + "__" + C.shard; C["row"] = C.groupby("pointer", sort=False).cumcount()          # order of the cached counts
C = C[C.scope.eq("backbone")]; C.index = (C.source + "::" + C.shard + "::" + C.cell_uid).to_numpy()
N = pd.read_csv(a.calls, sep="\t", usecols=["obs_name", "node"], dtype=str).set_index("obs_name")
C = C.join(N, how="inner"); C["view"] = C.node.map(view); C = C[C.view.ne("")]
C["unit"] = C.source + "|" + C.patient_key + "|" + C.timepoint.replace("", "single")
units = [c.replace("unit:", "", 1) for c in pd.read_csv(a.H, sep="\t", index_col=0, nrows=1).columns]; C = C[C.unit.isin(units)]
cnt = pd.crosstab(C.unit, C.view).reindex(index=units, columns=VIEWS, fill_value=0)
fit_units = cnt.index[(cnt >= a.min_cells).all(1)]; say("fit units", len(fit_units), "of", len(units))
cnt.assign(fit=cnt.index.isin(fit_units)).to_csv(out/"unit_view_counts.tsv", sep="\t")
pick = []
for (u, v), d in C.groupby(["unit", "view"], sort=True):
    if len(d) < a.min_cells: continue
    pick.append(d.iloc[np.sort(rng.choice(len(d), min(len(d), a.max_cells), replace=False))])
C = pd.concat(pick); C["fit"] = C.unit.isin(fit_units); say("sampled cells", len(C), C.groupby("view").size().to_dict())
P = pd.read_csv(Path(a.qc)/"tables/gene_panel_v2.tsv", sep="\t", dtype=str); sym = P.gene_symbol.fillna(P.stable_gene_id).to_numpy()
blocks = []
for ptr, d in C.groupby("pointer", sort=False):
    dd = Path(a.qc)/"counts_panel"/ptr; ip = np.load(dd/"indptr.npy")
    X = sp.csr_matrix((np.load(dd/"data.npy", mmap_mode="r"), np.load(dd/"indices.npy", mmap_mode="r").astype(np.int32), ip), shape=(len(ip) - 1, len(P)))
    blocks.append((d.index, X[d.row.to_numpy()].astype(np.float32)))
C = C.loc[np.concatenate([b[0] for b in blocks])]; X = sp.vstack([b[1] for b in blocks], format="csr"); say("counts", X.shape)
tot = np.asarray(X.sum(1)).ravel(); X = sp.diags(1e4 / np.maximum(tot, 1)) @ X; X.data = np.log1p(X.data); X = X.tocsr()
excl = np.array([bool(re.match(r"^(MT-|RPL|RPS|IG[HKL][VDJC]|HB[AB]|KRT)", s)) for s in sym])
fitmask = C.fit.to_numpy(); vmean = {v: np.asarray(X[fitmask & C.view.eq(v).to_numpy()].mean(0)).ravel() for v in VIEWS}
receipt = dict(fit_units=int(len(fit_units)), units=len(units), seed=a.seed, min_cells=a.min_cells, max_cells=a.max_cells, views={})
for v in VIEWS:
    m = C.view.eq(v).to_numpy(); D = C[m]; Xv = X[m]; f = D.fit.to_numpy()
    other = set()
    for w in VIEWS:
        if w != v: other |= set(np.argsort(-(vmean[w] - vmean[v]))[:a.marker_n])
    det = np.asarray((Xv[f] > 0).mean(0)).ravel()
    ok = ~excl & (det >= 0.01); ok[list(other)] = False
    G = np.where(ok)[0]; E = Xv[:, G].toarray()
    src = D.source.to_numpy(); mu = pd.DataFrame(E[f]).groupby(src[f]).mean()          # source means from fit cells
    Ec = E - mu.reindex(src).to_numpy()
    g = np.argsort(-Ec[f].var(0))[:a.n_genes]; G, E, Ec = G[g], E[:, g], Ec[:, g]
    with h5py.File(out/f"{v}.h5", "w") as h:
        h["genes"] = sym[G].astype("S"); h["cells"] = D.index.to_numpy().astype("S"); h["unit"] = D.unit.to_numpy().astype("S"); h["source"] = src.astype("S")
        h["fit"] = f.astype(np.int8); h["cellQ"] = np.log10(D.total_counts.astype(float).to_numpy()); h["geneQ"] = np.log10(D.n_genes.astype(float).to_numpy())
        for name, M in (("centered", Ec), ("raw", E)):
            sd = M[f].std(0); sd[sd == 0] = 1; mf = M[f].mean(0); Z = (M - mf) / sd
            U, s, Vt = np.linalg.svd(Z[f], full_matrices=False); PC = Z @ Vt[:a.n_pcs].T
            h[f"tpm_{name}"] = M.astype(np.float32); h[f"X_{name}"] = PC.astype(np.float32); h[f"pc_var_{name}"] = (s[:a.n_pcs] ** 2 / (s ** 2).sum()).astype(np.float32)
    receipt["views"][v] = dict(cells=int(m.sum()), fit_cells=int(f.sum()), score_units=int(D.unit.nunique()), genes=int(len(G)), excluded_other_markers=len(other))
    say(v, receipt["views"][v])
C[["unit", "source", "view", "node", "fit"]].to_csv(out/"cells_private.tsv.gz", sep="\t")
json.dump(receipt, open(out/"prepare_receipt.json", "w"), indent=1); say("done")
