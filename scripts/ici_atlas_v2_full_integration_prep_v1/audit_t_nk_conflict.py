"""Read-only: author-T cells that scANVI calls NK (and author-B called Plasma) - which sources, and do their marker counts look like T or NK?"""
import sys, numpy as np, pandas as pd, anndata as ad
h5, pred = sys.argv[1:3]
P = pd.read_csv(pred, sep="\t", index_col=0, usecols=[0, 1, 5, 8, 9, 10] if False else None)
P = P[P.scope.eq("backbone")]
for a, b in (("T", "NK"), ("B", "Plasma")):
    d = P[P.broad_lineage.eq(a)]
    t = pd.crosstab(d.source, d.pred_lineage.eq(b)); t.columns = [f"pred_{a}_or_other", f"pred_{b}"]; t[f"frac_pred_{b}"] = (t[f"pred_{b}"] / t.sum(1)).round(3)
    print(f"== author {a} -> predicted {b}, backbone, by source"); print(t.to_string())
A = ad.read_h5ad(h5, backed="r"); sym = pd.Series(A.var.gene_symbol.astype(str).to_numpy())
mk = [g for g in ["CD3D", "CD3E", "CD8A", "CD4", "TRDC", "NKG7", "KLRD1", "NCAM1", "FCGR3A", "GZMB", "MS4A1", "CD79A", "JCHAIN", "MZB1"] if g in set(sym)]
cols = [int(np.flatnonzero(sym == g)[0]) for g in mk]
rng = np.random.default_rng(0); out = []
for name, mask in (("authorT_predT", (P.broad_lineage == "T") & (P.pred_lineage == "T")), ("authorT_predNK", (P.broad_lineage == "T") & (P.pred_lineage == "NK")),
                   ("authorNK_predNK", (P.broad_lineage == "NK") & (P.pred_lineage == "NK")), ("authorB_predB", (P.broad_lineage == "B") & (P.pred_lineage == "B")),
                   ("authorB_predPlasma", (P.broad_lineage == "B") & (P.pred_lineage == "Plasma")), ("authorPlasma_predPlasma", (P.broad_lineage == "Plasma") & (P.pred_lineage == "Plasma"))):
    ids = P.index[mask.to_numpy()]; ids = rng.choice(ids, min(len(ids), 20000), replace=False)
    pos = np.sort(A.obs_names.get_indexer(ids)); X = A[pos].to_memory().X[:, cols]
    X = X.toarray() if hasattr(X, "toarray") else X
    out.append(pd.Series((X > 0).mean(0).round(3), index=mk, name=f"{name} (n={len(pos)})"))
print("== fraction of cells with >0 counts"); print(pd.DataFrame(out).to_string())
