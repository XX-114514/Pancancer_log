"""Relabel rerun (2026-12-12): match new CoVarNet modules to the old-label pilot modules.
For each pair (old export, new export): cosine of node loadings W (shared nodes) and Spearman of unit activity H (shared units),
one-to-one by Hungarian on cosine. usage: 18_relabel_compare.py OLD_EXPORT NEW_EXPORT OUT_TSV"""
import sys, numpy as np, pandas as pd
from scipy.optimize import linear_sum_assignment
old, new, out = sys.argv[1:4]
def ld(d):
    W = pd.read_csv(f"{d}/W.tsv", sep="\t", index_col=0); H = pd.read_csv(f"{d}/H.tsv", sep="\t", index_col=0); H = H / H.sum(0); return W, H
Wo, Ho = ld(old); Wn, Hn = ld(new)
nodes = Wo.index.intersection(Wn.index); units = Ho.columns.intersection(Hn.columns)
A = Wo.loc[nodes]; B = Wn.loc[nodes]
cos = pd.DataFrame((A / np.linalg.norm(A, axis=0)).T.to_numpy() @ (B / np.linalg.norm(B, axis=0)).to_numpy(), index=Wo.columns, columns=Wn.columns)
r, c = linear_sum_assignment(-cos.to_numpy()); rows = []
for i, j in zip(r, c):
    a, b = cos.index[i], cos.columns[j]
    rows.append(dict(old=a, new=b, cosine_W=cos.iat[i, j], spearman_H=pd.concat([Ho.loc[a, units], Hn.loc[b, units]], axis=1).corr("spearman").iat[0, 1],
                     top_nodes_new=",".join(B[b].sort_values(ascending=False).index[:6])))
M = pd.DataFrame(rows); M.to_csv(out, sep="\t", index=False)
print(f"shared nodes {len(nodes)}/{len(Wo)} old, {len(Wn)} new; shared units {len(units)}/{Ho.shape[1]} old, {Hn.shape[1]} new")
pd.set_option("display.width", 250); print(M.round(3).to_string())
