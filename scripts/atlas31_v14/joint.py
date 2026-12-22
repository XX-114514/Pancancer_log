"""Section 5 of the v1.4 prereg: passed modules against passed factors. usage: joint.py BASE
Source-centred Spearman, 5,000 within-source permutations of the factor rows, maxT over all pairs."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

B = Path(sys.argv[1]); N = 5000; rng = np.random.default_rng(20261220)
g = pd.read_csv(B/"mofa/main/PROVISIONAL_mofa_gate.tsv", sep="\t")
Z = pd.read_csv(B/"mofa/main/factors.tsv", sep="\t", index_col=0)[g.factor[g.passes_all_five].tolist()]
A = {}
for d in ("identity", "state", "cluster"):
    t = pd.read_csv(B/d/"gate.tsv", sep="\t", index_col=0)
    a = pd.read_csv(B/d/"assemble/sample_CM_activity.tsv", sep="\t", index_col=0)
    for m in t.index[t.pass_all]:
        A[f"{d}:{m}"] = a[m]
A = pd.DataFrame(A)
if A.empty or Z.empty:
    sys.exit("no joint object")
u = A.dropna().index.intersection(Z.index); A, Z = A.loc[u], Z.loc[u]
src = u.str.split("|").str[0]; code = pd.factorize(src)[0]
print("units", len(u), "sources", len(set(src)), "pairs", A.shape[1]*Z.shape[1])
def ranks(x):
    x = (x - x.groupby(np.asarray(src)).transform("mean")).rank().values
    x = x - x.mean(0); return x/np.sqrt((x**2).sum(0))
RA, RZ = ranks(A), ranks(Z); obs = RA.T @ RZ
null = np.empty((N,)+obs.shape); base = np.argsort(code, kind="stable")
for i in range(N):
    p = np.empty(len(u), int); p[base] = np.lexsort((rng.random(len(u)), code)); null[i] = RA.T @ RZ[p]
mx = np.abs(null).max((1, 2))
w = np.array([(src == s).sum() for s in pd.unique(src)])
out = []
for i, m in enumerate(A):
    for j, f in enumerate(Z):
        signs = [np.sign(np.corrcoef(A.loc[src == s, m].rank(), Z.loc[src == s, f].rank())[0, 1])
                 for s in pd.unique(src) if (src == s).sum() >= 10 and A.loc[src == s, m].nunique() > 1]
        out.append((m, f, obs[i, j], (1+(np.abs(null[:, i, j]) >= abs(obs[i, j])).sum())/(N+1),
                    (1+(mx >= abs(obs[i, j])).sum())/(N+1), int(sum(np.array(signs) == np.sign(obs[i, j]))), len(signs)))
o = pd.DataFrame(out, columns="module factor rho perm_p maxT_p sources_same_sign sources_ge10".split())
(B/"joint").mkdir(exist_ok=True); o.round(5).to_csv(B/"joint/module_factor.tsv", sep="\t", index=False)
print("null max |rho| q95", round(np.quantile(mx, .95), 3)); print(o.round(4).to_string(index=False))
print(pd.DataFrame(ranks(A).T @ ranks(A), index=A.columns, columns=A.columns).round(2).to_string())
