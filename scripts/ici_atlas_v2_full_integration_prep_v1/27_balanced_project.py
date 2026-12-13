#!/usr/bin/env python
"""Source-balanced refit, step 3 (pre-registered 2026-12-14): project every unit onto a draw's W and match to the full fit.

The draw's W is matched one-to-one to the full fit's W by cosine of the node loadings (Hungarian), and the draw's
modules are renamed to the full-fit module they match, so the downstream tables line up across draws. H for ALL units
(not only the ones in the draw) is obtained by non-negative least squares against the frozen scaled matrix, which keeps
the paired and response tests at their original sample size.
usage: 27_balanced_project.py SCALED_ALL_UNITS W_DRAW W_FULL OUT_H OUT_MATCH"""
import sys
import numpy as np, pandas as pd
from scipy.optimize import nnls, linear_sum_assignment

scaled, w_draw, w_full, out_h, out_match = sys.argv[1:6]
X = pd.read_csv(scaled, sep="\t", index_col=0)
Wd = pd.read_csv(w_draw, sep="\t", index_col=0)
Wf = pd.read_csv(w_full, sep="\t", index_col=0)
Wf = Wf.loc[[i for i in Wf.index if i in Wd.index]]
assert list(Wd.index) == list(X.index), "W rows must be the scaled matrix's nodes"

def unit(M):
    A = M.to_numpy(dtype=float)
    return A / np.maximum(np.linalg.norm(A, axis=0, keepdims=True), 1e-300)

C = unit(Wf.loc[Wd.index]).T @ unit(Wd)                                    # full modules x draw modules
r, c = linear_sum_assignment(-C)
match = pd.DataFrame({"full": Wf.columns[r], "draw": Wd.columns[c], "cosine": C[r, c]})
match.to_csv(out_match, sep="\t", index=False)

A = Wd.to_numpy(dtype=float)
H = np.column_stack([nnls(A, X[u].to_numpy(dtype=float))[0] for u in X.columns])
H = pd.DataFrame(H, index=Wd.columns, columns=X.columns)
H = H.loc[match.draw.to_numpy()]
H.index = match.full.to_numpy()
H = H.loc[sorted(H.index)]
H.to_csv(out_h, sep="\t")
print("matched cosine", " ".join(f"{a}->{b}:{v:.3f}" for a, b, v in match.itertuples(index=False)))
