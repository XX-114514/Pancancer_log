"""DIALOGUE leave-one-source-out comparison (pre-registered 2026-12-11).
Match each refit MCP to a full-fit MCP by sample scores (mean over views of Spearman on all scored units, sign allowed, Hungarian),
report up-gene Jaccard, and the held-out source's own main-contrast paired test (BH over its rows), oriented to the full fit.
usage: 25_dialogue_loo_compare.py FULL_DIR LOO_ROOT OUT   (FULL_DIR and each LOO_ROOT/minus_<src> hold mcp_genes.tsv and tests/)"""
import sys, os, glob, numpy as np, pandas as pd
from scipy.optimize import linear_sum_assignment
from statsmodels.stats.multitest import multipletests
full, root, out = sys.argv[1:4]; os.makedirs(out, exist_ok=True)
VIEWS = ["CD8T", "CD4T", "Myeloid", "Fibroblast"]
def load(d):
    return (pd.read_csv(f"{d}/tests/sample_scores.tsv", sep="\t", index_col=0), pd.read_csv(f"{d}/mcp_genes.tsv", sep="\t"),
            pd.read_csv(f"{d}/tests/paired_change.tsv", sep="\t"))
FA, FG, FP = load(full); fm = sorted({r.split("|")[0] for r in FA.index})
match_rows, held_rows = [], []
for d in sorted(glob.glob(f"{root}/minus_*")):
    src = os.path.basename(d).replace("minus_", "")
    if not os.path.exists(f"{d}/tests/paired_change.tsv"): print("missing", d); continue
    LA, LG, LP = load(d); lm = sorted({r.split("|")[0] for r in LA.index})
    C = np.zeros((len(fm), len(lm)))
    for i, a in enumerate(fm):
        for j, b in enumerate(lm):
            rs = []
            for v in VIEWS:
                x, y = f"{a}|{v}", f"{b}|{v}"
                if x in FA.index and y in LA.index:
                    z = pd.concat([FA.loc[x], LA.loc[y]], axis=1).dropna()
                    if len(z) >= 10: rs.append(z.corr("spearman").iat[0, 1])
            C[i, j] = np.mean(rs) if rs else 0.0
    ri, ci = linear_sum_assignment(-np.abs(C))
    for i, j in zip(ri, ci):
        a, b, rho = fm[i], lm[j], C[i, j]; sgn = np.sign(rho) or 1.0
        jac = []
        for v in VIEWS:
            A = set(FG.gene[(FG.mcp == a) & (FG.view == v) & (FG.direction == "up")])
            B = set(LG.gene[(LG.mcp == b) & (LG.view == v) & (LG.direction == ("up" if sgn > 0 else "down"))])
            if A | B: jac.append(len(A & B) / len(A | B))
        match_rows.append(dict(left_out=src, full_mcp=a, loo_mcp=b, sign=int(sgn), mean_rho=rho, up_jaccard=np.mean(jac)))
        # held-out source: per-source main-contrast test of the matched refit program, oriented to the full fit
        for v in VIEWS:
            r = LP[(LP.contrast == "main") & (LP.source == src) & (LP.row == f"{b}|{v}")]
            f = FP[(FP.contrast == "main") & (FP.source == src) & (FP.row == f"{a}|{v}")]
            if len(r):
                held_rows.append(dict(left_out=src, full_row=f"{a}|{v}", loo_row=f"{b}|{v}", patients=int(r.patients.iat[0]),
                                      loo_delta_oriented=sgn * r.mean_delta.iat[0], perm_p=r.perm_p.iat[0],
                                      full_fit_delta_same_source=f.mean_delta.iat[0] if len(f) else np.nan,
                                      full_fit_p_same_source=f.perm_p.iat[0] if len(f) else np.nan))
M = pd.DataFrame(match_rows); M.to_csv(f"{out}/loo_matching.tsv", sep="\t", index=False)
H = pd.DataFrame(held_rows)
if len(H):
    H = H[np.isfinite(H.perm_p)].copy()
    for s, g in H.groupby("left_out"): H.loc[g.index, "bh_q_within_source"] = multipletests(g.perm_p, method="fdr_bh")[1]
    H["held_out_replicates"] = (H.perm_p < .05) & (np.sign(H.loo_delta_oriented) == np.sign(H.full_fit_delta_same_source))
H.to_csv(f"{out}/held_out_tests.tsv", sep="\t", index=False)
st = M.groupby("full_mcp").agg(min_abs_rho=("mean_rho", lambda x: np.abs(x).min()), mean_jaccard=("up_jaccard", "mean"), fits=("left_out", "size"))
st["stable"] = (st.min_abs_rho >= .7) & (st.fits == M.left_out.nunique()); st.to_csv(f"{out}/stability.tsv", sep="\t")
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 200)
print(M.round(3).to_string()); print(st.round(3).to_string())
if len(H): print(H.sort_values(["left_out", "perm_p"]).round(4).to_string())
