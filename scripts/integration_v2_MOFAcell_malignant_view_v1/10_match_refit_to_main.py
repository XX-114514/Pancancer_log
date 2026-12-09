import sys, glob, numpy as np, pandas as pd
R = sys.argv[1]; pd.set_option("display.width", 250)
def load(d): return {f.split("weights_")[1][:-7]: pd.read_csv(f, sep="\t", index_col=0) for f in sorted(glob.glob(f"{d}/weights_*.tsv.gz"))}
A, B = load(f"{R}/results/main"), load(f"{R}/results/refit_strict_malignant")
r2 = pd.read_csv(f"{R}/results/refit_strict_malignant/r2.tsv", sep="\t", index_col=0)
print(r2.round(3).to_string())
SA = pd.concat(A.values()); SB = pd.concat(B.values()); sh = SA.index.intersection(SB.index)
C = pd.DataFrame(np.corrcoef(SA.loc[sh].T, SB.loc[sh].T)[:10, 10:], index=SA.columns, columns=SB.columns)
print("stacked weight r, main (rows) vs refit (cols), shared features", len(sh)); print(C.round(2).to_string())
b = C.loc["F9"].abs().idxmax(); print("best match for main F9:", b, round(C.loc["F9", b], 3))
for v in A:
    s = A[v].index.intersection(B[v].index)
    r = np.corrcoef(A[v].loc[s, "F9"], B[v].loc[s, b])[0, 1]
    print(f"  {v:11s} n={len(s):4d} r={r:.2f}  R2 refit={r2.loc[v, b]:.3f}")
W = B["malignant"][b]; W.index = [i.split("::", 1)[1] for i in W.index]; sgn = np.sign(C.loc["F9", b])
w = (W * sgn).sort_values(); print("malignant +", ",".join(w.index[::-1][:15])); print("malignant -", ",".join(w.index[:15]))
S1 = pd.read_csv(f"{R}/results/main/samples.tsv", sep="\t", dtype={"sample": str}).set_index("sample")
S2 = pd.read_csv(f"{R}/results/refit_strict_malignant/samples.tsv", sep="\t", dtype={"sample": str}).set_index("sample")
u = S1.index.intersection(S2.index); print("score r on", len(u), "shared units:", round(np.corrcoef(S1.loc[u, "F9"], S2.loc[u, b])[0, 1], 3))
C.round(3).to_csv(f"{R}/results/refit_strict_malignant/weight_match_vs_main.tsv", sep="\t")
