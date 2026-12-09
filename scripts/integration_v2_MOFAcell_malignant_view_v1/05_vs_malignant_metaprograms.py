"""Factor scores vs unit-level malignant meta-program (Gavish 2023) scores from the T4 run (read-only).
Source-centred Pearson r, within-source permutation p (5,000), BH over all factor x MP pairs.
  python 05_vs_malignant_metaprograms.py RESULT_DIR MP_TABLE OUT_TSV"""
import sys, numpy as np, pandas as pd
RES, MPF, OUT = sys.argv[1:4]
sys.argv = [sys.argv[0], RES, "", "", "", "/dev/null"]
src = open(__file__.replace("05_vs_malignant_metaprograms.py", "03_posthoc.py")).read()
ns = {}; exec(src.split("# A. match")[0].replace("os.makedirs(OUT, exist_ok=True)", ""), ns)
S, fc, perm_assoc, bh = ns["S"], ns["fc"], ns["perm_assoc"], ns["bh"]
T = pd.read_csv(MPF, sep="\t", dtype={"unit_id": str}); T = T.set_index(T.columns[0])
T = T.select_dtypes("number")
rows = []
for mp in T.columns:
    t = perm_assoc(S[fc], T[mp].reindex(S.index), S["source"]); t["mp"] = mp; t["factor"] = t.index; rows.append(t)
A = pd.concat(rows).reset_index(drop=True); A["q_BH"] = bh(A.p_perm); A.round(4).to_csv(OUT, sep="\t", index=False)
pd.set_option("display.width", 250)
print("units with MP scores:", int(S.index.isin(T.index).sum()))
print(A.pivot(index="mp", columns="factor", values="r_source_centred")[fc].round(2).to_string())
for f in ["F9", "F5", "F8", "F7"]:
    d = A[(A.factor == f) & (A.q_BH < 0.05)].sort_values("r_source_centred")
    print(f"-- {f}: BH<0.05 pairs", len(d)); print(d[["mp", "r_source_centred", "p_perm", "q_BH", "n"]].round(4).to_string(index=False))
print("MP_DONE")
