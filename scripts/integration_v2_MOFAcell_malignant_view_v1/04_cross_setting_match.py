"""Match main-run factors to factors of the sensitivity fits and of the tme_v1 pilot by weight correlation on shared view::gene features.
   python 04_cross_setting_match.py MAIN_DIR OUT_TSV name=DIR [name=DIR ...]"""
import sys, glob, os
import numpy as np, pandas as pd
def load(d):
    W = [pd.read_csv(f, sep="\t", index_col=0) for f in sorted(glob.glob(f"{d}/weights_*.tsv.gz"))]
    return pd.concat(W)
main = load(sys.argv[1]); out = sys.argv[2]; rows = []
fac_main = pd.read_csv(f"{sys.argv[1]}/factors.tsv", sep="\t", index_col=0)
for arg in sys.argv[3:]:
    name, d = arg.split("=", 1); O = load(d)
    fo = pd.read_csv(f"{d}/factors.tsv", sep="\t", index_col=0) if os.path.exists(f"{d}/factors.tsv") else None
    sh = main.index.intersection(O.index)
    C = np.corrcoef(main.loc[sh].T.values, O.loc[sh].T.values)[:main.shape[1], main.shape[1]:]
    C = pd.DataFrame(C, index=main.columns, columns=O.columns)
    for f in main.columns:
        b = C.loc[f].abs().idxmax()
        rows.append({"setting": name, "factor_main": f, "main_passes": bool(fac_main.loc[f, "passes"]), "best_match": b,
                     "abs_r": round(abs(C.loc[f, b]), 3), "match_passes": (bool(fo.loc[b, "passes"]) if fo is not None else None),
                     "n_shared_features": len(sh)})
T = pd.DataFrame(rows); T.to_csv(out, sep="\t", index=False)
print(T.pivot(index="factor_main", columns="setting", values="abs_r").to_string())
print(T.assign(lab=lambda d: d.best_match + d.match_passes.map({True: "*", False: "", None: ""}).fillna("")).pivot(index="factor_main", columns="setting", values="lab").to_string())
print("CROSS_DONE")
