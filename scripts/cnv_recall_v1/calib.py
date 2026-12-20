"""Compare recall calls on pilot units with hallmark CNV flags (independent infercnvpy run, audit) and author labels."""
import pandas as pd, numpy as np, glob
R = pd.concat([pd.read_csv(f, sep="\t") for f in glob.glob("pilot_units/*.tsv.gz")])
H = pd.read_pickle("../cnv_audit_20261220/pilot_cells_private.pkl")
H = H[H.grp == "obs"][["cancer", "malignancy_call", "author", "any_hallmark", "all_hallmarks"]]
J = R.set_index("cell_id").join(H, how="inner")
pd.set_option("display.width", 250)
print("joined", len(J), "of", len(R))
print(pd.crosstab([J.cancer, J.call], J.any_hallmark, normalize="index").round(3).join(pd.crosstab([J.cancer, J.call], J.any_hallmark).sum(1).rename("n")))
print(pd.crosstab([J.cancer, J.malignancy_call], J.call))
a = J[J.author != "no_author"]
print(pd.crosstab([a.author], a.call))
print(R.groupby("cluster_signature").size().sort_values(ascending=False).head(25))
