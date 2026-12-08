"""Read-only: find which source shards lack key marker genes in the feature alignment tables."""
import sys, glob, os, pandas as pd, numpy as np, zarr
from anndata.io import read_elem
var_dir, dedup, legacy = sys.argv[1:4]
mk = {"CD4": "ENSG00000010610", "CD1C": "ENSG00000158481", "LILRA4": "ENSG00000239961", "RGS5": "ENSG00000143248", "ACKR1": "ENSG00000213088", "CD8A": "ENSG00000153563"}
rows = []
for f in sorted(glob.glob(var_dir + "/*_feature_alignment.tsv.gz")):
    d = pd.read_csv(f, sep="\t", dtype=str, keep_default_na=False)
    name = os.path.basename(f).replace("_feature_alignment.tsv.gz", "")
    r = {"shard": name, "n": len(d), "n_stable": int((d.stable_id != "").sum())}
    for s, e in mk.items():
        h = d[(d.native_feature == s) | (d.native_feature_label == s) | (d.native_feature.str.split(".").str[0] == e) | (d.stable_id == e)]
        r[s] = "absent" if h.empty else "|".join(sorted(set(h.identity_status + ":" + h.stable_id.str[-6:] + ":" + h.unique_stable_id_in_shard)))[:40]
    rows.append(r)
print(pd.DataFrame(rows).to_string(index=False))
v = zarr.open_group(legacy, mode="r")["var"]
idx = pd.Index(np.asarray(read_elem(v[v.attrs["_index"]])).astype(str))
print("legacy var n", len(idx), "cols", [k for k in v.keys()][:12], "example", list(idx[:3]))
for s, e in mk.items():
    print("legacy", s, s in idx, e in idx)
