"""Run from WEHI migration root. All per-cell outputs stay on the server."""
from pathlib import Path
import pandas as pd
import numpy as np

root = Path("w2o_records_tree")
out = Path(__file__).resolve().parent
files = sorted((root / "malignancy_v1").glob("*.tsv.gz"))
assert len(files) == 72


def labels(pattern, cols):
    path, = Path(".").glob(pattern)
    return pd.read_csv(path, sep="\t", usecols=["cell_id", *cols], dtype=str,
                       keep_default_na=False).set_index("cell_id", verify_integrity=True)


def flag(s):
    f = s.astype(str).str.lower().map({"true": "yes", "false": "no", "1.0": "yes",
                                      "0.0": "no", "1": "yes", "0": "no"})
    assert not (s.notna() & f.isna()).any()
    return f.fillna("unknown")


r = labels("w2o_annotation_r2_tree/tme_v1/annotation_v2/lineage_r2/cell_labels_r2.tsv.gz",
           ["label_major", "r1_action"])
v = labels("w2o_annotation_r4*/annotation/cell_labels_r4.tsv.gz", ["class8", "is_node"])
parts = []
for path in files:
    m = pd.read_table(path, low_memory=False, index_col="cell_id")
    if "cnv_corr_threshold" not in m:
        m["cnv_corr_threshold"] = np.nan
    s = pd.read_table(root / "tme_v1/annotation_v2/doublets" / path.name, low_memory=False,
                      index_col="cell_id")
    assert m.index.is_unique and s.index.is_unique and s.index.isin(m.index).all()
    assert (s.unit_id == m.unit_id.loc[s.index]).all()
    x = m[["malignancy_call", "malignancy_rule", "scATOMIC_tumour", "cnv_call"]].copy()
    x["source"] = path.name.split(".tsv")[0]
    x["cell_cnv"] = flag(m.cnv_cell_positive).where(
        m[["cnv_score","cnv_corr","cnv_threshold","cnv_corr_threshold"]].notna().all(axis=1),
        "unknown")
    x["scrub"] = flag(s.scrublet_predicted).where(s.doublet_score.notna(), "unknown")
    x["scrub"] = x.scrub.fillna("outside")
    x = pd.concat([x, r.reindex(x.index), v.reindex(x.index)], axis=1).fillna("outside")
    x["node"] = x.pop("is_node")
    x["doublet"] = np.select(
        [x.r1_action.eq("remove_doublet_like") & x.scrub.eq("yes"),
         x.r1_action.eq("remove_doublet_like"), x.scrub.eq("yes")],
        ["dual", "cluster", "scrub_review"], "no_flag")
    x["review"] = np.select(
        [x.malignancy_call.eq("malignant") & x.scATOMIC_tumour.eq("tumour") & x.cell_cnv.eq("yes"),
         x.malignancy_call.eq("malignant"),
         x.malignancy_call.eq("uncertain") & x.cnv_call.eq("cnv_positive") & x.cell_cnv.eq("yes"),
         x.malignancy_call.eq("uncertain"),
         x.cnv_call.eq("cnv_negative") & x.cell_cnv.eq("yes")],
        ["supported_malignant", "malignant_review", "uncertain_cell_support",
         "uncertain_other", "negative_cluster_cell_positive"], "unchanged")
    x["strict_tme"] = (x.node.eq("True") & x.malignancy_call.eq("non_malignant")
                       & x.doublet.eq("no_flag") & x.scrub.eq("no"))
    parts.append(x.groupby(list(x.columns), dropna=False).size().reset_index(name="n"))
    x.to_csv(out / path.name, sep="\t", compression={"method": "gzip", "compresslevel": 1})
    print(path.name, len(x), flush=True)
t = pd.concat(parts, ignore_index=True)
t.to_csv(out / "summary.tsv", sep="\t", index=False)
assert t.loc[t.label_major.eq("B_Plasma"), "n"].sum() == 313252
assert t.loc[t.node.ne("outside"), "n"].sum() == len(v)
