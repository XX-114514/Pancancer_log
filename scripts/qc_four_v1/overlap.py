"""Run from migration root with zarr 2 and pandas. Keep sample tables private."""
from pathlib import Path
import pandas as pd
import zarr

out = Path("annotation1_overlap_20261217")
out.mkdir(exist_ok=True)
o = zarr.open_group("zarr/tme_v1.zarr/obs", mode="r")


def read(key):
    x = o[key]
    if isinstance(x, zarr.Group):
        return pd.Categorical.from_codes(x["codes"][:], x["categories"][:])
    return x[:]


labels = "w2o_annotation_r2_tree/tme_v1/annotation_v2/lineage_r2/cell_labels_r2.tsv.gz"
d = pd.read_csv(labels, sep="\t", usecols=["cell_id", "label_major", "r1_action"],
                dtype=str, keep_default_na=False).set_index("cell_id", verify_integrity=True)
d = d[d.label_major == "B_Plasma"].copy()
ids = pd.Index(read("cell_id"))
idx = ids.get_indexer(d.index)
if (idx < 0).any() or (d.r1_action == "").any():
    raise ValueError("Incomplete label or ID coverage")
for key in ["source", "sample_id", "malignancy_call", "malig_scATOMIC_tumour", "malig_cnv_call"]:
    d[key] = read(key)[idx]
d["low"] = d.r1_action.eq("keep_flag_low_depth")
d["discord"] = (d.malignancy_call.eq("uncertain") & d.malig_scATOMIC_tumour.eq("normal")
                & d.malig_cnv_call.eq("cnv_positive"))
d["both"] = d.low & d.discord
totals = (len(d), d.low.sum(), d.discord.sum(), d.both.sum())
print(totals, flush=True)
if totals[:3] != (313252, 103855, 30080):
    raise ValueError("R1 baseline mismatch")
for keys in [["source"], ["source", "sample_id"]]:
    t = d.groupby(keys, observed=True, dropna=False).agg(
        n=("low", "size"), low=("low", "sum"), discord=("discord", "sum"), both=("both", "sum"))
    if t.n.sum() != len(d):
        raise ValueError("Missing strata")
    t["expected"] = t.low * t.discord / t.n
    a, b, c = t.both, t.low - t.both, t.discord - t.both
    e = t.n - a - b - c
    informative = (a * e + b * c) > 0
    print(keys, len(t), informative.sum(), t.expected.sum(),
          (a * e / t.n).sum() / (b * c / t.n).sum(),
          (a * e > b * c).sum(), t.index.to_frame(index=False).isna().sum())
    t.sort_values("discord", ascending=False).to_csv(out / (keys[-1] + ".tsv"), sep="\t")
