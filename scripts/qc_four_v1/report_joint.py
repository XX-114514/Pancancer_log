"""Export aggregate counts only, after joint.py."""
from pathlib import Path
import pandas as pd

out = Path(__file__).resolve().parent
t = pd.read_table(out / "summary.tsv", keep_default_na=False)
assert t.source.nunique() == 72
b = t[t.label_major.eq("B_Plasma") & t.malignancy_call.eq("uncertain")
      & t.scATOMIC_tumour.eq("normal") & t.cnv_call.eq("cnv_positive")].copy()
assert b.n.sum() == 30080
b["depth"] = b.r1_action.eq("keep_flag_low_depth")
v = t[t.node.astype(str).eq("True")]
r = t[t.r1_action.eq("remove_doublet_like")]
p = t[t.cnv_call.isin(["cnv_positive", "cnv_negative"])]
panels = {
    "calls": (t, "malignancy_call scrub"),
    "tiers": (t, "review cell_cnv"),
    "paired": (p, "scATOMIC_tumour cnv_call"),
    "r1_removed": (r, "scrub malignancy_call"),
    "bp": (b, "depth cell_cnv scrub"),
    "bp_sources": (b[b.source.isin(["GSE184362", "GSE131907"])], "source cell_cnv scrub"),
    "nodes": (v, "class8 malignancy_call scrub strict_tme"),
    "stromal": (v[v.class8.eq("Stromal")], "scATOMIC_tumour cnv_call cell_cnv"),
}
for name, (data, fields) in panels.items():
    a = data.groupby(fields.split()).n.sum().reset_index()
    a.to_csv(out / (name + ".tsv"), sep="\t", index=False)
    if name == "nodes":
        print(data.assign(uncertain=data.n * data.malignancy_call.eq("uncertain"),
                          pos=data.n * data.scrub.eq("yes"),
                          unknown=data.n * data.scrub.ne("no") * data.scrub.ne("yes"),
                          strict=data.n * data.strict_tme).groupby("class8")[
                              ["n", "uncertain", "pos", "unknown", "strict"]].sum())
    else:
        print(name, a.to_string(index=False))
for label, cohort in [("R1", t[t.r1_action.str.len().gt(0) & t.r1_action.ne("outside")]),
                      ("B_discord", b), ("R4", v)]:
    print(label, cohort.groupby(["doublet", "scrub"]).n.sum())
print(v.groupby(["malignancy_call", "scrub"]).n.sum())
