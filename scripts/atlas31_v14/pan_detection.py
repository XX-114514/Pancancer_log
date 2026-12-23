"""Post hoc diagnostics for HYPO, run in a fresh private output directory."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from panpairs import evaluate, holm

base, out = map(Path, sys.argv[1:])
d = base/"state"
meta = pd.read_table(d/"unit_meta.tsv", dtype=str, keep_default_na=False, index_col=0)
groups = ["MonoMac","FibMural"]
den = pd.read_table(d/"denominator.tsv", index_col=0)[groups]
den = den.loc[den.min(axis=1)>=20]
t = meta.loc[den.index, ["patient","source","oncotree","site"]].copy()
t["depth"] = den.min(axis=1)
freq = pd.read_table(d/"frequency_na.tsv", index_col=0).T.loc[t.index]


def counts(name):
    f = freq[[g+"_"+name for g in groups]].to_numpy()
    assert np.isfinite(f).all() and (f>=0).all() and (f<=1).all()
    n = f*den.to_numpy()
    np.testing.assert_allclose(n, n.round(), atol=1e-7, rtol=0)
    return n.round().astype(int)


n = counts("Hypoxia")
total = den.to_numpy()
frac = n/total
scores = {
    "remove_00": np.where(n.max(1)[:,None]>0, frac, np.nan),
    "both_present": np.where(n.min(1)[:,None]>0, frac, np.nan),
    "detect20": hypergeom.sf(0,total,n,20),
    "vs_infl": np.log((n+.5)/(counts("Inflammation")+.5)),
    "vs_isg": np.log((n+.5)/(counts("ISG")+.5))
}
t[["x","y"]] = frac
z = t.groupby(["oncotree","source","patient"])[["x","y"]].mean()
z = z.groupby(level=[0,1]).filter(lambda g: len(g)>=5 and g.nunique().min()>1)
z = z.groupby(level=0).filter(lambda g: len(g)>=15)
assert len(z)==375 and z.index.get_level_values(0).nunique()==12
labels = 2*(z.x>0).astype(int)+(z.y>0).astype(int)
support = labels.value_counts().reindex(range(4), fill_value=0)
support.index = ["neither","fib_only","myeloid_only","both"]
support.rename("n").to_csv(out/"support.tsv", sep="\t", index_label="observed")
rows, details = [], []
for i,(name,values) in enumerate(scores.items()):
    t[["x","y"]] = values
    row, detail = evaluate(t,"main",20261301+i)
    rows.append(dict(test=name, **row))
    details.extend(dict(test=name, **r) for r in detail)
res = pd.DataFrame(rows)
res["holm"] = holm(res.p)
for key, table in [("detection",res),("detection_codes",pd.DataFrame(details))]:
    table.to_csv(out/(key+".tsv"),sep="\t",index=False,float_format="%.6f",na_rep="NA")
