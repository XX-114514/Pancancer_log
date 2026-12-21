from pathlib import Path

import pandas as pd

P = Path("..")
V = P / "atlas31_l3_identity_v12"
out = Path(__file__).parent


def read(p, **kw):
    return pd.read_csv(p, sep="\t", **kw)


m = pd.read_pickle(P / "atlas31_l3_v1_1_20261220/atlas31_v2e1_l3_v1_1_private.pkl")
m = m.loc[
    m.l3_main_analysis.eq(True) & m.l3_name_v1_1.ne(""),
    ["row", "l3_group", "l3_cluster"],
].set_index("row")
j = read(
    P / "atlas31_l2_fine_20261219/tissue_join_private.tsv.gz",
    usecols=["row", "source", "sample_id", "patient_id"],
    dtype=str,
).dropna()
j.index = j.row.astype(int)
m = m.join((j.source + "|" + j.sample_id).rename("unit"), how="inner")
meta = read("compose/unit_meta.tsv", index_col=0)
old = read("compose/counts.tsv.gz", index_col=0)
frames = []
for g, a in m.groupby("l3_group", observed=True):
    b = pd.read_pickle(V / g / "v12_named_private.pkl").set_index("row").loc[a.index]
    z = pd.crosstab(a.unit, a.l3_cluster.astype(int)).reindex(meta.index, fill_value=0)
    z.columns = [g + ":" + str(i) for i in z.columns]
    assert (z == old[z.columns]).all().all()
    t = pd.crosstab(a.unit, b.l3_cluster.astype(int)).reindex(meta.index, fill_value=0)
    assert (t.sum(axis=1) == meta[g]).all()
    t.columns = [g + ":" + str(i) for i in t.columns]
    frames.append(t.div(meta[g].where(meta[g] >= 20), axis=0).fillna(0))
    a = a.copy()
    a["old"] = g + ":" + a.l3_cluster.astype(int).astype(str)
    a["new"] = g + ":" + b.l3_cluster.astype(int).astype(str)
    pd.crosstab(a.old, a.new).to_csv(out / (g + ".csv"))
f = pd.concat(frames, axis=1).T
f = f.loc[f.max(axis=1) > 0, f.sum() > 0]
print(len(m), f.shape)
f.insert(0, "group", f.index.str.split(":").str[0])
f.to_csv(out / "frequency.tsv", sep="\t")
