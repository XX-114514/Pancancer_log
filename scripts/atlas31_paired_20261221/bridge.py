"""Run within atlas31_l3_figures_20261220. Private inputs remain on cluster."""

from pathlib import Path

import pandas as pd

D = Path(__file__).parent


def read(p):
    return pd.read_csv(p, sep="\t", index_col=0)


base = Path("covarnet/main")
meta = read("compose/unit_meta.tsv")
names = read("compose/nodes.tsv").reset_index().set_index("node").l3_name
d = read("../atlas31_l3_identity_v12/naming_v12.tsv").reset_index()
new = pd.Series(d.l3_name.values, index=d.group + ":" + d.cluster.astype(str))
x, y = [read(p / "frequency.tsv").iloc[:, 1:].T for p in [base, D]]
y = y.loc[x.index]
assert x.shape[0] == 1085


def center(z, col="source"):
    return z - z.groupby(meta[col]).transform("mean")


def cor(a, b):
    return a.apply(lambda u: b.corrwith(u)).T


f = read("mofacell/main_K10/factors.tsv")
print("MOFA shared", len(f.index.intersection(x.index)))

v = pd.DataFrame(
    {
        "oldtip": x["EC:1"],
        "newtip": y["EC:4"],
        "oldcaf": x["FibMural:0"] + x["FibMural:2"],
        "newcaf": y["FibMural:0"] + y["FibMural:1"] + y["FibMural:7"],
        "pc": y["FibMural:12"],
        "post": y["FibMural:0"],
        "col": y["FibMural:1"],
        "post7": y["FibMural:7"],
        "pgf": y["EC:10"],
        "cap": y["EC:5"] + y["EC:6"],
        "gja": y["EC:7"],
    }
)
for depth in (20, 50, 100):
    b = v.loc[(meta.EC >= depth) & (meta.FibMural >= depth)]
    t = b.groupby([meta.source, meta.patient]).mean()
    u = t - t.groupby(level=0).transform("mean")
    print(depth, len(t), u.corr().iloc[:, :2].round(3))
    if depth == 20:
        q = b.groupby([meta.oncotree, meta.source, meta.patient]).mean()
        q = q - q.groupby(level=[0, 1]).transform("mean")
        print("cancer-source", q.corr().iloc[2:5, :2].round(3))
        a = b.join(f).groupby([meta.source, meta.patient]).mean()
        a = a - a.groupby(level=0).transform("mean")
        print("MOFA", a.corr().loc[f.columns, v.columns[:5]].round(3))
        for k in ["EC", "FibMural"]:
            w = read("mofacell/main_K10/weights_" + k + ".tsv")
            for i in f.columns:
                print(
                    k, i, ",".join(w[i].abs().nlargest(4).index.str.split("_").str[-1])
                )
        for g, i in [
            ("EC", "EC:1"),
            ("FibMural", "FibMural:0"),
            ("FibMural", "FibMural:2"),
        ]:
            t = pd.read_csv(D / (g + ".csv"), index_col=0).loc[i]
            print(i, t.sum(), t.nlargest(5).to_dict())
