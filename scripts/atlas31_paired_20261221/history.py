"""Run within atlas31_l3_figures_20261220. Private inputs remain on cluster."""

from pathlib import Path

import numpy as np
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
    b = v.loc[(meta.EC >= depth) & (meta.FibMural >= depth)].copy()
    for version, ec1, ec2, pc, caf in [
        ("v11", b.oldtip, x["EC:3"], x["FibMural:15"], b.oldcaf),
        ("v12", b.newtip + b.gja, b.pgf, b.pc, b.newcaf),
    ]:
        for off in [0.1, 0.5, 1]:
            q = pd.DataFrame(index=b.index)
            q["endo"] = np.log((ec1 * meta.EC + off) / (ec2 * meta.EC + off))
            q["mural"] = np.log(
                (pc * meta.FibMural + off) / (caf * meta.FibMural + off)
            )
            q["EC"] = np.log(meta.loc[b.index, "EC"])
            q["FM"] = np.log(meta.loc[b.index, "FibMural"])
            t = q.groupby([meta.source, meta.oncotree, meta.patient]).mean()
            u = t - t.groupby(level=[0, 1]).transform("mean")
            z = u.values[:, :2]
            w = u.values[:, 2:]
            a = z - w @ np.linalg.lstsq(w, z, rcond=None)[0]
            print(
                depth,
                version,
                off,
                len(t),
                "raw,adj",
                round(np.corrcoef(z.T)[0, 1], 3),
                round(np.corrcoef(a.T)[0, 1], 3),
            )
            if depth == 20 and off == 0.5:
                h = [
                    np.corrcoef(g.values[:, :2].T)[0, 1]
                    for _, g in u.groupby(level=1)
                    if len(g) >= 10 and g.endo.std() > 0 and g.mural.std() > 0
                ]
                print(
                    "cancers >=10",
                    len(h),
                    sum(r > 0 for r in h),
                    np.round(np.median(h), 3),
                )
                print(
                    "leave-cancer-out",
                    np.round(
                        np.percentile(
                            [
                                np.corrcoef(u.drop(k, level=1).values[:, :2].T)[0, 1]
                                for k in u.index.get_level_values(1).unique()
                            ],
                            [0, 100],
                        ),
                        3,
                    ),
                )
