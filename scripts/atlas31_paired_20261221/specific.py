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

for depth in [20, 50, 100]:
    b = v.loc[(meta.EC >= depth) & (meta.FibMural >= depth)].copy()
    ec = meta.loc[b.index, "EC"]
    fm = meta.loc[b.index, "FibMural"]

    def ratio(a, b, n):
        return np.log((a * n + 0.5) / (b * n + 0.5))

    b["pgh"] = b.newtip + b.gja
    b["ecbalance"] = ratio(b.pgh, b.pgf, ec)
    b["stbalance"] = ratio(b.post, b.pc, fm)
    b["restbalance"] = ratio(b.newcaf, b.pc, fm)
    b["oldpc"] = x["FibMural:15"]
    b["oldbal"] = ratio(b.oldcaf, b.oldpc, fm)
    b["ns"] = (b.pgh + b.pgf) * ec
    b["nf"] = b.post * fm + b.pc * fm

    def stats(q, group, depth=depth):
        t = q.groupby(group).mean()
        u = t - t.groupby(level=list(range(len(group) - 1))).transform("mean")
        h = np.stack([w.values.T @ w.values for _, w in u.groupby(level=0)])
        rng = np.random.default_rng(247)
        s = h.sum(axis=0)
        m = np.einsum(
            "ij,jkl->ikl",
            rng.multinomial(len(h), np.repeat(1 / len(h), len(h)), 3000),
            h,
        )

        def r(i, j):
            a, b = t.columns.get_loc(i), t.columns.get_loc(j)
            z = np.concatenate((s[None], m, s - h))
            return z[:, a, b] / np.sqrt(z[:, a, a] * z[:, b, b])

        def show(name, a):
            print(
                name,
                np.round(
                    [
                        a[0],
                        *np.quantile(a[1:3001], [0.025, 0.975]),
                        a[3001:].min(),
                        a[3001:].max(),
                    ],
                    3,
                ),
            )

        print("n", len(t), len(h))
        show("balance", r("ecbalance", "stbalance"))
        show("pooled", r("ecbalance", "restbalance"))
        show("pc_diff", r("pc", "pgh") - r("pc", "pgf"))
        if depth == 20:
            for i in ["post", "pc", "newcaf"]:
                for j in ["newtip", "gja", "pgf", "pgh"]:
                    show(i + j, r(i, j))
            show(
                "contrast",
                r("pc", "pgh")
                - r("pc", "pgf")
                - r("newcaf", "pgh")
                + r("newcaf", "pgf"),
            )
            show("oldbal", r("ecbalance", "oldbal"))
            show("F5", r("ecbalance", "Factor5"))
            show("F6", r("ecbalance", "Factor6"))

    stats(b.join(f), [meta.source, meta.patient])
    if depth == 20:
        stats(b.join(f), [meta.source, meta.oncotree, meta.patient])
        stats(b[(b.ns >= 10) & (b.nf >= 10)].join(f), [meta.source, meta.patient])
