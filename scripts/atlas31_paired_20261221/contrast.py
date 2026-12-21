"""Run within atlas31_l3_figures_20261220. Private inputs remain on cluster."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from sklearn.metrics import adjusted_rand_score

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
boots = {}
for z, n in [(x, names), (y, new)]:

    def get(g, pat, z=z, n=n):
        ix = [
            i for i in z if i.startswith(g + ":") and __import__("re").search(pat, n[i])
        ]
        return z[ix].sum(axis=1).where(meta[g] >= 20)

    a = pd.DataFrame(
        {
            "caf": get("FibMural", "^CAF_POSTN|^CAF_COL11A1"),
            "tip": get("EC", "tip_ESM1"),
            "pc": get("FibMural", "Pericyte_RGS5"),
            "spp": get("MonoMac", "^Macro_SPP1"),
            "tph": get("CD4T", "Tfh_CXCL13"),
            "tex": get("CD8T", "_Tex"),
            "reg": get("CD4T", "_Treg"),
        }
    )
    for i, j in [
        ("caf", "spp"),
        ("caf", "tip"),
        ("tip", "pc"),
        ("tip", "spp"),
        ("pc", "spp"),
        ("tph", "tex"),
        ("reg", "tex"),
    ]:
        b = a[[i, j]].dropna()
        t = b.groupby([meta.source, meta.patient]).mean()
        u = t - t.groupby(level=0).transform("mean")
        h = u.groupby(level=0).apply(lambda w: w.to_numpy().T @ w.to_numpy()).tolist()
        m = np.array(h)

        def pear(v):
            return v[..., 0, 1] / np.sqrt(v[..., 0, 0] * v[..., 1, 1])

        s = m.sum(axis=0)
        boot = pear(
            np.einsum(
                "ij,jkl->ikl",
                np.random.default_rng(42).multinomial(
                    len(m), np.ones(len(m)) / len(m), size=3000
                ),
                m,
            )
        )
        if (i, j) in boots:
            prev, keys = boots[i, j]
            assert t.index.equals(keys)
            print("delta CI", np.quantile(boot - prev, [0.025, 0.975]).round(3))
        boots[i, j] = boot, t.index
        print(
            i,
            j,
            len(t),
            len(m),
            np.round(
                [
                    pear(s),
                    *np.quantile(boot, [0.025, 0.975]),
                    min(pear(s - m)),
                    max(pear(s - m)),
                ],
                3,
            ),
        )
    q = a[["tip", "pc", "spp", "caf"]].dropna()
    zq = q.groupby([meta.source, meta.patient]).mean()
    print(
        "complete",
        len(zq),
        (zq - zq.groupby(level=0).transform("mean")).corr().round(3),
    )
    for i, j in [("tip", "pc"), ("tph", "tex"), ("reg", "tex")]:
        q = a[[i, j]].dropna()
        q = q.groupby([meta.oncotree, meta.source, meta.patient]).mean()
        q = q - q.groupby(level=[0, 1]).transform("mean")
        print("within cancer-source", i, j, q[i].corr(q[j]).round(3))
if not (D / "assemble/sample_CM_activity.tsv").exists():
    sys.exit()
a, b = [read(p / "assemble/sample_CM_activity.tsv").loc[x.index] for p in [base, D]]
r = cor(a, b)
idx = linear_sum_assignment(-r.values)[1]
b = b.iloc[:, idx]
print(r.round(2))
print(
    "dominant agreement,ARI",
    np.mean(a.values.argmax(1) == b.values.argmax(1)),
    adjusted_rand_score(a.values.argmax(1), b.values.argmax(1)),
)
o, p = [
    read(q / "assemble/CM_members_after_author_network_filter.tsv") for q in [base, D]
]
tab = pd.concat([pd.read_csv(t, index_col=0) for t in D.glob("*.csv")]).fillna(0)
for i, j in zip(a, b):
    u = o.loc[[i]].subCluster
    v = p.loc[[j]].subCluster
    inter = tab.reindex(index=u, columns=v, fill_value=0).values.sum()
    union = (
        tab.reindex(index=u).sum().sum() + tab.reindex(columns=v).sum().sum() - inter
    )
    print(
        i,
        j,
        "r,within source,within cancer,IoU",
        np.round(
            [
                a[i].corr(b[j]),
                center(a)[i].corr(center(b)[j]),
                center(a, "oncotree")[i].corr(center(b, "oncotree")[j]),
                inter / union,
            ],
            3,
        ),
    )
    print(" ".join(new[v]))
    fc = center(f.reindex(a.index))
    t = fc.corrwith(center(a)[i])
    w = fc.corrwith(center(b)[j])
    k = t.abs().idxmax()
    print(k, round(t[k], 3), round(w[k], 3), "max delta", round((t - w).abs().max(), 3))
