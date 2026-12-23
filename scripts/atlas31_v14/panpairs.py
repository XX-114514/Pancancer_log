"""Conditional reanalysis of v1.4 frequencies. Outputs contain aggregates only."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import rankdata

PAIRS = [
    ("ISG_MC8", "MonoMac_ISG", "CD8T_ISG"),
    ("ISG_MF", "MonoMac_ISG", "FibMural_ISG"),
    ("ISG_ME", "MonoMac_ISG", "EC_ISG"),
    ("ISG_C8F", "CD8T_ISG", "FibMural_ISG"),
    ("INFL", "MonoMac_Inflammation", "FibMural_Inflammation"),
    ("HYPO", "MonoMac_Hypoxia", "FibMural_Hypoxia"),
    ("CYCLE", "CD4T_Cycling", "CD8T_Cycling"),
    ("CX_HAV", "CD4T_TfhTphLike_CXCL13", "CD8T_TexLike_HAVCR2"),
    ("CX_CHI", "CD4T_TfhTphLike_CXCL13", "MonoMac_LAMLike_CHIT1"),
    ("REG_MCM", "CD4T_Treg_TNFRSF9", "CD8T_Cycling_MCM2"),
]
MODES = ["main", "primary", "depth50", "multi", "one"]


def holm(p):
    order = np.argsort(p)
    adj = np.maximum.accumulate(np.array(p)[order] * np.arange(len(p), 0, -1))
    return np.minimum(1, adj[np.argsort(order)])


def normalized(v):
    r = rankdata(v)
    r -= r.mean()
    return r / np.linalg.norm(r)


def strata(t, mode):
    z = t.loc[t.depth >= (50 if mode == "depth50" else 20)].dropna(subset=["x", "y"])
    if mode == "primary":
        z = z[z.site == "primary_organ_site"]
    keys = ["oncotree", "source", "patient"]
    if mode == "one":
        z = z.sort_index().sort_values("depth", ascending=False, kind="stable").drop_duplicates(keys)
    z = z.groupby(keys, as_index=False)[["x", "y"]].mean()
    groups = {}
    for (c, s), g in z.groupby(keys[:2]):
        if len(g) >= 5 and min(g.x.nunique(), g.y.nunique()) > 1:
            groups.setdefault(c, []).append((s, normalized(g.x), normalized(g.y)))
    return {c: a for c, a in groups.items() if len(a) >= (2 if mode == "multi" else 1)
            and sum(len(x) for _, x, _ in a) >= 15}


def evaluate(t, mode, seed):
    groups = strata(t, mode)
    rng = np.random.default_rng(seed)
    null = np.zeros(9999)
    detail, by_source = [], {}
    for c, layers in groups.items():
        n = sum(len(x) for _, x, _ in layers)
        score = 0.
        for s, x, y in layers:
            w = (len(x)-1) / (n-len(layers))
            score += w * (x @ y)
            by_source[s] = by_source.get(s, 0) + len(x)
            if mode == "main":
                perm = rng.permuted(np.broadcast_to(y, (len(null), len(y))), axis=1)
                null += (w / len(groups)) * (perm @ x)
        detail.append(dict(code=c, n=n, sources=len(layers), rho=score,
                           largest=max(len(x) for _, x, _ in layers)/n))
    k = len(groups)
    total = sum(by_source.values())
    rs = np.array([i["rho"] for i in detail])
    avg = rs.mean() if k else np.nan
    loo = (rs.sum() - rs)/(k-1) if k > 1 else np.array([np.nan])
    row = dict(codes=k, n=total, sources=len(by_source), largest=max(by_source.values())/total if k else np.nan,
               positive=int((rs>1e-12).sum()), mean=avg, omit_min=loo.min(), omit_max=loo.max())
    if mode == "main":
        row["p"] = (1+np.sum(np.abs(null) >= abs(avg)-1e-12))/10000 if k else 1.
    return row, detail


def run(base, out):
    def read(path):
        z = pd.read_table(path, dtype=str, keep_default_na=False, index_col=0)
        assert z.index.is_unique and z.columns.is_unique
        return z

    rows, details = [], []
    for i, (label, left, right) in enumerate(PAIRS):
        d = base / ("state" if i < 7 else "cluster")
        meta = read(d/"unit_meta.tsv")
        assert len(meta) == 1084 and (meta[["patient", "source", "oncotree"]] != "").all().all()
        den = read(d/"denominator.tsv").astype(int)
        freq = read(d/"frequency_na.tsv").T.replace("", np.nan).astype(float)
        assert set(freq.index) == set(den.index) == set(meta.index)
        t = meta[["source", "patient", "oncotree", "site"]].copy()
        cols = [node.split("_")[0] for node in (left, right)]
        t["depth"] = den[cols].min(axis=1)
        t["x"], t["y"] = freq[left], freq[right]
        assert (t[["x","y"]].notna().all(axis=1) == (t.depth >= 20)).all()
        for mode in MODES:
            row, cells = evaluate(t, mode, 20261223+i)
            rows.append(dict(pair=label, mode=mode, **row))
            details.extend(dict(pair=label, mode=mode, **cell) for cell in cells)
    df = pd.DataFrame(rows)
    main = df[df["mode"] == "main"].copy()
    main["holm"] = holm(main.p)
    good = df.groupby("pair").apply(lambda a: bool(((a.codes>=3) & (a["mean"]>0)).all()))
    main["priority"] = ((main.holm < .05) & (main.codes >= 5) &
                        (main.positive >= .75*main.codes) & (main.omit_min>0) & main.pair.map(good))
    for name, frame in [("primary",main),("branches",df.drop(columns="p")),("cancers",pd.DataFrame(details))]:
        frame.to_csv(out/(name+".tsv"), index=False, sep="\t", float_format="%.6f", na_rep="NA")


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
