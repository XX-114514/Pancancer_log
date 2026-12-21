"""Two v13 sensitivity inputs with fixed lineage denominators."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd


def variants(x, f):
    x = x.set_index(x.group + ":" + x.cluster.astype(str), verify_integrity=True)
    if not f.index.is_unique or set(f.index) != set(x.index):
        raise ValueError("unpaired clusters")
    x = x.loc[f.index]
    z = f.drop(columns="group")
    if not x.group.equals(f.group) or not np.isfinite(z.values).all() or (z < 0).any().any():
        raise ValueError("invalid frequencies")
    s = x.state.fillna("").str.strip()
    keys = (x.group + ":state_" + s).where(~s.isin(["", "-"]) & ~s.str.contains("?", regex=False), x.index)
    state = z.groupby(keys, sort=False).sum()
    state.insert(0, "group", state.index.str.split(":").str[0])
    np.testing.assert_allclose(state.groupby("group").sum(), f.groupby("group").sum())
    review = x.needs_review.astype(str).str.lower()
    if not review.isin(["true", "false"]).all():
        raise ValueError("unknown review flag")
    return {"state": state, "ab": f.loc[x.grade.isin(["A", "B"]) & review.eq("false")]}


if __name__ == "__main__":
    v, p, d = map(Path, sys.argv[1:])
    for name, frame in variants(pd.read_table(v/"naming_v13.tsv"),
                                pd.read_table(p/"frequency.tsv", index_col=0)).items():
        (d/name).mkdir()
        print(name, frame.shape, (frame.iloc[:, 1:].sum() == 0).sum())
        frame.to_csv(d/name/"frequency.tsv", sep="\t", index_label="")
