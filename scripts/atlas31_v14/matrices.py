"""P1: composition matrices from the v1.4 master table. usage: matrices.py OUT"""
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd

OUT = Path(sys.argv[1])
x = pd.read_pickle(OUT/"master_v14_private.pkl")
u = pd.read_csv(OUT/"units_private.tsv", sep="\t", index_col=0, dtype=str)
SIZE = dict(identity=50, state=47, cluster=133)


def build(view, keep, unit, thr):
    """frequency (nodes x units), measured mask (groups x units), numerator share per group"""
    y = pd.DataFrame(dict(unit=x[unit].astype(str), group=x.group.astype(str), node=x[view+"_node"].astype(str)))[keep]
    den = y.groupby(["group", "unit"]).size().unstack(fill_value=0)
    y = y[y.node.ne("")]
    owner = y.drop_duplicates(["node", "group"]).set_index("node").group
    assert owner.index.is_unique and len(owner) == SIZE[view]
    num = y.groupby(["node", "unit"]).size().unstack(fill_value=0).reindex(columns=den.columns, fill_value=0)
    owner = owner.loc[num.index]
    ok = den >= thr
    f = num / den.loc[owner.values].where(ok.loc[owner.values]).values
    assert np.nanmax(f.groupby(owner).sum(min_count=1).values) <= 1 + 1e-9
    share = num.groupby(owner).sum().sum(axis=1) / den.sum(axis=1)
    use = ok.any()
    return f.loc[:, use], ok.loc[:, use], den.loc[:, use], owner, share


adm, lib = x.admit, x.l4_main_analysis & x.unit_lib.notna()
designs = dict(identity=("identity", adm, "unit", 20), state=("state", adm, "unit", 20), cluster=("cluster", adm, "unit", 20),
               identity_thr50=("identity", adm, "unit", 50), identity_lib=("identity", lib, "unit_lib", 20))
rep = {}
for name, args in designs.items():
    f, ok, den, owner, share = build(*args)
    d = OUT/name
    d.mkdir()
    z = f.fillna(0)
    assert (z.max(axis=1) > z.min(axis=1)).all()
    empty = int((z.sum() == 0).sum())
    f.to_csv(d/"frequency_na.tsv", sep="\t")
    z.insert(0, "majorCluster", owner)
    z.to_csv(d/"frequency.tsv", sep="\t", index_label="node")
    ok.astype(int).T.to_csv(d/"measured.tsv", sep="\t", index_label="unit")
    den.T.to_csv(d/"denominator.tsv", sep="\t", index_label="unit")
    meta = u.loc[f.columns]
    meta.to_csv(d/"unit_meta.tsv", sep="\t", index_label="unit")
    rep[name] = dict(nodes=len(f), units=f.shape[1], all_zero_units=empty, patients=int(meta.patient.nunique()),
                     sources=int(meta.source.nunique()), oncotree=int(meta.oncotree.nunique()), cells=int(args[1].sum()),
                     mean_measured=round(float(ok.values.mean()), 3), units_per_group=ok.sum(axis=1).to_dict(),
                     node_share={k: round(v, 3) for k, v in share.fillna(0).items()})
(OUT/"designs.json").write_text(json.dumps(rep, indent=1))
print(json.dumps(rep, indent=1)); print("PASS matrices")
