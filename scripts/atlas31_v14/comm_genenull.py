"""POST HOC (added after seeing the CM07 scan): is the pair-wide positive shift specific to ligand-receptor pairs?
Repeats the same scoring with random expression-decile-matched gene pairs that are absent from CellChatDB.
usage: comm_genenull.py BASE MODULE MIN_CELLS [N_RANDOM] [state|cluster]"""
import itertools
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd

B = Path(sys.argv[1]); MOD = sys.argv[2]; MIN = int(sys.argv[3])
NR = int(sys.argv[4]) if len(sys.argv) > 4 else 2000
C = B/f"comm_{MOD}_min{MIN}"
rng = np.random.default_rng(20261223)
rd = lambda f, **k: pd.read_csv(f, sep="\t", **k)
def which_design():
    if len(sys.argv) > 5:
        return sys.argv[5]
    p = [d for d in ("identity", "state", "cluster")
         if MOD in (g := rd(B/d/"gate.tsv", index_col=0)).index and bool(g.pass_all[MOD])]
    assert len(p) == 1, f"{MOD} passes the gates in {p}; name the design explicitly"
    return p[0]
design = which_design()
sfx = ("" if design == "state" else f"_{design}") + ("" if MIN == 20 else f"_min{MIN}")
PB = B/"comm"/f"pb{sfx}.npz"; PBC = B/"comm"/f"pb_columns{sfx}.tsv"

cd = rd(PBC); z = np.load(PB); genes = pd.Index(z["genes"]); meas = z["measured"]
E = np.log2(z["counts"]/cd.total_umi.values[:, None]*1e6 + 1).astype(np.float32)
act = rd(B/f"{design}/assemble/sample_CM_activity.tsv", index_col=0)[MOD]
u = rd(B/"units_private.tsv", index_col=0)
t = rd(C/"association.tsv"); pairs = t.drop_duplicates(["sender", "receiver"])[["sender", "receiver"]].values.tolist()
cols = {n: pd.Series(g.index.values, index=g.unit.values) for n, g in cd.groupby("node")}
lr = rd(B/"comm/cellchatdb.tsv")
split = lambda s: [x for x in str(s).split(",") if x]
inlr = {g for c in ("ligand_subunits", "receptor_subunits") for s in lr[c] for g in split(s)}

def unit(v, s):
    v = pd.DataFrame(np.asarray(v, float))
    c = v - v.groupby(np.asarray(s)).transform("mean")
    r = c.rank().values; r = r - r.mean(0)
    n = np.sqrt((r**2).sum(0)); n[n == 0] = np.inf
    return (r/n).astype(np.float32)

out = []
for s, r in pairs:
    ix = cols[s].index.intersection(cols[r].index).intersection(act.index)
    src = pd.Series(u.source.loc[ix].values, index=ix); ix = src[src.map(src.value_counts()) >= 3].index
    src = u.source.loc[ix]
    cs, cr = cols[s].loc[ix].values, cols[r].loc[ix].values
    ok = np.flatnonzero(meas[cs].all(0) & meas[cr].all(0) & ~np.isin(genes, list(inlr)))
    mean = E[np.r_[cs, cr]][:, ok].mean(0)
    dec = pd.qcut(pd.Series(mean).rank(method="first"), 10, labels=False).values
    real = t[(t.sender == s) & (t.receiver == r)]
    # match the decile distribution of the real interactions' own subunit means
    sub = {g: E[np.r_[cs, cr], genes.get_loc(g)].mean() for g in inlr if g in genes}
    edge = np.quantile(mean, np.arange(.1, 1, .1))
    want = []
    for row in real.itertuples():
        g = split(lr.ligand_subunits[lr.interaction_name.eq(row.interaction).idxmax()])[0]
        want.append(int(np.searchsorted(edge, sub.get(g, mean.mean()))))
    pick = rng.choice(len(want), NR)
    a = np.array([rng.choice(ok[dec == min(want[i], 9)]) for i in pick])
    b = np.array([rng.choice(ok[dec == min(want[i], 9)]) for i in pick])
    sc = np.minimum(E[np.ix_(cs, a)], E[np.ix_(cr, b)])
    keep = sc.std(0) > 0
    rho = unit(act.loc[ix].values[:, None], src)[:, 0] @ unit(sc[:, keep], src)
    out.append(dict(sender=s, receiver=r, units=len(ix), random_pairs=int(keep.sum()),
                    random_median_rho=float(np.median(rho)), random_frac_positive=float((rho > 0).mean()),
                    random_abs_q95=float(np.quantile(np.abs(rho), .95)),
                    lr_median_rho=float(real.rho.median()), lr_frac_positive=float((real.rho > 0).mean()),
                    lr_abs_q95=float(real.rho.abs().quantile(.95))))
    print(out[-1], flush=True)
o = pd.DataFrame(out)
o.round(4).to_csv(C/"POSTHOC_gene_null.tsv", sep="\t", index=False)
print(o.round(3).to_string(index=False))
rep = dict(module=MOD, min_cells=MIN, random_pairs_per_node_pair=NR,
           random_median_rho=round(float(o.random_median_rho.median()), 4),
           lr_median_rho=round(float(o.lr_median_rho.median()), 4),
           random_frac_positive=round(float(o.random_frac_positive.median()), 4),
           lr_frac_positive=round(float(o.lr_frac_positive.median()), 4))
(C/"POSTHOC_gene_null.json").write_text(json.dumps(rep, indent=1))
print(json.dumps(rep, indent=1)); print("PASS comm_genenull")
