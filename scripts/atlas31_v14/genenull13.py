"""Part B of docs/ATLAS31_V14_CLUSTER13_PREREG_20261223.md: the matched random gene-pair null, BOTH ends matched
separately (G-41), under the same covariates as comm13.py. usage: genenull13.py NEW_BASE OLD_BASE MODULE [N_RANDOM]"""
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd

N = Path(sys.argv[1]); B = Path(sys.argv[2]); MOD = sys.argv[3]
NR = int(sys.argv[4]) if len(sys.argv) > 4 else 2000
C = N/f"comm_{MOD}"
rng = np.random.default_rng(20261223)
rd = lambda f, **k: pd.read_csv(f, sep="\t", **k)
SETS = dict(hb="HBA1 HBA2 HBB",
            ieg="FOS FOSB JUN JUNB JUND EGR1 ATF3 IER2 IER3 DUSP1 ZFP36 NR4A1 KLF6 BTG2 PPP1R15A SOCS3",
            hsp="HSPA1A HSPA1B DNAJB1 HSPH1 HSPE1 HSPD1 HSP90AA1 BAG3")

cd = rd(B/"comm/pb_columns_cluster.tsv")
z = np.load(B/"comm/pb_cluster.npz"); genes = pd.Index(z["genes"]); meas = z["measured"]
E = np.log2(z["counts"]/cd.total_umi.values[:, None]*1e6 + 1).astype(np.float32)
LOGC = np.log10(cd.cells.values.astype(float)); LOGU = np.log10(cd.total_umi.values.astype(float))
act = rd(B/"cluster/assemble/sample_CM_activity.tsv", index_col=0)[MOD]
u = rd(B/"units_private.tsv", index_col=0)
t = rd(C/"association.tsv")
pairs = t.drop_duplicates(["sender", "receiver"])[["sender", "receiver"]].values.tolist()
cols = {n: pd.Series(g.index.values, index=g.unit.values) for n, g in cd.groupby("node")}
lr = rd(B/"comm/cellchatdb.tsv")
split = lambda s: [x for x in str(s).split(",") if x]
inlr = {g for c in ("ligand_subunits", "receptor_subunits") for s in lr[c] for g in split(s)}
LIG = {r.interaction_name: split(r.ligand_subunits)[0] for r in lr.itertuples()}
REC = {r.interaction_name: split(r.receptor_subunits)[0] for r in lr.itertuples()}

covar, cov = None, None
ap = N/"confound/association.tsv"
if ap.exists():
    t0 = rd(ap); t0 = t0[(t0.object == f"cluster:{MOD}") & t0.verdict.isin(["support", "weak"])]
    if len(t0):
        covar = t0.sort_values("rho", key=abs).indicator.iloc[-1]
        zc = np.load(B/"confound/parenchyma.npz"); cg = pd.Index(zc["genes"])
        lb = rd(B/"confound/libraries.tsv", index_col=0)
        v = u[u.lib.map(lb.cells).ge(50)]
        cp = np.log2(zc["counts"][v.lib.values]/lb.umi.values[v.lib.values][:, None]*1e6 + 1)
        M = pd.DataFrame(zc["measured"][v.lib.values], index=v.index, columns=cg)
        s = [x for x in SETS[covar].split() if covar == "hb" or M[x].all()]
        cov = pd.DataFrame(cp, index=v.index, columns=cg)[s].mean(axis=1)
        if covar == "hb":
            cov = cov[M[SETS["hb"].split()].all(axis=1)]
print(MOD, "covariate", covar, "pairs", len(pairs), flush=True)

def unit(v, s):
    v = pd.DataFrame(np.asarray(v, float))
    c = v - v.groupby(np.asarray(s)).transform("mean")
    r = c.rank().values; r = r - r.mean(0)
    n = np.sqrt((r**2).sum(0)); n[n == 0] = np.inf
    return (r/n).astype(np.float32)

def renorm(x):
    n = np.linalg.norm(x, axis=0); return x/np.where(n > 0, n, 1)

def deciles(mean):
    d = pd.qcut(pd.Series(mean).rank(method="first"), 10, labels=False).values
    return d, np.quantile(mean, np.arange(.1, 1, .1))

out = []
for s, r in pairs:
    ix = cols[s].index.intersection(cols[r].index).intersection(act.index)
    if cov is not None:
        ix = ix.intersection(cov.index)
    ix = pd.Index(sorted(set(ix)))
    src = pd.Series(u.source.loc[ix].values, index=ix); ix = src[src.map(src.value_counts()) >= 3].index
    src = u.source.loc[ix]
    cs, cr = cols[s].loc[ix].values, cols[r].loc[ix].values
    ok = np.flatnonzero(meas[cs].all(0) & meas[cr].all(0) & ~np.isin(genes, list(inlr)))
    mS = E[cs][:, ok].mean(0); mR = E[cr][:, ok].mean(0)          # each end, its own distribution
    dS, eS = deciles(mS); dR, eR = deciles(mR)
    poolS = [ok[dS == i] for i in range(10)]; poolR = [ok[dR == i] for i in range(10)]
    real = t[(t.sender == s) & (t.receiver == r)]
    wantS, wantR = [], []
    for row in real.itertuples():
        gl, gr = LIG.get(row.interaction), REC.get(row.interaction)
        vS = E[cs, genes.get_loc(gl)].mean() if gl in genes else mS.mean()
        vR = E[cr, genes.get_loc(gr)].mean() if gr in genes else mR.mean()
        wantS.append(min(int(np.searchsorted(eS, vS)), 9)); wantR.append(min(int(np.searchsorted(eR, vR)), 9))
    pick = rng.choice(len(wantS), NR)
    a = np.array([rng.choice(poolS[wantS[i]]) for i in pick])
    b = np.array([rng.choice(poolR[wantR[i]]) for i in pick])
    sc = np.minimum(E[np.ix_(cs, a)], E[np.ix_(cr, b)])
    keep = sc.std(0) > 0
    RS = unit(sc[:, keep], src)
    A = unit(act.loc[ix].values[:, None], src)[:, 0]
    K = [LOGC[cs], LOGU[cs], LOGC[cr], LOGU[cr]]
    if cov is not None:
        K.append(cov.loc[ix].values)
    K = unit(np.c_[tuple(K)], src)
    Q, _ = np.linalg.qr(K.astype(np.float64)); Q = Q.astype(np.float32)
    RS = renorm(RS - Q @ (Q.T @ RS))
    A = A - Q @ (Q.T @ A); A = A/(np.linalg.norm(A) or 1)
    rho = A @ RS
    out.append(dict(sender=s, receiver=r, units=len(ix), random_pairs=int(keep.sum()),
                    random_median_rho=float(np.median(rho)), random_frac_positive=float((rho > 0).mean()),
                    random_abs_q95=float(np.quantile(np.abs(rho), .95)),
                    lr_median_rho=float(real.rho.median()), lr_frac_positive=float((real.rho > 0).mean()),
                    lr_abs_q95=float(real.rho.abs().quantile(.95))))
    print(out[-1], flush=True)
o = pd.DataFrame(out)
o.round(4).to_csv(C/"gene_null.tsv", sep="\t", index=False)
# module-level verdict of section 5
dmed = float((o.lr_median_rho - o.random_median_rho).median())
q95_not_better = float(o.random_abs_q95.median()) >= float(o.lr_abs_q95.median())
rep = dict(module=MOD, node_pairs=len(o), random_pairs_per_node_pair=NR,
           random_median_rho=round(float(o.random_median_rho.median()), 4),
           lr_median_rho=round(float(o.lr_median_rho.median()), 4),
           median_difference=round(dmed, 4),
           random_abs_q95=round(float(o.random_abs_q95.median()), 4),
           lr_abs_q95=round(float(o.lr_abs_q95.median()), 4),
           pairs_lr_higher_by_002=int(((o.lr_median_rho - o.random_median_rho) >= .02).sum()),
           module_verdict=("no specific information in the ligand-receptor layer"
                           if (dmed < .02 or q95_not_better) else "carries information beyond random gene pairs"))
(C/"gene_null.json").write_text(json.dumps(rep, indent=1))
print(json.dumps(rep, indent=1), flush=True)
