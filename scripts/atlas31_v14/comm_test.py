"""CM03 communication tests of docs/ATLAS31_V14_CM03_COMMUNICATION_PREREG_20261223.md. usage: comm_test.py BASE"""
import itertools
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd

B = Path(sys.argv[1]); C = B/"comm"; N = 5000; NCTRL = 200
rng = np.random.default_rng(20261223)
rd = lambda f, **k: pd.read_csv(f, sep="\t", **k)
MINU, MINS = 30, 5
SETS = dict(hb="HBA1 HBA2 HBB", platelet="PPBP PF4",
            ieg="FOS FOSB JUN JUNB JUND EGR1 ATF3 IER2 IER3 DUSP1 ZFP36 NR4A1 KLF6 BTG2 PPP1R15A SOCS3",
            hsp="HSPA1A HSPA1B DNAJB1 HSPH1 HSPE1 HSPD1 HSP90AA1 BAG3")

# ---- inputs -----------------------------------------------------------------
cd = rd(C/"pb_columns.tsv")
z = np.load(C/"pb.npz"); genes = pd.Index(z["genes"]); meas = z["measured"]
E = np.log2(z["counts"]/cd.total_umi.values[:, None]*1e6 + 1).astype(np.float32)
act = rd(B/"state/assemble/sample_CM_activity.tsv", index_col=0)["CM03"]
u = rd(B/"units_private.tsv", index_col=0)
mem = rd(B/"state/members.tsv"); mem = mem[mem.cm == "CM03"]
nodes = mem.subCluster[mem.weight >= .01].tolist()
other = sorted(set(cd.node) - set(mem.subCluster))
lineage = cd.drop_duplicates("node").set_index("node").lineage
ambient = {k: set(v) for k, v in json.loads((B/"mofa_input/ambient_genes.json").read_text()).items()}

lr = rd(C/"cellchatdb.tsv")
split = lambda s: [x for x in str(s).split(",") if x]
lr["L"] = lr.ligand_subunits.map(split); lr["R"] = lr.receptor_subunits.map(split)
inside = lambda g: all(x in genes for x in g)
lr = lr[lr.L.map(inside) & lr.R.map(inside)].reset_index(drop=True)
gi = {g: genes.get_loc(g) for g in {x for c in ("L", "R") for g in lr[c] for x in g}}
print("nodes", len(nodes), "other nodes", len(other), "interactions in gene space", len(lr), "of", len(rd(C/"cellchatdb.tsv")))

# per node: unit -> column index
cols = {n: pd.Series(g.index.values, index=g.unit.values) for n, g in cd.groupby("node")}

# ---- confound covariate, decided by the 12-22 rules --------------------------
covar = None
ap = C.parent/"confound/association.tsv"
if ap.exists():
    t = rd(ap); t = t[(t.object == "state:CM03") & t.verdict.isin(["support", "weak"])]
    if len(t):
        covar = t.sort_values("rho", key=abs).indicator.iloc[-1]
        zc = np.load(B/"confound/parenchyma.npz"); cg = pd.Index(zc["genes"])
        lb = rd(B/"confound/libraries.tsv", index_col=0)
        v = u[u.lib.map(lb.cells).ge(50)]
        cp = np.log2(zc["counts"][v.lib.values]/lb.umi.values[v.lib.values][:, None]*1e6 + 1)
        M = pd.DataFrame(zc["measured"][v.lib.values], index=v.index, columns=cg)
        s = [x for x in SETS[covar].split() if covar == "hb" or M[x].all()]
        cov = pd.DataFrame(cp, index=v.index, columns=cg)[s].mean(axis=1)
        if covar == "hb":
            cov = cov[M[SETS["hb"].split()].all(axis=1)]
print("covariate", covar)

# ---- helpers ----------------------------------------------------------------
def prep(ix):
    s = pd.Series(u.source.loc[ix].values, index=ix)
    n = s.map(s.value_counts())
    return s[n >= 3].index

def unit(v, s):
    """source-centred ranks, unit length, columns independent"""
    v = pd.DataFrame(np.asarray(v, float))
    c = v - v.groupby(np.asarray(s)).transform("mean")
    r = c.rank().values; r = r - r.mean(0)
    n = np.sqrt((r**2).sum(0)); n[n == 0] = np.inf
    return (r/n).astype(np.float32)

def shuffles(code, n):
    base = np.argsort(code, kind="stable")
    out = np.empty((n, len(code)), int)
    for i in range(n):
        p = np.empty(len(code), int); p[base] = np.lexsort((rng.random(len(code)), code)); out[i] = p
    return out

def resid(x, c):
    """regress the covariate column c out of every column of x (both already unit length)"""
    return x - np.outer(c, c @ x)

def table(pairs, tag):
    rows, nullmax = [], np.zeros(N, np.float32)
    for s, r in pairs:
        ix = cols[s].index.intersection(cols[r].index).intersection(act.index)
        if covar is not None:
            ix = ix.intersection(cov.index)
        ix = prep(pd.Index(sorted(set(ix))))
        src = u.source.loc[ix]
        if len(ix) < MINU or src.nunique() < MINS:
            continue
        cs, cr = cols[s].loc[ix].values, cols[r].loc[ix].values
        okL = meas[cs].all(0); okR = meas[cr].all(0)
        keep = [i for i, (l, rr) in enumerate(zip(lr.L, lr.R))
                if all(okL[gi[g]] for g in l) and all(okR[gi[g]] for g in rr)]
        if not keep:
            continue
        S = np.empty((len(ix), len(keep)), np.float32)
        for j, i in enumerate(keep):
            a = E[np.ix_(cs, [gi[g] for g in lr.L[i]])].min(1)
            b = E[np.ix_(cr, [gi[g] for g in lr.R[i]])].min(1)
            S[:, j] = np.minimum(a, b)
        var = S.std(0) > 0
        keep = [k for k, v in zip(keep, var) if v]
        S = S[:, var]
        if not len(keep):
            continue
        RS = unit(S, src)
        A = unit(act.loc[ix].values[:, None], src)[:, 0]
        code = pd.factorize(src.values)[0]
        P = shuffles(code, N)
        An = A[P].T.copy()                      # units x N
        if covar is not None:
            cv = unit(cov.loc[ix].values[:, None], src)[:, 0]
            RS = resid(RS, cv); An = resid(An, cv); A = A - cv*(cv @ A)
            RS /= np.sqrt((RS**2).sum(0), where=RS.any(0), out=np.ones(RS.shape[1]))
            An /= np.sqrt((An**2).sum(0), where=An.any(0), out=np.ones(An.shape[1]))
            A /= np.linalg.norm(A) or 1
        obs = A @ RS
        null = An.T @ RS                        # N x K
        pmax = np.abs(null).max(1)                 # post hoc: maxT within this node pair only
        nullmax = np.maximum(nullmax, pmax)
        pp = (1 + (np.abs(null) >= np.abs(obs)).sum(0))/(N + 1)
        for j, i in enumerate(keep):
            rows.append(dict(sender=s, receiver=r, interaction=lr.interaction_name[i], pathway=lr.pathway_name[i],
                             rho=obs[j], perm_p=pp[j], units=len(ix), sources=src.nunique(),
                             ambient=any(g in ambient.get(lineage[s], ()) for g in lr.L[i])
                                     or any(g in ambient.get(lineage[r], ()) for g in lr.R[i]),
                             pair_null_q95=float(np.quantile(pmax, .95)),
                             maxT_pair_p=(1 + (pmax >= abs(obs[j])).sum())/(N + 1),
                             ix_=ix, j_=j))
        print(tag, s, "->", r, "units", len(ix), "sources", src.nunique(), "interactions", len(keep), flush=True)
    t = pd.DataFrame(rows)
    if t.empty:
        return t, nullmax
    t["maxT_p"] = [(1 + (nullmax >= abs(r)).sum())/(N + 1) for r in t.rho]
    sign = []
    for row in t.itertuples():
        if min(row.maxT_p, row.maxT_pair_p) >= .05:
            sign.append((np.nan, np.nan)); continue
        ix = row.ix_; src = u.source.loc[ix]
        a = act.loc[ix]
        n = 0; tot = 0
        for g, i in src.groupby(src.values).groups.items():
            if len(i) >= 10 and a.loc[i].nunique() > 1:
                tot += 1
                cs, cr = cols[row.sender].loc[i].values, cols[row.receiver].loc[i].values
                k = lr.interaction_name.eq(row.interaction).idxmax()
                sc = np.minimum(E[np.ix_(cs, [gi[g2] for g2 in lr.L[k]])].min(1),
                                E[np.ix_(cr, [gi[g2] for g2 in lr.R[k]])].min(1))
                if np.std(sc) > 0:
                    n += np.sign(np.corrcoef(pd.Series(a.loc[i]).rank(), pd.Series(sc).rank())[0, 1]) == np.sign(row.rho)
        sign.append((int(n), tot))
    t["sources_same_sign"] = [x[0] for x in sign]; t["sources_ge10"] = [x[1] for x in sign]
    return t.drop(columns=["ix_", "j_"]), nullmax


# ---- main: ordered cross-lineage pairs among CM03 members -------------------
main_pairs = [(s, r) for s, r in itertools.permutations(nodes, 2) if lineage[s] != lineage[r]]
within = [(s, r) for s, r in itertools.permutations(nodes, 2) if lineage[s] == lineage[r]]
print("ordered cross-lineage pairs", len(main_pairs), "within-lineage", len(within))
t, nm = table(main_pairs, "main")
t.sort_values("maxT_p").round(5).to_csv(C/"association.tsv", sep="\t", index=False)
print("null max|rho| q95", round(float(np.quantile(nm, .95)), 3))
print(t[t.maxT_p < .05].sort_values("rho").round(3).to_string(index=False))
print("post hoc per-pair maxT p<0.05:", int((t.maxT_pair_p < .05).sum()))
print(t[t.maxT_pair_p < .05].sort_values("rho").head(40).round(3).to_string(index=False))

w, _ = table(within, "within")
w.sort_values("maxT_p").round(5).to_csv(C/"within_lineage_descriptive.tsv", sep="\t", index=False)

allp = [(s, r) for s, r in itertools.permutations(other, 2) if lineage[s] != lineage[r]]
pick = [allp[i] for i in rng.choice(len(allp), min(NCTRL, len(allp)), replace=False)]
c, cnm = table(pick, "control")
c.sort_values("maxT_p").round(5).to_csv(C/"control_pairs.tsv", sep="\t", index=False)

rep = dict(covariate=covar, interactions_tested_main=int(len(t)), pairs_main=int(t.groupby(["sender", "receiver"]).ngroups) if len(t) else 0,
           null_max_rho_q95=round(float(np.quantile(nm, .95)), 4), significant_maxT=int((t.maxT_p < .05).sum()) if len(t) else 0,
           significant_no_ambient=int(((t.maxT_p < .05) & ~t.ambient).sum()) if len(t) else 0,
           significant_maxT_pair_posthoc=int((t.maxT_pair_p < .05).sum()) if len(t) else 0,
           significant_maxT_pair_posthoc_no_ambient=int(((t.maxT_pair_p < .05) & ~t.ambient).sum()) if len(t) else 0,
           control_pairs_sampled=len(pick), control_pairs_tested=int(c.groupby(["sender", "receiver"]).ngroups) if len(c) else 0,
           control_abs_rho_q95=round(float(np.quantile(np.abs(c.rho), .95)), 4) if len(c) else None,
           control_null_max_rho_q95=round(float(np.quantile(cnm, .95)), 4),
           main_abs_rho_q95=round(float(np.quantile(np.abs(t.rho), .95)), 4) if len(t) else None)
(C/"complete.json").write_text(json.dumps(rep, indent=1))
print(json.dumps(rep, indent=1)); print("PASS comm_test")
