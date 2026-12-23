"""Part B of docs/ATLAS31_V14_CLUSTER13_PREREG_20261223.md: module-internal communication for one cluster module,
with the G-42 depth/cell-count covariates in the primary spec. No family A at this layer; maxT per node pair (G-40).
usage: comm13.py NEW_BASE OLD_BASE MODULE"""
import itertools
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd

N = Path(sys.argv[1]); B = Path(sys.argv[2]); MOD = sys.argv[3]
MIN = 20; design = "cluster"
C = N/f"comm_{MOD}"; C.mkdir(exist_ok=True)
PB = B/"comm/pb_cluster.npz"; PBC = B/"comm/pb_columns_cluster.tsv"
NPERM = 5000; MINU, MINS = 30, 5
rng = np.random.default_rng(20261223)
rd = lambda f, **k: pd.read_csv(f, sep="\t", **k)
SETS = dict(hb="HBA1 HBA2 HBB",
            ieg="FOS FOSB JUN JUNB JUND EGR1 ATF3 IER2 IER3 DUSP1 ZFP36 NR4A1 KLF6 BTG2 PPP1R15A SOCS3",
            hsp="HSPA1A HSPA1B DNAJB1 HSPH1 HSPE1 HSPD1 HSP90AA1 BAG3")

cd = rd(PBC)
z = np.load(PB); genes = pd.Index(z["genes"]); meas = z["measured"]
E = np.log2(z["counts"]/cd.total_umi.values[:, None]*1e6 + 1).astype(np.float32)
LOGC = np.log10(cd.cells.values.astype(float)); LOGU = np.log10(cd.total_umi.values.astype(float))
act = rd(B/f"{design}/assemble/sample_CM_activity.tsv", index_col=0)[MOD]
u = rd(B/"units_private.tsv", index_col=0)
mem = rd(B/f"{design}/members.tsv"); mem = mem[mem.cm == MOD]
nodes = mem.subCluster[mem.weight >= .01].tolist()
lineage = cd.drop_duplicates("node").set_index("node").lineage
missing = [n for n in nodes if n not in set(cd.node)]   # a member cluster with no >=20-cell column anywhere
nodes = [n for n in nodes if n not in missing]
ambient = {k: set(v) for k, v in json.loads((B/"mofa_input/ambient_genes.json").read_text()).items()}

lr = rd(B/"comm/cellchatdb.tsv")
split = lambda s: [x for x in str(s).split(",") if x]
lr["L"] = lr.ligand_subunits.map(split); lr["R"] = lr.receptor_subunits.map(split)
inside = lambda g: all(x in genes for x in g)
lr = lr[lr.L.map(inside) & lr.R.map(inside)].reset_index(drop=True)

# circularity: a ligand or receptor that is itself a member cluster's marker
ev = rd(B/"../atlas31_l3_identity_v12/evidence.tsv")
m = pd.read_pickle(B/"master_v14_private.pkl")
m = m.loc[m.admit, ["group", "cluster", "cluster_node"]].astype({"group": str, "cluster_node": str}).drop_duplicates()
key = m[m.cluster_node.isin(nodes)].merge(ev, on=["group", "cluster"], how="left")
marks = set()
for c in ("markers_vs_rest", "top_up_vs_nearest"):
    for v in key[c].dropna():
        marks |= {x.split(":")[0] for x in str(v).split(",") if x}
del m
lr["marker"] = [bool((set(l) | set(r)) & marks) for l, r in zip(lr.L, lr.R)]
gi = {g: genes.get_loc(g) for g in {x for c in ("L", "R") for g in lr[c] for x in g}}
cols = {n: pd.Series(g.index.values, index=g.unit.values) for n, g in cd.groupby("node")}
print(MOD, "members", len(nodes), "members without a pseudobulk column", missing, "interactions", len(lr), "member-marker genes", len(marks),
      "marker-flagged", int(lr.marker.sum()), flush=True)

# confound covariate: whatever this round's own 13-module screen calls support or weak
covar, cov = None, None
ap = N/"confound/association.tsv"
if ap.exists():
    t0 = rd(ap); t0 = t0[(t0.object == f"{design}:{MOD}") & t0.verdict.isin(["support", "weak"])]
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
print("confound covariate", covar, flush=True)


def prep(ix):
    s = pd.Series(u.source.loc[ix].values, index=ix)
    return s[s.map(s.value_counts()) >= 3].index

def unit(v, s):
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

def score(cs, cr, i):
    return np.minimum(E[np.ix_(cs, [gi[g] for g in lr.L[i]])].min(1),
                      E[np.ix_(cr, [gi[g] for g in lr.R[i]])].min(1))

def renorm(x):
    n = np.linalg.norm(x, axis=0); return x/np.where(n > 0, n, 1)

def support(ix, s, r, i, rho):
    src = u.source.loc[ix]; a = act.loc[ix]; n = tot = 0
    for _, g in src.groupby(src.values).groups.items():
        if len(g) < 10 or a.loc[g].nunique() <= 1:
            continue
        sc = score(cols[s].loc[g].values, cols[r].loc[g].values, i)
        if np.std(sc) > 0:
            tot += 1
            n += np.sign(np.corrcoef(a.loc[g].rank(), pd.Series(sc).rank())[0, 1]) == np.sign(rho)
    return int(n), tot


rows, nullB = [], np.zeros(NPERM, np.float32)
pairs = [(s, r) for s, r in itertools.permutations(nodes, 2) if lineage[s] != lineage[r]]
print("ordered cross-lineage pairs", len(pairs), flush=True)
for s, r in pairs:
    ix = cols[s].index.intersection(cols[r].index).intersection(act.index)
    if cov is not None:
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
        S[:, j] = score(cs, cr, i)
    var = S.std(0) > 0
    keep = [k for k, v in zip(keep, var) if v]; S = S[:, var]
    if not len(keep):
        continue
    RS = unit(S, src)
    A = unit(act.loc[ix].values[:, None], src)[:, 0]
    An = A[shuffles(pd.factorize(src.values)[0], NPERM)].T.copy()
    # G-42: log10 cells and log10 total UMI of BOTH columns, plus any confound indicator
    K = [LOGC[cs], LOGU[cs], LOGC[cr], LOGU[cr]]
    if cov is not None:
        K.append(cov.loc[ix].values)
    K = unit(np.c_[tuple(K)], src)
    Q, _ = np.linalg.qr(K.astype(np.float64))
    Q = Q.astype(np.float32)
    RS = renorm(RS - Q @ (Q.T @ RS))
    An = renorm(An - Q @ (Q.T @ An))
    A = A - Q @ (Q.T @ A); A = A/(np.linalg.norm(A) or 1)
    obs = A @ RS; null = An.T @ RS
    pairmax = np.abs(null).max(1)
    nullB = np.maximum(nullB, pairmax)
    pp = (1 + (np.abs(null) >= np.abs(obs)).sum(0))/(NPERM + 1)
    for j, i in enumerate(keep):
        rows.append(dict(sender=s, receiver=r, interaction=lr.interaction_name[i], pathway=lr.pathway_name[i],
                         rho=obs[j], perm_p=pp[j], units=len(ix), sources=src.nunique(),
                         marker=bool(lr.marker[i]),
                         ambient=any(g in ambient.get(lineage[s], ()) for g in lr.L[i])
                                 or any(g in ambient.get(lineage[r], ()) for g in lr.R[i]),
                         pair_null_q95=float(np.quantile(pairmax, .95)),
                         maxT_pair_p=(1 + (pairmax >= abs(obs[j])).sum())/(NPERM + 1), idx_=i, ix_=ix))
    print("pair", s, "->", r, "units", len(ix), "sources", src.nunique(), "interactions", len(keep), flush=True)

t = pd.DataFrame(rows)
if t.empty:
    (C/"complete.json").write_text(json.dumps(dict(module=MOD, members=len(nodes), members_without_column=missing, testable_pairs=0, note="no pair met the entry rule")))
    print("no testable node pair"); sys.exit()
t["maxT_global_p"] = [(1 + (nullB >= abs(x)).sum())/(NPERM + 1) for x in t.rho]
sig = t.maxT_pair_p < .05
sup = [support(x.ix_, x.sender, x.receiver, x.idx_, x.rho) if sig[x.Index] else (np.nan, np.nan)
       for x in t.itertuples()]
t["sources_same_sign"] = [x[0] for x in sup]; t["sources_ge10"] = [x[1] for x in sup]
t["criterion_1_maxT"] = sig
t["criterion_2_sources"] = (t.sources_ge10 >= 2) & (t.sources_same_sign == t.sources_ge10)
t = t.drop(columns=["idx_", "ix_"])
t.sort_values("maxT_pair_p").round(5).to_csv(C/"association.tsv", sep="\t", index=False)
rep = dict(module=MOD, members=len(nodes), members_without_column=missing, ordered_cross_lineage_pairs=len(pairs),
           testable_pairs=int(t.groupby(["sender", "receiver"]).ngroups), tests=len(t),
           covariate=covar, covariate_columns=int(K.shape[1]),
           pairs_with_maxT_hit=int(t[sig].groupby(["sender", "receiver"]).ngroups),
           maxT_hits=int(sig.sum()), marker_flagged=int(t.marker.sum()),
           passing_1_and_2=int((t.criterion_1_maxT & t.criterion_2_sources).sum()))
(C/"complete.json").write_text(json.dumps(rep, indent=1))
print(json.dumps(rep, indent=1), flush=True)
