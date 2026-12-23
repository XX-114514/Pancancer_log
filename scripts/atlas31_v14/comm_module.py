"""Module-internal communication tests, per docs/ATLAS31_V14_CM07_COMMUNICATION_PREREG_20261223.md.
Family A (upstream interferon ligands) gets its own maxT; family B (everything) is corrected per node pair (G-40).
usage: comm_module.py BASE MODULE MIN_CELLS [state|cluster]
A module name such as CM01 exists in more than one design, so the design is taken from where it passes all four gates."""
import itertools
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd

B = Path(sys.argv[1]); MOD = sys.argv[2]; MIN = int(sys.argv[3])
C = B/f"comm_{MOD}_min{MIN}"; C.mkdir(exist_ok=True)
rd0 = lambda f, **k: pd.read_csv(f, sep="\t", **k)
def which_design():
    if len(sys.argv) > 4:
        return sys.argv[4]
    p = [d for d in ("identity", "state", "cluster")
         if MOD in (g := rd0(B/d/"gate.tsv", index_col=0)).index and bool(g.pass_all[MOD])]
    assert len(p) == 1, f"{MOD} passes the gates in {p}; name the design explicitly"
    return p[0]
design = which_design()
sfx = ("" if design == "state" else f"_{design}") + ("" if MIN == 20 else f"_min{MIN}")
PB = B/"comm"/f"pb{sfx}.npz"; PBC = B/"comm"/f"pb_columns{sfx}.tsv"
N = 5000; NCTRL = 200; MINU, MINS = 30, 5
rng = np.random.default_rng(20261223)
rd = lambda f, **k: pd.read_csv(f, sep="\t", **k)
FAMILY_A = {"IFNG", "IFNL1"}                       # upstream ligands that are in the gene space and detected
TNK = {"CD4T_Cytotoxic", "CD8T_ISG", "CD4T_ISG", "NKILC_ISG"}
ISG = set("""ISG15 IFI6 IFI27 IFI44 IFI44L IFIT1 IFIT2 IFIT3 IFIT5 MX1 MX2 OAS1 OAS2 OAS3 OASL
STAT1 STAT2 IRF7 IRF9 RSAD2 CMPK2 EPSTI1 HERC5 HERC6 LY6E BST2 XAF1 SAMD9 SAMD9L
PARP9 PARP14 DDX58 DDX60 IFIH1 USP18 SIGLEC1 CXCL9 CXCL10 CXCL11 GBP1 GBP4 GBP5
TAP1 PSMB8 PSMB9 B2M HLA-A HLA-B HLA-C HLA-E HLA-F IDO1 ISG20 IFITM1 IFITM2 IFITM3""".split())
SETS = dict(hb="HBA1 HBA2 HBB", platelet="PPBP PF4",
            ieg="FOS FOSB JUN JUNB JUND EGR1 ATF3 IER2 IER3 DUSP1 ZFP36 NR4A1 KLF6 BTG2 PPP1R15A SOCS3",
            hsp="HSPA1A HSPA1B DNAJB1 HSPH1 HSPE1 HSPD1 HSP90AA1 BAG3")

cd = rd(PBC)
z = np.load(PB); genes = pd.Index(z["genes"]); meas = z["measured"]
E = np.log2(z["counts"]/cd.total_umi.values[:, None]*1e6 + 1).astype(np.float32)
act = rd(B/f"{design}/assemble/sample_CM_activity.tsv", index_col=0)[MOD]
u = rd(B/"units_private.tsv", index_col=0)
mem = rd(B/f"{design}/members.tsv"); mem = mem[mem.cm == MOD]
nodes = mem.subCluster[mem.weight >= .01].tolist()
other = sorted(set(cd.node) - set(mem.subCluster))
lineage = cd.drop_duplicates("node").set_index("node").lineage
ambient = {k: set(v) for k, v in json.loads((B/"mofa_input/ambient_genes.json").read_text()).items()}

lr = rd(B/"comm/cellchatdb.tsv")
split = lambda s: [x for x in str(s).split(",") if x]
lr["L"] = lr.ligand_subunits.map(split); lr["R"] = lr.receptor_subunits.map(split)
inside = lambda g: all(x in genes for x in g)
lr = lr[lr.L.map(inside) & lr.R.map(inside)].reset_index(drop=True)
lr["famA"] = [bool(set(l) & FAMILY_A) for l in lr.L]
lr["isg"] = [bool((set(l) | set(r)) & ISG) for l, r in zip(lr.L, lr.R)]
# circularity at the cluster level: a ligand or receptor that is itself a member cluster's marker
marks = set()
if design == "cluster":
    ev = rd(B/"../atlas31_l3_identity_v12/evidence.tsv")
    m = pd.read_pickle(B/"master_v14_private.pkl")
    m = m.loc[m.admit, ["group", "cluster", "cluster_node"]].astype({"group": str, "cluster_node": str}).drop_duplicates()
    key = m[m.cluster_node.isin(nodes)].merge(ev, on=["group", "cluster"], how="left")
    for c in ("markers_vs_rest", "top_up_vs_nearest"):
        for v in key[c].dropna():
            marks |= {x.split(":")[0] for x in str(v).split(",") if x}
    del m
lr["marker"] = [bool((set(l) | set(r)) & marks) for l, r in zip(lr.L, lr.R)]
print("member-marker genes", len(marks), "marker-flagged interactions", int(lr.marker.sum()), flush=True)
gi = {g: genes.get_loc(g) for g in {x for c in ("L", "R") for g in lr[c] for x in g}}
cols = {n: pd.Series(g.index.values, index=g.unit.values) for n, g in cd.groupby("node")}
print(MOD, "min", MIN, "members", len(nodes), "interactions", len(lr), "family A", int(lr.famA.sum()),
      "ISG-flagged", int(lr.isg.sum()), flush=True)
print("family A interactions:", lr.interaction_name[lr.famA].tolist())

covar = None
ap = B/"confound/association.tsv"
if ap.exists():
    t = rd(ap); t = t[(t.object == f"{design}:{MOD}") & t.verdict.isin(["support", "weak"])]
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
print("covariate", covar, flush=True)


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

def support(ix, s, r, i, rho):
    """sources with >= 10 units: how many, and how many share the overall sign"""
    src = u.source.loc[ix]; a = act.loc[ix]; n = tot = 0
    for _, g in src.groupby(src.values).groups.items():
        if len(g) < 10 or a.loc[g].nunique() <= 1:
            continue
        sc = score(cols[s].loc[g].values, cols[r].loc[g].values, i)
        if np.std(sc) > 0:
            tot += 1
            n += np.sign(np.corrcoef(a.loc[g].rank(), pd.Series(sc).rank())[0, 1]) == np.sign(rho)
    return int(n), tot


def table(pairs, tag):
    rows, nullA, nullB = [], np.zeros(N, np.float32), np.zeros(N, np.float32)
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
            S[:, j] = score(cs, cr, i)
        var = S.std(0) > 0
        keep = [k for k, v in zip(keep, var) if v]; S = S[:, var]
        if not len(keep):
            continue
        RS = unit(S, src)
        A = unit(act.loc[ix].values[:, None], src)[:, 0]
        An = A[shuffles(pd.factorize(src.values)[0], N)].T.copy()
        if covar is not None:
            cv = unit(cov.loc[ix].values[:, None], src)[:, 0]
            RS = RS - np.outer(cv, cv @ RS); An = An - np.outer(cv, cv @ An); A = A - cv*(cv @ A)
            RS /= np.where(np.linalg.norm(RS, axis=0) > 0, np.linalg.norm(RS, axis=0), 1)
            An /= np.where(np.linalg.norm(An, axis=0) > 0, np.linalg.norm(An, axis=0), 1)
            A /= np.linalg.norm(A) or 1
        obs = A @ RS; null = An.T @ RS
        pairmax = np.abs(null).max(1)
        nullB = np.maximum(nullB, pairmax)
        isA = np.array([bool(lr.famA[i]) for i in keep])
        if isA.any():
            nullA = np.maximum(nullA, np.abs(null[:, isA]).max(1))
        pp = (1 + (np.abs(null) >= np.abs(obs)).sum(0))/(N + 1)
        for j, i in enumerate(keep):
            rows.append(dict(family="A" if lr.famA[i] else "B", sender=s, receiver=r,
                             interaction=lr.interaction_name[i], pathway=lr.pathway_name[i],
                             rho=obs[j], perm_p=pp[j], units=len(ix), sources=src.nunique(),
                             tnk_sender=s in TNK, isg=bool(lr.isg[i]), marker=bool(lr.marker[i]),
                             ambient=any(g in ambient.get(lineage[s], ()) for g in lr.L[i])
                                     or any(g in ambient.get(lineage[r], ()) for g in lr.R[i]),
                             pair_null_q95=float(np.quantile(pairmax, .95)),
                             maxT_pair_p=(1 + (pairmax >= abs(obs[j])).sum())/(N + 1), idx_=i, ix_=ix))
        print(tag, s, "->", r, "units", len(ix), "sources", src.nunique(), "interactions", len(keep), flush=True)
    t = pd.DataFrame(rows)
    if t.empty:
        return t, nullA, nullB
    t["maxT_familyA_p"] = [(1 + (nullA >= abs(x.rho)).sum())/(N + 1) if x.family == "A" else np.nan
                           for x in t.itertuples()]
    t["maxT_global_p"] = [(1 + (nullB >= abs(x)).sum())/(N + 1) for x in t.rho]
    sig = (t.family == "A") | (t.maxT_pair_p < .05)
    sup = [support(x.ix_, x.sender, x.receiver, x.idx_, x.rho) if sig[x.Index] else (np.nan, np.nan)
           for x in t.itertuples()]
    t["sources_same_sign"] = [x[0] for x in sup]; t["sources_ge10"] = [x[1] for x in sup]
    t["finding"] = (((t.family == "A") & (t.maxT_familyA_p < .05)) | ((t.family == "B") & (t.maxT_pair_p < .05))) \
        & (t.sources_ge10 >= 2) & (t.sources_same_sign == t.sources_ge10) & ~t.isg & ~t.marker
    return t.drop(columns=["idx_", "ix_"]), nullA, nullB


members = [(s, r) for s, r in itertools.permutations(nodes, 2) if lineage[s] != lineage[r]]
print("ordered cross-lineage pairs", len(members), flush=True)
t, nA, nB = table(members, "member")
t.sort_values(["family", "maxT_pair_p"]).round(5).to_csv(C/"association.tsv", sep="\t", index=False)
a = t[t.family == "A"]
print("\n=== family A (upstream interferon ligands), null max|rho| q95", round(float(np.quantile(nA, .95)), 3))
print(a.sort_values("maxT_familyA_p").round(3).to_string(index=False))
print("\n=== family B, global null max|rho| q95", round(float(np.quantile(nB, .95)), 3),
      "| per-pair p<0.05:", int((t[t.family == "B"].maxT_pair_p < .05).sum()))
print(t[(t.family == "B") & (t.maxT_pair_p < .05)].sort_values("maxT_pair_p").head(40).round(3).to_string(index=False))
print("\n=== findings (rule 5 of the prereg)"); print(t[t.finding].round(3).to_string(index=False))

allp = [(s, r) for s, r in itertools.permutations(other, 2) if lineage[s] != lineage[r]]
pick = [allp[i] for i in rng.choice(len(allp), min(NCTRL, len(allp)), replace=False)]
c, _, cnB = table(pick, "control")
c.sort_values("maxT_pair_p").round(5).to_csv(C/"control_pairs.tsv", sep="\t", index=False)

rep = dict(module=MOD, min_cells=MIN, covariate=covar, members=len(nodes),
           pairs_possible=len(members), pairs_tested=int(t.groupby(["sender", "receiver"]).ngroups) if len(t) else 0,
           tests_total=int(len(t)), tests_familyA=int(len(a)),
           familyA_null_q95=round(float(np.quantile(nA, .95)), 4),
           familyA_maxT_sig=int((a.maxT_familyA_p < .05).sum()) if len(a) else 0,
           familyB_global_null_q95=round(float(np.quantile(nB, .95)), 4),
           familyB_global_sig=int((t.maxT_global_p < .05).sum()) if len(t) else 0,
           familyB_perpair_sig=int((t[t.family == "B"].maxT_pair_p < .05).sum()) if len(t) else 0,
           findings=int(t.finding.sum()) if len(t) else 0,
           marker_flagged=int(t.marker.sum()) if len(t) else 0,
           median_rho_by_pair={f"{a}->{b}": round(float(v), 4) for (a, b), v in
                               (t.groupby(["sender", "receiver"]).rho.median().items() if len(t) else [])},
           findings_no_ambient=int((t.finding & ~t.ambient).sum()) if len(t) else 0,
           abs_rho_q95=round(float(np.quantile(np.abs(t.rho), .95)), 4) if len(t) else None,
           control_pairs_sampled=len(pick), control_pairs_tested=int(c.groupby(["sender", "receiver"]).ngroups) if len(c) else 0,
           control_abs_rho_q95=round(float(np.quantile(np.abs(c.rho), .95)), 4) if len(c) else None,
           control_perpair_sig=int((c.maxT_pair_p < .05).sum()) if len(c) else 0)
(C/"complete.json").write_text(json.dumps(rep, indent=1))
print(json.dumps(rep, indent=1)); print("PASS comm_module", MOD, MIN)
