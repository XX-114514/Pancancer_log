"""Part A of docs/ATLAS31_V14_CLUSTER13_PREREG_20261223.md: descriptive overview of all 13 cluster modules.
usage: module_desc.py NEW_BASE OLD_BASE"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

N = Path(sys.argv[1]); O = Path(sys.argv[2])
rng = np.random.default_rng(20261223)
rd = lambda f, **k: pd.read_csv(f, sep="\t", **k)

gate = rd(O/"cluster/gate.tsv", index_col=0)
mem = rd(O/"cluster/members.tsv")
act = rd(O/"cluster/assemble/sample_CM_activity.tsv", index_col=0)
u = rd(O/"units_private.tsv", index_col=0)
Z = rd(O/"mofa/main/factors.tsv", index_col=0)
fg = rd(O/"mofa/main/PROVISIONAL_mofa_gate.tsv")
pr = rd(O/"mofa/main/factor_programs.tsv"); pr = pr[pr.set == "early"].groupby("factor").auc.mean()
FAC = [f for f in fg.factor[fg.passes_all_five]]

MODS = list(gate.index)
LAB = {}
for m in MODS:
    g = gate.loc[m]
    lab = []
    if bool(g.pass_all):
        lab.append("gate_pass")
    if not bool(g.g2_coverage):
        lab.append("coverage_artifact")
    if not bool(g.g1_seed):
        lab.append("unstable_seed")
    if not bool(g.g3_loso):
        lab.append("loso_fail")
    LAB[m] = ";".join(lab)
LAB["CM05"] += ";confounded"; LAB["CM10"] += ";confound_weak"

# 1. members and lineage make-up
mm = mem[mem.weight >= .01].copy()
mm["label"] = mm.cm.map(LAB)
mm.sort_values(["cm", "rank_in_factor"]).round(4).to_csv(N/"module_members.tsv", sep="\t", index=False)

rows = []
for m in MODS:
    s = mm[mm.cm == m]
    a = act[m]
    rows.append(dict(cm=m, label=LAB[m], members=len(s), lineages=s.majorCluster.nunique(),
                     lineage_mix=",".join(f"{k}:{v}" for k, v in s.majorCluster.value_counts().items()),
                     top3=",".join(s.sort_values("rank_in_factor").subCluster.head(3)),
                     weight_top=round(float(s.weight.max()), 4),
                     samples_nonzero=int((a > 0).sum()), samples=len(a),
                     max_abs_cov_rho=float(gate.max_abs_cov_rho[m]),
                     eta2_source=float(gate.eta2_source[m]), eta2_oncotree=float(gate.eta2_oncotree[m]),
                     seed_cosine_min=float(gate.seed_cosine_min[m]), loso_median=float(gate.loso_median[m]),
                     maxT_p=float(gate.maxT_p[m]),
                     net_nodes=int(gate.net_nodes[m]), net_edges=int(gate.net_edges[m]),
                     net_nodes_r05=int(gate.net_nodes_r05[m]), net_edges_r05=int(gate.net_edges_r05[m])))
ov = pd.DataFrame(rows)
ov.to_csv(N/"module_overview.tsv", sep="\t", index=False)
print(ov.drop(columns=["lineage_mix", "top3"]).to_string(index=False), flush=True)


def prep(ix):
    s = pd.Series(u.source.loc[ix].values, index=ix)
    return s[s.map(s.value_counts()) >= 3].index

def unit(v, s):
    v = pd.DataFrame(np.asarray(v, float))
    c = v - v.groupby(np.asarray(s)).transform("mean")
    r = c.rank().values; r = r - r.mean(0)
    n = np.sqrt((r**2).sum(0)); n[n == 0] = np.inf
    return r/n

def perm(s):
    code = pd.factorize(np.asarray(s))[0]; p = np.empty(len(s), int)
    p[np.argsort(code, kind="stable")] = np.lexsort((rng.random(len(s)), code)); return p

# 5. the 13 modules against the two gate-passing MOFA factors, same pipe as joint/module_factor.tsv
out, nullmax = [], np.zeros(5000)
for m in MODS:
    for f in FAC:
        sgn = 1 if pr[f] > .5 else -1
        d = pd.concat([act[m], Z[f]*sgn], axis=1).dropna()
        ix = prep(d.index)
        if len(ix) < 30:
            continue
        s = u.source.loc[ix]
        a, b = unit(act.loc[ix, [m]], s)[:, 0], unit((Z.loc[ix, [f]]*sgn), s)[:, 0]
        rho = a @ b
        nu = np.array([a @ b[perm(s)] for _ in range(5000)])
        nullmax = np.maximum(nullmax, np.abs(nu))
        sg = [np.sign(np.corrcoef(act.loc[i, m].rank(), Z.loc[i, f].rank())[0, 1]*sgn)
              for _, i in s.groupby(s).groups.items() if len(i) >= 10 and act.loc[i, m].nunique() > 1]
        out.append(dict(module=f"cluster:{m}", label=LAB[m], factor=f, units=len(ix), sources=s.nunique(),
                        rho=rho, perm_p=(1 + (np.abs(nu) >= abs(rho)).sum())/5001,
                        sources_same_sign=int(sum(np.array(sg) > 0)), sources_ge10=len(sg)))
jf = pd.DataFrame(out)
jf.insert(7, "maxT_p", [(1 + (nullmax >= abs(r)).sum())/5001 for r in jf.rho])
jf.round(4).to_csv(N/"module_factor13.tsv", sep="\t", index=False)
print("\n=== modules x MOFA factors ==="); print(jf.round(3).to_string(index=False), flush=True)

# 6. module-module activity correlation, descriptive only
ix = prep(act.index)
V = unit(act.loc[ix, MODS], u.source.loc[ix])
C = pd.DataFrame(V.T @ V, index=MODS, columns=MODS)
C.round(3).to_csv(N/"module_module_corr.tsv", sep="\t")
print("\n=== module x module (within-source centred Spearman, descriptive) ===")
print(C.round(2).to_string())
