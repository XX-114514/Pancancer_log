"""Confound checks of docs/ATLAS31_V14_CONFOUND_PREREG_20261222.md. usage: confound_test.py BASE"""
import itertools, sys
from pathlib import Path
import numpy as np
import pandas as pd

B = Path(sys.argv[1]); C = B/"confound"; rng = np.random.default_rng(20261222)
rd = lambda f, **k: pd.read_csv(f, sep="\t", **k)
SETS = dict(hb="HBA1 HBA2 HBB", platelet="PPBP PF4", ieg="FOS FOSB JUN JUNB JUND EGR1 ATF3 IER2 IER3 DUSP1 ZFP36 NR4A1 KLF6 BTG2 PPP1R15A SOCS3",
            hsp="HSPA1A HSPA1B DNAJB1 HSPH1 HSPE1 HSPD1 HSP90AA1 BAG3")
PRIMARY = {"identity:CM06": "hb", "cluster:CM10": "hb", "cluster:CM05": "ieg", "Factor5": "ieg"}

obj = {}
for d in ("identity", "state", "cluster"):
    t = rd(B/d/"gate.tsv", index_col=0); a = rd(B/d/"assemble/sample_CM_activity.tsv", index_col=0)
    for m in t.index[t.pass_all]: obj[f"{d}:{m}"] = a[m]
g = rd(B/"mofa/main/PROVISIONAL_mofa_gate.tsv"); Z = rd(B/"mofa/main/factors.tsv", index_col=0)
pr = rd(B/"mofa/main/factor_programs.tsv"); pr = pr[pr.set == "early"].groupby("factor").auc.mean()
for f in g.factor[g.passes_all_five]: obj[f] = Z[f]*(1 if pr[f] > .5 else -1)
X = pd.DataFrame(obj)

z = np.load(C/"parenchyma.npz"); genes = pd.Index(z["genes"]); lib = rd(C/"libraries.tsv", index_col=0)
u = rd(B/"units_private.tsv", index_col=0); u = u[u.lib.map(lib.cells).ge(50)]; u = u.loc[u.index.intersection(X.index)]
assert u.lib.is_unique and (u.source.values == lib.source.loc[u.lib].values).all()
L = u.lib.values; meas = z["measured"][L]; cpm = np.log2(z["counts"][L]/lib.umi.values[L][:, None]*1e6+1)
E = pd.DataFrame(cpm, index=u.index, columns=genes); M = pd.DataFrame(meas, index=u.index, columns=genes)
hbok = M[SETS["hb"].split()].all(axis=1)
used, ind = {}, {}
for k, s in SETS.items():
    s = s.split(); s = s if k == "hb" else [x for x in s if M[x].all()]; used[k] = s
    ind[k] = E[s].mean(axis=1) if s else pd.Series(np.nan, index=E.index)
I = pd.DataFrame(ind); I.loc[~hbok, "hb"] = np.nan
print("libraries", len(u), "hb ok", hbok.sum(), {k: (len(v), len(SETS[k].split())) for k, v in used.items()})
full = [x for x in genes if M[x].all()]
bins = pd.qcut(E[full].mean().rank(method="first"), 10, labels=False)
targets = {x for v in SETS.values() for x in v.split()}
ok = ~np.isin(full, list(targets)); POOL = [np.flatnonzero((bins.values == i) & ok) for i in range(10)]
# a target gene missing from some library has no bin of its own: use the bin of its mean over the libraries that measured it
edge = np.quantile(E[full].mean(), np.arange(.1, 1, .1))
BIN = {x: int(np.searchsorted(edge, E.loc[M[x], x].mean())) for x in targets}

def prep(ix):
    s = pd.Series(u.source.loc[ix]); n = s.map(s.value_counts()); return s[n >= 3].index
def unit(v, s):   # source-centred ranks, unit length
    v = pd.DataFrame(np.asarray(v, float)); c = v - v.groupby(np.asarray(s)).transform("mean")
    r = c.rank().values; r = r - r.mean(0); return r/np.sqrt((r**2).sum(0))
def perm(s):
    code = pd.factorize(np.asarray(s))[0]; p = np.empty(len(s), int)
    p[np.argsort(code, kind="stable")] = np.lexsort((rng.random(len(s)), code)); return p

rows, nullmax = [], np.zeros(5000)
for o, k in itertools.product(X, I):
    ix = pd.concat([X[o], I[k]], axis=1).dropna().index; ix = prep(ix)
    if len(ix) < 30: continue
    s = u.source.loc[ix]; a, b = unit(X.loc[ix, [o]], s)[:, 0], unit(I.loc[ix, [k]], s)[:, 0]; rho = a @ b
    nu = np.array([a @ b[perm(s)] for _ in range(5000)]); nullmax = np.maximum(nullmax, np.abs(nu))
    gs = np.empty((len(ix), 1000)); ev = E.loc[ix, full].values
    for j in range(1000):
        pick = [rng.choice(POOL[BIN[x]]) for x in used[k]]
        gs[:, j] = ev[:, pick].mean(1)
    gn = a @ unit(gs, s)
    sg = [np.sign(np.corrcoef(X.loc[i, o].rank(), I.loc[i, k].rank())[0, 1]) for _, i in s.groupby(s).groups.items() if len(i) >= 10 and X.loc[i, o].nunique() > 1]
    rows.append(dict(object=o, indicator=k, primary=PRIMARY.get(o) == k, units=len(ix), sources=s.nunique(), rho=rho,
                     perm_p=(1+(np.abs(nu) >= abs(rho)).sum())/5001, gene_null_p=(1+(np.abs(gn) >= abs(rho)).sum())/1001,
                     gene_null_median=np.median(gn), sources_positive=int(sum(np.array(sg) > 0)), sources_ge10=len(sg)))
t = pd.DataFrame(rows); t.insert(7, "maxT_p", [(1+(nullmax >= abs(r)).sum())/5001 for r in t.rho])
sig = (t.maxT_p < .05) & (t.gene_null_p < .05)
t["verdict"] = np.where(sig & (t.rho >= .2), "support", np.where(sig & (t.rho >= .1), "weak", "none"))
t.round(4).to_csv(C/"association.tsv", sep="\t", index=False); print(t.round(3).to_string(index=False))

ret = []
for o in [x for x in X if ":" in x]:
    d, m = o.split(":"); top = rd(B/d/"members.tsv"); top = top[(top.cm == m) & (top.weight >= .01)]
    F = rd(B/d/"frequency_na.tsv", index_col=0)
    if len(F.index.intersection(X.index)) < 10: F = F.T
    pairs = [(x.subCluster, y.subCluster) for x, y in itertools.combinations(top.itertuples(), 2) if x.majorCluster != y.majorCluster]
    for k in ("hb", "ieg"):
        data = []
        for p, q in pairs:
            w = F.loc[F.index.intersection(I.index), [p, q]].join(I[k]).dropna(); w = w.loc[prep(w.index)]
            if len(w) < 30: continue
            s = u.source.loc[w.index].values; c = (w - w.groupby(s).transform("mean")).values; data.append((c, s))
        def stat(shuffle):
            out = []
            for c, s in data:
                v = c[:, 2][perm(s)] if shuffle else c[:, 2]
                if (v**2).sum() == 0: continue
                e = c[:, :2] - np.outer(v, v @ c[:, :2])/(v @ v); out.append(np.corrcoef(e.T)[0, 1])
            return np.mean(out)
        raw = np.mean([np.corrcoef(c[:, :2].T)[0, 1] for c, _ in data]); adj = stat(False)
        nu = np.array([stat(True) for _ in range(1000)])
        ret.append(dict(object=o, indicator=k, primary=PRIMARY.get(o) == k, pairs=len(data), r_before=raw, r_after=adj, retained=adj/raw, drop_p=(1+(nu <= adj).sum())/1001))
ret = pd.DataFrame(ret); ret.round(4).to_csv(C/"retention.tsv", sep="\t", index=False); print(ret.round(3).to_string(index=False))

ix = prep(pd.concat([X["Factor5"], X["cluster:CM05"], I.ieg], axis=1).dropna().index); s = u.source.loc[ix]
q = np.c_[unit(X.loc[ix, ["Factor5", "cluster:CM05"]], s), unit(I.loc[ix, ["ieg"]], s)]; c = q.T @ q
print("Factor5~CM05 before/after ieg", round(c[0, 1], 3), round((c[0, 1]-c[0, 2]*c[1, 2])/np.sqrt((1-c[0, 2]**2)*(1-c[1, 2]**2)), 3), len(ix))
D = u.join(I).join(lib[["erythroid", "mt"]], on="lib"); D["erythroid"] = D.erythroid.astype(float)
ix = prep(D.dropna(subset=["hb", "erythroid", "mt"]).index); v = unit(D.loc[ix, ["hb", "platelet", "ieg", "hsp", "erythroid", "mt"]].fillna(0), u.source.loc[ix])
print(pd.DataFrame(v.T @ v, *[["hb", "platelet", "ieg", "hsp", "erythroid", "mt"]]*2).round(2).to_string())
