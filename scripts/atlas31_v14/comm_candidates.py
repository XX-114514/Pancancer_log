"""Hardened test of the 21 frozen candidates, per docs/ATLAS31_V14_CANDIDATE_TEST_PREREG_20261223.md.
Both ends of the matched null are drawn from their own expression decile; depth, cell count and (CM10) blood
enter as covariates; sources are split in half for a consistency check. usage: comm_candidates.py BASE LIST.tsv"""
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd

B = Path(sys.argv[1]); LIST = Path(sys.argv[2])
OUT = B/"comm_candidates"; OUT.mkdir(exist_ok=True)
N = 5000; NR = 2000; rng = np.random.default_rng(20261223)
rd = lambda f, **k: pd.read_csv(f, sep="\t", **k)
HB = "HBA1 HBA2 HBB".split()

cd = rd(B/"comm/pb_columns_cluster.tsv")
z = np.load(B/"comm/pb_cluster.npz"); genes = pd.Index(z["genes"]); meas = z["measured"]
E = np.log2(z["counts"]/cd.total_umi.values[:, None]*1e6 + 1).astype(np.float32)
depth = pd.DataFrame(dict(cells=np.log10(cd.cells.values), umi=np.log10(cd.total_umi.values)))
u = rd(B/"units_private.tsv", index_col=0)
cand = rd(LIST)
cols = {n: pd.Series(g.index.values, index=g.unit.values) for n, g in cd.groupby("node")}
lr = rd(B/"comm/cellchatdb.tsv")
split = lambda s: [x for x in str(s).split(",") if x]
lr["L"] = lr.ligand_subunits.map(split); lr["R"] = lr.receptor_subunits.map(split)
lr = lr[[all(x in genes for x in l) and all(x in genes for x in r) for l, r in zip(lr.L, lr.R)]].reset_index(drop=True)
inlr = {g for c in ("L", "R") for gg in lr[c] for g in gg}
gi = {g: genes.get_loc(g) for g in inlr}
act = {m: rd(B/"cluster/assemble/sample_CM_activity.tsv", index_col=0)[m] for m in cand.module.unique()}

# blood indicators from the parenchymal reference (confound prereg definitions)
zc = np.load(B/"confound/parenchyma.npz"); cg = pd.Index(zc["genes"])
lb = rd(B/"confound/libraries.tsv", index_col=0)
v = u[u.lib.map(lb.cells).ge(50)]
cp = np.log2(zc["counts"][v.lib.values]/lb.umi.values[v.lib.values][:, None]*1e6 + 1)
M = pd.DataFrame(zc["measured"][v.lib.values], index=v.index, columns=cg)
blood = pd.DataFrame(dict(hb=pd.DataFrame(cp, index=v.index, columns=cg)[HB].mean(axis=1),
                          erythroid=lb.erythroid.loc[v.lib].astype(float).values), index=v.index)
blood.loc[~M[HB].all(axis=1), "hb"] = np.nan
print("blood reference units", int(blood.hb.notna().sum()), flush=True)


def unit(v_, s):
    v_ = pd.DataFrame(np.asarray(v_, float))
    c = v_ - v_.groupby(np.asarray(s)).transform("mean")
    r = c.rank().values; r = r - r.mean(0)
    n = np.sqrt((r**2).sum(0)); n[n == 0] = np.inf
    return (r/n).astype(np.float32)

def norm(x):
    n = np.linalg.norm(x, axis=0); n = np.where(n > 0, n, 1); return x/n

def resid(x, K):
    """remove the span of covariate columns K (orthonormalised) from every column of x"""
    q, _ = np.linalg.qr(K)
    return norm(x - q @ (q.T @ x))

def shuffles(code, n):
    base = np.argsort(code, kind="stable")
    out = np.empty((n, len(code)), int)
    for i in range(n):
        p = np.empty(len(code), int); p[base] = np.lexsort((rng.random(len(code)), code)); out[i] = p
    return out

def score(cs, cr, i):
    return np.minimum(E[np.ix_(cs, [gi[g] for g in lr.L[i]])].min(1),
                      E[np.ix_(cr, [gi[g] for g in lr.R[i]])].min(1))

rows, pairinfo = [], {}
for row in cand.itertuples():
    m, s, r = row.module, row.sender, row.receiver
    A = act[m]
    ix = cols[s].index.intersection(cols[r].index).intersection(A.index)
    if m == "CM10":
        ix = ix.intersection(blood.dropna(subset=["hb", "erythroid"]).index)
    src = pd.Series(u.source.loc[ix].values, index=ix); ix = pd.Index(sorted(src[src.map(src.value_counts()) >= 3].index))
    src = u.source.loc[ix]; code = pd.factorize(src.values)[0]
    cs, cr = cols[s].loc[ix].values, cols[r].loc[ix].values
    K = [unit(depth.iloc[cs].values, src), unit(depth.iloc[cr].values, src)]
    if m == "CM10":
        K.append(unit(blood.loc[ix, ["hb", "erythroid"]].values, src))
    K = np.hstack(K)
    i = int(lr.index[lr.interaction_name == row.interaction][0])
    key = (m, s, r)
    if key not in pairinfo:
        okL = meas[cs].all(0); okR = meas[cr].all(0)
        keep = [j for j, (l, rr) in enumerate(zip(lr.L, lr.R))
                if all(okL[gi[g]] for g in l) and all(okR[gi[g]] for g in rr)]
        S = np.column_stack([score(cs, cr, j) for j in keep])
        var = S.std(0) > 0; keep = [k for k, w in zip(keep, var) if w]; S = S[:, var]
        RS = resid(unit(S, src), K)
        av = resid(unit(A.loc[ix].values[:, None], src), K)[:, 0]
        An = resid(av[shuffles(code, N)].T.copy(), K)
        null = An.T @ RS
        pairinfo[key] = dict(keep=keep, obs=av @ RS, pairmax=np.abs(null).max(1), null=null,
                             units=len(ix), sources=src.nunique(), av=av, RS=RS, ix=ix, src=src, cs=cs, cr=cr)
        print(key, "units", len(ix), "sources", src.nunique(), "interactions", len(keep),
              "still per-pair maxT sig:", int(((1 + (pairinfo[key]["pairmax"][:, None] >= np.abs(pairinfo[key]["obs"])).sum(0))/(N+1) < .05).sum()), flush=True)
    P = pairinfo[key]
    j = P["keep"].index(i)
    rho = float(P["obs"][j]); pp = float((1 + (P["pairmax"] >= abs(rho)).sum())/(N + 1))

    # both-ends-matched null
    okL = meas[P["cs"]].all(0); okR = meas[P["cr"]].all(0)
    pool_s = np.flatnonzero(okL & ~np.isin(genes, list(inlr))); pool_r = np.flatnonzero(okR & ~np.isin(genes, list(inlr)))
    ms = E[P["cs"]][:, pool_s].mean(0); mr = E[P["cr"]][:, pool_r].mean(0)
    lig = float(E[np.ix_(P["cs"], [gi[g] for g in lr.L[i]])].min(1).mean())
    rec = float(E[np.ix_(P["cr"], [gi[g] for g in lr.R[i]])].min(1).mean())
    # each end from its own expression decile, as the prereg says
    def decile(mean_, value):
        edge = np.quantile(mean_, np.arange(.1, 1, .1))
        d = int(np.searchsorted(edge, value))
        lo = 0 if d == 0 else edge[d-1]; hi = edge[d] if d < 9 else np.inf
        return np.flatnonzero((mean_ >= lo) & (mean_ <= hi))
    pick_s = pool_s[decile(ms, lig)]; pick_r = pool_r[decile(mr, rec)]
    a = rng.choice(pick_s, NR); b = rng.choice(pick_r, NR)
    sc = np.minimum(E[np.ix_(P["cs"], a)], E[np.ix_(P["cr"], b)])
    keepc = sc.std(0) > 0
    gr = P["av"] @ resid(unit(sc[:, keepc], P["src"]), K)
    gq95 = float(np.quantile(np.abs(gr), .95))

    # within-source support and the pre-specified half split
    ssame = stot = 0; halves = {}
    sizes = P["src"].value_counts()
    order = sorted(sizes.index, key=lambda x: (-sizes[x], x))
    assign = {x: ("A" if k % 2 == 0 else "B") for k, x in enumerate(order)}
    raw = pd.Series(score(P["cs"], P["cr"], i), index=P["ix"])
    for g, idx in P["src"].groupby(P["src"].values).groups.items():
        if len(idx) >= 10 and A.loc[idx].nunique() > 1 and raw.loc[idx].std() > 0:
            stot += 1
            ssame += np.sign(np.corrcoef(A.loc[idx].rank(), raw.loc[idx].rank())[0, 1]) == np.sign(rho)
    for h in ("A", "B"):
        hx = P["ix"][[assign[x] == h for x in P["src"].values]]
        hs = u.source.loc[hx]
        if len(hx) < 15 or hs.nunique() < 2:
            halves[h] = (np.nan, np.nan, len(hx)); continue
        hk = np.hstack([unit(depth.iloc[cols[s].loc[hx].values].values, hs), unit(depth.iloc[cols[r].loc[hx].values].values, hs)]
                       + ([unit(blood.loc[hx, ["hb", "erythroid"]].values, hs)] if m == "CM10" else []))
        hv = resid(unit(A.loc[hx].values[:, None], hs), hk)[:, 0]
        hsc = resid(unit(raw.loc[hx].values[:, None], hs), hk)[:, 0]
        hr = float(hv @ hsc)
        hn = resid(hv[shuffles(pd.factorize(hs.values)[0], N)].T.copy(), hk)
        halves[h] = (hr, float((1 + (np.abs(hn.T @ hsc[:, None])[:, 0] >= abs(hr)).sum())/(N + 1)), len(hx))

    low = np.nan
    if m == "CM10":
        med = blood.loc[P["ix"], "hb"].median()
        lx = P["ix"][(blood.loc[P["ix"], "hb"] <= med).values]
        ls = u.source.loc[lx]
        if len(lx) >= 15 and ls.nunique() >= 2:
            low = float(unit(A.loc[lx].values[:, None], ls)[:, 0] @ unit(raw.loc[lx].values[:, None], ls)[:, 0])
    c1 = np.sign(rho) == np.sign(row.rho) and abs(rho) >= abs(row.rho)/2
    c2 = pp < .05
    c3 = abs(rho) > gq95
    c4 = ssame >= 3
    c5 = True if m != "CM10" else (not np.isnan(low) and np.sign(low) == np.sign(rho))
    passed = int(c1) + int(c2) + int(c3) + int(c4) + int(c5)
    rows.append(dict(module=m, sender=s, receiver=r, interaction=row.interaction, pathway=row.pathway,
                     rho_before=row.rho, rho=rho, maxT_pair_p=pp, both_end_null_q95=gq95,
                     ligand_end_null_q95=row.random_abs_q95, sources_same_sign=int(ssame), sources_ge10=int(stot),
                     hb_low_rho=low, units=P["units"], sources=P["sources"],
                     rho_A=halves["A"][0], p_A=halves["A"][1], units_A=halves["A"][2],
                     rho_B=halves["B"][0], p_B=halves["B"][1], units_B=halves["B"][2],
                     c1_sign_size=c1, c2_maxT=c2, c3_beats_matched_null=c3, c4_three_sources=c4, c5_hb_low=c5,
                     criteria_passed=passed,
                     verdict="pass" if passed == 5 else ("partial" if passed == 4 else "fail"),
                     replicates=bool(np.sign(halves["A"][0]) == np.sign(halves["B"][0])
                                     and min(abs(halves["A"][0]), abs(halves["B"][0])) >= .15
                                     and min(halves["A"][1], halves["B"][1]) < .05),
                     ambient=row.ambient))
    print(rows[-1]["interaction"], rows[-1]["verdict"], "rho", round(rho, 3), "was", row.rho,
          "null", round(gq95, 3), "sources", f"{ssame}/{stot}", flush=True)

t = pd.DataFrame(rows)
t.round(5).to_csv(OUT/"candidate_tests.tsv", sep="\t", index=False)
cols_show = ["module", "sender", "receiver", "interaction", "rho_before", "rho", "maxT_pair_p", "both_end_null_q95",
             "ligand_end_null_q95", "sources_same_sign", "sources_ge10", "rho_A", "rho_B", "criteria_passed", "verdict", "replicates"]
print(t[cols_show].round(3).to_string(index=False))
rep = dict(candidates=len(t), passed=int((t.verdict == "pass").sum()), partial=int((t.verdict == "partial").sum()),
           failed=int((t.verdict == "fail").sum()), replicated=int(t.replicates.sum()),
           beats_both_end_null=int(t.c3_beats_matched_null.sum()),
           median_null_shift=round(float((t.both_end_null_q95 - t.ligand_end_null_q95).median()), 4),
           by_criterion={c: int(t[c].sum()) for c in ("c1_sign_size", "c2_maxT", "c3_beats_matched_null", "c4_three_sources", "c5_hb_low")})
(OUT/"complete.json").write_text(json.dumps(rep, indent=1))
print(json.dumps(rep, indent=1)); print("PASS comm_candidates")
