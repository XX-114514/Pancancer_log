"""DIALOGUE pilot post-fit tests (pre-registered 2026-12-11, before the fit finished).
Cell score = mean(up genes) - mean(down genes) on the same variant's expression; sample score = mean over that view's cells in the sample.
MCPs kept if they have genes in >= 2 views. Paired tests and response tests as in 13/15 (sign-flip / within-source label permutation, 10,000).
usage: 24_dialogue_tests.py INPUT_DIR VARIANT MCP_GENES.tsv UNIT_META CLINICAL_MANIFEST COVARNET_K08_H OUT"""
import sys, re, json, os, numpy as np, pandas as pd, h5py
from statsmodels.stats.multitest import multipletests
inp, variant, gfile, meta, man, hk8, out = sys.argv[1:8]; os.makedirs(out, exist_ok=True); rng = np.random.default_rng(20261211); NP = 10000
G = pd.read_csv(gfile, sep="\t"); keep = G.groupby("mcp").view.nunique(); G = G[G.mcp.isin(keep.index[keep >= 2])]
VIEWS = ["CD8T", "CD4T", "Myeloid", "Fibroblast"]; rows = {}; fitu = set()
for v in VIEWS:
    h = h5py.File(f"{inp}/{v}.h5", "r"); genes = pd.Index(h["genes"][:].astype(str)); unit = h["unit"][:].astype(str); E = h[f"tpm_{variant}"][:]
    fitu |= set(unit[h["fit"][:].astype(bool)])
    for m, g in G[G.view.eq(v)].groupby("mcp"):
        up = genes.get_indexer(g.gene[g.direction.eq("up")]); dn = genes.get_indexer(g.gene[g.direction.eq("down")])
        assert (up >= 0).all() and (dn >= 0).all()
        sc = (E[:, up].mean(1) if len(up) else 0) - (E[:, dn].mean(1) if len(dn) else 0)
        rows[f"{m}|{v}"] = pd.Series(sc).groupby(unit).mean()
A = pd.DataFrame(rows).T; A.to_csv(f"{out}/sample_scores.tsv", sep="\t")
U = pd.read_csv(meta, sep="\t", index_col=0, dtype=str, keep_default_na=False); U = U.loc[U.index.isin(A.columns)]
CON = {"main": {"GSE246613": ("Base", "PD1"), "GSE286827": ("pre", "post"), "GSE236581": ("I", "II")},
       "sens": {"GSE246613": ("Base", "RTPD1"), "GSE236581": ("I", "LAST")}}
def pairs(s, t0, t1):
    o = []
    for pt, g in U[U.source.eq(s)].groupby("patient"):
        tp = dict(zip(g.timepoint, g.index))
        if t1 == "LAST":
            later = sorted([t for t in tp if t != t0], key=lambda t: ["I", "II", "III", "IV"].index(t) if t in ["I", "II", "III", "IV"] else 9)
            if not later: continue
            t1x = later[-1]
        else: t1x = t1
        if t0 in tp and t1x in tp: o.append((pt, tp[t0], tp[t1x]))
    return o
def signflip(d):
    d = d[np.isfinite(d)]; n = len(d)
    if n < 5: return np.nan, n, np.nan
    null = np.abs((rng.choice([-1, 1], (NP, n)) * d).mean(1)); return d.mean(), n, (1 + (null >= abs(d.mean())).sum()) / (NP + 1)
res, deltas = [], []
for c, con in CON.items():
    for r in A.index:
        per = {}
        for s, (t0, t1) in con.items():
            P = pairs(s, t0, t1); d = np.array([A.at[r, b] - A.at[r, a] for _, a, b in P])
            for (pt, _, _), x in zip(P, d): deltas.append(dict(contrast=c, row=r, source=s, patient=pt, delta=x))
            per[s] = d[np.isfinite(d)]; m, n, pv = signflip(d); res.append(dict(contrast=c, row=r, source=s, patients=n, mean_delta=m, perm_p=pv))
        ok = {s: d for s, d in per.items() if len(d) >= 5}
        if ok:
            obs = np.mean([d.mean() for d in ok.values()])
            null = np.abs(np.mean([(rng.choice([-1, 1], (NP, len(d))) * d).mean(1) for d in ok.values()], axis=0))
            res.append(dict(contrast=c, row=r, source="ALL_equal_weight", patients=sum(len(d) for d in ok.values()), mean_delta=obs, perm_p=(1 + (null >= abs(obs)).sum()) / (NP + 1)))
R = pd.DataFrame(res)
for c, g in R[R.source.eq("ALL_equal_weight")].groupby("contrast"): R.loc[g.index, "bh_q"] = multipletests(g.perm_p, method="fdr_bh")[1]
R.to_csv(f"{out}/paired_change.tsv", sep="\t", index=False); D = pd.DataFrame(deltas)
m = R[R.contrast.eq("main") & R.source.ne("ALL_equal_weight")]
rule = m.groupby("row").apply(lambda g: pd.Series(dict(sig_up=int(((g.perm_p < .05) & (g.mean_delta > 0)).sum()), sig_down=int(((g.perm_p < .05) & (g.mean_delta < 0)).sum()))))
rule["treatment_effect_rule"] = np.where(rule.sig_up >= 2, "up", np.where(rule.sig_down >= 2, "down", "none")); rule.to_csv(f"{out}/direction_rule_main.tsv", sep="\t")
# response
M = pd.read_csv(man, sep="\t", dtype=str, keep_default_na=False); M = M[M.source.isin(CON["main"])]
def lab(r):
    b = re.search(r"binary=(\w+)", r.response_raw); x = b.group(1) if b else r.response
    return {"R": "R", "NR": "NR", "responder": "R", "non-responder": "NR"}.get(x, "")
M["bin"] = M.apply(lab, axis=1); L = M.groupby(["source", "patient"]).bin.agg(lambda s: "|".join(sorted(set(s) - {""})))
L.index = [f"{s}::{p.split('::')[-1]}" for s, p in L.index]
D["resp"] = [L.get(f"{s}::{p.split('::')[-1]}", "") for s, p in zip(D.source, D.patient)]
rr = []
for r, g0 in D[D.contrast.eq("main")].groupby("row"):
    per = []
    for s, g in g0.dropna(subset=["delta"]).groupby("source"):
        y = g.delta.to_numpy(); q = g.resp.eq("R").to_numpy(); nr = g.resp.eq("NR").to_numpy(); y, q = y[q | nr], q[q | nr]
        if q.sum() < 2 or (~q).sum() < 2: continue
        obs = y[q].mean() - y[~q].mean(); null = np.array([(lambda z: y[z].mean() - y[~z].mean())(rng.permutation(q)) for _ in range(NP)])
        rr.append(dict(row=r, source=s, nR=int(q.sum()), nNR=int((~q).sum()), diff=obs, p=(1 + (np.abs(null) >= abs(obs)).sum()) / (NP + 1))); per.append((obs, null))
    if per:
        o = np.mean([x[0] for x in per]); n = np.mean([x[1] for x in per], axis=0)
        rr.append(dict(row=r, source="ALL_equal_weight", diff=o, p=(1 + (np.abs(n) >= abs(o)).sum()) / (NP + 1)))
Q = pd.DataFrame(rr); j = Q.source.eq("ALL_equal_weight"); Q.loc[j, "bh_q"] = multipletests(Q.loc[j, "p"], method="fdr_bh")[1]; Q.to_csv(f"{out}/response.tsv", sep="\t", index=False)
# descriptive: cross-view coherence on units outside the fit set, and correspondence with CoVarNet K=8
desc = []
for mcp in sorted({r.split("|")[0] for r in A.index}):
    rs = [r for r in A.index if r.startswith(mcp + "|")]
    for i in range(len(rs)):
        for k in range(i + 1, len(rs)):
            for part, cols in (("fit", [c for c in A.columns if c in fitu]), ("not_fit", [c for c in A.columns if c not in fitu])):
                x = A.loc[[rs[i], rs[k]], cols].T.dropna()
                if len(x) >= 10: desc.append(dict(mcp=mcp, a=rs[i], b=rs[k], units=part, n=len(x), spearman=x.corr("spearman").iat[0, 1]))
pd.DataFrame(desc).to_csv(f"{out}/cross_view_coherence.tsv", sep="\t", index=False)
H = pd.read_csv(hk8, sep="\t", index_col=0); H.columns = [c.replace("unit:", "", 1) for c in H.columns]; H = H / H.sum(0)
cv = pd.DataFrame({cm: A.T.corrwith(H.loc[cm].reindex(A.columns), method="spearman") for cm in ["CM08", "CM01"]}); cv.to_csv(f"{out}/vs_covarnet_K08.tsv", sep="\t")
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 200)
print(R[R.contrast.eq("main")].pivot(index="row", columns="source", values="mean_delta").round(3).join(R[R.contrast.eq("main")].pivot(index="row", columns="source", values="perm_p").round(4), rsuffix="_p").to_string())
print(R[R.source.eq("ALL_equal_weight")][["contrast", "row", "patients", "mean_delta", "perm_p", "bh_q"]].round(4).to_string())
print(rule.to_string()); print(Q[Q.source.eq("ALL_equal_weight")].round(4).to_string())
print(pd.DataFrame(desc).groupby(["mcp", "units"]).spearman.median().round(2).unstack().to_string()); print(cv.round(2).to_string())
json.dump(dict(variant=variant, mcps_kept=sorted(G.mcp.unique()), rows=list(A.index), fit_units=len(fitu)), open(f"{out}/receipt.json", "w"), indent=1)
