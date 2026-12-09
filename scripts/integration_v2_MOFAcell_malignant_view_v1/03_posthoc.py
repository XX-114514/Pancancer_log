"""Post-hoc checks for the six-view run. Association inference: within-source permutation p and matched-gene null p only.

  python 03_posthoc.py RESULT_DIR PB_DIR PILOT_MAIN_DIR CM_ACTIVITY_TSV OUT_DIR
"""
import sys, os, json, itertools
import numpy as np, pandas as pd
RES, PB, PILOT, CMF, OUT = sys.argv[1:6]
os.makedirs(OUT, exist_ok=True)
NPERM = 5000; rng = np.random.default_rng(20261208)
S = pd.read_csv(f"{RES}/samples.tsv", sep="\t", dtype={"sample": str}).set_index("sample")
fc = [c for c in S.columns if c.startswith("F") and c[1:].isdigit()]
r2 = pd.read_csv(f"{RES}/r2.tsv", sep="\t", index_col=0); fac = pd.read_csv(f"{RES}/factors.tsv", sep="\t", index_col=0)
views = list(r2.index)

def centre(x, src):
    return x - x.groupby(src).transform("mean")

def perm_assoc(Z, x, src, nperm=NPERM):
    """Source-centred Pearson r of each column of Z with x; two-sided within-source permutation p."""
    ok = x.notna() & Z.notna().all(1); Z, x, src = Z[ok], x[ok], src[ok]
    n_src = src.map(src.value_counts()); ok = n_src >= 3; Z, x, src = Z[ok], x[ok], src[ok]
    Zc = Z.apply(lambda c: centre(c, src)).values; xc = centre(x, src).values
    Zs = Zc / np.sqrt((Zc ** 2).sum(0)); den = np.sqrt((xc ** 2).sum())
    r = Zs.T @ xc / den
    codes = pd.factorize(src)[0]; order = np.argsort(codes, kind="stable"); bounds = np.r_[0, np.cumsum(np.bincount(codes))]
    hits = np.zeros(len(r))
    for _ in range(nperm):
        xp = xc.copy()
        for a, b in zip(bounds[:-1], bounds[1:]):
            idx = order[a:b]; xp[idx] = xc[rng.permutation(idx)]
        hits += np.abs(Zs.T @ xp / den) >= np.abs(r) - 1e-12
    return pd.DataFrame({"r_source_centred": r, "p_perm": (1 + hits) / (nperm + 1), "n": len(xc)}, index=Z.columns)

def bh(p):
    p = np.asarray(p, float); o = np.argsort(p); q = np.empty_like(p); q[o] = np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]; return np.minimum(q, 1)

# A. match to pilot factors on shared units
P = pd.read_csv(f"{PILOT}/samples.tsv", sep="\t", dtype={"sample": str}).set_index("sample")
pf = [c for c in P.columns if c.startswith("F") and c[1:].isdigit()]
sh = S.index.intersection(P.index)
C = pd.DataFrame(np.corrcoef(S.loc[sh, fc].T.values, P.loc[sh, pf].T.values)[:len(fc), len(fc):], index=fc, columns=["pilot_" + c for c in pf])
C.round(3).to_csv(f"{OUT}/match_to_pilot.tsv", sep="\t")
print("== A. match to pilot (shared units %d) ==" % len(sh)); print(pd.DataFrame({"best_pilot": C.abs().idxmax(1), "abs_r": C.abs().max(1).round(2)}).T.to_string())
print("pilot passing factors best match here:", {p: (C["pilot_" + p].abs().idxmax(), round(C["pilot_" + p].abs().max(), 2)) for p in ["F5", "F6", "F10"]})

# B. malignant fraction
G = pd.read_csv(f"{PB}/groups.tsv", sep="\t", dtype={"unit_id": str})
nc = G.pivot_table(index="unit_id", columns="view", values="n_cells", aggfunc="sum").fillna(0)
frac = np.arcsin(np.sqrt(nc.get("malignant", 0) / nc.sum(1))).rename("malignant_fraction_asin")
tB = perm_assoc(S[fc], frac.reindex(S.index), S["source"]); tB["set"] = "this_run"
tP = perm_assoc(P[["F5", "F6", "F10"]], frac.reindex(P.index), P["source"]); tP.index = ["pilot_" + i for i in tP.index]; tP["set"] = "pilot_passing"
B = pd.concat([tB, tP]); B["q_BH"] = bh(B.p_perm); B.round(4).to_csv(f"{OUT}/assoc_malignant_fraction.tsv", sep="\t")
print("== B. factor score vs malignant cell fraction =="); print(B.round(3).to_string())

# C. CoVarNet module activity
CM = pd.read_csv(CMF, sep="\t", dtype={"unit_id": str}).set_index("unit_id")
rows = []
for cm in CM.columns:
    t = perm_assoc(S[fc], CM[cm].reindex(S.index), S["source"]); t["cm"] = cm; t["factor"] = t.index; rows.append(t)
Cm = pd.concat(rows).reset_index(drop=True); Cm["q_BH"] = bh(Cm.p_perm); Cm.round(4).to_csv(f"{OUT}/assoc_covarnet_K15_activity.tsv", sep="\t", index=False)
print("== C. factor x CoVarNet module (source-centred r); units with both:", int(S.index.isin(CM.index).sum()))
print(Cm.pivot(index="factor", columns="cm", values="r_source_centred").loc[fc].round(2).to_string())
sig = Cm[(Cm.q_BH < 0.05)].assign(a=lambda d: d.r_source_centred.abs()).sort_values("a", ascending=False)
print("pairs with BH<0.05:", len(sig), "of", len(Cm)); print(sig.head(25)[["factor", "cm", "r_source_centred", "p_perm", "q_BH"]].round(4).to_string(index=False))

# D/E. weights
W = {v: pd.read_csv(f"{RES}/weights_{v}.tsv.gz", sep="\t", index_col=0) for v in views}
for v in W: W[v].index = [i.split("::", 1)[1] for i in W[v].index]
STRESS = ["FOS","FOSB","JUN","JUNB","JUND","EGR1","IER2","IER3","HSPA1A","HSPA1B","HSPA8","HSPB1","HSP90AA1","HSP90AB1","DNAJB1","DNAJA1","ATF3","ZFP36","NR4A1","DUSP1","SOCS3","KLF2","KLF4","KLF6","CEBPB","CEBPD","BTG2","NFKBIA","PPP1R15A","UBC","MCL1","HSPH1","HSPE1","ID3","NFKBIZ","MAFF","CCNL1","GADD45B","IRF1","SRSF5"]
rows = []
print("== D. top weights (factors with >=2 views at R2>=0.01) ==")
for f in fc:
    act = [v for v in views if r2.loc[v, f] >= 0.01]
    cors = [W[a][f].corr(W[b][f].reindex(W[a].index)) for a, b in itertools.combinations(act, 2) if len(W[a].index.intersection(W[b].index)) >= 100]
    row = {"factor": f, "views_R2_ge_0.01": ",".join(act), "mean_crossview_weight_r": np.mean(cors) if cors else np.nan}
    for v in views:
        w = W[v][f]; present = [g for g in STRESS if g in w.index]
        if len(present) >= 5:
            obs = w[present].mean(); null = np.array([w.values[rng.choice(len(w), len(present), replace=False)].mean() for _ in range(10000)])
            row[f"stress_z_{v}"] = (obs - null.mean()) / null.std(); row[f"stress_p_gene_null_{v}"] = (1 + (np.abs(null - null.mean()) >= abs(obs - null.mean())).sum()) / 10001; row[f"stress_n_{v}"] = len(present)
    rows.append(row)
    if len(act) >= 2:
        print(f"-- {f} passes={bool(fac.loc[f, 'passes'])} views={act} crossview_r={row['mean_crossview_weight_r']:.2f}")
        for v in act:
            w = W[v][f].sort_values(); print(f"   {v:11s} R2={r2.loc[v, f]:.3f} + {','.join(w.index[::-1][:14])} | - {','.join(w.index[:14])}")
D = pd.DataFrame(rows).set_index("factor"); D.round(4).to_csv(f"{OUT}/weights_diagnostics.tsv", sep="\t")
print("== E. stress-set enrichment z (matched-gene null) =="); print(D[[c for c in D.columns if c.startswith("stress_z_")]].round(1).to_string())
print("== F. malignant-TME coupled factors (pre-specified rule) ==")
cpl = [f for f in fc if bool(fac.loc[f, 'passes']) and r2.loc["malignant", f] >= 0.01 and (r2.drop(index="malignant")[f] >= 0.01).any()] if "malignant" in r2.index else []
print(cpl if cpl else "none"); json.dump({"coupled_factors": cpl, "shared_units_with_pilot": int(len(sh))}, open(f"{OUT}/posthoc_summary.json", "w"))
print("POSTHOC_DONE")
