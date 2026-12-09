"""F9 recheck on CNV-confidence tiers of malignant cells (rules in PLAN.md, 2026-12-09 addendum).
  python 08_f9_tier_check.py PB_DIR TIER_DIR MAIN_DIR OUT_DIR"""
import sys, os, json, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mofacell_lib as ml
PB, TD, MAIN, OUT = sys.argv[1:5]; os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(20261210); F = "F9"; NP = 5000
sums = np.load(f"{PB}/sums_decontx.npy").astype(np.float64)
groups = pd.read_csv(f"{PB}/groups.tsv", sep="\t", dtype={"unit_id": str, "patient_id": str})
genes = np.array([x.strip() for x in open(f"{PB}/genes.txt")])
prep = ml.prepare_views(sums, groups, genes, sample_key="unit_id", min_cells=20, center=True)
Y, meta = prep["Y"], prep["samples"]; idx = meta["sample"].astype(str).values
src = pd.Series(meta["source"].values, index=idx)
# genes kept by prepare_views (all-source presence on the main groups, minus technical) -> needed for CPM library size
agg, tab = ml.aggregate(sums, groups, "unit_id"); k = tab.view.isin(ml.VIEWS).values & (tab.n_cells.values >= 20)
agg, tab = agg[k], tab[k].reset_index(drop=True); sc, sn = pd.factorize(tab.source); bs = np.zeros((len(sn), agg.shape[1])); np.add.at(bs, sc, agg)
g0 = (bs > 0).all(0) & ~np.array([bool(ml.TECH_GENE.match(x)) for x in genes]); gi = {x: i for i, x in enumerate(genes[g0])}
W = {v: pd.read_csv(f"{MAIN}/weights_{v}.tsv.gz", sep="\t", index_col=0)[F] for v in Y}
fm = [f.split("::", 1)[1] for f in prep["features"]["malignant"]]; wm = W["malignant"].values; cols = [gi[x] for x in fm]
def side_view(v):
    w = W[v].values; return pd.Series(Y[v] @ w / (w @ w), index=idx)
def mal_proj(S, units, srcs, centre=True):
    lc = ml.log_cpm(S[:, g0])[:, cols]
    if centre:
        d = pd.DataFrame(lc, index=units); s = pd.Series(srcs, index=units)
        ok = s.map(s.value_counts()) >= 5; d, s = d[ok.values], s[ok.values]
        d = d - d.groupby(s.values).transform("mean"); lc, units = d.values, d.index
    return pd.Series(lc @ wm / (wm @ wm), index=units)
# tiers
TG = pd.read_csv(f"{TD}/groups.tsv", sep="\t", dtype={"unit_id": str, "patient_id": str}); TS = np.load(f"{TD}/sums_decontx.npy").astype(np.float64)
mrow = (groups.view == "malignant").values & (groups.n_cells.values >= 20)
side = {"all": mal_proj(sums[mrow], groups.unit_id[mrow].values, groups.source[mrow].values)}
for t in ["hc", "strict"]:
    r = (TG.tier == t).values & (TG.n_cells.values >= 20); side[t] = mal_proj(TS[r], TG.unit_id[r].values, TG.source[r].values)
orig = side_view("malignant").dropna(); sh = orig.index.intersection(side["all"].index)
recon_r = float(np.corrcoef(orig[sh], side["all"][sh])[0, 1]); print("reconstruction r (all-cell projection vs fitted-data projection):", round(recon_r, 4))
def centre(x, s): return x - x.groupby(s).transform("mean")
def ptest(a, b):
    d = pd.DataFrame({"a": a, "b": b}).dropna(); d["s"] = src.reindex(d.index).values; d = d[d.s.map(d.s.value_counts()) >= 3]
    A, B = centre(d.a, d.s).values, centre(d.b, d.s).values; r = A @ B / np.sqrt((A @ A) * (B @ B))
    gr = [np.where(d.s.values == u)[0] for u in d.s.unique()]; hits = 0
    for _ in range(NP):
        Bp = B.copy()
        for g_ in gr: Bp[g_] = B[rng.permutation(g_)]
        hits += abs(A @ Bp / np.sqrt((A @ A) * (Bp @ Bp))) >= abs(r) - 1e-12
    return float(r), (1 + hits) / (NP + 1), len(d)
# test 2: coupling on the same units
common = side["all"].index.intersection(side["hc"].index).intersection(side["strict"].index)
rows = []
for v in [x for x in Y if x != "malignant"]:
    tv = side_view(v)
    for t in ["all", "hc", "strict"]:
        r, p, n = ptest(side[t].reindex(common), tv); rows.append({"tme_view": v, "tier": t, "r": r, "p_perm": p, "n": n})
T2 = pd.DataFrame(rows); base = T2[T2.tier == "all"].set_index("tme_view").r
T2["retention_vs_all"] = T2.r / T2.tme_view.map(base); T2.round(4).to_csv(f"{OUT}/tier_coupling.tsv", sep="\t", index=False)
print("== test 2: malignant F9 side by tier vs TME sides (same", len(common), "units)")
print(T2.pivot(index="tme_view", columns="tier", values="r").round(3).to_string()); print(T2.pivot(index="tme_view", columns="tier", values="p_perm").round(4).to_string())
print(T2.pivot(index="tme_view", columns="tier", values="retention_vs_all").round(2).to_string())
keep2 = {t: bool(((T2[T2.tier == t].retention_vs_all >= 0.7) & (T2[T2.tier == t].p_perm < 0.05)).sum() >= 3) for t in ["hc", "strict"]}
# test 1a: paired lc vs hc within unit (uncentred projection; source offsets cancel)
r_hc = (TG.tier == "hc").values & (TG.n_cells.values >= 20); r_lc = (TG.tier == "lc").values & (TG.n_cells.values >= 20)
ph = mal_proj(TS[r_hc], TG.unit_id[r_hc].values, TG.source[r_hc].values, centre=False)
pl = mal_proj(TS[r_lc], TG.unit_id[r_lc].values, TG.source[r_lc].values, centre=False)
pu = ph.index.intersection(pl.index); sd = side["all"].std()
d = ((pl[pu] - ph[pu]) / sd).values; obs_ = d.mean(); flips = np.array([(d * rng.choice([-1, 1], len(d))).mean() for _ in range(NP)])
p1a = (1 + (np.abs(flips) >= abs(obs_)).sum()) / (NP + 1)
print(f"== test 1a: lc - hc on F9 malignant projection, {len(pu)} paired units ({src.reindex(pu).nunique()} sources): mean {obs_:.3f} SD units, "
      f"fraction negative {np.mean(d < 0):.2f}, sign-flip p {p1a:.4f}")
# per-pole genes
wv = W["malignant"]; wv.index = fm; neg = wv.nsmallest(30).index; pos = wv.nlargest(30).index
L_h = pd.DataFrame(ml.log_cpm(TS[r_hc][:, g0]), index=TG.unit_id[r_hc].values, columns=genes[g0]).loc[pu]
L_l = pd.DataFrame(ml.log_cpm(TS[r_lc][:, g0]), index=TG.unit_id[r_lc].values, columns=genes[g0]).loc[pu]
pole = pd.DataFrame({"negative_pole_lc_minus_hc": (L_l[neg] - L_h[neg]).mean(0), "positive_pole_lc_minus_hc": np.nan}, index=neg)
pole2 = pd.DataFrame({"positive_pole_lc_minus_hc": (L_l[pos] - L_h[pos]).mean(0)}, index=pos)
pd.concat([pole[["negative_pole_lc_minus_hc"]], pole2]).round(3).to_csv(f"{OUT}/pole_genes_lc_minus_hc.tsv", sep="\t")
print("mean log2 lc-hc: negative-pole genes", round(float((L_l[neg] - L_h[neg]).values.mean()), 3), "| positive-pole genes", round(float((L_l[pos] - L_h[pos]).values.mean()), 3))
print("negative pole, largest lc excess:", (L_l[neg] - L_h[neg]).mean(0).sort_values(ascending=False).head(10).round(2).to_dict())
# test 1b: original side vs lc fraction
nc = TG.pivot_table(index="unit_id", columns="tier", values="n_cells", aggfunc="sum").fillna(0)
lcf = np.arcsin(np.sqrt(nc["lc"] / (nc["lc"] + nc["hc"])))
r1b, p1b, n1b = ptest(orig, lcf.reindex(idx))
print(f"== test 1b: fitted F9 malignant side vs lc fraction (arcsine sqrt): r {r1b:.3f}, p {p1b:.4f}, n {n1b}")
res = {"reconstruction_r": recon_r, "n_common_units": int(len(common)), "test1a": {"n_pairs": int(len(pu)), "mean_lc_minus_hc_sd": float(obs_), "p_signflip": float(p1a)},
       "test1b": {"r": r1b, "p": float(p1b), "n": n1b},
       "contamination_supported": bool(obs_ < 0 and p1a < 0.05 and r1b < 0 and p1b < 0.05), "coupling_retained": keep2}
json.dump(res, open(f"{OUT}/tier_check_summary.json", "w"), indent=1); print(json.dumps(res, indent=1)); print("TIERCHECK_DONE")
