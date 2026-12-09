"""Does F9's malignant-TME co-variation survive removal of dissociation stress and of genes shared across views?
Per view, side_v = projection of the (source-centred) view matrix on the main-fit F9 weights.
Correlate the malignant side with each TME side: source-centred Pearson r, within-source permutation p (5,000).
Variants: (a) all features; (b) dropping genes in the top-100 |weight| of >=2 views (shared / possible ambient genes);
(c) both sides residualised on stress covariates (tme_v1 pilot F6 score = its dissociation-stress factor; malignant Mal_Stress MP score).
  python 06_f9_stress_check.py PB_DIR MAIN_DIR PILOT_MAIN_DIR MP_TABLE OUT_TSV"""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mofacell_lib as ml
PB, MAIN, PILOT, MPF, OUT = sys.argv[1:6]
rng = np.random.default_rng(20261209); F = "F9"
sums = np.load(f"{PB}/sums_decontx.npy").astype(np.float64)
groups = pd.read_csv(f"{PB}/groups.tsv", sep="\t", dtype={"unit_id": str})
genes = [x.strip() for x in open(f"{PB}/genes.txt")]
prep = ml.prepare_views(sums, groups, genes, sample_key="unit_id", min_cells=20, center=True)
Y, meta = prep["Y"], prep["samples"]
S = pd.read_csv(f"{MAIN}/samples.tsv", sep="\t", dtype={"sample": str})
assert (S["sample"].astype(str).values == meta["sample"].astype(str).values).all(), "sample order differs from main fit"
idx = meta["sample"].astype(str).values; src = pd.Series(meta["source"].values, index=idx)
W = {v: pd.read_csv(f"{MAIN}/weights_{v}.tsv.gz", sep="\t", index_col=0)[F] for v in Y}
feat = {v: [f.split("::", 1)[1] for f in prep["features"][v]] for v in Y}
top = {v: set(pd.Series(W[v].values, index=feat[v]).abs().nlargest(100).index) for v in Y}
cnt = pd.Series([g for v in Y for g in top[v]]).value_counts(); shared = set(cnt[cnt >= 2].index)
print("genes in top-100 of >=2 views:", len(shared), sorted(shared)[:60])
def side(v, drop=()):
    keep = np.array([g not in drop for g in feat[v]]); w = W[v].values[keep]; y = Y[v][:, keep]
    s = y @ w / (w @ w); return pd.Series(s, index=idx)  # NaN rows stay NaN
P = pd.read_csv(f"{PILOT}/samples.tsv", sep="\t", dtype={"sample": str}).set_index("sample")
MP = pd.read_csv(MPF, sep="\t", dtype={"unit_id": str}); MP = MP.set_index(MP.columns[0])
cov = pd.DataFrame({"pilot_F6_stress": P["F6"].reindex(idx), "Mal_Stress": MP["Mal_Stress"].reindex(idx)}, index=idx)
def centre(x, s): return x - x.groupby(s).transform("mean")
def test(a, b, covs=None):
    d = pd.DataFrame({"a": a, "b": b}); d["src"] = src
    if covs is not None: d = d.join(covs)
    d = d.dropna(); d = d[d.src.map(d.src.value_counts()) >= 3]
    A, B = centre(d.a, d.src), centre(d.b, d.src)
    if covs is not None:
        X = np.column_stack([centre(d[c], d.src) for c in covs.columns])
        A = A - X @ np.linalg.lstsq(X, A, rcond=None)[0]; B = B - X @ np.linalg.lstsq(X, B, rcond=None)[0]
    A, B = np.asarray(A), np.asarray(B); r = A @ B / np.sqrt((A @ A) * (B @ B))
    codes = pd.factorize(d.src)[0]; groups_ = [np.where(codes == k)[0] for k in range(codes.max() + 1)]
    hits = 0
    for _ in range(5000):
        Bp = B.copy()
        for g in groups_: Bp[g] = B[rng.permutation(g)]
        hits += abs(A @ Bp / np.sqrt((A @ A) * (Bp @ Bp))) >= abs(r) - 1e-12
    return r, (1 + hits) / 5001, len(d)
rows = []
mal_all, mal_drop = side("malignant"), side("malignant", shared)
for v in [x for x in Y if x != "malignant"]:
    for name, a, b, c in [("all_features", mal_all, side(v), None),
                          ("drop_shared_top_genes", mal_drop, side(v, shared), None),
                          ("all_features_adj_stress", mal_all, side(v), cov),
                          ("drop_shared_adj_stress", mal_drop, side(v, shared), cov)]:
        r, p, n = test(a, b, c); rows.append({"tme_view": v, "variant": name, "r": round(r, 3), "p_perm": round(p, 4), "n": n})
T = pd.DataFrame(rows); T.to_csv(OUT, sep="\t", index=False)
print(T.pivot(index="tme_view", columns="variant", values="r").to_string())
print(T.pivot(index="tme_view", columns="variant", values="p_perm").to_string())
print("F9CHECK_DONE")
