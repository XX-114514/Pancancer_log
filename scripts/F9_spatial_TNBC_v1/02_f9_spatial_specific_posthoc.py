"""POST-HOC variant of 01 (written after the main result): lineage signatures restricted to genes whose mean CP10k in lineage L is >= 3x that in malignant cells, and genes shared with the malignant signature removed (guards against transcript spill-over between neighbouring cells).
F9 spatial tests SP1-SP3 on TNBC Xenium 5K (rules in ../PLAN.md). Read-only on inputs.
  python 01_f9_spatial.py H5AD PRED_PKL MOFA_MAIN_DIR OUT NPROC [--bin 100] [--edge 0] [--tag main] [--nnull 200]"""
import sys, os, json, argparse
import numpy as np, pandas as pd, h5py, scipy.sparse as sp
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
from multiprocessing import Pool
ap = argparse.ArgumentParser(); ap.add_argument("h5ad"); ap.add_argument("pred"); ap.add_argument("mofa"); ap.add_argument("out"); ap.add_argument("nproc", type=int)
ap.add_argument("--bin", type=float, default=100.0); ap.add_argument("--edge", type=int, default=0); ap.add_argument("--tag", default="main"); ap.add_argument("--nnull", type=int, default=200)
ap.add_argument("--sp2", action="store_true", help="also run SP2/SP3 (main run only)")
a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
SEED = 20261209; MIN_CELLS, MIN_TX, MIN_BINS = 5, 300, 30
LIN = ["malignant", "stromal", "myeloid", "T_NK", "endothelial"]
def lineage(p):
    if p == "Malignant": return "malignant"
    if p.startswith("Str_") or p == "Stromal_other": return "stromal"
    if p.startswith("Mye_") or p == "Myeloid_other": return "myeloid"
    if p.startswith(("CD4T_", "CD8T_", "ILC_NK_")) or p == "T_NK_other": return "T_NK"
    if p.startswith("EC_") or p == "Endothelial_other": return "endothelial"
    return None
HYPOXIA = ["SLC2A1", "ADM", "HK2", "NDRG1", "ENO2", "PGK1", "CA9", "BNIP3", "VEGFA", "P4HA1", "ANKRD37", "LDHA", "PDK1", "ERO1A",
           "EGLN3", "BHLHE40", "PFKFB3", "ALDOA", "MXI1", "KDM3A", "INSIG2", "P4HA2", "FAM162A"]
f = h5py.File(a.h5ad, "r")
def col(k):
    x = f["obs"][k]
    if isinstance(x, h5py.Group): return np.asarray(x["categories"][:]).astype(str)[x["codes"][:]]
    x = x[:]; return x.astype(str) if x.dtype.kind in "SO" else x
idx = col(f["obs"].attrs.get("_index", "_index")); genes = col_v = f["var"][f["var"].attrs.get("_index", "_index")][:].astype(str)
obs = pd.DataFrame({"patient": col("patient_key"), "x": col("x_centroid").astype(float), "y": col("y_centroid").astype(float), "panel": col("panel")}, index=idx)
X = sp.csr_matrix((f["X"]["data"][:], f["X"]["indices"][:], f["X"]["indptr"][:]), shape=(len(idx), len(genes)))
P = pd.read_pickle(a.pred).set_index("cell")
assert (P.index.values == obs.index.values).all(), "annotation order differs from h5ad"
obs["lin"] = [lineage(p) for p in P.pred.values]
# genes measured in every panel
meas = np.ones(len(genes), bool)
for pn in obs.panel.unique():
    m = (obs.panel == pn).values; meas &= np.asarray(X[m].sum(0)).ravel() > 0
gpos = {g: i for i, g in enumerate(genes) if meas[i]}
sig = {}
for v in LIN:
    W = pd.read_csv(f"{a.mofa}/weights_{v}.tsv.gz", sep="\t", index_col=0)["F9"]; W.index = [i.split("::", 1)[1] for i in W.index]
    sig[v] = ([gpos[g] for g in W.nlargest(50).index if g in gpos], [gpos[g] for g in W.nsmallest(50).index if g in gpos])
hyp = [gpos[g] for g in HYPOXIA if g in gpos]
def lin_mean(v):
    m = (obs.lin == v).values; M = X[m]; tot = np.asarray(M.sum(1)).ravel(); tot[tot == 0] = 1
    return np.asarray(sp.diags(1e4 / tot) @ M).mean(0).ravel() if False else np.asarray((sp.diags(1e4 / tot) @ M).mean(0)).ravel()
mmean = lin_mean("malignant"); malset = set(sig["malignant"][0]) | set(sig["malignant"][1])
spec_log = {}
for v in LIN[1:]:
    lm = lin_mean(v); keep = lambda gl: [g for g in gl if lm[g] >= 3 * mmean[g] and g not in malset]
    p0, n0 = sig[v]; sig[v] = (keep(p0), keep(n0)); spec_log[v] = {"pos": [str(genes[g]) for g in sig[v][0]], "neg": [str(genes[g]) for g in sig[v][1]]}
print("SPECIFIC", json.dumps(spec_log), flush=True)
others = np.vstack([lin_mean(v) for v in LIN[1:]]).max(0)
malspec = np.array([g for g in np.nonzero(meas)[0] if mmean[g] >= 3 * others[g] and g not in set(hyp)])
print("malignant-specific genes for SP2 null:", len(malspec), flush=True)
def matched_spec(meanexpr, members, rng, k):
    e = pd.Series(meanexpr[malspec], index=malspec); dec = pd.qcut(e.rank(method="first"), 5, labels=False)
    me = pd.Series(meanexpr[members], index=members); cuts = e.quantile([0.2, 0.4, 0.6, 0.8]).values
    q = np.digitize(me.values, cuts); pools = {i: dec.index[dec.values == i].values for i in range(5)}
    return np.array([[rng.choice(pools[qq]) for qq in q] for _ in range(k)])
meta = {"genes_measured_all_panels": int(meas.sum()), "signature_sizes": {v: [len(p), len(n)] for v, (p, n) in sig.items()},
        "hypoxia_genes": [g for g in HYPOXIA if g in gpos], "cells_by_lineage": obs.lin.value_counts().to_dict(), "bin_um": a.bin, "edge_bins_excluded": a.edge}
print(json.dumps(meta), flush=True); json.dump(meta, open(f"{a.out}/meta_{a.tag}.json", "w"), indent=1)
mg = np.nonzero(meas)[0]
def lcp(M):  # rows pseudobulk counts -> log2 CP10k
    tot = M.sum(1, keepdims=True); return np.log2(1 + 1e4 * M / np.maximum(tot, 1)), tot.ravel()
def matched(meanexpr, members, rng, k):
    dec = pd.qcut(pd.Series(meanexpr[mg]).rank(method="first"), 10, labels=False).values; d = pd.Series(dec, index=mg)
    excl = set(members); pools = {q: np.array([g for g in d.index[d.values == q] if g not in excl]) for q in range(10)}
    return np.array([[rng.choice(pools[d[g]]) for g in members] for _ in range(k)])  # k x len(members)
def score(L, pos, neg): return L[:, pos].mean(1) - (L[:, neg].mean(1) if len(neg) else 0)
def resid(y, Z):
    Z = np.column_stack([np.ones(len(y)), Z]); return y - Z @ np.linalg.lstsq(Z, y, rcond=None)[0]
def pcor(a_, b_, Z): ra, rb = resid(a_, Z), resid(b_, Z); return float(ra @ rb / np.sqrt((ra @ ra) * (rb @ rb)))
def edge_mask(bx, by):
    occ = set(zip(bx, by)); dist = {}
    frontier = {c for c in occ if sum((c[0] + i, c[1] + j) in occ for i in (-1, 0, 1) for j in (-1, 0, 1) if i or j) < 8}
    for d in range(a.edge):
        for c in frontier: dist.setdefault(c, d)
        nxt = set()
        for c in frontier:
            for i in (-1, 0, 1):
                for j in (-1, 0, 1):
                    n = (c[0] + i, c[1] + j)
                    if n in occ and n not in dist: nxt.add(n)
        frontier = nxt
    return np.array([(x_, y_) not in dist for x_, y_ in zip(bx, by)])
def patient(pid):
    rng = np.random.default_rng(SEED + int("".join(ch for ch in pid if ch.isdigit()) or 0))
    o = obs[obs.patient == pid]; rows = np.nonzero((obs.patient == pid).values)[0]; Xp = X[rows]
    bx, by = np.floor(o.x.values / a.bin).astype(int), np.floor(o.y.values / a.bin).astype(int)
    key = bx * 100000 + by
    out = {"patient": pid}; B = {}
    for v in LIN:
        m = (o.lin == v).values
        if m.sum() == 0: continue
        codes, uniq = pd.factorize(key[m]); A = sp.csr_matrix((np.ones(m.sum()), (codes, np.arange(m.sum()))), shape=(len(uniq), m.sum()))
        M = (A @ Xp[m]).toarray().astype(float); n = np.bincount(codes)
        L, tot = lcp(M); ok = (n >= MIN_CELLS) & (tot >= MIN_TX)
        B[v] = pd.DataFrame({"key": uniq[ok], "tot": np.log(tot[ok])}).assign(_L=list(L[ok]))
    if "malignant" not in B: return out, None
    if a.edge:
        allk = pd.unique(key); em = edge_mask(allk // 100000, allk % 100000); interior = set(allk[em])
        for v in B: B[v] = B[v][B[v].key.isin(interior)]
    mal = B["malignant"].set_index("key"); Lm = np.vstack(mal._L.values) if len(mal) else None
    out["n_bins_malignant"] = len(mal)
    if Lm is not None and len(mal): out["mal_score_raw_mean"] = float(score(Lm, *sig["malignant"]).mean())
    for v in LIN[1:]:
        if v not in B: continue
        d = B[v].set_index("key"); sh = mal.index.intersection(d.index)
        out[f"n_bins_{v}"] = len(sh)
        if len(sh) < MIN_BINS: continue
        Lmv = np.vstack(mal.loc[sh, "_L"].values); Lv = np.vstack(d.loc[sh, "_L"].values); Z = np.column_stack([mal.loc[sh, "tot"].values, d.loc[sh, "tot"].values])
        sm = score(Lmv, *sig["malignant"]); obs_r = pcor(sm, score(Lv, *sig[v]), Z)
        mean_e = Lv.mean(0); pos, neg = sig[v]
        NP_ = matched(mean_e, pos, rng, a.nnull); NN_ = matched(mean_e, neg, rng, a.nnull) if len(neg) else [[]] * a.nnull
        null = np.array([pcor(sm, score(Lv, list(NP_[k]), list(NN_[k]) if len(neg) else []), Z) for k in range(a.nnull)])
        out[f"r_{v}"] = obs_r; out[f"nullmed_{v}"] = float(np.median(null)); out[f"stat_{v}"] = obs_r - float(np.median(null))
        out[f"null_{v}"] = (null - np.median(null)).tolist()
    if not a.sp2: return out, None
    # SP2: malignant hypoxia vs distance to nearest endothelial cell
    mm = (o.lin == "malignant").values; em_ = (o.lin == "endothelial").values
    if em_.sum() >= 20 and mm.sum() >= 100:
        dist = cKDTree(o[["x", "y"]].values[em_]).query(o[["x", "y"]].values[mm])[0]
        db = np.digitize(dist, [25, 50, 100, 200]); A = sp.csr_matrix((np.ones(mm.sum()), (db, np.arange(mm.sum()))), shape=(5, mm.sum()))
        M = (A @ Xp[mm]).toarray().astype(float); n = np.bincount(db, minlength=5); L, tot = lcp(M); ok = n >= 20
        out["sp2_bins"] = int(ok.sum()); out["sp2_n_by_bin"] = n.tolist()
        if ok.sum() >= 3:
            lev = np.arange(5)[ok]; Lk = L[ok]
            out["rho_hyp"] = float(spearmanr(lev, Lk[:, hyp].mean(1))[0]); out["rho_f9mal"] = float(spearmanr(lev, score(Lk, *sig["malignant"]))[0])
            out["rho_depth"] = float(spearmanr(lev, np.log(tot[ok] / n[ok]))[0])
            Nh = matched_spec(Lk.mean(0), hyp, rng, a.nnull); nh = np.array([spearmanr(lev, Lk[:, list(Nh[k])].mean(1))[0] for k in range(a.nnull)])
            nh = np.nan_to_num(nh); out["rho_hyp_nullmed"] = float(np.median(nh)); out["null_hyp"] = (nh - np.median(nh)).tolist()
            out["stat_hyp"] = out["rho_hyp"] - float(np.median(nh))
    # SP3 bin-level malignant raw scores for variance decomposition
    sc = score(Lm, *sig["malignant"]) if Lm is not None and len(mal) else np.array([])
    return out, sc
if __name__ == "__main__":
    pids = sorted(obs.patient.unique())
    with Pool(a.nproc) as p: res = p.map(patient, pids)
    rows = [r for r, _ in res]; rng = np.random.default_rng(SEED)
    D = pd.DataFrame([{k: v for k, v in r.items() if not k.startswith("null_")} for r in rows])
    D.to_csv(f"{a.out}/per_patient_{a.tag}_PRIVATE.tsv", sep="\t", index=False)
    summ = {"tag": a.tag, "patients": len(pids)}
    def cohort(statkey, nullkey):
        ok = [r for r in rows if statkey in r and np.isfinite(r[statkey])]
        if len(ok) < 10: return {"n": len(ok), "note": "fewer than 10 patients"}
        s = np.array([r[statkey] for r in ok]); obs_ = s.mean()
        flips = np.array([(s * rng.choice([-1, 1], len(s))).mean() for _ in range(10000)]); p_flip = (1 + (np.abs(flips) >= abs(obs_)).sum()) / 10001
        N = np.array([r[nullkey] for r in ok]).mean(0); p_gene = (1 + (N >= obs_).sum()) / (len(N) + 1)
        return {"n": len(ok), "mean_stat": float(obs_), "mean_raw": float(np.mean([r[statkey.replace("stat_", "r_") if statkey.startswith("stat_") and statkey != "stat_hyp" else "rho_hyp"] for r in ok])),
                "frac_positive": float((s > 0).mean()), "p_signflip": float(p_flip), "p_gene_null": float(p_gene)}
    for v in LIN[1:]: summ[f"SP1_{v}"] = cohort(f"stat_{v}", f"null_{v}")
    sp1 = {v: summ[f"SP1_{v}"] for v in LIN[1:]}
    def passed(c): return c.get("n", 0) >= 10 and c["mean_stat"] > 0 and c["p_signflip"] < 0.05 and c["p_gene_null"] < 0.05
    summ["SP1_supported"] = bool(passed(sp1["stromal"]) and sum(passed(sp1[v]) for v in ["myeloid", "T_NK", "endothelial"]) >= 2)
    if a.sp2:
        summ["SP2_hypoxia_vs_vessel_distance"] = cohort("stat_hyp", "null_hyp")
        ok = [r for r in rows if "rho_f9mal" in r]
        summ["SP2_descriptive"] = {"mean_rho_f9_malignant": float(np.nanmean([r["rho_f9mal"] for r in ok])), "mean_rho_depth": float(np.nanmean([r["rho_depth"] for r in ok]))}
        c = summ["SP2_hypoxia_vs_vessel_distance"]; summ["SP2_supported"] = bool(c.get("n", 0) >= 10 and c["mean_stat"] > 0 and c["p_signflip"] < 0.05 and c["p_gene_null"] < 0.05)
        sc = [(r["patient"], s) for r, (_, s) in zip(rows, res) if s is not None and len(s)]
        allv = np.concatenate([s for _, s in sc]); between = np.var([s.mean() for _, s in sc]) ; within = np.mean([s.var() for _, s in sc])
        summ["SP3_variance"] = {"between_patient_var_of_means": float(between), "mean_within_patient_var": float(within), "between_fraction": float(between / (between + within))}
    json.dump(summ, open(f"{a.out}/summary_{a.tag}.json", "w"), indent=1); print(json.dumps(summ, indent=1)); print("SPATIAL_DONE", a.tag, flush=True)
