"""F9 spatial replication (rules in ../PLAN.md). Section-level SP1/SP2, aggregated to patients (RCC) or sections (MEL).
Primary: SP1 with the original signatures; SP2 with the malignant-specific gene null.
Secondary: SP1 with lineage-specific signatures; SP2 with the random matched-gene null.
  python 03_f9_spatial_replication.py H5AD PRED_PKL MOFA_MAIN_DIR OUT NPROC --unit patient|section --min-units N [--edge 3] [--region "Tumour core"] --tag TAG"""
import sys, os, json, argparse
import numpy as np, pandas as pd, h5py, scipy.sparse as sp
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
from multiprocessing import Pool
ap = argparse.ArgumentParser(); [ap.add_argument(x) for x in ["h5ad", "pred", "mofa", "out"]]; ap.add_argument("nproc", type=int)
ap.add_argument("--unit", required=True, choices=["patient", "section"]); ap.add_argument("--min-units", type=int, required=True)
ap.add_argument("--bin", type=float, default=100.0); ap.add_argument("--edge", type=int, default=0); ap.add_argument("--region", default=None)
ap.add_argument("--tag", required=True); ap.add_argument("--nnull", type=int, default=200)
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
idx = col(f["obs"].attrs.get("_index", "_index")); genes = f["var"][f["var"].attrs.get("_index", "_index")][:].astype(str)
Xg = f["layers"]["counts"] if "layers" in f and "counts" in f["layers"] else f["X"]
X = sp.csr_matrix((Xg["data"][:], Xg["indices"][:], Xg["indptr"][:]), shape=(len(idx), len(genes)))
Pd = pd.read_pickle(a.pred)
assert (Pd.cell.values == idx).all(), "annotation order differs from h5ad"
obs = pd.DataFrame({"patient": Pd.patient.values, "section": Pd.section.values, "x": col("x_centroid").astype(float), "y": col("y_centroid").astype(float),
                    "lin": [lineage(p) for p in Pd.pred.values]}, index=idx)
if a.region:
    keep = (Pd.region.values == a.region); obs, X = obs[keep], X[keep]
meas = np.asarray(X.sum(0)).ravel() > 0; gpos = {g: i for i, g in enumerate(genes) if meas[i]}; mg = np.nonzero(meas)[0]
sig = {}
for v in LIN:
    W = pd.read_csv(f"{a.mofa}/weights_{v}.tsv.gz", sep="\t", index_col=0)["F9"]; W.index = [i.split("::", 1)[1] for i in W.index]
    sig[v] = ([gpos[g] for g in W.nlargest(50).index if g in gpos], [gpos[g] for g in W.nsmallest(50).index if g in gpos])
hyp = [gpos[g] for g in HYPOXIA if g in gpos]
def lin_mean(v):
    m = (obs.lin == v).values; M = X[m]; tot = np.asarray(M.sum(1)).ravel(); tot[tot == 0] = 1
    return np.asarray((sp.diags(1e4 / tot) @ M).mean(0)).ravel()
LM = {v: lin_mean(v) for v in LIN}; malset = set(sig["malignant"][0]) | set(sig["malignant"][1])
sig_spec = {v: tuple([g for g in gl if LM[v][g] >= 3 * LM["malignant"][g] and g not in malset] for gl in sig[v]) for v in LIN[1:]}
others = np.vstack([LM[v] for v in LIN[1:]]).max(0); malspec = np.array([g for g in mg if LM["malignant"][g] >= 3 * others[g] and g not in set(hyp)])
meta = {"cells_by_lineage": obs.lin.value_counts().to_dict(), "signature_sizes": {v: [len(p), len(n)] for v, (p, n) in sig.items()},
        "specific_sizes": {v: [len(p), len(n)] for v, (p, n) in sig_spec.items()}, "specific_genes": {v: [[str(genes[g]) for g in gl] for gl in sig_spec[v]] for v in sig_spec},
        "hypoxia_genes": [str(genes[g]) for g in hyp], "malignant_specific_null_pool": int(len(malspec)), "sections": int(obs.section.nunique()), "patients": int(obs.patient.nunique())}
print(json.dumps(meta), flush=True); json.dump(meta, open(f"{a.out}/meta_{a.tag}.json", "w"), indent=1)
def lcp(M): tot = M.sum(1, keepdims=True); return np.log2(1 + 1e4 * M / np.maximum(tot, 1)), tot.ravel()
def matched(meanexpr, members, rng, k, pool=None):
    pool = mg if pool is None else pool
    e = pd.Series(meanexpr[pool], index=pool); excl = set(members); cuts = e.quantile(np.linspace(0.1, 0.9, 9)).values
    qe = np.digitize(e.values, cuts); pools = {q: np.array([g for g in e.index[qe == q] if g not in excl]) for q in range(10)}
    qm = np.digitize(meanexpr[members], cuts)
    return np.array([[rng.choice(pools[q] if len(pools[q]) else e.index.values) for q in qm] for _ in range(k)])
def score(L, pos, neg): return L[:, list(pos)].mean(1) - (L[:, list(neg)].mean(1) if len(neg) else 0)
def resid(y, Z): Z = np.column_stack([np.ones(len(y)), Z]); return y - Z @ np.linalg.lstsq(Z, y, rcond=None)[0]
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
def section(sec):
    rng = np.random.default_rng(SEED + abs(hash(sec)) % 100000)
    rows = np.nonzero((obs.section == sec).values)[0]; o = obs.iloc[rows]; Xp = X[rows]
    out = {"section": sec, "patient": o.patient.iloc[0]}
    bx, by = np.floor(o.x.values / a.bin).astype(int), np.floor(o.y.values / a.bin).astype(int); key = bx * 100000 + by
    B = {}
    for v in LIN:
        m = (o.lin == v).values
        if m.sum() == 0: continue
        codes, uniq = pd.factorize(key[m]); A = sp.csr_matrix((np.ones(m.sum()), (codes, np.arange(m.sum()))), shape=(len(uniq), m.sum()))
        M = (A @ Xp[m]).toarray().astype(float); n = np.bincount(codes); L, tot = lcp(M); ok = (n >= MIN_CELLS) & (tot >= MIN_TX)
        B[v] = pd.DataFrame({"key": uniq[ok], "tot": np.log(np.maximum(tot[ok], 1))}).assign(_L=list(L[ok]))
    if "malignant" not in B: return out
    if a.edge:
        allk = pd.unique(key); em = edge_mask(allk // 100000, allk % 100000); interior = set(allk[em])
        for v in B: B[v] = B[v][B[v].key.isin(interior)]
    mal = B["malignant"].set_index("key")
    for v in LIN[1:]:
        if v not in B: continue
        d = B[v].set_index("key"); sh = mal.index.intersection(d.index); out[f"n_bins_{v}"] = len(sh)
        if len(sh) < MIN_BINS: continue
        Lmv = np.vstack(mal.loc[sh, "_L"].values); Lv = np.vstack(d.loc[sh, "_L"].values); Z = np.column_stack([mal.loc[sh, "tot"].values, d.loc[sh, "tot"].values])
        sm = score(Lmv, *sig["malignant"]); me = Lv.mean(0)
        for tag, sg in [("", sig[v]), ("spec_", sig_spec[v])]:
            pos, neg = sg
            if len(pos) < 3: continue
            r = pcor(sm, score(Lv, pos, neg), Z); NP_ = matched(me, pos, rng, a.nnull); NN_ = matched(me, neg, rng, a.nnull) if len(neg) else None
            null = np.array([pcor(sm, score(Lv, NP_[k], NN_[k] if NN_ is not None else []), Z) for k in range(a.nnull)])
            out[f"{tag}r_{v}"] = r; out[f"{tag}stat_{v}"] = r - float(np.median(null)); out[f"{tag}null_{v}"] = (null - np.median(null)).tolist()
    mm = (o.lin == "malignant").values; em_ = (o.lin == "endothelial").values
    if em_.sum() >= 20 and mm.sum() >= 100:
        dist = cKDTree(o[["x", "y"]].values[em_]).query(o[["x", "y"]].values[mm])[0]
        db = np.digitize(dist, [25, 50, 100, 200]); A = sp.csr_matrix((np.ones(mm.sum()), (db, np.arange(mm.sum()))), shape=(5, mm.sum()))
        M = (A @ Xp[mm]).toarray().astype(float); n = np.bincount(db, minlength=5); L, tot = lcp(M); ok = n >= 20
        if ok.sum() >= 3:
            lev = np.arange(5)[ok]; Lk = L[ok]; out["rho_hyp"] = float(spearmanr(lev, Lk[:, hyp].mean(1))[0])
            out["rho_f9mal"] = float(spearmanr(lev, score(Lk, *sig["malignant"]))[0]); out["rho_depth"] = float(spearmanr(lev, np.log(tot[ok] / n[ok]))[0])
            for tag, pool in [("spec", malspec), ("rand", None)]:
                Nh = matched(Lk.mean(0), hyp, rng, a.nnull, pool); nh = np.nan_to_num(np.array([spearmanr(lev, Lk[:, Nh[k]].mean(1))[0] for k in range(a.nnull)]))
                out[f"stat_hyp_{tag}"] = out["rho_hyp"] - float(np.median(nh)); out[f"null_hyp_{tag}"] = (nh - np.median(nh)).tolist(); out[f"nullmed_hyp_{tag}"] = float(np.median(nh))
    return out
if __name__ == "__main__":
    secs = sorted(obs.section.unique())
    with Pool(a.nproc) as p: rows = p.map(section, secs)
    pd.DataFrame([{k: v for k, v in r.items() if "null_" not in k} for r in rows]).to_csv(f"{a.out}/per_section_{a.tag}_PRIVATE.tsv", sep="\t", index=False)
    rng = np.random.default_rng(SEED)
    def units(statkey, nullkey):
        ok = [r for r in rows if statkey in r and np.isfinite(r[statkey])]
        if a.unit == "section": return [(r[statkey], np.array(r[nullkey]), r[statkey.replace("stat_", "r_")] if "hyp" not in statkey else r["rho_hyp"]) for r in ok]
        by = {}
        for r in ok: by.setdefault(r["patient"], []).append(r)
        return [(np.mean([r[statkey] for r in rs]), np.mean([r[nullkey] for r in rs], 0), np.mean([r[statkey.replace("stat_", "r_")] if "hyp" not in statkey else r["rho_hyp"] for r in rs])) for rs in by.values()]
    def cohort(statkey, nullkey):
        u = units(statkey, nullkey)
        if len(u) < a.min_units: return {"n": len(u), "note": f"fewer than {a.min_units} {a.unit}s"}
        s = np.array([x[0] for x in u]); N = np.array([x[1] for x in u]).mean(0); obs_ = s.mean()
        flips = np.array([(s * rng.choice([-1, 1], len(s))).mean() for _ in range(10000)])
        return {"n": len(u), "mean_stat": float(obs_), "mean_raw": float(np.mean([x[2] for x in u])), "frac_positive": float((s > 0).mean()),
                "p_signflip": float((1 + (np.abs(flips) >= abs(obs_)).sum()) / 10001), "p_gene_null": float((1 + (N >= obs_).sum()) / (len(N) + 1))}
    def passed(c): return c.get("n", 0) >= a.min_units and c["mean_stat"] > 0 and c["p_signflip"] < 0.05 and c["p_gene_null"] < 0.05
    summ = {"tag": a.tag, "unit": a.unit, "sections": len(secs)}
    for pre in ["", "spec_"]:
        for v in LIN[1:]: summ[f"SP1_{pre}{v}"] = cohort(f"{pre}stat_{v}", f"{pre}null_{v}")
        summ[f"SP1_{pre}supported"] = bool(passed(summ[f"SP1_{pre}stromal"]) and sum(passed(summ[f"SP1_{pre}{v}"]) for v in ["myeloid", "T_NK", "endothelial"]) >= 2)
    for tag in ["spec", "rand"]: summ[f"SP2_{tag}"] = cohort(f"stat_hyp_{tag}", f"null_hyp_{tag}")
    summ["SP2_supported_primary"] = bool(passed(summ["SP2_spec"]))
    ok = [r for r in rows if "rho_hyp" in r]
    summ["SP2_descriptive"] = {"mean_rho_hyp": float(np.mean([r["rho_hyp"] for r in ok])) if ok else None, "nullmed_spec": float(np.mean([r["nullmed_hyp_spec"] for r in ok])) if ok else None,
                               "nullmed_rand": float(np.mean([r["nullmed_hyp_rand"] for r in ok])) if ok else None,
                               "mean_rho_f9_malignant": float(np.mean([r["rho_f9mal"] for r in ok])) if ok else None, "mean_rho_depth": float(np.mean([r["rho_depth"] for r in ok])) if ok else None}
    summ["replicated"] = bool(summ["SP1_supported"] and summ["SP2_supported_primary"])
    json.dump(summ, open(f"{a.out}/summary_{a.tag}.json", "w"), indent=1); print(json.dumps(summ, indent=1)); print("REPL_DONE", a.tag, flush=True)
