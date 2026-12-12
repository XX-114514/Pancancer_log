"""Tex-anchored tests E1 / E2 / E3 exactly as pre-registered (docs/ICI_ATLAS_V2_TEX_ANCHOR_PREREG_20261212.md).
Fractions are within-compartment; every variable is turned into a normal score within its source and centred, then pooled.
Only two kinds of p value are produced: a within-source permutation p that shuffles whole patient blocks, and (for the
exploratory myeloid proxy) a matched-gene null p. Model standard errors and Wald z are never computed. BH per family;
leave-one-source-out for the main claims. Three anchors are run in parallel and all three are reported.
usage: 51_tex_tests.py UNIT_DIR OUT_DIR [--perm 10000] [--perm-loo 2000] [--high-conf] [--min-den 100]"""
import json, argparse, time
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import norm
p = argparse.ArgumentParser(); p.add_argument("units"); p.add_argument("out")
p.add_argument("--perm", type=int, default=10000); p.add_argument("--perm-loo", type=int, default=2000)
p.add_argument("--high-conf", action="store_true"); p.add_argument("--min-den", type=int, default=100)
p.add_argument("--min-units-per-source", type=int, default=5); p.add_argument("--seed", type=int, default=20261212)
a = p.parse_args(); out = Path(a.out); out.mkdir(parents=True, exist_ok=True); t0 = time.time(); rng = np.random.default_rng(a.seed)
say = lambda *m: print(*m, round(time.time() - t0), "s", flush=True)

ANCHORS = ["CD8_Tex", "CD8_Tex_GZMK", "CD8_Tex_union"]
PARTNERS = ["CD4_Treg", "CD4_Tph/Th1-CXCL13"]
CONTROLS = ["CD8_Tem_GZMK", "CD4_Tcm/Tm"]
DEN = {"CD8_Tex": "CD8", "CD8_Tex_GZMK": "CD8", "CD8_Tex_union": "CD8", "CD8_Tem_GZMK": "CD8",
       "CD4_Treg": "CD4", "CD4_Tph/Th1-CXCL13": "CD4", "CD4_Tcm/Tm": "CD4", "CD4_Tfh": "CD4"}
PROXIES = ["mye_frac_mregDC_LAMP3_CCR7", "mye_frac_CXCL9", "broad_B_plasma_frac"]

U = pd.read_csv(Path(a.units) / "tex_units_private.tsv.gz", sep="\t", index_col=0, low_memory=False)
truthy = lambda s: s.map({True: True, False: False, "True": True, "False": False, 1: True, 0: False}).fillna(False).astype(bool)
E = U[truthy(U.eligible_primary)].copy()
pre = "n_hi_" if a.high_conf else "n_"
for s, d in DEN.items():
    num = E.get(pre + s); den = E.get(pre + d)
    if num is None or den is None: E["f_" + s] = np.nan; continue
    ok = den.to_numpy() >= (a.min_den if not a.high_conf else max(50, a.min_den // 2))
    E["f_" + s] = np.where(ok, num.to_numpy() / np.maximum(den.to_numpy(), 1), np.nan)
say("eligible units", len(E), "patients", E.patient_key.nunique(), "sources", E.source.nunique(), "high_conf", a.high_conf)

# ---- within-source normal score, then centre; sources with < min units are dropped from that variable
def ns_within(df, col):
    v = df[col].to_numpy(float); z = np.full(len(df), np.nan)
    for s, idx in df.groupby("source").indices.items():
        ok = idx[np.isfinite(v[idx])]
        if len(ok) < a.min_units_per_source: continue
        r = pd.Series(v[ok]).rank(method="average").to_numpy(); zz = norm.ppf((r - 0.5) / len(ok)); z[ok] = zz - zz.mean()
    return z

# ---- patient-block permutation: whole blocks swapped within (source, block size)
def blocks(df):
    strata = {}
    for (s, pt), idx in df.groupby(["source", "patient_key"]).indices.items(): strata.setdefault((s, len(idx)), []).append(np.asarray(idx))
    return [v for v in strata.values() if len(v) >= 2], [v for v in strata.values() if len(v) < 2]
def permute(y, bl):
    yp = y.copy()
    for grp in bl:
        order = rng.permutation(len(grp))
        for i, g in enumerate(grp): yp[g] = y[grp[order[i]]]
    return yp

def pperm(stat_fn, y, df, nperm):
    bl, fixed = blocks(df); obs = stat_fn(y)
    if not np.isfinite(obs): return obs, np.nan, 0
    draws = np.array([stat_fn(permute(y, bl)) for _ in range(nperm)])
    draws = draws[np.isfinite(draws)]
    pv = (1 + int((np.abs(draws) >= abs(obs)).sum())) / (1 + len(draws)) if len(draws) else np.nan
    return obs, pv, int(sum(len(g) for g in fixed))

def corr_test(df, xa, xb, nperm, loo=True):
    d = df[np.isfinite(df["z_" + xa]) & np.isfinite(df["z_" + xb])]
    if len(d) < 20 or d.source.nunique() < 3: return None
    x = d["z_" + xa].to_numpy(); y = d["z_" + xb].to_numpy()
    f = lambda yy: float(np.corrcoef(x, yy)[0, 1])
    r, pv, nfix = pperm(f, y, d, nperm)
    row = dict(x=xa, y=xb, units=len(d), patients=int(d.patient_key.nunique()), sources=int(d.source.nunique()),
               r=round(r, 4), p_perm=pv, units_not_permutable=nfix)
    if loo:
        worst_p, worst_src, flip = 0.0, "", False
        for s in sorted(d.source.unique()):
            dd = d[d.source.ne(s)]
            if dd.source.nunique() < 3 or len(dd) < 20: continue
            xx = dd["z_" + xa].to_numpy(); ff = lambda yy: float(np.corrcoef(xx, yy)[0, 1])
            rr, pp, _ = pperm(ff, dd["z_" + xb].to_numpy(), dd, a.perm_loo)
            if np.sign(rr) != np.sign(r): flip = True
            if pp is not None and np.isfinite(pp) and pp > worst_p: worst_p, worst_src = pp, s
        row.update(loo_worst_p=round(worst_p, 4), loo_worst_source_removed=worst_src, loo_sign_flip=flip)
    return row

def group_test(df, var, nperm):
    d = df[np.isfinite(df["z_" + var]) & df.response.isin(["R", "NR"])]
    if d.empty: return None
    pt = d.groupby(["source", "patient_key"]).agg(z=("z_" + var, "mean"), g=("response", "first")).reset_index()
    if pt.g.nunique() < 2 or pt.groupby("g").size().min() < 5: return None
    z = pt.z.to_numpy(); g = (pt.g.to_numpy() == "R")
    f = lambda gg: float(z[gg.astype(bool)].mean() - z[~gg.astype(bool)].mean())
    gl = g.astype(float); obs = f(gl)
    draws = []
    for _ in range(nperm):
        pp = gl.copy()
        for s, idx in pt.groupby("source").indices.items(): pp[idx] = rng.permutation(gl[idx])
        draws.append(f(pp))
    draws = np.asarray(draws)
    return dict(variable=var, patients=len(pt), R=int(g.sum()), NR=int((~g).sum()), sources=int(pt.source.nunique()),
                diff_R_minus_NR=round(obs, 4), p_perm=(1 + int((np.abs(draws) >= abs(obs)).sum())) / (1 + len(draws)))

def paired_test(df, var, nperm, by_response=False):
    d = df[np.isfinite(df["z_" + var]) & df.phase.isin(["pre", "post"])]
    pt = d.groupby(["source", "patient_key", "phase"])["z_" + var].mean().unstack("phase")
    pt = pt.dropna(subset=["pre", "post"]) if {"pre", "post"} <= set(pt.columns) else pt.iloc[:0]
    if len(pt) < 8: return None
    dif = (pt["post"] - pt["pre"]).to_numpy(); src = pt.index.get_level_values(0).to_numpy()
    if not by_response:
        obs = float(dif.mean())
        draws = np.array([float((dif * rng.choice([-1.0, 1.0], len(dif))).mean()) for _ in range(nperm)])
        return dict(variable=var, patients=len(dif), sources=int(len(set(src))), mean_post_minus_pre=round(obs, 4),
                    p_perm=(1 + int((np.abs(draws) >= abs(obs)).sum())) / (1 + len(draws)))
    rp = df.groupby(["source", "patient_key"]).response.first().reindex(pt.index).to_numpy()
    m = np.isin(rp, ["R", "NR"])
    if m.sum() < 10 or len(set(rp[m])) < 2: return None
    dif, rp, src = dif[m], rp[m], src[m]; g = (rp == "R")
    if min(g.sum(), (~g).sum()) < 4: return None
    f = lambda gg: float(dif[gg].mean() - dif[~gg].mean())
    obs = f(g); draws = []
    for _ in range(nperm):
        pp = g.copy()
        for s in set(src): i = np.flatnonzero(src == s); pp[i] = rng.permutation(g[i])
        draws.append(f(pp))
    draws = np.asarray(draws)
    return dict(variable=var, patients=int(len(dif)), R=int(g.sum()), NR=int((~g).sum()), sources=int(len(set(src))),
                diff_change_R_minus_NR=round(obs, 4), p_perm=(1 + int((np.abs(draws) >= abs(obs)).sum())) / (1 + len(draws)))

def bh(df, col="p_perm"):
    q = np.full(len(df), np.nan); v = df[col].to_numpy(float); ok = np.flatnonzero(np.isfinite(v))
    if len(ok):
        o = ok[np.argsort(v[ok])]; n = len(o)
        qq = np.minimum.accumulate((v[o] * n / np.arange(n, 0, -1))[::-1])[::-1]
        q[o] = np.minimum(qq, 1)
    return df.assign(q_BH=np.round(q, 4))

for s in list(DEN) + PROXIES:
    if "f_" + s in E.columns: E["z_" + s] = ns_within(E, "f_" + s)
    elif s in E.columns: E["z_" + s] = ns_within(E, s)
say("variables scored")

fam = {}
# ---- E1 (all eligible sources, response not needed)
spec = ([("E1a", A, P2) for A in ANCHORS for P2 in PARTNERS] + [("E1b", PARTNERS[0], PARTNERS[1])]
        + [("E1c", A, c) for A in ANCHORS for c in CONTROLS])
rows = [(t, corr_test(E, x, y, a.perm)) for t, x, y in spec]
E1 = pd.DataFrame([dict(test=t, **r) for t, r in rows if r])
fam["E1"] = bh(E1); say("E1 done", len(E1))

# ---- E1d capture-scope strata (descriptive, no BH; direction check only)
d1d = []
for sc, d in E.groupby("capture_scope"):
    if d.source.nunique() < 3: continue
    for A in ANCHORS:
        for P2 in PARTNERS:
            r = corr_test(d, A, P2, max(1000, a.perm // 10), loo=False)
            if r: d1d.append(dict(capture_scope=sc, **r))
fam["E1d"] = pd.DataFrame(d1d); say("E1d done", len(d1d))

# ---- E2 by endpoint family
e2 = []
for efam, d in E[E.endpoint_family.isin(["pathological", "imaging_clinical"])].groupby("endpoint_family"):
    for v in ANCHORS + PARTNERS:
        r = group_test(d, v, a.perm)
        if r: e2.append(dict(test="E2a", endpoint_family=efam, **r))
    for A in ANCHORS:                                                                                      # E2b axis strength by response
        for P2 in PARTNERS:
            sub = {g: d[d.response.eq(g)] for g in ("R", "NR")}
            rr = {g: corr_test(sub[g], A, P2, max(1000, a.perm // 10), loo=False) for g in sub}
            if all(rr.values()):
                e2.append(dict(test="E2b", endpoint_family=efam, variable=A + " ~ " + P2, r_R=rr["R"]["r"], r_NR=rr["NR"]["r"],
                               diff_r=round(rr["R"]["r"] - rr["NR"]["r"], 4), patients=rr["R"]["patients"] + rr["NR"]["patients"],
                               p_perm=np.nan, note="difference of within-group correlations; no permutation p (patients per group too few)"))
E2 = pd.DataFrame(e2)
fam["E2_pathological"] = bh(E2[E2.endpoint_family.eq("pathological")]) if len(E2) else E2
fam["E2_imaging_clinical"] = bh(E2[E2.endpoint_family.eq("imaging_clinical")]) if len(E2) else E2
# E2c ordinal (GSE200996 only)
o = E[np.isfinite(E.response_ordinal.to_numpy(float))]
e2c = []
for v in ANCHORS + PARTNERS:
    d = o[np.isfinite(o["z_" + v])]
    if len(d) >= 10:
        from scipy.stats import spearmanr
        rho, _ = spearmanr(d.response_ordinal.to_numpy(float), d["f_" + v].to_numpy())
        e2c.append(dict(test="E2c", variable=v, units=len(d), sources=int(d.source.nunique()), spearman_rho=round(float(rho), 4),
                        p_perm=np.nan, note="Spearman only, single source, reported without inference"))
fam["E2c_ordinal"] = pd.DataFrame(e2c); say("E2 done", len(E2), len(e2c))

# ---- E3 paired
e3 = [dict(test="E3a", **r) for v in ANCHORS + PARTNERS for r in [paired_test(E, v, a.perm)] if r]
e3b = [dict(test="E3b", **r) for v in ANCHORS + PARTNERS for r in [paired_test(E, v, a.perm, by_response=True)] if r]
fam["E3"] = bh(pd.DataFrame(e3)) if e3 else pd.DataFrame()
fam["E3b"] = bh(pd.DataFrame(e3b)) if e3b else pd.DataFrame()
say("E3 done", len(e3), len(e3b))

# ---- secondary (exploratory): myeloid / B proxies, with the matched-gene null for mregDC
sec = []
nullf = Path(a.units) / "mregdc_gene_null_private.npy"
NULL = np.load(nullf) if nullf.exists() else None
NUNIT = pd.read_csv(Path(a.units) / "mregdc_gene_null_units.txt", header=None)[0].astype(str).to_numpy() if NULL is not None else None
for A in ANCHORS:
    for pr in PROXIES:
        if "z_" + pr not in E.columns: continue
        d = E[np.isfinite(E["z_" + A]) & np.isfinite(E["z_" + pr])]
        if pr.startswith("mye_"): d = d[truthy(d.myeloid_estimable)]
        r = corr_test(d, A, pr, max(1000, a.perm // 10), loo=False)
        if not r: continue
        r["test"] = "secondary"; r["gene_null_p"] = np.nan
        if pr == "mye_frac_mregDC_LAMP3_CCR7" and NULL is not None:
            pos = pd.Index(NUNIT).get_indexer(d.index); keep = pos >= 0
            if keep.all() and NULL.shape[1] > 0:
                x = d["z_" + A].to_numpy(); rs = []
                for t in range(NULL.shape[1]):
                    z = ns_within(d.assign(tmp=NULL[pos, t]), "tmp")
                    m = np.isfinite(z) & np.isfinite(x)
                    if m.sum() > 20: rs.append(float(np.corrcoef(x[m], z[m])[0, 1]))
                if rs: r["gene_null_p"] = (1 + int((np.abs(rs) >= abs(r["r"])).sum())) / (1 + len(rs))
        sec.append(r)
fam["secondary"] = bh(pd.DataFrame(sec)) if sec else pd.DataFrame()
say("secondary done", len(sec))

sfx = "_highconf" if a.high_conf else ""
for k, d in fam.items():
    if len(d): d.to_csv(out / f"tex_{k}{sfx}.tsv", sep="\t", index=False); print("==", k); print(d.to_string(index=False), flush=True)
json.dump(dict(units=int(len(E)), patients=int(E.patient_key.nunique()), sources=int(E.source.nunique()), anchors=ANCHORS,
               perm=a.perm, perm_loo=a.perm_loo, high_conf=bool(a.high_conf), min_den=a.min_den, seed=a.seed,
               families={k: int(len(v)) for k, v in fam.items()}, gene_null_pairs=int(NULL.shape[1]) if NULL is not None else 0,
               seconds=int(time.time() - t0)), open(out / f"receipt{sfx}.json", "w"), indent=1)
say("DONE")
