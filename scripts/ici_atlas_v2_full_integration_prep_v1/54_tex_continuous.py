"""C1 / C2 / C3: the Tex questions re-run on continuous program scores instead of discrete fine labels.

Spec: docs/ICI_ATLAS_V2_TEX_CONTINUOUS_SPEC_20261213.md. The gene programs, the score definition, the tests and the
falsifiable predictions were written down before any score was computed. Statistics are those of the two earlier
rounds: within-source normal score then centring, pooled Pearson r, whole-patient-block permutation for the
correlations, patient-level sign flips for the paired test, source-stratified label permutation for the response
test, BH inside each family, leave-one-source-out for the correlations. Model SE and Wald z are never computed.
Every reported statistic also gets a detection-rate-matched random-gene-set p; a statistic counts only if it passes
both. usage: 54_tex_continuous.py EXPR_DIR UNIT_DIR OUT_DIR [--perm 10000] [--perm-loo 2000] [--null-sets 1000]"""
import os, json, argparse, time
from pathlib import Path
p = argparse.ArgumentParser()
for k in ("expr", "units", "out"): p.add_argument(k)
p.add_argument("--perm", type=int, default=10000); p.add_argument("--perm-loo", type=int, default=2000)
p.add_argument("--null-sets", type=int, default=1000); p.add_argument("--det-tol", type=float, default=0.30)
p.add_argument("--min-units-per-source", type=int, default=5); p.add_argument("--min-genes", type=int, default=4)
p.add_argument("--seed", type=int, default=20261213)
a = p.parse_args()
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "8"
import numpy as np, pandas as pd
from scipy.stats import norm
out = Path(a.out); out.mkdir(parents=True, exist_ok=True); t0 = time.time(); rng = np.random.default_rng(a.seed)
say = lambda *m: print(*m, round(time.time() - t0), "s", flush=True)

# ---- the programs, written down in the spec before any score was computed
PROG = {
 "terminal_exhaustion":  ("CD8", "PDCD1 CTLA4 LAG3 HAVCR2 TIGIT TOX ENTPD1 LAYN RBPJ BATF"),
 "pre_exhaustion_GZMK":  ("CD8", "GZMK EOMES CXCR3 CRTAM CD28 SLAMF6"),
 "cytotoxic_effector":   ("CD8", "GZMB PRF1 GNLY NKG7 KLRD1 FGFBP2 FCGR3A KLRG1"),
 "naive_memory":         ("CD8", "TCF7 LEF1 SELL CCR7 IL7R BACH2"),
 "proliferation":        ("CD8", "MKI67 TOP2A STMN1 TYMS PCNA"),
 "CD4_Treg":             ("CD4", "FOXP3 IL2RA IKZF2 TNFRSF4 TNFRSF18 CCR8"),
 "CD4_Tph_CXCL13":       ("CD4", "CXCL13 TOX2 IL21 CD200 BTLA POU2AF1 MAF"),
}
PROG = {k: (c, g.split()) for k, (c, g) in PROG.items()}
CD8_PROGS = [k for k, (c, _) in PROG.items() if c == "CD8"]
ANCHOR, PRE_EX = "terminal_exhaustion", "pre_exhaustion_GZMK"
PARTNERS = ["CD4_Treg", "CD4_Tph_CXCL13"]
CONTROLS = ["cytotoxic_effector", "naive_memory"]
all_prog_genes = {g for _, gs in PROG.values() for g in gs}
assert sum(len(gs) for _, gs in PROG.values()) == len(all_prog_genes), "the programs must be gene-disjoint"

Z = np.load(Path(a.expr) / "unit_compartment_expression_private.npz", allow_pickle=True)
units = Z["units"].astype(str); genes = pd.Index(Z["genes"].astype(str))
truthy = lambda s: s.map({True: True, False: False, "True": True, "False": False, 1: True, 0: False}).fillna(False).astype(bool)
U = pd.read_csv(Path(a.units) / "tex_units_private.tsv.gz", sep="\t", index_col=0, low_memory=False)
E = U[truthy(U.eligible_primary)].loc[units].copy()
say("units", len(E), "patients", E.patient_key.nunique(), "sources", E.source.nunique(), "panel genes", len(genes))

# ---- scores: per gene standardise the unit mean across units, then average over the program's genes
STD, DET = {}, {}
for c in ("CD4", "CD8"):
    M = Z["mean_" + c].astype(float)
    mu, sd = M.mean(0), M.std(0)
    STD[c] = np.where(sd > 0, (M - mu) / np.where(sd > 0, sd, 1), 0.0)
    DET[c] = Z["det_" + c].astype(float).mean(0)
gidx = {g: i for i, g in enumerate(genes)}

def score(comp, gs):
    i = [gidx[g] for g in gs if g in gidx]
    return STD[comp][:, i].mean(1) if len(i) >= a.min_genes else np.full(len(E), np.nan)

missing = {k: [g for g in gs if g not in gidx] for k, (c, gs) in PROG.items()}
for k, (c, gs) in PROG.items(): E["s_" + k] = score(c, gs)
E["s_diff_preex_minus_terminal"] = E["s_" + PRE_EX] - E["s_" + ANCHOR]
say("program scores built; genes missing from the panel:", {k: v for k, v in missing.items() if v} or "none")

# ---- matched random gene sets, drawn once per program and reused by every test of that program
def matched_sets(comp, gs, n):
    i = np.array([gidx[g] for g in gs if g in gidx]); d = DET[comp]
    med = float(np.median(d[i])); lo, hi = med * (1 - a.det_tol), med * (1 + a.det_tol)
    pool = np.flatnonzero((d >= lo) & (d <= hi))
    pool = np.array([j for j in pool if genes[j] not in all_prog_genes])
    if len(pool) < len(i) + 5: return None, 0
    return np.stack([rng.choice(pool, len(i), replace=False) for _ in range(n)]), len(pool)

NULLS, POOL = {}, {}
for k, (c, gs) in PROG.items():
    NULLS[k], POOL[k] = matched_sets(c, gs, a.null_sets)
    say("null sets", k, "pool", POOL[k])

def null_scores(k):
    """The unit-level score of every matched random set of program k: (units, null_sets)."""
    c = PROG[k][0]; S = NULLS[k]
    return None if S is None else np.stack([STD[c][:, s].mean(1) for s in S], 1)

NS = {k: null_scores(k) for k in PROG}
NS["diff_preex_minus_terminal"] = (NS[PRE_EX] - NS[ANCHOR]) if NS[PRE_EX] is not None and NS[ANCHOR] is not None else None

# ---- statistics, identical to the earlier rounds
def ns_within(df, v):
    z = np.full(len(df), np.nan)
    for s, idx in df.groupby("source").indices.items():
        ok = idx[np.isfinite(v[idx])]
        if len(ok) < a.min_units_per_source: continue
        r = pd.Series(v[ok]).rank(method="average").to_numpy(); zz = norm.ppf((r - 0.5) / len(ok)); z[ok] = zz - zz.mean()
    return z

def blocks(df):
    st = {}
    for (s, pt), idx in df.groupby(["source", "patient_key"]).indices.items(): st.setdefault((s, len(idx)), []).append(np.asarray(idx))
    return [v for v in st.values() if len(v) >= 2], [v for v in st.values() if len(v) < 2]

def permute(y, bl):
    yp = y.copy()
    for grp in bl:
        o = rng.permutation(len(grp))
        for i, g in enumerate(grp): yp[g] = y[grp[o[i]]]
    return yp

def pperm(f, y, df, nperm):
    bl, fixed = blocks(df); obs = f(y)
    if not np.isfinite(obs): return obs, np.nan, 0
    d = np.array([f(permute(y, bl)) for _ in range(nperm)]); d = d[np.isfinite(d)]
    return obs, ((1 + int((np.abs(d) >= abs(obs)).sum())) / (1 + len(d)) if len(d) else np.nan), int(sum(len(g) for g in fixed))

def gnull_p(obs, draws):
    draws = np.asarray([d for d in draws if np.isfinite(d)])
    return (1 + int((np.abs(draws) >= abs(obs)).sum())) / (1 + len(draws)) if len(draws) else np.nan

def bh(df, c="p_perm"):
    q = np.full(len(df), np.nan); v = df[c].to_numpy(float); ok = np.flatnonzero(np.isfinite(v))
    if len(ok):
        o = ok[np.argsort(v[ok])]; n = len(o)
        q[o] = np.minimum(np.minimum.accumulate((v[o] * n / np.arange(n, 0, -1))[::-1])[::-1], 1)
    return df.assign(q_BH=np.round(q, 4))

# ---- C1 co-variation, with a gene null on the y variable's program
def c1(xk, yk):
    E["zx"] = ns_within(E, E["s_" + xk].to_numpy()); E["zy"] = ns_within(E, E["s_" + yk].to_numpy())
    d = E[np.isfinite(E.zx) & np.isfinite(E.zy)]
    if len(d) < 20 or d.source.nunique() < 3: return None
    x = d.zx.to_numpy(); f = lambda yy: float(np.corrcoef(x, yy)[0, 1])
    r, pv, nfix = pperm(f, d.zy.to_numpy(), d, a.perm)
    row = dict(x=xk, y=yk, units=len(d), patients=int(d.patient_key.nunique()), sources=int(d.source.nunique()),
               r=round(r, 4), p_perm=pv, units_not_permutable=nfix)
    if NS.get(yk) is not None:
        pos = pd.Index(E.index).get_indexer(d.index)
        rs = []
        for t in range(NS[yk].shape[1]):
            zz = ns_within(d, NS[yk][pos, t])
            m = np.isfinite(zz) & np.isfinite(x)
            if m.sum() > 20: rs.append(float(np.corrcoef(x[m], zz[m])[0, 1]))
        row["gene_null_p"] = round(gnull_p(r, rs), 4)
    worst, src, flip = 0.0, "", False
    for s in sorted(d.source.unique()):
        dd = d[d.source.ne(s)]
        if dd.source.nunique() < 3 or len(dd) < 20: continue
        xx = dd.zx.to_numpy(); ff = lambda yy: float(np.corrcoef(xx, yy)[0, 1])
        rr, pp, _ = pperm(ff, dd.zy.to_numpy(), dd, a.perm_loo)
        if np.sign(rr) != np.sign(r): flip = True
        if np.isfinite(pp) and pp > worst: worst, src = pp, s
    row.update(loo_worst_p=round(worst, 4), loo_worst_source_removed=src, loo_sign_flip=flip)
    return row

rows = ([c1(x, y) for x in (ANCHOR, PRE_EX) for y in PARTNERS] + [c1(x, y) for x in (ANCHOR, PRE_EX) for y in CONTROLS]
        + [c1(PARTNERS[0], PARTNERS[1])])
C1 = bh(pd.DataFrame([r for r in rows if r])); say("C1 done", len(C1))

# ---- C2 paired change, sign-flip permutation; the gene null re-runs the same statistic on each random set
def paired(vals, keyname, nullmat):
    z = ns_within(E, np.asarray(vals, float))
    d = E.assign(z=z); d = d[np.isfinite(d.z) & d.phase.isin(["pre", "post"])]
    pt = d.groupby(["source", "patient_key", "phase"]).z.mean().unstack("phase")
    if not {"pre", "post"} <= set(pt.columns): return None
    pt = pt.dropna(subset=["pre", "post"])
    if len(pt) < 8: return None
    dif = (pt["post"] - pt["pre"]).to_numpy(); obs = float(dif.mean())
    draws = np.array([float((dif * rng.choice([-1.0, 1.0], len(dif))).mean()) for _ in range(a.perm)])
    row = dict(variable=keyname, patients=len(dif), sources=int(pt.index.get_level_values(0).nunique()),
               mean_post_minus_pre=round(obs, 4), p_perm=(1 + int((np.abs(draws) >= abs(obs)).sum())) / (1 + len(draws)))
    if nullmat is not None:
        rs = []
        for t in range(nullmat.shape[1]):
            zz = ns_within(E, nullmat[:, t])
            dd = E.assign(z=zz); dd = dd[np.isfinite(dd.z) & dd.phase.isin(["pre", "post"])]
            q = dd.groupby(["source", "patient_key", "phase"]).z.mean().unstack("phase")
            if not {"pre", "post"} <= set(q.columns): continue
            q = q.dropna(subset=["pre", "post"])
            if len(q) >= 8: rs.append(float((q["post"] - q["pre"]).mean()))
        row["gene_null_p"] = round(gnull_p(obs, rs), 4)
    return row

c2 = [paired(E["s_" + k].to_numpy(), k, NS.get(k)) for k in CD8_PROGS]
c2.append(paired(E.s_diff_preex_minus_terminal.to_numpy(), "diff_preex_minus_terminal", NS["diff_preex_minus_terminal"]))
C2 = bh(pd.DataFrame([r for r in c2 if r])); say("C2 done", len(C2))

# ---- C3 response, by endpoint family, source-stratified label permutation
def group(df, vals, keyname, nullmat):
    z = ns_within(E, np.asarray(vals, float))
    d = df.assign(z=z[pd.Index(E.index).get_indexer(df.index)])
    d = d[np.isfinite(d.z) & d.response.isin(["R", "NR"])]
    if d.empty: return None
    pt = d.groupby(["source", "patient_key"]).agg(z=("z", "mean"), g=("response", "first")).reset_index()
    if pt.g.nunique() < 2 or pt.groupby("g").size().min() < 5: return None
    zz = pt.z.to_numpy(); g0 = (pt.g.to_numpy() == "R").astype(float)
    f = lambda gg: float(zz[gg.astype(bool)].mean() - zz[~gg.astype(bool)].mean())
    obs = f(g0); draws = []; sidx = list(pt.groupby("source").indices.values())
    for _ in range(a.perm):
        pp = g0.copy()
        for idx in sidx: pp[idx] = rng.permutation(g0[idx])
        draws.append(f(pp))
    draws = np.asarray(draws)
    row = dict(variable=keyname, patients=len(pt), R=int(g0.sum()), NR=int((1 - g0).sum()), sources=int(pt.source.nunique()),
               diff_R_minus_NR=round(obs, 4), p_perm=(1 + int((np.abs(draws) >= abs(obs)).sum())) / (1 + len(draws)))
    if nullmat is not None:
        rs = []
        for t in range(nullmat.shape[1]):
            zt = ns_within(E, nullmat[:, t])
            dd = df.assign(z=zt[pd.Index(E.index).get_indexer(df.index)])
            dd = dd[np.isfinite(dd.z) & dd.response.isin(["R", "NR"])]
            if dd.empty: continue
            q = dd.groupby(["source", "patient_key"]).agg(z=("z", "mean"), g=("response", "first"))
            if q.g.nunique() < 2: continue
            rs.append(float(q.z[q.g.eq("R")].mean() - q.z[q.g.eq("NR")].mean()))
        row["gene_null_p"] = round(gnull_p(obs, rs), 4)
    return row

fam = {"C1": C1, "C2": C2}
for efam, df in E[E.endpoint_family.isin(["pathological", "imaging_clinical"])].groupby("endpoint_family"):
    r3 = [group(df, E["s_" + k].to_numpy(), k, NS.get(k)) for k in list(PROG)]
    r3.append(group(df, E.s_diff_preex_minus_terminal.to_numpy(), "diff_preex_minus_terminal", NS["diff_preex_minus_terminal"]))
    fam["C3_" + efam] = bh(pd.DataFrame([r for r in r3 if r]))
    say("C3", efam, "done", len(fam["C3_" + efam]))

for k, d in fam.items():
    if len(d): d.to_csv(out / f"tex_{k}.tsv", sep="\t", index=False); print("==", k); print(d.to_string(index=False), flush=True)
E[["source", "patient_key", "phase", "response", "endpoint_family"] + ["s_" + k for k in PROG] + ["s_diff_preex_minus_terminal"]
  ].to_csv(out / "unit_program_scores_private.tsv.gz", sep="\t")
json.dump(dict(units=int(len(E)), patients=int(E.patient_key.nunique()), sources=int(E.source.nunique()),
               programs={k: dict(compartment=c, genes=gs, missing=missing[k], null_pool=int(POOL[k]),
                                 null_sets=int(0 if NULLS[k] is None else NULLS[k].shape[0])) for k, (c, gs) in PROG.items()},
               perm=a.perm, perm_loo=a.perm_loo, null_sets=a.null_sets, det_tol=a.det_tol, seed=a.seed,
               families={k: int(len(v)) for k, v in fam.items()},
               rule="a statistic counts only if both p_perm and gene_null_p are small; spec ICI_ATLAS_V2_TEX_CONTINUOUS_SPEC_20261213.md",
               seconds=int(time.time() - t0)), open(out / "receipt.json", "w"), indent=1)
say("DONE")
