"""Cohort expansion, batch one: X1-X4 on continuous program scores over the original 393 units plus the eligible units
of GSE314906 and GSE232240.

Spec: docs/ICI_ATLAS_V2_COHORT_EXPANSION_PRESPEC_20261213.md, sections 3-8 and amendments 1-8. Everything in this file
was fixed in that document before any program score of a new source existed.

The statistics are those of 54_tex_continuous.py, copied rather than re-derived: within-source normal score then
centring; pooled Pearson r with whole-patient-block permutation; patient-level sign flips for the paired test;
source-stratified label permutation for the response test; BH inside each family; leave-one-source-out for the
correlations; a detection-rate-matched random gene set p beside every permutation p. Model SE and Wald z are never
computed. A statistic counts only if it passes both.

What is new, each written into amendment 8 before this ran:
  X3 also gets leave-one-source-out, because prediction 3 of section 6 is stated in terms of it;
  X4, the endpoint-definition contrast inside GSE314906, with its own null (section 5);
  every permutation test also reports the |statistic| needed for p < 0.05 under its own null, so that a negative
    can be read against the smallest effect this sample could have shown (section 6, last paragraph);
  the random gene sets are drawn from the genes every participating source has (8.2): one universe for tests that
    include GSE232240 and a larger one for tests that do not;
  --orig-only runs the same code on the 393 original units alone. Its statistics must equal the archived C1-C3
    tables; that both validates this copy of the code and is the fallback that 8.3 requires.
usage: 61_cohort_expansion_tests.py ORIG_EXPR_NPZ ORIG_UNITS ORIG_CONT_DIR NEW_DIR OUT_DIR [--orig-only]"""
import os, json, argparse, time
from pathlib import Path
p = argparse.ArgumentParser()
for k in ("orig_expr", "orig_units", "orig_cont", "new", "out"): p.add_argument(k)
p.add_argument("--orig-only", action="store_true")
p.add_argument("--perm", type=int, default=10000); p.add_argument("--perm-loo", type=int, default=2000)
p.add_argument("--perm-x4", type=int, default=10000)
p.add_argument("--null-sets", type=int, default=1000); p.add_argument("--det-tol", type=float, default=0.30)
p.add_argument("--min-units-per-source", type=int, default=5); p.add_argument("--min-genes", type=int, default=4)
p.add_argument("--seed", type=int, default=20261213)
p.add_argument("--threads", type=int, default=4)
p.add_argument("--sort-inconsistent", default="",
               help="clause 3.4: a TSV with a patient_key column; those pairs are left out of the X2 table 'X2_rule_3_4'. "
                    "That table is computed after every other test, so all other tables are unchanged by this option.")
a = p.parse_args()
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = str(a.threads)
import numpy as np, pandas as pd
from scipy.stats import norm
out = Path(a.out); out.mkdir(parents=True, exist_ok=True); t0 = time.time(); rng = np.random.default_rng(a.seed)
say = lambda *m: print(*m, round(time.time() - t0), "s", flush=True)

# ---- the programs: identical to 54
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
assert sum(len(gs) for _, gs in PROG.values()) == len(all_prog_genes)

CANCER = {"GSE123813": "BCC", "GSE169246": "TNBC", "GSE176021": "NSCLC", "GSE200996": "HNSCC", "GSE206325": "HCC",
          "GSE235863": "HCC", "GSE236581": "CRC", "GSE241934": "NSCLC", "GSE246613": "TNBC", "GSE266919": "TNBC",
          "GSE286827": "HNSCC", "GSE294109": "RCC", "GSE314906": "ESCC", "GSE232240": "HNSCC"}
truthy = lambda s: s.map({True: True, False: False, "True": True, "False": False, 1: True, 0: False}).fillna(False).astype(bool)

# ---- the original 393 units, exactly as 54 read them
Z0 = np.load(a.orig_expr, allow_pickle=True)
u0 = Z0["units"].astype(str); genes = pd.Index(Z0["genes"].astype(str))
U0 = pd.read_csv(a.orig_units, sep="\t", index_col=0, low_memory=False)
E0 = U0[truthy(U0.eligible_primary)].loc[u0].copy()
E0["resp_path"] = np.where(E0.endpoint_family.eq("pathological") & E0.response.isin(["R", "NR"]), E0.response, None)
E0["resp_img"] = np.where(E0.endpoint_family.eq("imaging_clinical") & E0.response.isin(["R", "NR"]), E0.response, None)
E0["resp_path_sens"] = E0["resp_path"]
E0["cross_run_pair"] = False; E0["batch_matched"] = True; E0["treatment_group"] = ""
E0["origin"] = "original"
M = {c: [Z0["mean_" + c].astype(float)] for c in ("CD4", "CD8")}
D = {c: [Z0["det_" + c].astype(float)] for c in ("CD4", "CD8")}
parts = [E0]

if not a.orig_only:
    Z1 = np.load(Path(a.new) / "new_unit_compartment_expression_private.npz", allow_pickle=True)
    assert list(Z1["genes"].astype(str)) == list(genes), "the new expression matrix is not on the same panel"
    U1 = pd.read_csv(Path(a.new) / "new_units_private.tsv.gz", sep="\t", index_col=0, low_memory=False)
    u1 = Z1["units"].astype(str); keep = truthy(U1.eligible_primary).reindex(u1).to_numpy()
    E1 = U1.loc[u1[keep]].copy(); E1["origin"] = "new"
    for c in ("CD4", "CD8"):
        M[c].append(Z1["mean_" + c].astype(float)[keep]); D[c].append(Z1["det_" + c].astype(float)[keep])
    parts.append(E1)

COLS = ["source", "patient_key", "phase", "resp_path", "resp_path_sens", "resp_img", "cross_run_pair", "batch_matched",
        "treatment_group", "origin"]
E = pd.concat([d[COLS] for d in parts]); E["cancer_type"] = E.source.map(CANCER)
assert E.cancer_type.notna().all(), "a source without a cancer type"
for c in ("cross_run_pair", "batch_matched"): E[c] = truthy(E[c])
M = {c: np.vstack(v) for c, v in M.items()}; D = {c: np.vstack(v) for c, v in D.items()}
say("units", len(E), "patients", E.patient_key.nunique(), "sources", E.source.nunique(), "panel", len(genes),
    "mode", "ORIGINAL ONLY" if a.orig_only else "EXPANDED")

# ---- scores: 54's definition; nan-aware only because a new source may lack panel genes (8.1: standardise over the full set)
STD, DET = {}, {}
for c in ("CD4", "CD8"):
    X = M[c]; mu, sd = np.nanmean(X, 0), np.nanstd(X, 0)
    STD[c] = np.where(sd > 0, (X - mu) / np.where(sd > 0, sd, 1), 0.0)
    STD[c][np.isnan(X)] = np.nan
    DET[c] = np.nanmean(D[c], 0)
gidx = {g: i for i, g in enumerate(genes)}
missing = {}
for k, (c, gs) in PROG.items():
    i = [gidx[g] for g in gs if g in gidx]
    v = STD[c][:, i]
    missing[k] = sorted(E.source[np.isnan(v).any(1)].unique().tolist())   # clause 3.3: such a source gets no score
    E["s_" + k] = v.mean(1) if len(i) >= a.min_genes else np.nan
E["s_diff_preex_minus_terminal"] = E["s_" + PRE_EX] - E["s_" + ANCHOR]
say("scores built; sources missing a program gene:", {k: v for k, v in missing.items() if v} or "none")

# ---- gene universes (8.2): genes present in every unit of every participating source
present_all = ~np.isnan(M["CD8"]).any(0) & ~np.isnan(M["CD4"]).any(0)
no232 = E.source.ne("GSE232240").to_numpy()
present_no232 = ~np.isnan(M["CD8"][no232]).any(0) & ~np.isnan(M["CD4"][no232]).any(0)
UNIV = {"all": present_all, "no_GSE232240": present_no232}
if a.orig_only:   # one universe and one draw, so that the random stream is consumed exactly as in 54
    UNIV = {"all": present_all}
say("gene universes", {k: int(v.sum()) for k, v in UNIV.items()})

def matched_sets(comp, gs, n, mask):
    i = np.array([gidx[g] for g in gs if g in gidx]); d = DET[comp]
    med = float(np.median(d[i])); lo, hi = med * (1 - a.det_tol), med * (1 + a.det_tol)
    pool = np.flatnonzero((d >= lo) & (d <= hi) & mask)
    pool = np.array([j for j in pool if genes[j] not in all_prog_genes])
    if len(pool) < len(i) + 5: return None, 0
    return np.stack([rng.choice(pool, len(i), replace=False) for _ in range(n)]), len(pool)

NS, POOL = {}, {}
for un, mask in UNIV.items():
    NS[un] = {}
    for k, (c, gs) in PROG.items():
        S, POOL[(un, k)] = matched_sets(c, gs, a.null_sets, mask)
        NS[un][k] = None if S is None else np.stack([STD[c][:, s].mean(1) for s in S], 1)
    NS[un]["diff_preex_minus_terminal"] = NS[un][PRE_EX] - NS[un][ANCHOR]
    say("null sets drawn for universe", un, {k: POOL[(un, k)] for k in PROG})
if a.orig_only: NS["no_GSE232240"] = NS["all"]

# ---- statistics: 54's, taking the unit table explicitly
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

def crit(draws):
    """|statistic| that this test's own null would call p < 0.05: the smallest effect this sample could have shown."""
    d = np.abs(np.asarray(draws)); d = d[np.isfinite(d)]
    return round(float(np.quantile(d, 0.95)), 4) if len(d) else np.nan

def pperm(f, y, df, nperm):
    bl, fixed = blocks(df); obs = f(y)
    if not np.isfinite(obs): return obs, np.nan, 0, np.nan
    d = np.array([f(permute(y, bl)) for _ in range(nperm)]); d = d[np.isfinite(d)]
    return obs, ((1 + int((np.abs(d) >= abs(obs)).sum())) / (1 + len(d)) if len(d) else np.nan), int(sum(len(g) for g in fixed)), crit(d)

def gnull_p(obs, draws):
    draws = np.asarray([d for d in draws if np.isfinite(d)])
    return (1 + int((np.abs(draws) >= abs(obs)).sum())) / (1 + len(draws)) if len(draws) else np.nan

def bh(df, c="p_perm"):
    q = np.full(len(df), np.nan); v = df[c].to_numpy(float); ok = np.flatnonzero(np.isfinite(v))
    if len(ok):
        o = ok[np.argsort(v[ok])]; n = len(o)
        q[o] = np.minimum(np.minimum.accumulate((v[o] * n / np.arange(n, 0, -1))[::-1])[::-1], 1)
    return df.assign(q_BH=np.round(q, 4))

def composition(df):
    pt = df.drop_duplicates("patient_key")
    return ";".join(f"{k}:{v}" for k, v in pt.cancer_type.value_counts().items())

# ---- X1 (= C1): co-variation
def x1(xk, yk, ns):
    zx = ns_within(E, E["s_" + xk].to_numpy()); zy = ns_within(E, E["s_" + yk].to_numpy())
    m = np.isfinite(zx) & np.isfinite(zy); d = E[m]
    if len(d) < 20 or d.source.nunique() < 3: return None
    x = zx[m]; f = lambda yy: float(np.corrcoef(x, yy)[0, 1])
    r, pv, nfix, cr = pperm(f, zy[m], d, a.perm)
    row = dict(x=xk, y=yk, units=len(d), patients=int(d.patient_key.nunique()), sources=int(d.source.nunique()),
               r=round(r, 4), p_perm=pv, units_not_permutable=nfix, min_detectable_abs_r_p05=cr)
    if ns.get(yk) is not None:
        pos = np.flatnonzero(m); rs = []
        for t in range(ns[yk].shape[1]):
            zz = ns_within(d, ns[yk][pos, t]); mm = np.isfinite(zz) & np.isfinite(x)
            if mm.sum() > 20: rs.append(float(np.corrcoef(x[mm], zz[mm])[0, 1]))
        row["gene_null_p"] = round(gnull_p(r, rs), 4)
    worst, src, flip = 0.0, "", False
    for s in sorted(d.source.unique()):
        keep = d.source.ne(s).to_numpy(); dd = d[keep]
        if dd.source.nunique() < 3 or len(dd) < 20: continue
        xx = x[keep]; ff = lambda yy: float(np.corrcoef(xx, yy)[0, 1])
        rr, pp, _, _ = pperm(ff, zy[m][keep], dd, a.perm_loo)
        if np.sign(rr) != np.sign(r): flip = True
        if np.isfinite(pp) and pp > worst: worst, src = pp, s
    row.update(loo_worst_p=round(worst, 4), loo_worst_source_removed=src, loo_sign_flip=flip, cancer_types=composition(d))
    return row

# ---- X2 (= C2): paired change; `drop` removes patients from the pairs only, after the scores are fixed
def x2(vals, keyname, nullmat, drop=()):
    z = ns_within(E, np.asarray(vals, float))
    d = E.assign(z=z); d = d[np.isfinite(d.z) & d.phase.isin(["pre", "post"]) & ~d.patient_key.isin(drop)]
    pt = d.groupby(["source", "patient_key", "phase"]).z.mean().unstack("phase")
    if not {"pre", "post"} <= set(pt.columns): return None
    pt = pt.dropna(subset=["pre", "post"])
    if len(pt) < 8: return None
    dif = (pt["post"] - pt["pre"]).to_numpy(); obs = float(dif.mean())
    draws = np.array([float((dif * rng.choice([-1.0, 1.0], len(dif))).mean()) for _ in range(a.perm)])
    src = pt.index.get_level_values(0)
    row = dict(variable=keyname, patients=len(dif), sources=int(src.nunique()),
               mean_post_minus_pre=round(obs, 4), p_perm=(1 + int((np.abs(draws) >= abs(obs)).sum())) / (1 + len(draws)),
               min_detectable_abs_p05=crit(draws),
               cancer_types=";".join(f"{k}:{v}" for k, v in pd.Series(src).map(CANCER).value_counts().items()))
    if nullmat is not None:
        rs = []
        for t in range(nullmat.shape[1]):
            zz = ns_within(E, nullmat[:, t])
            dd = E.assign(z=zz); dd = dd[np.isfinite(dd.z) & dd.phase.isin(["pre", "post"]) & ~dd.patient_key.isin(drop)]
            q = dd.groupby(["source", "patient_key", "phase"]).z.mean().unstack("phase")
            if not {"pre", "post"} <= set(q.columns): continue
            q = q.dropna(subset=["pre", "post"])
            if len(q) >= 8: rs.append(float((q["post"] - q["pre"]).mean()))
        row["gene_null_p"] = round(gnull_p(obs, rs), 4)
    return row

# ---- X3 (= C3): response, one endpoint family at a time; `col` names that family's label
def x3(df, col, vals, keyname, nullmat, nperm=None):
    nperm = nperm or a.perm
    z = ns_within(E, np.asarray(vals, float))
    d = df.assign(z=z[pd.Index(E.index).get_indexer(df.index)])
    d = d[np.isfinite(d.z) & d[col].isin(["R", "NR"])]
    if d.empty: return None
    pt = d.groupby(["source", "patient_key"]).agg(z=("z", "mean"), g=(col, "first")).reset_index()
    if pt.g.nunique() < 2 or pt.groupby("g").size().min() < 5: return None
    zz = pt.z.to_numpy(); g0 = (pt.g.to_numpy() == "R").astype(float)
    f = lambda gg: float(zz[gg.astype(bool)].mean() - zz[~gg.astype(bool)].mean())
    obs = f(g0); draws = []; sidx = list(pt.groupby("source").indices.values())
    for _ in range(nperm):
        pp = g0.copy()
        for idx in sidx: pp[idx] = rng.permutation(g0[idx])
        draws.append(f(pp))
    draws = np.asarray(draws)
    row = dict(variable=keyname, patients=len(pt), R=int(g0.sum()), NR=int((1 - g0).sum()), sources=int(pt.source.nunique()),
               diff_R_minus_NR=round(obs, 4), p_perm=(1 + int((np.abs(draws) >= abs(obs)).sum())) / (1 + len(draws)),
               min_detectable_abs_p05=crit(draws),
               cancer_types=";".join(f"{k}:{v}" for k, v in pt.source.map(CANCER).value_counts().items()))
    if nullmat is not None:
        rs = []
        for t in range(nullmat.shape[1]):
            zt = ns_within(E, nullmat[:, t])
            dd = df.assign(z=zt[pd.Index(E.index).get_indexer(df.index)])
            dd = dd[np.isfinite(dd.z) & dd[col].isin(["R", "NR"])]
            if dd.empty: continue
            q = dd.groupby(["source", "patient_key"]).agg(z=("z", "mean"), g=(col, "first"))
            if q.g.nunique() < 2: continue
            rs.append(float(q.z[q.g.eq("R")].mean() - q.z[q.g.eq("NR")].mean()))
        row["gene_null_p"] = round(gnull_p(obs, rs), 4)
    return row

VARS = list(PROG) + ["diff_preex_minus_terminal"]
sv = lambda k: E["s_" + k].to_numpy()

def x3_main(df, col, ns, tag):
    T = bh(pd.DataFrame([r for r in [x3(df, col, sv(k), k, ns.get(k)) for k in VARS] if r]))
    say(tag, "done", len(T)); return T

def x3_loo(T, df, col, tag):
    # leave-one-source-out (amendment 8): the whole family re-run without each source, BH inside each re-run
    loo = {k: dict(loo_worst_p=0.0, loo_worst_q=0.0, loo_worst_source_removed="", loo_sign_flip=False) for k in T.variable}
    for s in sorted(df.source.unique()):
        dd = df[df.source.ne(s)]
        if dd.source.nunique() < 2: continue
        rr = [x3(dd, col, sv(k), k, None, a.perm_loo) for k in VARS]
        rr = [r for r in rr if r]
        if not rr: continue
        L = bh(pd.DataFrame(rr)).set_index("variable")
        for k in T.variable:
            if k not in L.index: continue
            o = float(T.set_index("variable").loc[k, "diff_R_minus_NR"])
            if np.sign(L.loc[k, "diff_R_minus_NR"]) != np.sign(o): loo[k]["loo_sign_flip"] = True
            if L.loc[k, "p_perm"] > loo[k]["loo_worst_p"]:
                loo[k].update(loo_worst_p=round(float(L.loc[k, "p_perm"]), 4), loo_worst_source_removed=s)
            loo[k]["loo_worst_q"] = max(loo[k]["loo_worst_q"], round(float(L.loc[k, "q_BH"]), 4))
    T = T.merge(pd.DataFrame.from_dict(loo, orient="index").rename_axis("variable").reset_index(), on="variable", how="left")
    say(tag, "leave-one-source-out done")
    return T

# ---- X4: the endpoint-definition contrast inside GSE314906 (section 5)
def x4(k, ns):
    z = ns_within(E, sv(k))
    d = E.assign(z=z); d = d[d.source.eq("GSE314906") & d.resp_path.isin(["R", "NR"]) & d.resp_img.isin(["R", "NR"]) & np.isfinite(d.z)]
    pt = d.groupby("patient_key").agg(z=("z", "mean"), p=("resp_path", "first"), i=("resp_img", "first"))
    zz = pt.z.to_numpy(); P = pt.p.eq("R").to_numpy(); I = pt.i.eq("R").to_numpy()
    stat = lambda P_, I_: float((zz[P_].mean() - zz[~P_].mean()) - (zz[I_].mean() - zz[~I_].mean()))
    obs = stat(P, I)
    disc = np.flatnonzero(P != I); nA = int((P & ~I).sum())       # A: pathological R, imaging NR
    draws = []
    for _ in range(a.perm_x4):
        P_, I_ = P.copy(), I.copy(); A = rng.choice(disc, nA, replace=False)
        P_[disc] = False; I_[disc] = True; P_[A] = True; I_[A] = False
        draws.append(stat(P_, I_))
    draws = np.asarray(draws)
    row = dict(variable=k, patients=len(pt), concordant=int((P == I).sum()), discordant=len(disc),
               path_R=int(P.sum()), img_R=int(I.sum()), d_path=round(float(zz[P].mean() - zz[~P].mean()), 4),
               d_img=round(float(zz[I].mean() - zz[~I].mean()), 4), d_path_minus_d_img=round(obs, 4),
               p_perm=(1 + int((np.abs(draws) >= abs(obs)).sum())) / (1 + len(draws)), min_detectable_abs_p05=crit(draws),
               treatment_groups=";".join(f"{a_}:{b_}" for a_, b_ in
                                         E.loc[d.index].drop_duplicates("patient_key").treatment_group.value_counts().items()))
    if ns.get(k) is not None:
        rs = []
        for t in range(ns[k].shape[1]):
            zt = ns_within(E, ns[k][:, t]); w = pd.Series(zt, index=E.index).loc[d.index]
            q = pd.DataFrame({"z": w.to_numpy(), "pk": d.patient_key.to_numpy()}).groupby("pk").z.mean().reindex(pt.index).to_numpy()
            if np.isfinite(q).all():
                rs.append(float((q[P].mean() - q[~P].mean()) - (q[I].mean() - q[~I].mean())))
        row["gene_null_p"] = round(gnull_p(obs, rs), 4)
    return row

# ================================================================ run
fam = {}
nsA = NS["all"]; nsB = NS["no_GSE232240"]
fam["X1"] = bh(pd.DataFrame([r for r in ([x1(x, y, nsA) for x in (ANCHOR, PRE_EX) for y in PARTNERS]
                                         + [x1(x, y, nsA) for x in (ANCHOR, PRE_EX) for y in CONTROLS]
                                         + [x1(PARTNERS[0], PARTNERS[1], nsA)]) if r]))
say("X1 done", len(fam["X1"]))
fam["X2"] = bh(pd.DataFrame([r for r in [x2(sv(k), k, nsA.get(k)) for k in CD8_PROGS + ["diff_preex_minus_terminal"]] if r]))
say("X2 done", len(fam["X2"]))
if not a.orig_only:
    drop = sorted(E.patient_key[E.cross_run_pair].unique())
    fam["X2_same_run_pairs_only"] = bh(pd.DataFrame([r for r in [x2(sv(k), k, nsA.get(k), drop) for k in CD8_PROGS + ["diff_preex_minus_terminal"]] if r]))
    say("X2 without the cross-run pairs", drop, "done")

path = E[E.resp_path.isin(["R", "NR"])]
img = E[E.resp_img.isin(["R", "NR"])]
# 54 ran imaging/clinical before pathological (alphabetical groupby); the same order keeps --orig-only bit-exact
X3 = {"X3_imaging_clinical": (img, "resp_img"), "X3_pathological": (path, "resp_path")}
if not a.orig_only:
    X3["X3_pathological_GSE314906_residual_sensitivity"] = (E[E.resp_path_sens.isin(["R", "NR"])], "resp_path_sens")
    X3["X3_pathological_GSE232240_batch_matched"] = (path[path.batch_matched], "resp_path")
for k, (df, col) in X3.items():
    fam[k] = x3_main(df, col, nsB if k == "X3_imaging_clinical" else nsA, k)
for k, (df, col) in X3.items():
    fam[k] = x3_loo(fam[k], df, col, k)
if not a.orig_only:
    fam["X4"] = bh(pd.DataFrame([x4(k, nsB) for k in VARS]))
    say("X4 done")
if a.sort_inconsistent and not a.orig_only:
    # clause 3.4: pairs whose pre and post T cells come from different sorts do not enter X2. Run last so that the
    # random stream of every earlier test is consumed exactly as in a run without this option.
    bad = sorted(pd.read_csv(a.sort_inconsistent, sep="\t").patient_key.astype(str).unique())
    fam["X2_rule_3_4"] = bh(pd.DataFrame([r for r in [x2(sv(k), k, nsA.get(k), bad) for k in CD8_PROGS + ["diff_preex_minus_terminal"]] if r]))
    fam["X2_rule_3_4"]["pairs_left_out_by_3_4"] = ";".join(bad)
    say("X2 under clause 3.4, left out:", bad)

# ---- 8.3: side by side with the archived C tables (in --orig-only these must be equal: the code check)
ARCH = {"X1": ("tex_C1.tsv", ["x", "y"], "r"), "X2": ("tex_C2.tsv", ["variable"], "mean_post_minus_pre"),
        "X3_pathological": ("tex_C3_pathological.tsv", ["variable"], "diff_R_minus_NR"),
        "X3_imaging_clinical": ("tex_C3_imaging_clinical.tsv", ["variable"], "diff_R_minus_NR")}
check = {}
for k, (f, key, stat) in ARCH.items():
    A = pd.read_csv(Path(a.orig_cont) / f, sep="\t")
    A = A[key + [stat, "p_perm", "gene_null_p"]].rename(columns={stat: "orig_stat", "p_perm": "orig_p_perm", "gene_null_p": "orig_gene_null_p"})
    fam[k] = fam[k].merge(A, on=key, how="left")
    fam[k]["same_direction_as_orig"] = np.sign(fam[k][stat]) == np.sign(fam[k]["orig_stat"])
    check[k] = dict(stat=float(np.nanmax(np.abs(fam[k][stat] - fam[k]["orig_stat"]))),
                    p_perm=float(np.nanmax(np.abs(fam[k]["p_perm"] - fam[k]["orig_p_perm"]))),
                    gene_null_p=float(np.nanmax(np.abs(fam[k]["gene_null_p"] - fam[k]["orig_gene_null_p"]))))
say("max |statistic - archived C statistic| by family:", check)

for k, d in fam.items():
    d.to_csv(out / f"{k}.tsv", sep="\t", index=False); print("==", k); print(d.to_string(index=False), flush=True)
E[["source", "patient_key", "phase", "resp_path", "resp_img", "cancer_type", "origin"] + ["s_" + k for k in VARS]
  ].to_csv(out / "unit_program_scores_private.tsv.gz", sep="\t")
comp = E.drop_duplicates("patient_key").groupby(["origin", "cancer_type"]).size().rename("patients").reset_index()
comp.to_csv(out / "cancer_type_composition.tsv", sep="\t", index=False)
json.dump(dict(mode="original_only" if a.orig_only else "expanded",
               units=int(len(E)), patients=int(E.patient_key.nunique()), sources=int(E.source.nunique()),
               gene_universes={k: int(v.sum()) for k, v in UNIV.items()},
               null_pool={f"{u}|{k}": int(v) for (u, k), v in POOL.items()},
               programs_missing_in_sources=missing,
               max_abs_diff_from_archived_C=check,
               perm=a.perm, perm_loo=a.perm_loo, perm_x4=a.perm_x4, null_sets=a.null_sets, det_tol=a.det_tol, seed=a.seed,
               families={k: int(len(v)) for k, v in fam.items()},
               rule="a statistic counts only if both p_perm and gene_null_p are small; spec ICI_ATLAS_V2_COHORT_EXPANSION_PRESPEC_20261213.md",
               seconds=int(time.time() - t0)), open(out / "receipt.json", "w"), indent=1)
say("DONE")
