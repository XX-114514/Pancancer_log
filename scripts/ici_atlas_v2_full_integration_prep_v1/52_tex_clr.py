"""E1 re-run under parameterisations that are not closed inside one compartment.

Round 1 (51_tex_tests.py) used within-compartment fractions exactly as pre-registered
(docs/ICI_ATLAS_V2_TEX_ANCHOR_PREREG_20261212.md). Afterwards a design flaw was recorded: those fractions
sum to 1 inside a compartment, so a same-compartment control is structurally negative and the CD4 partner
tests are near-equivalent to the mirror-image CD4 control test. E1c therefore cannot judge specificity.
This script does NOT change any pre-registered decision rule and does not touch E2 / E3. It only recomputes
the E1 family under four parameterisations of the same counts and reports them side by side:

  within            n_state / n_compartment                                 (round 1, for comparison)
  clr_compartment   centred log ratio inside the compartment composition    (removes the scale, keeps the closure)
  clr_tnk           centred log ratio over all T/NK fine labels at once     (CD4 and CD8 in one geometry)
  logdens           log( n_state / cells_admitted )                         (relative to every admitted cell, not to T/NK)

Statistics are the same as round 1: within-source normal score then centring, pooled Pearson r, patient-block
permutation p, BH inside each (test family x parameterisation), leave-one-source-out for E1a / E1c.
Only permutation p values are produced; model SE and Wald z are never computed.
usage: 52_tex_clr.py CELL_SCOPE FINE_LABELS UNIT_DIR OUT_DIR [--perm 10000] [--perm-loo 2000] [--pseudo 0.5]
"""
import os, json, argparse, time
from pathlib import Path
p = argparse.ArgumentParser()
for k in ("scope", "fine", "units", "out"): p.add_argument(k)
p.add_argument("--perm", type=int, default=10000); p.add_argument("--perm-loo", type=int, default=2000)
p.add_argument("--pseudo", type=float, default=0.5); p.add_argument("--min-units-per-source", type=int, default=5)
p.add_argument("--seed", type=int, default=20261213)
a = p.parse_args()
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "8"
import numpy as np, pandas as pd
from scipy.stats import norm
out = Path(a.out); out.mkdir(parents=True, exist_ok=True); t0 = time.time(); rng = np.random.default_rng(a.seed)
say = lambda *m: print(*m, round(time.time() - t0), "s", flush=True)

ANCHORS = ["CD8_Tex", "CD8_Tex_GZMK", "CD8_Tex_union"]
PARTNERS = ["CD4_Treg", "CD4_Tph/Th1-CXCL13"]
CONTROLS = ["CD8_Tem_GZMK", "CD4_Tcm/Tm"]
COMP = {"CD8_Tex": "CD8", "CD8_Tex_GZMK": "CD8", "CD8_Tex_union": "CD8", "CD8_Tem_GZMK": "CD8",
        "CD4_Treg": "CD4", "CD4_Tph/Th1-CXCL13": "CD4", "CD4_Tcm/Tm": "CD4"}
PARAMS = ["within", "clr_compartment", "clr_tnk", "logdens"]

# ---- eligible units and their metadata come from the round-1 unit table unchanged
truthy = lambda s: s.map({True: True, False: False, "True": True, "False": False, 1: True, 0: False}).fillna(False).astype(bool)
U0 = pd.read_csv(Path(a.units) / "tex_units_private.tsv.gz", sep="\t", index_col=0, low_memory=False)
E0 = U0[truthy(U0.eligible_primary)]
say("eligible units from round 1", len(E0), "patients", E0.patient_key.nunique(), "sources", E0.source.nunique())

# ---- full unit x fine-label count matrix (round 1 kept only the seven pre-registered states)
C = pd.read_csv(a.scope, sep="\t", dtype={"cell_uid": str}, keep_default_na=False, na_values=[""],
                usecols=["cell_uid", "source", "shard", "patient_key", "timepoint", "tissue_class", "scope"])
C = C[C.scope.ne("excluded")].copy(); C.index = (C.source + "::" + C.shard + "::" + C.cell_uid).to_numpy()
C["patient_key"] = C.patient_key.fillna(C.source + "::unknown_patient")
C["unit"] = C.source + "|" + C.patient_key + "|" + C.timepoint.fillna("NA") + "|" + C.tissue_class.fillna("unverified")
C = C[C.unit.isin(E0.index)]
F = pd.read_csv(a.fine, sep="\t", index_col=0, usecols=lambda c: c in ("", "Unnamed: 0", "fine_label", "compartment"))
C["fine_label"] = F.fine_label.reindex(C.index).to_numpy(); C["compartment"] = F.compartment.reindex(C.index).to_numpy()
ct = pd.crosstab(C.unit, C.fine_label).reindex(E0.index).fillna(0)
lab2comp = C.dropna(subset=["fine_label"]).groupby("fine_label").compartment.agg(lambda s: s.value_counts().idxmax())
say("fine labels in the unit matrix", ct.shape[1], "cells used", len(C))

E = E0.copy()
N = ct.to_numpy(float) + a.pseudo                                  # one multiplicative pseudocount for every parameterisation
cells = E0.cells_admitted.to_numpy(float)
parts = {c: [i for i, l in enumerate(ct.columns) if lab2comp.get(l) == c] for c in ("CD4", "CD8")}
L = np.log(N)
clr_tnk = L - L.mean(1, keepdims=True)                             # all T/NK labels as one composition
clr_comp = np.full_like(L, np.nan)
for c, idx in parts.items():
    if idx: clr_comp[:, idx] = L[:, idx] - L[:, idx].mean(1, keepdims=True)
col = {l: i for i, l in enumerate(ct.columns)}

def value(state, par):
    if state == "CD8_Tex_union":                                   # the union is a sum of two parts: built in the same geometry
        i = [col[s] for s in ("CD8_Tex", "CD8_Tex_GZMK") if s in col]
        if not i: return np.full(len(E), np.nan)
        n = N[:, i].sum(1)
        if par == "within": return n / np.maximum(N[:, parts["CD8"]].sum(1), 1e-9)
        if par == "clr_compartment": return np.log(n) - L[:, parts["CD8"]].mean(1)
        if par == "clr_tnk": return np.log(n) - L.mean(1)
        return np.log(n / cells)
    if state not in col: return np.full(len(E), np.nan)
    j = col[state]
    if par == "within": return N[:, j] / np.maximum(N[:, parts[COMP[state]]].sum(1), 1e-9)
    if par == "clr_compartment": return clr_comp[:, j]
    if par == "clr_tnk": return clr_tnk[:, j]
    return np.log(N[:, j] / cells)

# ---- statistics: identical to round 1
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
    pv = (1 + int((np.abs(d) >= abs(obs)).sum())) / (1 + len(d)) if len(d) else np.nan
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
        worst, src, flip = 0.0, "", False
        for s in sorted(d.source.unique()):
            dd = d[d.source.ne(s)]
            if dd.source.nunique() < 3 or len(dd) < 20: continue
            xx = dd["z_" + xa].to_numpy(); ff = lambda yy: float(np.corrcoef(xx, yy)[0, 1])
            rr, pp, _ = pperm(ff, dd["z_" + xb].to_numpy(), dd, a.perm_loo)
            if np.sign(rr) != np.sign(r): flip = True
            if np.isfinite(pp) and pp > worst: worst, src = pp, s
        row.update(loo_worst_p=round(worst, 4), loo_worst_source_removed=src, loo_sign_flip=flip)
    return row

def bh(df, c="p_perm"):
    q = np.full(len(df), np.nan); v = df[c].to_numpy(float); ok = np.flatnonzero(np.isfinite(v))
    if len(ok):
        o = ok[np.argsort(v[ok])]; n = len(o)
        q[o] = np.minimum(np.minimum.accumulate((v[o] * n / np.arange(n, 0, -1))[::-1])[::-1], 1)
    return df.assign(q_BH=np.round(q, 4))

spec = ([("E1a", A, P2) for A in ANCHORS for P2 in PARTNERS] + [("E1b", PARTNERS[0], PARTNERS[1])]
        + [("E1c", A, c) for A in ANCHORS for c in CONTROLS])
allrows = []
for par in PARAMS:
    for s in ANCHORS + PARTNERS + CONTROLS: E["z_" + s] = ns_within(E, value(s, par))
    rows = [dict(parameterisation=par, test=t, **r) for t, x, y in spec for r in [corr_test(E, x, y, a.perm)] if r]
    allrows.append(bh(pd.DataFrame(rows)))
    say(par, "done", len(rows))
R = pd.concat(allrows, ignore_index=True)
R.to_csv(out / "tex_E1_parameterisations.tsv", sep="\t", index=False)

# ---- side-by-side view of the same pair across parameterisations
W = R.pivot_table(index=["test", "x", "y"], columns="parameterisation", values="r").reindex(columns=PARAMS)
Q = R.pivot_table(index=["test", "x", "y"], columns="parameterisation", values="q_BH").reindex(columns=PARAMS)
W.columns = ["r_" + c for c in W.columns]; Q.columns = ["q_" + c for c in Q.columns]
S = W.join(Q).reset_index()
S.to_csv(out / "tex_E1_parameterisation_compare.tsv", sep="\t", index=False)
print("== E1 across parameterisations"); print(R.to_string(index=False), flush=True)
print("== side by side"); print(S.to_string(index=False), flush=True)
json.dump(dict(units=int(len(E)), patients=int(E.patient_key.nunique()), sources=int(E.source.nunique()),
               fine_labels_in_composition=int(ct.shape[1]), parts={k: len(v) for k, v in parts.items()},
               parameterisations=PARAMS, pseudocount=a.pseudo, perm=a.perm, perm_loo=a.perm_loo, seed=a.seed,
               note="pre-registered decision rules unchanged; this is the post-hoc fix of the E1c closure flaw",
               seconds=int(time.time() - t0)), open(out / "receipt.json", "w"), indent=1)
say("DONE")
