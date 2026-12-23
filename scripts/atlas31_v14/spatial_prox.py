"""Spatial proximity test of the three candidates, per docs/ATLAS31_V14_SPATIAL_PROXIMITY_PREREG_20261223.md.
Statistic: fraction of A cells with at least one B cell within r um. Null: permute the marker-positive flag
within the same broad lineage and the same section. usage: spatial_prox.py BASE PANEL"""
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.spatial import cKDTree

B = Path(sys.argv[1]); PANEL = sys.argv[2]
AN = B/PANEL/"annot"; OUT = B/PANEL/"prox"; OUT.mkdir(parents=True, exist_ok=True)
R_MAIN, RADII = 30.0, (15.0, 30.0, 50.0)
NPERM, NPERM_CTRL, MIN_CELLS, N_CTRL = 1000, 200, 30, 20
rng = np.random.default_rng(20261223)

# CM09's two candidates are the same ordered cell pair reversed; co-localization is symmetric, so one test
# lineages are the flag's own compartment in the layered annotation, not a single broad class
MYE = ("Mono_Mac", "Myeloid")
PAIRS = [
    ("CM09_CHIT1mac__CXCL13cd4", MYE, "mk_MonoMac_CHIT1_pos", ("CD4T", "T_NK"), "mk_CD4_CXCL13_pos"),
    ("CM10_FCN1mono__PTGDRcd8",  MYE, "mk_MonoMac_FCN1_pos",  ("CD8T", "T_NK"), "mk_CD8T_PTGDR_pos"),
]
LINEAGE_CONTROLS = ["B_naive", "Str_Pericyte"]

m = pd.read_pickle(AN/"cells_layered_PRIVATE.pkl")
keep = m.broad_label.ne("low_depth") & m.x.notna() & m.y.notna()
row_of_h5ad = np.flatnonzero(keep.values)
m = m[keep].reset_index(drop=True)
unit_col = "patient_key" if "patient_key" in m else ("sample_key" if "sample_key" in m else "section_key")
sec_col = "section_key" if "section_key" in m else unit_col
cz = np.load(AN/"control_positivity.npz")
cpos = cz["pos"][row_of_h5ad]; cgenes = cz["genes"]
print(PANEL, "cells", len(m), "unit", unit_col, m[unit_col].nunique(), "sections", m[sec_col].nunique(),
      "control genes", len(cgenes), flush=True)


def incidence(xy_a, xy_pool, r):
    """sparse boolean A x pool matrix of 'within r'"""
    nb = cKDTree(xy_pool).query_ball_point(xy_a, r)
    ind = np.concatenate([np.asarray(v, int) for v in nb]) if len(nb) else np.zeros(0, int)
    ptr = np.concatenate([[0], np.cumsum([len(v) for v in nb])])
    return sp.csr_matrix((np.ones(len(ind), np.int8), ind, ptr), shape=(len(xy_a), len(xy_pool)))


def test_section(xy, a_mask, b_mask, pool_mask, r, nperm):
    """observed enrichment, null mean and the null distribution"""
    pool = np.flatnonzero(pool_mask); k = int(b_mask.sum())
    if a_mask.sum() < MIN_CELLS or k < MIN_CELLS or len(pool) <= k:
        return None
    M = incidence(xy[a_mask], xy[pool], r)
    in_pool = np.flatnonzero(b_mask[pool])
    v = np.zeros(len(pool), np.int8); v[in_pool] = 1
    obs = float((M @ v > 0).mean())
    P = np.zeros((len(pool), nperm), np.int8)
    for i in range(nperm):
        P[rng.choice(len(pool), k, replace=False), i] = 1
    null = np.asarray((M @ P > 0).mean(0)).ravel()
    return obs, float(null.mean()), null


def lin_mask(d, lin):
    return d.broad_label.isin(lin).values


rows, ctrl_rows = [], []
nulls = {}   # (pair, radius) -> {section: (obs_log2, null_log2 array)}; for the patient-level pooled p
for name, a_lin, a_flag, b_lin, b_flag in PAIRS:
    for sec, d in m.groupby(sec_col, sort=True):
        idx = d.index.values; d = d.reset_index(drop=True)
        xy = d[["x", "y"]].values
        a_mask = lin_mask(d, a_lin) & (d[a_flag] > 0).values
        pool_mask = lin_mask(d, b_lin)
        b_mask = pool_mask & (d[b_flag] > 0).values
        for r in RADII:
            res = test_section(xy, a_mask, b_mask, pool_mask, r, NPERM)
            if res is None:
                continue
            obs, nullmean, null = res
            if obs > 0 and nullmean > 0:
                nl = np.log2(np.maximum(null, 1e-9)/nullmean)
                nulls.setdefault((name, r), {})[str(sec)] = (str(d[unit_col].iloc[0]),
                                                             float(np.log2(obs/nullmean)), nl)
            rows.append(dict(pair=name, kind="candidate", radius=r, section=str(sec), unit=str(d[unit_col].iloc[0]),
                             a_cells=int(a_mask.sum()), b_cells=int(b_mask.sum()), b_lineage=int(pool_mask.sum()),
                             obs=obs, null_mean=nullmean,
                             log2_enrich=float(np.log2(obs/nullmean)) if obs > 0 and nullmean > 0 else np.nan,
                             p_section=float((1 + (null >= obs).sum())/(NPERM + 1))))
        # lineage controls: the same A group against unrelated populations, main radius only
        for cl in LINEAGE_CONTROLS:
            pm = (d.fine_label_gated == cl).values
            res = test_section(xy, a_mask, pm, pm | lin_mask(d, b_lin), R_MAIN, NPERM_CTRL)
            if res is None:
                continue
            obs, nullmean, _ = res
            rows.append(dict(pair=name, kind=f"lineage_control:{cl}", radius=R_MAIN, section=str(sec),
                             unit=str(d[unit_col].iloc[0]), a_cells=int(a_mask.sum()), b_cells=int(pm.sum()),
                             b_lineage=int((pm | lin_mask(d, b_lin)).sum()), obs=obs, null_mean=nullmean,
                             log2_enrich=float(np.log2(obs/nullmean)) if obs > 0 and nullmean > 0 else np.nan,
                             p_section=np.nan))
    print(name, "candidate+lineage-control rows", sum(1 for x in rows if x["pair"] == name), flush=True)

    # matched marker controls: B-lineage genes whose positive fraction matches the candidate marker's
    bl = lin_mask(m, b_lin)
    target = float((m.loc[bl, b_flag] > 0).mean())
    frac = cpos[bl].mean(0)
    ok = np.flatnonzero((frac > 0.001) & (frac < 0.9))
    sel = ok[np.argsort(np.abs(frac[ok] - target))[:N_CTRL]]
    print(name, "control target frac", round(target, 4), "matched", [f"{g}:{frac[i]:.3f}" for g, i in
          zip(cgenes[sel][:6], sel[:6])], flush=True)
    for gi in sel:
        for sec, d in m.groupby(sec_col, sort=True):
            idx = d.index.values; d = d.reset_index(drop=True)
            xy = d[["x", "y"]].values
            a_mask = lin_mask(d, a_lin) & (d[a_flag] > 0).values
            pool_mask = lin_mask(d, b_lin)
            res = test_section(xy, a_mask, pool_mask & cpos[idx, gi], pool_mask, R_MAIN, NPERM_CTRL)
            if res is None:
                continue
            obs, nullmean, _ = res
            ctrl_rows.append(dict(pair=name, gene=str(cgenes[gi]), section=str(sec), unit=str(d[unit_col].iloc[0]),
                                  obs=obs, null_mean=nullmean,
                                  log2_enrich=float(np.log2(obs/nullmean)) if obs > 0 and nullmean > 0 else np.nan))
    print(name, "marker-control rows", sum(1 for x in ctrl_rows if x["pair"] == name), flush=True)

t = pd.DataFrame(rows); c = pd.DataFrame(ctrl_rows)
t.round(5).to_csv(OUT/"sections.tsv", sep="\t", index=False)
c.round(5).to_csv(OUT/"marker_controls.tsv", sep="\t", index=False)

# patient-level pooled null: median over a patient's sections at the same permutation index, then over patients
pooled = {}
for key, secs in nulls.items():
    by_unit = {}
    for sec, (u, o, nl) in secs.items():
        by_unit.setdefault(u, []).append((o, nl))
    if len(by_unit) < 2:
        continue
    unit_obs = np.array([np.median([o for o, _ in v]) for v in by_unit.values()])
    unit_null = np.array([np.median(np.vstack([nl for _, nl in v]), axis=0) for v in by_unit.values()])
    g_obs = float(np.median(unit_obs)); g_null = np.median(unit_null, axis=0)
    pooled[key] = (g_obs, g_null)
    print("pooled", key, "obs", round(g_obs, 4), "null q95", round(float(np.quantile(g_null, .95)), 4),
          "p", round(float((1 + (g_null >= g_obs).sum())/(len(g_null) + 1)), 4), flush=True)
if pooled:
    keys = sorted(pooled)
    np.savez_compressed(OUT/"pooled_null.npz",
                        keys=np.array([f"{a}|{b}" for a, b in keys]),
                        obs=np.array([pooled[k][0] for k in keys]),
                        null=np.vstack([pooled[k][1] for k in keys]))

summary = []
for (name, kind, r), g in t.groupby(["pair", "kind", "radius"]):
    per_unit = g.groupby("unit").log2_enrich.median().dropna()
    cg = c[c.pair == name].groupby(["gene", "unit"]).log2_enrich.median().dropna()
    q95 = float(np.quantile(cg.values, .95)) if len(cg) else np.nan
    summary.append(dict(pair=name, kind=kind, radius=r, sections=len(g), units=len(per_unit),
                        median_log2_enrich=float(per_unit.median()) if len(per_unit) else np.nan,
                        units_positive=int((per_unit > 0).sum()),
                        frac_units_positive=float((per_unit > 0).mean()) if len(per_unit) else np.nan,
                        sections_p05=int((g.p_section < .05).sum()),
                        pooled_obs=pooled.get((name, r), (np.nan, None))[0] if kind == "candidate" else np.nan,
                        pooled_p=(float((1 + (pooled[(name, r)][1] >= pooled[(name, r)][0]).sum())/(NPERM + 1))
                                  if kind == "candidate" and (name, r) in pooled else np.nan),
                        control_log2_q95=q95,
                        beats_control=bool(per_unit.median() > q95) if len(per_unit) and np.isfinite(q95) else None))
s = pd.DataFrame(summary)
s.round(4).to_csv(OUT/"summary.tsv", sep="\t", index=False)
print(s.to_string(index=False))
(OUT/"complete.json").write_text(json.dumps(dict(
    panel=PANEL, cells=int(len(m)), unit_col=unit_col, units=int(m[unit_col].nunique()),
    sections=int(m[sec_col].nunique()), rows=int(len(t)), control_rows=int(len(c))), indent=1))
print("PASS spatial_prox", PANEL)
