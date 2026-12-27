"""§5.2: recompute the candidates with CAF-adjacent CD4_CXCL13 cells removed.

Two versions of everything are written side by side (prereg §5 item 2):
  * `keep` -- the 12-26 definition of `CD4_CXCL13`, unchanged,
  * `drop` -- the same, minus CD4T cells that have a FAP+ stromal cell within
    15 um, which are the ones a borrowed transcript could have created.

Cell level: E1 and E3 (the two edges with a CD4_CXCL13 end) and the triad T3, at
r30, r15 and the 15-50 um annulus, with the 12-26 within-section null so the
numbers line up with the original table.

Grid level: G_E1 and G_E3 under scheme T, the null §3 established, with the G-43
matched-gene baseline recomputed on the reduced cell set so the baseline and the
candidate always see the same cells.

Only the CD4_CXCL13 end is touched.  The CD8_Tex and Mye_CXCL9 ends keep their
12-26 definitions, so any change in E1 or E3 is attributable to the CD4 end.
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd

import triad_spatial_lib as L
from caf_spillover_lib import ADJ_UM, STROMAL_MAIN, adjacent_to, read_gene_counts
import grid_autocorr_lib as A
from grid_g43_lib import control_q95, maxt, partial_spearman, pick_matched_controls, rates, spearman
from run_grid_autocorr import grid_frames_xy, residualise

EXH = ["PDCD1", "HAVCR2", "LAG3", "TIGIT", "ENTPD1", "TOX"]
ISG = ["IFIT1", "IFIT2", "IFIT3", "MX1", "RSAD2", "OAS1"]
GENES_NEED = ["CXCL13", "FAP", "CXCL9"] + EXH + ISG

EXCLUDE_CTRL = set(
    GENES_NEED
    + ["CXCL10", "CXCL11", "GBP1", "IDO1", "STAT1", "CTLA4", "ICOS", "TOX2",
       "IL21", "IFNG", "CD4", "CD8A", "CD8B", "FOXP3", "LAMP3", "MS4A1", "CD19"]
)

SCALES = [("r30", 30.0, 0.0), ("r15", 15.0, 0.0), ("ring15_50", 50.0, 15.0)]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--panel", required=True)
    ap.add_argument("--annot-dir", required=True)
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--exclude-units", default="")
    ap.add_argument("--nperm", type=int, default=1000)
    ap.add_argument("--n-ctrl", type=int, default=30)
    ap.add_argument("--seed", type=int, default=20261227)
    args = ap.parse_args()

    t0 = time.time()
    say = lambda *m: print(f"[{args.panel}]", *m, f"({int(time.time() - t0)}s)", flush=True)
    annot, out = Path(args.annot_dir), Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    excl = set(x.strip() for x in args.exclude_units.split(",") if x.strip())

    m_full = pd.read_pickle(annot / "cells_layered_PRIVATE.pkl")
    keep = m_full.broad_label.ne("low_depth") & m_full.x.notna() & m_full.y.notna()
    keep_idx = np.flatnonzero(keep.values)
    m = m_full.loc[keep].reset_index(drop=True)
    del m_full
    cz = np.load(annot / "control_positivity.npz")
    cpos, cgenes = cz["pos"][keep_idx], np.array([str(g) for g in cz["genes"]])
    del cz
    cnt, found = read_gene_counts(Path(args.h5ad), GENES_NEED, keep_idx)
    gi = {g: i for i, g in enumerate(found)}
    pos = {g: cnt[:, i] > 0 for g, i in gi.items()}
    say("cells", len(m), "genes found", len(found))

    broad = m.broad_label.astype(str).to_numpy()
    x, y = m.x.to_numpy(float), m.y.to_numpy(float)
    xy = np.column_stack([x, y])
    ucol = "patient_key" if "patient_key" in m else ("sample_key" if "sample_key" in m else "section_key")
    units, secs = m[ucol].astype(str).to_numpy(), m.section_key.astype(str).to_numpy()

    pool_cd4 = broad == "CD4T"
    pool_cd8 = broad == "CD8T"
    pool_mye = np.isin(broad, ["Myeloid", "Mono_Mac", "DC"])
    immune = np.isin(broad, ["CD4T", "CD8T", "T_NK", "NK_ILC", "B", "Plasma",
                             "Myeloid", "Mono_Mac", "DC", "Mast"])

    nexh = np.sum([pos[g] for g in EXH if g in pos], axis=0)
    f_cd4 = pool_cd4 & pos["CXCL13"]
    f_cd8 = pool_cd8 & (nexh >= 2)
    f_mye = pool_mye & pos["CXCL9"]
    isg_flag = np.sum([pos[g] for g in ISG if g in pos], axis=0) >= 1

    # The one thing §5 changes: drop CD4T cells touching FAP+ stroma.
    is_str = np.isin(broad, STROMAL_MAIN)
    near_caf = np.zeros(len(m), dtype=bool)
    for sec in pd.unique(secs):
        sm = secs == sec
        q = np.flatnonzero(sm & pool_cd4)
        s = np.flatnonzero(sm & is_str & pos["FAP"])
        if q.size and s.size:
            near_caf[q] = adjacent_to(x, y, q, s, ADJ_UM)
    f_cd4_drop = f_cd4 & ~near_caf
    say("CD4_CXCL13 keep", int(f_cd4.sum()), "drop-version", int(f_cd4_drop.sum()))

    rng = np.random.default_rng(args.seed)

    # The matched control genes are picked ONCE per (version, grid test), from the
    # panel-wide CD4_CXCL13 rate, and then used in every section -- the same
    # construction as the §2 baseline.  Picking them per section instead would give
    # each gene only a handful of sections to take a median over, which inflates the
    # 95th percentile and makes the baseline incomparable to §2's.
    ctrl_pick = {}
    for ver, fa in (("keep", f_cd4), ("drop", f_cd4_drop)):
        tgt = float(fa[pool_cd4].mean())
        sel, _ = pick_matched_controls(cpos[pool_cd4], cgenes, tgt, EXCLUDE_CTRL, args.n_ctrl)
        ctrl_pick[ver] = sel
        say("control genes", ver, len(sel), "target rate", round(tgt, 5))

    cell_rows, grid_rows, ctrl_rows = [], [], []
    by_unit = {}

    for sec in pd.unique(secs):
        sm = secs == sec
        unit = units[sm][0]
        if unit in excl:
            continue
        sub = np.flatnonzero(sm)
        xys = xy[sub]

        for ver, fa in (("keep", f_cd4), ("drop", f_cd4_drop)):
            # ---- cell level: E1, E3, T3 ----
            for sname, rmax, rmin in SCALES:
                for tname, am, bm, pm in (
                    ("E1", fa, f_cd8, pool_cd8),
                    ("E3", fa, f_mye, pool_mye),
                ):
                    r = L.prox_test(
                        xys, am[sub], bm[sub], pm[sub], rmax, args.nperm, rng,
                        r_min=rmin, mode="section",
                    )
                    if r is None:
                        continue
                    obs, nmean, null = r
                    cell_rows.append(dict(
                        panel=args.panel, unit=unit, section=sec, version=ver,
                        test=tname, scale=sname, obs=obs,
                        log2_enrich=L.log2e(obs, nmean), p=L.perm_p(obs, null),
                        n_a=int(am[sub].sum()),
                    ))
                r3 = L.triad_test(
                    xys, fa[sub], f_cd8[sub], pool_cd8[sub], f_mye[sub], pool_mye[sub],
                    rmax, args.nperm, rng, r_min=rmin, mode="section",
                )
                if r3 is not None:
                    o3, m3, n3 = r3
                    cell_rows.append(dict(
                        panel=args.panel, unit=unit, section=sec, version=ver,
                        test="T3", scale=sname, obs=o3,
                        log2_enrich=L.log2e(o3, m3), p=L.perm_p(o3, n3),
                        n_a=int(fa[sub].sum()),
                    ))

            # ---- grid level: G_E1, G_E3 under scheme T ----
            for gname, pa, fa_g, pb, fb_g in (
                ("G_E1", pool_cd4, fa, pool_cd8, f_cd8),
                ("G_E3", pool_cd4, fa, pool_mye, f_mye),
            ):
                fr = grid_frames_xy(
                    xys, pa[sub], pb[sub], pool_mye[sub], isg_flag[sub], immune[sub]
                )
                if fr is None:
                    continue
                av, bv = rates(fr["idx_a"], fa_g[sub]), rates(fr["idx_b"], fb_g[sub])
                Z = fr["Z"]
                obs_p = partial_spearman(av, bv, Z)
                if not np.isfinite(obs_p):
                    continue
                rws, cls, shape, n = A.lattice(fr["gi"], fr["gj"])
                ea, eb = residualise(av, bv, Z)
                nl, kp, note = A.autocorr_null(
                    rws, cls, shape, ea, eb, "T", args.nperm, rng, False
                )
                grid_rows.append(dict(
                    panel=args.panel, unit=unit, section=sec, version=ver,
                    test=gname, grids=n, partial_rho=obs_p,
                    p_T=L.perm_p(obs_p, nl) if kp else np.nan, draws_T=kp, note=note,
                    raw_rho=spearman(av, bv),
                ))
                if kp:
                    by_unit.setdefault((ver, gname), {}).setdefault(unit, []).append((obs_p, nl))

                # matched-gene baseline, recomputed on this version's cell set
                pa_s = pa[sub]
                cp_pool = cpos[sub][pa_s]
                pa_idx = np.flatnonzero(pa_s)
                for ci in ctrl_pick[ver]:
                    cflag = np.zeros(len(sub), dtype=bool)
                    cflag[pa_idx] = cp_pool[:, ci]
                    cav = rates(fr["idx_a"], cflag)
                    ctrl_rows.append(dict(
                        panel=args.panel, unit=unit, section=sec, version=ver,
                        test=gname, gene=str(cgenes[ci]),
                        partial_rho=partial_spearman(cav, bv, Z),
                    ))
        say("section", sec, "done")

    dc, dg, dk = pd.DataFrame(cell_rows), pd.DataFrame(grid_rows), pd.DataFrame(ctrl_rows)
    dc.to_csv(out / "excl_cell_PRIVATE.tsv", sep="\t", index=False)
    dg.to_csv(out / "excl_grid_PRIVATE.tsv", sep="\t", index=False)
    dk.to_csv(out / "excl_controls_PRIVATE.tsv", sep="\t", index=False)

    # pooled values + maxT over the two grid candidates, per version
    pooled = []
    for ver in ("keep", "drop"):
        obs_l, null_l, lab = [], [], []
        for gname in ("G_E1", "G_E3"):
            bu = by_unit.get((ver, gname))
            if not bu:
                continue
            o, n = A.pool_obs_null_nan(bu)
            obs_l.append(o); null_l.append(n); lab.append(gname)
            q_gene, q_gu, ng = control_q95(
                dk[(dk.version == ver) & (dk.test == gname)], "partial_rho"
            )
            pooled.append(dict(
                panel=args.panel, version=ver, test=gname, pooled_partial_rho=o,
                control_q95_gene=q_gene, control_q95_gu=q_gu, n_ctrl_genes=ng,
                beats_gene_baseline=bool(np.isfinite(o) and np.isfinite(q_gene) and o > q_gene),
            ))
        if obs_l:
            mt = maxt(obs_l, null_l, lab)
            mt.insert(0, "version", ver)
            mt.insert(0, "panel", args.panel)
            mt.to_csv(out / f"excl_maxT_{ver}.tsv", sep="\t", index=False)
    pd.DataFrame(pooled).to_csv(out / "excl_pooled.tsv", sep="\t", index=False)

    json.dump(
        {"panel": args.panel, "seed": args.seed, "nperm": args.nperm,
         "n_cd4_cxcl13_keep": int(f_cd4.sum()), "n_cd4_cxcl13_drop": int(f_cd4_drop.sum()),
         "n_cd4_near_caf": int((near_caf & pool_cd4).sum()),
         "cell_rows": len(dc), "grid_rows": len(dg), "control_rows": len(dk),
         "seconds": int(time.time() - t0)},
        open(out / "receipt_excl.json", "w"), indent=1,
    )
    say("done; cell", len(dc), "grid", len(dg))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
