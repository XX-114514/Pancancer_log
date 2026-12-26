#!/usr/bin/env python
"""Re-test the 200 um grid readout against autocorrelation-preserving nulls (P0-B).

Implements docs/ICI_TRIAD_SPATIAL_SCALE_REANALYSIS_PREREG_20261227.md section 3.
Writes to a NEW run directory; the 12-26 and 12-27 baseline run directories are not
touched (G-03), and only the 2026-12-23 annotation products are reused (G-25).

The statistic, the eligible-tile rules, the covariates and the candidate/control sets are
exactly those of the 12-27 G-43 baseline. The only thing that changes is how the null is
drawn. The matched-gene baseline is built from the controls' observed rho, which does not
depend on the null scheme, so it is recomputed here and cross-checked against the 12-27
numbers rather than redefined.
"""
from __future__ import annotations

import argparse
import json
import os
import time
from pathlib import Path

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import h5py  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import grid_autocorr_lib as A  # noqa: E402
import grid_g43_lib as L  # noqa: E402
from run_grid_g43_baseline import (  # noqa: E402
    EXCLUDE_CTRL_GENES,
    GENES_NEED,
    GRID_SPECS,
    read_gene_pos,
)


def grid_frames_xy(xy, pool_a, pool_b, isg_pool, isg_flag, immune_mask):
    """Same eligibility as grid_g43_lib.grid_frames, but also keeping each tile's (i, j)."""
    gx = np.floor(xy[:, 0] / L.TILE_SIZE).astype(np.int64)
    gy = np.floor(xy[:, 1] / L.TILE_SIZE).astype(np.int64)
    gx -= gx.min() if len(gx) else 0
    gy -= gy.min() if len(gy) else 0
    g = (gx << 32) | gy
    idx_a, idx_b, risg, dimm, gi, gj = [], [], [], [], [], []
    for k in np.unique(g):
        m = g == k
        if int(m.sum()) < L.MIN_CELLS_GRID:
            continue
        ma, mb, mi = m & pool_a, m & pool_b, m & isg_pool
        if ma.sum() < L.MIN_LIN or mb.sum() < L.MIN_LIN or mi.sum() < L.MIN_LIN:
            continue
        idx_a.append(np.flatnonzero(ma))
        idx_b.append(np.flatnonzero(mb))
        risg.append(float(isg_flag[mi].mean()))
        dimm.append(float(immune_mask[m].mean()))
        w = np.flatnonzero(m)[0]
        gi.append(int(gx[w]))
        gj.append(int(gy[w]))
    if len(idx_a) < L.MIN_GRIDS:
        return None
    return dict(
        idx_a=idx_a,
        idx_b=idx_b,
        Z=np.column_stack([np.asarray(risg), np.asarray(dimm)]),
        gi=np.asarray(gi),
        gj=np.asarray(gj),
        n_grids=len(idx_a),
    )


def residualise(a: np.ndarray, b: np.ndarray, Z: np.ndarray):
    """Rank-space Freedman-Lane residuals, as in the 12-26 partial correlation."""
    n = len(a)
    ra = pd.Series(a).rank().to_numpy()
    rb = pd.Series(b).rank().to_numpy()
    rZ = np.column_stack([pd.Series(Z[:, j]).rank().to_numpy() for j in range(Z.shape[1])])
    X = np.column_stack([np.ones(n), rZ])
    ba, _, _, _ = np.linalg.lstsq(X, ra, rcond=None)
    bb, _, _, _ = np.linalg.lstsq(X, rb, rcond=None)
    return ra - X @ ba, rb - X @ bb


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
    cpos = cz["pos"][keep_idx]
    cgenes = np.array([str(g) for g in cz["genes"]])
    del cz
    gpos, gfound = read_gene_pos(Path(args.h5ad), GENES_NEED, keep_idx)
    gi_ = {g: i for i, g in enumerate(gfound)}
    say(f"loaded {len(m):,} cells")

    ucol = "patient_key" if "patient_key" in m else ("sample_key" if "sample_key" in m else "section_key")
    scol = "section_key" if "section_key" in m else ucol
    primary_cell = ~np.isin(m[ucol].astype(str).to_numpy(), list(excl))
    broad = m.broad_label.astype(str).to_numpy()
    xy_all = m[["x", "y"]].to_numpy(dtype=np.float64)
    pool_cd4, pool_cd8 = broad == "CD4T", broad == "CD8T"
    pool_mye = np.isin(broad, ["Mono_Mac", "DC", "Myeloid"])
    immune_all = np.isin(
        broad,
        ["CD4T", "CD8T", "T_NK", "NK_ILC", "Mono_Mac", "DC", "Mast", "Neutrophil", "Myeloid", "B", "Plasma"],
    )
    isg_cnt = sum(
        gpos[:, gi_[g]].astype(np.int8)
        for g in ["IFIT1", "IFIT2", "IFIT3", "MX1", "RSAD2", "OAS1"]
        if g in gi_
    )
    M_DEF = {
        "CD4_CXCL13": pool_cd4 & gpos[:, gi_["CXCL13"]],
        "CD8_Tex": pool_cd8 & (m.mk_CD8_Tex_mk_pos == 1).to_numpy(),
        "Mye_CXCL9": pool_mye & gpos[:, gi_["CXCL9"]],
        "CD4_FOXP3_no13": pool_cd4 & gpos[:, gi_["FOXP3"]] & (~gpos[:, gi_["CXCL13"]]),
        "Mye_TypeI_ISG": pool_mye & (isg_cnt >= 2),
        "Mye_LAMP3": pool_mye & gpos[:, gi_["LAMP3"]],
    }
    P_DEF = {"CD4T": pool_cd4, "CD8T": pool_cd8, "Myeloid": pool_mye}

    ctrl_sel = {}
    for _, _, _, _, pb_key, b_key in GRID_SPECS:
        if (b_key, pb_key) in ctrl_sel:
            continue
        pm = primary_cell & P_DEF[pb_key]
        t_frac = float((M_DEF[b_key] & pm).sum() / pm.sum()) if pm.sum() else 0.0
        sel, _ = L.pick_matched_controls(cpos[pm], cgenes, t_frac, EXCLUDE_CTRL_GENES, n_ctrl=args.n_ctrl)
        ctrl_sel[(b_key, pb_key)] = sel

    rows, ctrl_rows, diag_rows = [], [], []
    nulls = {}
    groups = list(m.groupby([ucol, scol], sort=True).indices.items())
    seeds = np.random.SeedSequence(args.seed).spawn(len(groups))
    say(f"processing {len(groups)} (unit, section) blocks...")

    for bi, (((u_val, s_val), idx), cseed) in enumerate(zip(groups, seeds), 1):
        u_str, s_str = str(u_val), str(s_val)
        if u_str in excl:
            continue
        rng = np.random.default_rng(cseed)
        xy = xy_all[idx]
        m_loc = {k: v[idx] for k, v in M_DEF.items()}
        p_loc = {k: v[idx] for k, v in P_DEF.items()}
        imm_loc, cpos_s = immune_all[idx], cpos[idx]
        fcache = {}

        for name, fam, pa_k, fa_k, pb_k, fb_k in GRID_SPECS:
            fk = (pa_k, pb_k)
            if fk not in fcache:
                fcache[fk] = grid_frames_xy(
                    xy, p_loc[pa_k], p_loc[pb_k], p_loc["Myeloid"], m_loc["Mye_TypeI_ISG"], imm_loc
                )
            fr = fcache[fk]
            if fr is None:
                continue
            ra = L.rates(fr["idx_a"], m_loc[fa_k])
            rb = L.rates(fr["idx_b"], m_loc[fb_k])
            rws, cls, shape, n = A.lattice(fr["gi"], fr["gj"])
            obs_raw = L.spearman(ra, rb)
            obs_part = L.partial_spearman(ra, rb, fr["Z"])
            if not np.isfinite(obs_raw):
                continue
            ea, eb = residualise(ra, rb, fr["Z"])
            rec = dict(
                test=name, family=fam, unit=u_str, section=s_str, grids=n,
                lattice_rows=shape[0], lattice_cols=shape[1],
                fill=round(n / (shape[0] * shape[1]), 4),
                superblocks=A.n_superblocks(shape),
                rho_raw=obs_raw, rho_partial=obs_part if np.isfinite(obs_part) else np.nan,
            )
            for scheme in ("T", "B"):
                nr, kr, note = A.autocorr_null(rws, cls, shape, ra, rb, scheme, args.nperm, rng, True)
                rec[f"p_raw_{scheme}"] = L.perm_p(obs_raw, nr) if kr else np.nan
                rec[f"draws_raw_{scheme}"] = kr
                rec[f"note_{scheme}"] = note
                if kr:
                    nulls.setdefault((name, "raw", scheme), {}).setdefault(u_str, []).append((obs_raw, nr))
                if np.isfinite(obs_part):
                    npa, kp, _ = A.autocorr_null(rws, cls, shape, ea, eb, scheme, args.nperm, rng, False)
                    rec[f"p_partial_{scheme}"] = L.perm_p(obs_part, npa) if kp else np.nan
                    rec[f"draws_partial_{scheme}"] = kp
                    if kp:
                        nulls.setdefault((name, "partial", scheme), {}).setdefault(u_str, []).append(
                            (obs_part, npa)
                        )
            rows.append(rec)
            diag_rows.append(
                dict(
                    test=name, unit=u_str, section=s_str, grids=n,
                    morans_I_A=A.morans_i(rws, cls, ra),
                    morans_I_B=A.morans_i(rws, cls, rb),
                    n_eff=A.n_eff_clifford(rws, cls, ra, rb),
                )
            )
            # Matched-gene baseline: observed rho only. It does not depend on the null
            # scheme, so this is a recomputation of the 12-27 baseline, not a new threshold.
            for j in ctrl_sel[(fb_k, pb_k)]:
                cf = L.rates(fr["idx_b"], cpos_s[:, j] & p_loc[pb_k])
                cr = L.spearman(ra, cf)
                if not np.isfinite(cr):
                    continue
                cea, ceb = residualise(ra, cf, fr["Z"])
                ctrl_rows.append(
                    dict(
                        test=name, gene=str(cgenes[j]), unit=u_str, section=s_str,
                        rho_raw=cr, rho_partial=L.partial_spearman(ra, cf, fr["Z"]),
                    )
                )
        if bi % 10 == 0 or bi == len(groups):
            say(f"block {bi}/{len(groups)}")

    df = pd.DataFrame(rows)
    cdf = pd.DataFrame(ctrl_rows)
    ddf = pd.DataFrame(diag_rows)
    df.to_csv(out / "autocorr_sections_PRIVATE.tsv", sep="\t", index=False)
    cdf.to_csv(out / "autocorr_controls_PRIVATE.tsv", sep="\t", index=False)
    ddf.to_csv(out / "autocorr_diagnostics_PRIVATE.tsv", sep="\t", index=False)

    srows = []
    for (name, fam, _, _, _, _) in GRID_SPECS:
        g = df[df.test == name] if len(df) else pd.DataFrame()
        sc = cdf[cdf.test == name] if len(cdf) else pd.DataFrame()
        dd = ddf[ddf.test == name] if len(ddf) else pd.DataFrame()
        rec = dict(panel=args.panel, test=name, family=fam, sections=int(len(g)))
        if len(dd):
            rec.update(
                median_morans_I_A=float(dd.morans_I_A.median()),
                median_morans_I_B=float(dd.morans_I_B.median()),
                median_n_eff=float(dd.n_eff.median()),
                median_n_eff_over_grids=float((dd.n_eff / dd.grids).median()),
            )
        for kind, col in (("raw", "rho_raw"), ("partial", "rho_partial")):
            per_u = g.groupby("unit")[col].median().dropna() if len(g) else pd.Series(dtype=float)
            q_gene, q_gu, ncg = L.control_q95(sc, col) if len(sc) else (np.nan, np.nan, 0)
            med = float(per_u.median()) if len(per_u) else np.nan
            rec.update(
                {
                    f"units_{kind}": int(len(per_u)),
                    f"median_rho_{kind}": med,
                    f"frac_pos_{kind}": float((per_u > 0).mean()) if len(per_u) else np.nan,
                    f"ctrl_q95_gene_{kind}": q_gene,
                    f"ctrl_q95_gu_{kind}": q_gu,
                    f"ctrl_genes_{kind}": ncg,
                    f"beats_ctrl_gene_{kind}": bool(med > q_gene)
                    if (np.isfinite(med) and np.isfinite(q_gene)) else None,
                }
            )
            for scheme in ("T", "B"):
                bu = nulls.get((name, kind, scheme))
                if bu and len(bu) >= 2:
                    o, nl = A.pool_obs_null_nan(bu)
                    rec[f"pooled_p_{kind}_{scheme}"] = L.perm_p(o, nl)
                else:
                    rec[f"pooled_p_{kind}_{scheme}"] = np.nan
        srows.append(rec)
    pd.DataFrame(srows).round(5).to_csv(out / "autocorr_summary.tsv", sep="\t", index=False)

    for tag, fams in (("cand3", {"candidate"}), ("all7", {"candidate", "control"})):
        for kind in ("raw", "partial"):
            for scheme in ("T", "B"):
                labs, obs, nl = [], [], []
                for (name, fam, _, _, _, _) in GRID_SPECS:
                    if fam not in fams:
                        continue
                    bu = nulls.get((name, kind, scheme))
                    if not bu or len(bu) < 2:
                        continue
                    o, n_ = A.pool_obs_null_nan(bu)
                    labs.append(name)
                    obs.append(o)
                    nl.append(n_)
                if labs:
                    L.maxt(obs, nl, labs).round(5).to_csv(
                        out / f"maxT_{tag}_{kind}_{scheme}.tsv", sep="\t", index=False
                    )

    receipt = dict(
        panel=args.panel, cells=int(len(m)), unit_col=ucol, section_col=scol,
        excluded_units=sorted(excl), nperm=args.nperm, n_ctrl=args.n_ctrl, seed=args.seed,
        section_rows=int(len(df)), control_rows=int(len(cdf)), seconds=int(time.time() - t0),
    )
    (out / "COMPLETED.json").write_text(json.dumps(receipt, indent=2))
    say("COMPLETED:", json.dumps(receipt))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
