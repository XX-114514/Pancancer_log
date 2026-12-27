#!/usr/bin/env python
"""Condition the 200 um grid readout on a B-cell aggregate proxy mask (P1).

Implements docs/ICI_TRIAD_SPATIAL_SCALE_REANALYSIS_PREREG_20261227.md section 4.1, 4.2
and 4.4. Section 4.3 (the cell-level partitioned permutation) is in run_tls_cell.py.

Writes to a NEW run directory. The 12-26 run and the two 12-27 runs are not touched (G-03)
and only the 2026-12-23 annotation products are read (G-25).

Everything except the tile set is unchanged from the 12-27 runs: same statistic, same
eligibility, same covariates, same candidate and control sets, and the null is scheme T
(toroidal shift), which the autocorrelation run made the primary one.
"""
from __future__ import annotations

import argparse
import json
import os
import time
from pathlib import Path

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import grid_autocorr_lib as A  # noqa: E402
import grid_g43_lib as L  # noqa: E402
import tls_proxy_lib as T  # noqa: E402
from run_grid_autocorr import residualise  # noqa: E402
from run_grid_g43_baseline import (  # noqa: E402
    EXCLUDE_CTRL_GENES,
    GENES_NEED,
    GRID_SPECS,
    read_gene_pos,
)


def frames_with_tiles(xy, pool_a, pool_b, isg_pool, isg_flag, immune_mask):
    """Eligible-tile index, plus each tile's full cell set and lattice coordinates.

    idx_all is needed because the mask counts B cells in the whole tile, not inside a
    lineage pool, and cell_tile_pos maps every cell back to its eligible tile for the
    cell-level work.
    """
    gx = np.floor(xy[:, 0] / L.TILE_SIZE).astype(np.int64)
    gy = np.floor(xy[:, 1] / L.TILE_SIZE).astype(np.int64)
    gx -= gx.min() if len(gx) else 0
    gy -= gy.min() if len(gy) else 0
    g = (gx << 32) | gy
    idx_a, idx_b, idx_all, risg, dimm, gi, gj = [], [], [], [], [], [], []
    cell_pos = np.full(len(xy), -1, dtype=np.int64)
    for k in np.unique(g):
        m = g == k
        if int(m.sum()) < L.MIN_CELLS_GRID:
            continue
        ma, mb, mi = m & pool_a, m & pool_b, m & isg_pool
        if ma.sum() < L.MIN_LIN or mb.sum() < L.MIN_LIN or mi.sum() < L.MIN_LIN:
            continue
        w = np.flatnonzero(m)
        cell_pos[w] = len(idx_all)
        idx_a.append(np.flatnonzero(ma))
        idx_b.append(np.flatnonzero(mb))
        idx_all.append(w)
        risg.append(float(isg_flag[mi].mean()))
        dimm.append(float(immune_mask[m].mean()))
        gi.append(int(gx[w[0]]))
        gj.append(int(gy[w[0]]))
    if len(idx_a) < L.MIN_GRIDS:
        return None
    return dict(
        idx_a=idx_a, idx_b=idx_b, idx_all=idx_all,
        Z=np.column_stack([np.asarray(risg), np.asarray(dimm)]),
        gi=np.asarray(gi), gj=np.asarray(gj),
        n_cells=np.asarray([len(w) for w in idx_all]),
        cell_pos=cell_pos, n_grids=len(idx_a),
    )


def scored(fr, flag_a, flag_b, nperm, rng, want_null=True):
    """Partial and raw Spearman on a tile set, with the scheme-T null."""
    ra = L.rates(fr["idx_a"], flag_a)
    rb = L.rates(fr["idx_b"], flag_b)
    obs_raw = L.spearman(ra, rb)
    obs_part = L.partial_spearman(ra, rb, fr["Z"])
    if not np.isfinite(obs_raw):
        return None
    res = dict(grids=len(ra), rho_raw=float(obs_raw),
               rho_partial=float(obs_part) if np.isfinite(obs_part) else np.nan)
    if not want_null:
        return res
    rws, cls, shape, _ = A.lattice(fr["gi"], fr["gj"])
    nr, kr, _ = A.autocorr_null(rws, cls, shape, ra, rb, "T", nperm, rng, True)
    res["p_raw_T"] = L.perm_p(obs_raw, nr) if kr else np.nan
    res["null_raw"] = nr if kr else None
    if np.isfinite(obs_part):
        ea, eb = residualise(ra, rb, fr["Z"])
        npa, kp, _ = A.autocorr_null(rws, cls, shape, ea, eb, "T", nperm, rng, False)
        res["p_partial_T"] = L.perm_p(obs_part, npa) if kp else np.nan
        res["null_partial"] = npa if kp else None
    else:
        res["p_partial_T"] = np.nan
        res["null_partial"] = None
    return res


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
    gpos, gfound = read_gene_pos(Path(args.h5ad), GENES_NEED, keep_idx)
    gi_ = {g: i for i, g in enumerate(gfound)}
    say(f"loaded {len(m):,} cells")

    ucol = "patient_key" if "patient_key" in m else ("sample_key" if "sample_key" in m else "section_key")
    scol = "section_key" if "section_key" in m else ucol
    primary_cell = ~np.isin(m[ucol].astype(str).to_numpy(), list(excl))
    broad = m.broad_label.astype(str).to_numpy()
    xy_all = m[["x", "y"]].to_numpy(dtype=np.float64)
    b_cell = broad == "B"
    pool_cd4, pool_cd8 = broad == "CD4T", broad == "CD8T"
    pool_mye = np.isin(broad, ["Mono_Mac", "DC", "Myeloid"])
    immune_all = np.isin(
        broad,
        ["CD4T", "CD8T", "T_NK", "NK_ILC", "Mono_Mac", "DC", "Mast", "Neutrophil", "Myeloid", "B", "Plasma"],
    )
    isg_cnt = sum(
        gpos[:, gi_[g]].astype(np.int8)
        for g in ["IFIT1", "IFIT2", "IFIT3", "MX1", "RSAD2", "OAS1"] if g in gi_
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
        tf = float((M_DEF[b_key] & pm).sum() / pm.sum()) if pm.sum() else 0.0
        ctrl_sel[(b_key, pb_key)] = L.pick_matched_controls(
            cpos[pm], cgenes, tf, EXCLUDE_CTRL_GENES, n_ctrl=args.n_ctrl
        )[0]

    mask_rows, res_rows, ctrl_rows = [], [], []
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
        imm_loc, b_loc, cpos_s = immune_all[idx], b_cell[idx], cpos[idx]
        fcache = {}

        for name, fam, pa_k, fa_k, pb_k, fb_k in GRID_SPECS:
            fk = (pa_k, pb_k)
            if fk not in fcache:
                fcache[fk] = frames_with_tiles(
                    xy, p_loc[pa_k], p_loc[pb_k], p_loc["Myeloid"], m_loc["Mye_TypeI_ISG"], imm_loc
                )
            fr = fcache[fk]
            if fr is None:
                continue
            cnt, frac = T.tile_b_counts(fr["idx_all"], b_loc, fr["n_cells"])
            flags = T.bagg_flags(cnt, frac)
            if name == GRID_SPECS[0][0]:
                mask_rows.append(
                    dict(
                        unit=u_str, section=s_str, grids=fr["n_grids"],
                        b_cells_in_eligible_tiles=int(cnt.sum()),
                        b_per_tile_median=float(np.median(cnt)),
                        b_per_tile_max=int(cnt.max()),
                        **{f"n_{t}": int(flags[t].sum()) for t in T.TIERS},
                        **{f"frac_{t}": round(float(flags[t].mean()), 4) for t in T.TIERS},
                    )
                )

            base = dict(test=name, family=fam, unit=u_str, section=s_str)

            # 4.2 item 2: exclusion, every tier, with the G-43 baseline recomputed on the
            # same reduced tile set.
            for tier in T.TIERS:
                sub = T.subset_frames(fr, ~flags[tier])
                if sub is None:
                    continue
                r = scored(sub, m_loc[fa_k], m_loc[fb_k], args.nperm, rng)
                if r is None:
                    continue
                res_rows.append(dict(base, mode=f"exclude_{tier}", **{
                    k: v for k, v in r.items() if not k.startswith("null_")}))
                for kind in ("raw", "partial"):
                    nl = r.get(f"null_{kind}")
                    o = r.get(f"rho_{kind}")
                    if nl is not None and np.isfinite(o):
                        nulls.setdefault((name, kind, f"exclude_{tier}"), {}).setdefault(
                            u_str, []).append((o, nl))
                if tier == T.MAIN_TIER:
                    for j in ctrl_sel[(fb_k, pb_k)]:
                        cf = cpos_s[:, j] & p_loc[pb_k]
                        cr = scored(sub, m_loc[fa_k], cf, args.nperm, rng, want_null=False)
                        if cr is None:
                            continue
                        ctrl_rows.append(dict(
                            test=name, mode=f"exclude_{tier}", gene=str(cgenes[j]),
                            unit=u_str, section=s_str,
                            rho_raw=cr["rho_raw"], rho_partial=cr["rho_partial"]))

            # 4.2 item 1: stratify on the main tier, both groups reported.
            for grp, keepm in (("in", flags[T.MAIN_TIER]), ("out", ~flags[T.MAIN_TIER])):
                sub = T.subset_frames(fr, keepm)
                if sub is None:
                    continue
                r = scored(sub, m_loc[fa_k], m_loc[fb_k], args.nperm, rng)
                if r is not None:
                    res_rows.append(dict(base, mode=f"stratify_{grp}", **{
                        k: v for k, v in r.items() if not k.startswith("null_")}))
                    # Section 4.2 item 1 asks for a permutation p in each stratum, so the
                    # nulls are kept for pooling as well, not only the per-section p.
                    for kind in ("raw", "partial"):
                        nl = r.get(f"null_{kind}")
                        o = r.get(f"rho_{kind}")
                        if nl is not None and np.isfinite(o):
                            nulls.setdefault((name, kind, f"stratify_{grp}"), {}).setdefault(
                                u_str, []).append((o, nl))

            # 4.2 item 3: B fraction as a third covariate, all tiles kept.
            r = scored(T.add_covariate(fr, frac), m_loc[fa_k], m_loc[fb_k], args.nperm, rng)
            if r is not None:
                res_rows.append(dict(base, mode="covariate_bfrac", **{
                    k: v for k, v in r.items() if not k.startswith("null_")}))
                for kind in ("raw", "partial"):
                    nl = r.get(f"null_{kind}")
                    o = r.get(f"rho_{kind}")
                    if nl is not None and np.isfinite(o):
                        nulls.setdefault((name, kind, "covariate_bfrac"), {}).setdefault(
                            u_str, []).append((o, nl))
        if bi % 10 == 0 or bi == len(groups):
            say(f"block {bi}/{len(groups)}")

    pd.DataFrame(mask_rows).to_csv(out / "mask_sections_PRIVATE.tsv", sep="\t", index=False)
    rdf = pd.DataFrame(res_rows)
    cdf = pd.DataFrame(ctrl_rows)
    rdf.to_csv(out / "tls_sections_PRIVATE.tsv", sep="\t", index=False)
    cdf.to_csv(out / "tls_controls_PRIVATE.tsv", sep="\t", index=False)

    srows = []
    for (name, fam, _, _, _, _) in GRID_SPECS:
        for mode in sorted(rdf["mode"].unique()) if len(rdf) else []:
            g = rdf[(rdf.test == name) & (rdf["mode"] == mode)]
            if not len(g):
                continue
            sc = cdf[(cdf.test == name) & (cdf["mode"] == mode)] if len(cdf) else pd.DataFrame()
            rec = dict(panel=args.panel, test=name, family=fam, mode=mode, sections=int(len(g)),
                       grids_median=float(g.grids.median()))
            for kind, col in (("raw", "rho_raw"), ("partial", "rho_partial")):
                per_u = g.groupby("unit")[col].median().dropna()
                med = float(per_u.median()) if len(per_u) else np.nan
                q_gene, q_gu, ncg = L.control_q95(sc, col) if len(sc) else (np.nan, np.nan, 0)
                bu = nulls.get((name, kind, mode))
                pp = np.nan
                if bu and len(bu) >= 2:
                    o, nl = A.pool_obs_null_nan(bu)
                    pp = L.perm_p(o, nl)
                rec.update({
                    f"units_{kind}": int(len(per_u)),
                    f"median_rho_{kind}": med,
                    f"frac_pos_{kind}": float((per_u > 0).mean()) if len(per_u) else np.nan,
                    f"pooled_p_{kind}_T": pp,
                    f"ctrl_q95_gene_{kind}": q_gene,
                    f"ctrl_genes_{kind}": ncg,
                    f"beats_ctrl_gene_{kind}": bool(med > q_gene)
                    if (np.isfinite(med) and np.isfinite(q_gene)) else None,
                })
            srows.append(rec)
    pd.DataFrame(srows).round(5).to_csv(out / "tls_summary.tsv", sep="\t", index=False)

    for mode in sorted(rdf["mode"].unique()) if len(rdf) else []:
        for kind in ("raw", "partial"):
            labs, obs, nl = [], [], []
            for (name, fam, _, _, _, _) in GRID_SPECS:
                if fam != "candidate":
                    continue
                bu = nulls.get((name, kind, mode))
                if not bu or len(bu) < 2:
                    continue
                o, n_ = A.pool_obs_null_nan(bu)
                labs.append(name)
                obs.append(o)
                nl.append(n_)
            if labs:
                L.maxt(obs, nl, labs).round(5).to_csv(
                    out / f"maxT_cand3_{kind}_{mode}.tsv", sep="\t", index=False)

    receipt = dict(panel=args.panel, cells=int(len(m)), unit_col=ucol, section_col=scol,
                   excluded_units=sorted(excl), nperm=args.nperm, n_ctrl=args.n_ctrl,
                   seed=args.seed, main_tier=T.MAIN_TIER, tiers=list(T.TIERS),
                   result_rows=int(len(rdf)), control_rows=int(len(cdf)),
                   seconds=int(time.time() - t0))
    (out / "COMPLETED.json").write_text(json.dumps(receipt, indent=2))
    say("COMPLETED:", json.dumps(receipt))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
