#!/usr/bin/env python
"""Run the 200 um grid-level G-43 matched random marker baseline for one panel.

Implements docs/ICI_TRIAD_SPATIAL_SCALE_REANALYSIS_PREREG_20261227.md section 2 (+ R1).
Writes to a NEW run directory; the 12-26 run directory is read-only here (G-03) and in
fact is not read at all -- only the 2026-12-23 annotation products are reused (G-25).

BLAS threads must be pinned to 1 before any pool is started (G-20); this script is
single-process per panel, but the env vars are set defensively at import time.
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

import grid_g43_lib as L  # noqa: E402

# Gene set and control-exclusion list: identical to the 12-26 run.
GENES_NEED = [
    "CXCL13", "CXCL9", "CXCL10", "FOXP3", "LAMP3",
    "IFIT1", "IFIT2", "IFIT3", "MX1", "RSAD2", "OAS1",
]
EXCLUDE_CTRL_GENES = set(
    GENES_NEED
    + [
        "CXCL11", "GBP1", "IDO1", "STAT1", "LAG3", "PDCD1", "HAVCR2", "TIGIT",
        "ENTPD1", "TOX", "CTLA4", "ICOS", "TOX2", "IL21", "IFNG", "CD4", "CD8A", "CD8B",
    ]
)

# Prereg section 2 + R1: three candidate edges and four pairwise controls.
# (name, family, pool_a_key, flag_a_key, pool_b_key, flag_b_key)
GRID_SPECS = [
    ("G_E1_CD4_CXCL13__CD8_Tex", "candidate", "CD4T", "CD4_CXCL13", "CD8T", "CD8_Tex"),
    ("G_E2_CD8_Tex__Mye_CXCL9", "candidate", "CD8T", "CD8_Tex", "Myeloid", "Mye_CXCL9"),
    ("G_E3_CD4_CXCL13__Mye_CXCL9", "candidate", "CD4T", "CD4_CXCL13", "Myeloid", "Mye_CXCL9"),
    ("G_CTRL_Treg__CD8_Tex", "control", "CD4T", "CD4_FOXP3_no13", "CD8T", "CD8_Tex"),
    ("G_CTRL_Treg__Mye_CXCL9", "control", "CD4T", "CD4_FOXP3_no13", "Myeloid", "Mye_CXCL9"),
    ("G_CTRL_CD4_CXCL13__Mye_LAMP3", "control", "CD4T", "CD4_CXCL13", "Myeloid", "Mye_LAMP3"),
    ("G_CTRL_CD8_Tex__Mye_LAMP3", "control", "CD8T", "CD8_Tex", "Myeloid", "Mye_LAMP3"),
    # Kept for completeness; its partial correlation is structurally unevaluable because
    # the B end IS the covariate. Reported with an explicit note rather than left blank.
    ("G_CTRL_CD4_CXCL13__Mye_TypeI_ISG", "control", "CD4T", "CD4_CXCL13", "Myeloid", "Mye_TypeI_ISG"),
]


def read_gene_pos(h5path: Path, genes: list, keep_idx: np.ndarray, chunk: int = 200000):
    """Identical to the 12-26 reader: binary positivity from layers/counts (fallback X)."""
    with h5py.File(h5path, "r") as f:
        vg = f["var"]
        allg = [x.decode() if isinstance(x, bytes) else str(x) for x in vg[vg.attrs["_index"]][:]]
        g2i = {g: i for i, g in enumerate(allg)}
        found = [g for g in genes if g in g2i]
        cols = np.array([g2i[g] for g in found], dtype=int)
        X = f["layers/counts"] if ("layers" in f and "counts" in f["layers"]) else f["X"]
        indptr = X["indptr"][:]
        n = len(indptr) - 1
        want = np.zeros(len(allg), dtype=bool)
        want[cols] = True
        col_of = -np.ones(len(allg), dtype=int)
        col_of[cols] = np.arange(len(found))
        pos = np.zeros((n, len(found)), dtype=bool)
        for s in range(0, n, chunk):
            e = min(s + chunk, n)
            lo, hi = int(indptr[s]), int(indptr[e])
            idx = X["indices"][lo:hi]
            dat = X["data"][lo:hi]
            r = np.repeat(np.arange(s, e), np.diff(indptr[s : e + 1]))
            ok = want[idx] & (dat > 0)
            pos[r[ok], col_of[idx[ok]]] = True
    return pos[keep_idx], found


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--panel", required=True)
    ap.add_argument("--annot-dir", required=True)
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--exclude-units", default="")
    ap.add_argument("--nperm", type=int, default=1000)
    ap.add_argument("--nperm-ctrl", type=int, default=200)
    ap.add_argument("--n-ctrl", type=int, default=30)
    ap.add_argument("--seed", type=int, default=20261227)
    args = ap.parse_args()

    t0 = time.time()
    say = lambda *m: print(f"[{args.panel}]", *m, f"({int(time.time() - t0)}s)", flush=True)

    annot = Path(args.annot_dir)
    out = Path(args.out_dir)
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

    say(f"loaded {len(m):,} cells, {len(cgenes)} control genes; reading target genes...")
    gpos, gfound = read_gene_pos(Path(args.h5ad), GENES_NEED, keep_idx)
    gi = {g: i for i, g in enumerate(gfound)}
    say(f"genes found: {gfound}")

    ucol = "patient_key" if "patient_key" in m else ("sample_key" if "sample_key" in m else "section_key")
    scol = "section_key" if "section_key" in m else ucol
    units_all = m[ucol].astype(str).to_numpy()
    primary_cell = ~np.isin(units_all, list(excl))

    broad = m.broad_label.astype(str).to_numpy()
    xy_all = m[["x", "y"]].to_numpy(dtype=np.float64)

    pool_cd4 = broad == "CD4T"
    pool_cd8 = broad == "CD8T"
    pool_mye = np.isin(broad, ["Mono_Mac", "DC", "Myeloid"])
    immune_all = np.isin(
        broad,
        ["CD4T", "CD8T", "T_NK", "NK_ILC", "Mono_Mac", "DC", "Mast", "Neutrophil", "Myeloid", "B", "Plasma"],
    )

    f_cxcl13 = gpos[:, gi["CXCL13"]]
    f_cxcl9 = gpos[:, gi["CXCL9"]]
    f_foxp3 = gpos[:, gi["FOXP3"]]
    f_lamp3 = gpos[:, gi["LAMP3"]]
    isg_cnt = sum(
        gpos[:, gi[g]].astype(np.int8) for g in ["IFIT1", "IFIT2", "IFIT3", "MX1", "RSAD2", "OAS1"] if g in gi
    )
    f_isg1 = isg_cnt >= 2
    f_tex = (m.mk_CD8_Tex_mk_pos == 1).to_numpy()

    M_DEF = {
        "CD4_CXCL13": pool_cd4 & f_cxcl13,
        "CD8_Tex": pool_cd8 & f_tex,
        "Mye_CXCL9": pool_mye & f_cxcl9,
        "CD4_FOXP3_no13": pool_cd4 & f_foxp3 & (~f_cxcl13),
        "Mye_TypeI_ISG": pool_mye & f_isg1,
        "Mye_LAMP3": pool_mye & f_lamp3,
    }
    P_DEF = {"CD4T": pool_cd4, "CD8T": pool_cd8, "Myeloid": pool_mye}

    # G-43 matched control genes: selected globally on primary-eligible cells inside each B pool,
    # exactly as in the 12-26 run, so the 30 um and 200 um baselines use the same gene sets.
    ctrl_sel: dict = {}
    for _, _, _, _, pb_key, b_key in GRID_SPECS:
        if (b_key, pb_key) in ctrl_sel:
            continue
        pm = primary_cell & P_DEF[pb_key]
        if pm.sum() == 0:
            ctrl_sel[(b_key, pb_key)] = np.zeros(0, dtype=int)
            continue
        t_frac = float((M_DEF[b_key] & pm).sum() / pm.sum())
        sel, _ = L.pick_matched_controls(cpos[pm], cgenes, t_frac, EXCLUDE_CTRL_GENES, n_ctrl=args.n_ctrl)
        ctrl_sel[(b_key, pb_key)] = sel
        say(f"G-43 matched {len(sel)} genes for {b_key} in {pb_key} (target_frac={t_frac:.4f})")

    cand_rows, ctrl_rows = [], []
    nulls_cand: dict = {}

    sec_groups = list(m.groupby([ucol, scol], sort=True).indices.items())
    seeds = np.random.SeedSequence(args.seed).spawn(len(sec_groups))
    say(f"processing {len(sec_groups)} (unit, section) blocks...")

    for bi, (((u_val, s_val), idx), cseed) in enumerate(zip(sec_groups, seeds), 1):
        u_str, s_str = str(u_val), str(s_val)
        if u_str in excl:
            continue
        rng = np.random.default_rng(cseed)
        xy = xy_all[idx]
        m_loc = {k: v[idx] for k, v in M_DEF.items()}
        p_loc = {k: v[idx] for k, v in P_DEF.items()}
        imm_loc = immune_all[idx]
        cpos_s = cpos[idx]

        frames_cache: dict = {}
        for name, fam, pa_k, fa_k, pb_k, fb_k in GRID_SPECS:
            fk = (pa_k, pb_k)
            if fk not in frames_cache:
                frames_cache[fk] = L.grid_frames(
                    xy, p_loc[pa_k], p_loc[pb_k], p_loc["Myeloid"], m_loc["Mye_TypeI_ISG"], imm_loc
                )
            fr = frames_cache[fk]
            if fr is None:
                continue
            res = L.grid_test_from_frames(fr, m_loc[fa_k], m_loc[fb_k], args.nperm, rng)
            if res is None:
                continue
            cand_rows.append(
                dict(
                    test=name, family=fam, unit=u_str, section=s_str, grids=res["grids"],
                    rho_raw=res["rho_raw"], p_raw=res["p_raw"],
                    rho_partial=res["rho_partial"], p_partial=res["p_partial"],
                )
            )
            nulls_cand.setdefault((name, "raw"), {}).setdefault(u_str, []).append(
                (res["rho_raw"], res["null_raw"])
            )
            if np.isfinite(res["rho_partial"]):
                nulls_cand.setdefault((name, "partial"), {}).setdefault(u_str, []).append(
                    (res["rho_partial"], res["null_partial"])
                )

            # G-43 control arm: same grids, same covariates, same permutation code.
            for j in ctrl_sel[(fb_k, pb_k)]:
                cflag = cpos_s[:, j] & p_loc[pb_k]
                cres = L.grid_test_from_frames(fr, m_loc[fa_k], cflag, args.nperm_ctrl, rng)
                if cres is None:
                    continue
                ctrl_rows.append(
                    dict(
                        test=name, gene=str(cgenes[j]), unit=u_str, section=s_str,
                        rho_raw=cres["rho_raw"], rho_partial=cres["rho_partial"],
                    )
                )
        if bi % 10 == 0 or bi == len(sec_groups):
            say(f"block {bi}/{len(sec_groups)} ({u_str}|{s_str})")

    cand_df = pd.DataFrame(cand_rows)
    ctrl_df = pd.DataFrame(ctrl_rows)
    cand_df.to_csv(out / "grid_sections_PRIVATE.tsv", sep="\t", index=False)
    ctrl_df.to_csv(out / "grid_controls_PRIVATE.tsv", sep="\t", index=False)

    rows = []
    for (name, fam, _, _, _, _) in GRID_SPECS:
        g = cand_df[cand_df.test == name] if len(cand_df) else pd.DataFrame()
        sub_c = ctrl_df[ctrl_df.test == name] if len(ctrl_df) else pd.DataFrame()
        rec = dict(panel=args.panel, test=name, family=fam, sections=int(len(g)))
        for kind, col in (("raw", "rho_raw"), ("partial", "rho_partial")):
            per_u = g.groupby("unit")[col].median().dropna() if len(g) else pd.Series(dtype=float)
            q_gene, q_gu, n_cg = L.control_q95(sub_c, col) if len(sub_c) else (np.nan, np.nan, 0)
            pooled_obs, pooled_p = np.nan, np.nan
            by_unit = nulls_cand.get((name, kind))
            if by_unit and len(by_unit) >= 2:
                pooled_obs, pooled_null = L.pool_obs_null(by_unit)
                pooled_p = L.perm_p(pooled_obs, pooled_null)
            med = float(per_u.median()) if len(per_u) else np.nan
            rec.update(
                {
                    f"units_{kind}": int(len(per_u)),
                    f"median_rho_{kind}": med,
                    f"frac_pos_{kind}": float((per_u > 0).mean()) if len(per_u) else np.nan,
                    f"pooled_p_{kind}": pooled_p,
                    f"ctrl_q95_gene_{kind}": q_gene,
                    f"ctrl_q95_gu_{kind}": q_gu,
                    f"ctrl_genes_{kind}": n_cg,
                    f"beats_ctrl_gene_{kind}": bool(med > q_gene)
                    if (np.isfinite(med) and np.isfinite(q_gene))
                    else None,
                    f"beats_ctrl_gu_{kind}": bool(med > q_gu)
                    if (np.isfinite(med) and np.isfinite(q_gu))
                    else None,
                }
            )
        rows.append(rec)
    sum_df = pd.DataFrame(rows)
    sum_df.round(5).to_csv(out / "grid_g43_summary.tsv", sep="\t", index=False)

    # maxT: candidates only (prereg R1 item 3), plus the 7-test version alongside.
    for tag, fams in (("cand3", {"candidate"}), ("all7", {"candidate", "control"})):
        for kind in ("raw", "partial"):
            labs, obs, nulls = [], [], []
            for (name, fam, _, _, _, _) in GRID_SPECS:
                if fam not in fams:
                    continue
                by_unit = nulls_cand.get((name, kind))
                if not by_unit or len(by_unit) < 2:
                    continue
                o, nl = L.pool_obs_null(by_unit)
                labs.append(name)
                obs.append(o)
                nulls.append(nl)
            if labs:
                L.maxt(obs, nulls, labs).round(5).to_csv(
                    out / f"maxT_{tag}_{kind}.tsv", sep="\t", index=False
                )

    receipt = dict(
        panel=args.panel,
        cells=int(len(m)),
        unit_col=ucol,
        section_col=scol,
        excluded_units=sorted(excl),
        nperm=args.nperm,
        nperm_ctrl=args.nperm_ctrl,
        n_ctrl=args.n_ctrl,
        seed=args.seed,
        grid_tests=len(GRID_SPECS),
        candidate_rows=int(len(cand_df)),
        control_rows=int(len(ctrl_df)),
        seconds=int(time.time() - t0),
    )
    (out / "COMPLETED.json").write_text(json.dumps(receipt, indent=2))
    say("COMPLETED:", json.dumps(receipt))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
