"""Run pre-registered ICI triad spatial proximity validation on one annotated Xenium 5K panel.

Per docs/ICI_TRIAD_SPATIAL_PROXIMITY_PREREG_20261226.md:
- Reads ONLY pre-existing atlas31_v14_spatial_20261223/<PANEL>/annot/ (read-only) + 11 genes from on-disk h5ad.
- Tests Primary family (E1, E2, E3, T3_Triad_CD4_anchor) + Biological Specificity Controls + Sensitivity definitions.
- Evaluates 4 fixed scales (15, 30, 15-50 ring, 50 um) x 2 nulls (section, tile200) + G-43 controls at EVERY scale.
- Also runs 200 um grid-level raw and ISG/immune-density-adjusted partial Spearman analysis.

usage:
  python run_triad_spatial_prox.py --panel NAME --annot-dir DIR --h5ad PATH --out-dir DIR [--exclude-units DI10]
"""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
import argparse
import json
import os
import sys
import time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import triad_spatial_lib as L  # noqa: E402

SCALES = [
    ("r15", 0.0, 15.0),
    ("r30", 0.0, 30.0),
    ("ring15_50", 15.0, 50.0),
    ("r50", 0.0, 50.0),
]
MODES = ("section", "tile200")
GENES_NEED = [
    "CXCL9", "CXCL10", "CXCL13", "FOXP3", "LAMP3",
    "IFIT1", "IFIT2", "IFIT3", "MX1", "RSAD2", "OAS1",
]
EXCLUDE_CTRL_GENES = set(
    GENES_NEED
    + [
        "CXCL11", "GBP1", "IDO1", "STAT1", "LAG3", "PDCD1", "HAVCR2", "TIGIT",
        "ENTPD1", "TOX", "CTLA4", "ICOS", "TOX2", "IL21", "IFNG", "CD4", "CD8A", "CD8B",
    ]
)


def read_gene_pos(h5path: Path, genes: list[str], keep_idx: np.ndarray, chunk: int = 200000) -> tuple[np.ndarray, list[str]]:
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


def _run_block(payload: dict) -> dict:
    """Process one (unit, section) block independently with its own deterministic RNG."""
    u_str = payload["u_str"]
    s_str = payload["s_str"]
    is_prim = payload["is_prim"]
    xy = payload["xy"]
    cpos_s = payload["cpos_s"]
    cgenes = payload["cgenes"]
    m_loc = payload["m_loc"]
    p_loc = payload["p_loc"]
    imm_loc = payload["imm_loc"]
    pair_specs = payload["pair_specs"]
    triad_specs = payload["triad_specs"]
    lin_neg_specs = payload["lin_neg_specs"]
    ctrl_sel_cache = payload["ctrl_sel_cache"]
    nperm = payload["nperm"]
    nperm_ctrl = payload["nperm_ctrl"]
    rng = np.random.default_rng(payload["child_seed"])

    sec_rows, ctrl_rows, linneg_rows, grid_rows = [], [], [], []
    pnull_entries = []  # ((tname, sc_name, mode), u_str, e, nl_e)
    gn_raw_entries = []
    gn_part_entries = []

    inc_cache: dict[tuple[str, str, str], tuple[sp.csr_matrix, np.ndarray]] = {}
    tcache: dict[tuple[str, str], tuple[np.ndarray, tuple[np.ndarray, list[np.ndarray]]]] = {}

    def get_inc(a_key: str, pb_key: str, sc_name: str, r_min: float, r_max: float) -> tuple[sp.csr_matrix, np.ndarray]:
        ck = (a_key, pb_key, sc_name)
        if ck not in inc_cache:
            am = m_loc[a_key]
            pm = p_loc[pb_key] & ~am
            M_full = L.incidence(xy[am], xy[pm], r_max=r_max, r_min=r_min)
            inc_cache[ck] = L._active_submatrix(M_full)
        return inc_cache[ck]

    def get_tcache(a_key: str, pb_key: str) -> tuple[np.ndarray, tuple[np.ndarray, list[np.ndarray]]]:
        tk = (a_key, pb_key)
        if tk not in tcache:
            pm = p_loc[pb_key] & ~m_loc[a_key]
            pt = L.tile_ids(xy[pm], size=L.TILE_SIZE)
            tcache[tk] = (pt, L.build_tile_groups(pt))
        return tcache[tk]

    # 1. Pairwise tests
    for tname, fam, a_key, b_key, pb_key, do_ctrl in pair_specs:
        am = m_loc[a_key]
        pm = p_loc[pb_key] & ~am
        bm = m_loc[b_key] & pm
        n_a, n_b, n_pool = int(am.sum()), int(bm.sum()), int(pm.sum())
        if n_a < L.MIN_CELLS_SECTION or n_b < L.MIN_CELLS_SECTION or n_pool <= n_b:
            continue
        tc = get_tcache(a_key, pb_key)
        for sc_name, r_min, r_max in SCALES:
            act_cache = get_inc(a_key, pb_key, sc_name, r_min, r_max)
            for mode in MODES:
                res = L.prox_test(
                    xy, am, bm, pm, r_max=r_max, r_min=r_min, nperm=nperm, rng=rng,
                    mode=mode, active_cache=act_cache, tile_cache=tc if mode == "tile200" else None,
                )
                if res is None:
                    continue
                obs, nm, nl = res
                e = L.log2e(obs, nm)
                sec_rows.append(
                    dict(
                        test=tname, family=fam, scale=sc_name, mode=mode,
                        unit=u_str, section=s_str, primary_eligible=is_prim,
                        n_a=n_a, n_b=n_b, n_pool=n_pool,
                        obs=obs, null_mean=nm, log2_enrich=e, p_section=L.perm_p(obs, nl),
                    )
                )
                if is_prim and np.isfinite(e) and nm > 0:
                    with np.errstate(divide="ignore", invalid="ignore"):
                        nl_e = np.log2(np.maximum(nl, 1e-9) / nm)
                    pnull_entries.append(((tname, sc_name, mode), u_str, e, nl_e))

                if is_prim and do_ctrl:
                    for gi_c in ctrl_sel_cache.get((b_key, pb_key), []):
                        bc = cpos_s[:, gi_c] & pm
                        n_bc = int(bc.sum())
                        if n_bc < L.MIN_CELLS_SECTION or n_pool <= n_bc:
                            continue
                        rc = L.prox_test(
                            xy, am, bc, pm, r_max=r_max, r_min=r_min, nperm=nperm_ctrl, rng=rng,
                            mode=mode, active_cache=act_cache, tile_cache=tc if mode == "tile200" else None,
                        )
                        if rc is None:
                            continue
                        oc, nmc, _ = rc
                        ctrl_rows.append(
                            dict(
                                test=tname, scale=sc_name, mode=mode,
                                gene=str(cgenes[gi_c]), unit=u_str, section=s_str,
                                log2_enrich=L.log2e(oc, nmc),
                            )
                        )

    # 2. 3-way triad tests
    for tname, fam, a_key, b1_key, p1_key, b2_key, p2_key, do_ctrl in triad_specs:
        am = m_loc[a_key]
        pm1 = p_loc[p1_key] & ~am
        pm2 = p_loc[p2_key] & ~am
        bm1 = m_loc[b1_key] & pm1
        bm2 = m_loc[b2_key] & pm2
        n_a, n_b1, n_b2 = int(am.sum()), int(bm1.sum()), int(bm2.sum())
        if (
            n_a < L.MIN_CELLS_SECTION
            or n_b1 < L.MIN_CELLS_SECTION
            or n_b2 < L.MIN_CELLS_SECTION
            or int(pm1.sum()) <= n_b1
            or int(pm2.sum()) <= n_b2
        ):
            continue
        tc1 = get_tcache(a_key, p1_key)
        tc2 = get_tcache(a_key, p2_key)
        for sc_name, r_min, r_max in SCALES:
            act1 = get_inc(a_key, p1_key, sc_name, r_min, r_max)
            act2 = get_inc(a_key, p2_key, sc_name, r_min, r_max)
            for mode in MODES:
                res = L.triad_test(
                    xy, am, bm1, pm1, bm2, pm2,
                    r_max=r_max, r_min=r_min, nperm=nperm, rng=rng, mode=mode,
                    active1_cache=act1, active2_cache=act2,
                    tile1_cache=tc1 if mode == "tile200" else None,
                    tile2_cache=tc2 if mode == "tile200" else None,
                )
                if res is None:
                    continue
                obs, nm, nl = res
                e = L.log2e(obs, nm)
                sec_rows.append(
                    dict(
                        test=tname, family=fam, scale=sc_name, mode=mode,
                        unit=u_str, section=s_str, primary_eligible=is_prim,
                        n_a=n_a, n_b=min(n_b1, n_b2), n_pool=min(int(pm1.sum()), int(pm2.sum())),
                        obs=obs, null_mean=nm, log2_enrich=e, p_section=L.perm_p(obs, nl),
                    )
                )
                if is_prim and np.isfinite(e) and nm > 0:
                    with np.errstate(divide="ignore", invalid="ignore"):
                        nl_e = np.log2(np.maximum(nl, 1e-9) / nm)
                    pnull_entries.append(((tname, sc_name, mode), u_str, e, nl_e))

                if is_prim and do_ctrl:
                    sel1 = ctrl_sel_cache.get((b1_key, p1_key), np.zeros(0, dtype=int))
                    sel2 = ctrl_sel_cache.get((b2_key, p2_key), np.zeros(0, dtype=int))
                    n_pair = min(len(sel1), len(sel2))
                    for ci in range(n_pair):
                        g1, g2 = int(sel1[ci]), int(sel2[ci])
                        bc1 = cpos_s[:, g1] & pm1
                        bc2 = cpos_s[:, g2] & pm2
                        if (
                            int(bc1.sum()) < L.MIN_CELLS_SECTION
                            or int(bc2.sum()) < L.MIN_CELLS_SECTION
                            or int(pm1.sum()) <= int(bc1.sum())
                            or int(pm2.sum()) <= int(bc2.sum())
                        ):
                            continue
                        rc = L.triad_test(
                            xy, am, bc1, pm1, bc2, pm2,
                            r_max=r_max, r_min=r_min, nperm=nperm_ctrl, rng=rng, mode=mode,
                            active1_cache=act1, active2_cache=act2,
                            tile1_cache=tc1 if mode == "tile200" else None,
                            tile2_cache=tc2 if mode == "tile200" else None,
                        )
                        if rc is None:
                            continue
                        oc, nmc, _ = rc
                        ctrl_rows.append(
                            dict(
                                test=tname, scale=sc_name, mode=mode,
                                gene=f"{cgenes[g1]}__{cgenes[g2]}", unit=u_str, section=s_str,
                                log2_enrich=L.log2e(oc, nmc),
                            )
                        )

    # 3. Lineage negative controls (r30, section mode)
    for lname, a_key, neg_key, bg_pool_key in lin_neg_specs:
        am = m_loc[a_key]
        nm_mask = m_loc[neg_key]
        pm = (nm_mask | p_loc[bg_pool_key]) & ~am
        res = L.prox_test(xy, am, nm_mask, pm, r_max=30.0, r_min=0.0, nperm=nperm_ctrl, rng=rng, mode="section")
        if res is None:
            continue
        obs, nm, nl = res
        linneg_rows.append(
            dict(
                test=lname, unit=u_str, section=s_str, primary_eligible=is_prim,
                log2_enrich=L.log2e(obs, nm), p_section=L.perm_p(obs, nl),
            )
        )

    # 4. 200 um grid-level regional correlation + partial correlation
    GRID_PAIRS = [
        ("G_E1_CD4_CXCL13__CD8_Tex", "CD4T", "CD4_CXCL13", "CD8T", "CD8_Tex"),
        ("G_E2_CD8_Tex__Mye_CXCL9", "CD8T", "CD8_Tex", "Myeloid", "Mye_CXCL9"),
        ("G_E3_CD4_CXCL13__Mye_CXCL9", "CD4T", "CD4_CXCL13", "Myeloid", "Mye_CXCL9"),
        ("G_CTRL_Treg__CD8_Tex", "CD4T", "CD4_FOXP3_no13", "CD8T", "CD8_Tex"),
        ("G_CTRL_CD4_CXCL13__Mye_TypeI_ISG", "CD4T", "CD4_CXCL13", "Myeloid", "Mye_TypeI_ISG"),
    ]
    for gname, pa_k, fa_k, pb_k, fb_k in GRID_PAIRS:
        gr = L.grid_regional_test(
            xy, p_loc[pa_k], m_loc[fa_k], p_loc[pb_k], m_loc[fb_k],
            p_loc["Myeloid"], m_loc["Mye_TypeI_ISG"], imm_loc,
            nperm=nperm, rng=rng, size=L.TILE_SIZE,
        )
        if gr is None:
            continue
        grid_rows.append(
            dict(
                test=gname, unit=u_str, section=s_str, primary_eligible=is_prim,
                grids=gr["grids"], rho_raw=gr["rho_raw"], p_raw=gr["p_raw"],
                rho_partial_isg_imm=gr["rho_partial_isg_imm"], p_partial=gr["p_partial"],
            )
        )
        if is_prim:
            gn_raw_entries.append((gname, u_str, gr["rho_raw"], gr["null_raw"]))
            if np.isfinite(gr["rho_partial_isg_imm"]):
                gn_part_entries.append((gname, u_str, gr["rho_partial_isg_imm"], gr["null_partial"]))

    return dict(
        block=f"{u_str}|{s_str}",
        sec_rows=sec_rows,
        ctrl_rows=ctrl_rows,
        linneg_rows=linneg_rows,
        grid_rows=grid_rows,
        pnull_entries=pnull_entries,
        gn_raw_entries=gn_raw_entries,
        gn_part_entries=gn_part_entries,
    )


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
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--seed", type=int, default=20261226)
    args = ap.parse_args()

    t0 = time.time()
    say = lambda *msg: print(f"[{args.panel}]", *msg, f"({int(time.time() - t0)}s)", flush=True)

    annot_dir = Path(args.annot_dir)
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    excl_units = set(x.strip() for x in args.exclude_units.split(",") if x.strip())

    m_full = pd.read_pickle(annot_dir / "cells_layered_PRIVATE.pkl")
    keep = m_full.broad_label.ne("low_depth") & m_full.x.notna() & m_full.y.notna()
    keep_idx = np.flatnonzero(keep.values)
    m = m_full.loc[keep].reset_index(drop=True)
    del m_full

    cz = np.load(annot_dir / "control_positivity.npz")
    cpos = cz["pos"][keep_idx]
    cgenes = np.array([str(g) for g in cz["genes"]])
    del cz

    say(f"loaded {len(m):,} cells, reading {len(GENES_NEED)} genes from h5ad...")
    gpos, gfound = read_gene_pos(Path(args.h5ad), GENES_NEED, keep_idx)
    gi = {g: i for i, g in enumerate(gfound)}
    say(f"genes found: {gfound}")

    ucol = "patient_key" if "patient_key" in m else ("sample_key" if "sample_key" in m else "section_key")
    scol = "section_key" if "section_key" in m else ucol
    units_all = m[ucol].astype(str).to_numpy()
    secs_all = m[scol].astype(str).to_numpy()
    primary_cell = ~np.isin(units_all, list(excl_units))

    broad = m.broad_label.astype(str).to_numpy()
    fine = m.fine_label_gated.astype(str).to_numpy()
    xy_all = m[["x", "y"]].to_numpy(dtype=np.float64)

    # Lineage pools
    pool_cd4 = broad == "CD4T"
    pool_cd8 = broad == "CD8T"
    pool_mye = np.isin(broad, ["Mono_Mac", "DC", "Myeloid"])
    pool_mm = np.isin(broad, ["Mono_Mac", "Myeloid"])
    pool_cd4_tnk = np.isin(broad, ["CD4T", "T_NK"])
    pool_cd8_tnk = np.isin(broad, ["CD8T", "T_NK"])
    immune_all = np.isin(broad, ["CD4T", "CD8T", "T_NK", "NK_ILC", "Mono_Mac", "DC", "Mast", "Neutrophil", "Myeloid", "B", "Plasma"])

    # Binary flags
    f_cxcl13 = gpos[:, gi["CXCL13"]]
    f_cxcl9 = gpos[:, gi["CXCL9"]]
    f_cxcl10 = gpos[:, gi["CXCL10"]]
    f_foxp3 = gpos[:, gi["FOXP3"]]
    f_lamp3 = gpos[:, gi["LAMP3"]]
    isg1_cnt = sum(gpos[:, gi[g]].astype(np.int8) for g in ["IFIT1", "IFIT2", "IFIT3", "MX1", "RSAD2", "OAS1"] if g in gi)
    f_isg1 = isg1_cnt >= 2
    f_cd8_tex_mk = (m.mk_CD8_Tex_mk_pos == 1).to_numpy()

    # Defined masks
    M_DEF = {
        "CD4_CXCL13": pool_cd4 & f_cxcl13,
        "CD8_Tex": pool_cd8 & f_cd8_tex_mk,
        "Mye_CXCL9": pool_mye & f_cxcl9,
        "CD4_FOXP3_no13": pool_cd4 & f_foxp3 & (~f_cxcl13),
        "Mye_TypeI_ISG": pool_mye & f_isg1,
        "Mye_LAMP3": pool_mye & f_lamp3,
        "Mye_CXCL9_or_10": pool_mye & (f_cxcl9 | f_cxcl10),
        "MonoMac_CXCL9": pool_mm & f_cxcl9,
        "L2_CD4T_CXCL13": fine == "CD4T_CXCL13",
        "L2_CD8T_Tex": fine == "CD8T_Tex",
        "TNK_CD4_CXCL13": pool_cd4_tnk & f_cxcl13,
        "TNK_CD8_Tex": pool_cd8_tnk & f_cd8_tex_mk,
        "B_naive": fine == "B_naive",
        "Str_Pericyte": fine == "Str_Pericyte",
    }
    P_DEF = {
        "CD4T": pool_cd4,
        "CD8T": pool_cd8,
        "Myeloid": pool_mye,
        "MonoMac": pool_mm,
        "CD4T_TNK": pool_cd4_tnk,
        "CD8T_TNK": pool_cd8_tnk,
    }

    # Test specifications:
    # Pairwise: (name, family, a_key, b_key, pool_b_key, do_g43_ctrl)
    PAIR_SPECS = [
        # Primary pairwise edges
        ("E1_CD4_CXCL13__CD8_Tex", "primary", "CD4_CXCL13", "CD8_Tex", "CD8T", True),
        ("E2_CD8_Tex__Mye_CXCL9", "primary", "CD8_Tex", "Mye_CXCL9", "Myeloid", True),
        ("E3_CD4_CXCL13__Mye_CXCL9", "primary", "CD4_CXCL13", "Mye_CXCL9", "Myeloid", True),
        # Specificity controls (all with G-43 controls!)
        ("CTRL_Treg__CD8_Tex", "specificity_ctrl", "CD4_FOXP3_no13", "CD8_Tex", "CD8T", True),
        ("CTRL_Treg__Mye_CXCL9", "specificity_ctrl", "CD4_FOXP3_no13", "Mye_CXCL9", "Myeloid", True),
        ("CTRL_CD4_CXCL13__Mye_TypeI_ISG", "specificity_ctrl", "CD4_CXCL13", "Mye_TypeI_ISG", "Myeloid", True),
        ("CTRL_CD8_Tex__Mye_TypeI_ISG", "specificity_ctrl", "CD8_Tex", "Mye_TypeI_ISG", "Myeloid", True),
        ("CTRL_CD4_CXCL13__Mye_LAMP3", "specificity_ctrl", "CD4_CXCL13", "Mye_LAMP3", "Myeloid", True),
        ("CTRL_CD8_Tex__Mye_LAMP3", "specificity_ctrl", "CD8_Tex", "Mye_LAMP3", "Myeloid", True),
        # Sensitivity definitions
        ("SENS_E1_rev_CD8_Tex__CD4_CXCL13", "sensitivity", "CD8_Tex", "CD4_CXCL13", "CD4T", True),
        ("SENS_E2_rev_Mye_CXCL9__CD8_Tex", "sensitivity", "Mye_CXCL9", "CD8_Tex", "CD8T", False),
        ("SENS_E3_rev_Mye_CXCL9__CD4_CXCL13", "sensitivity", "Mye_CXCL9", "CD4_CXCL13", "CD4T", False),
        ("SENS_E2_CD8_Tex__Mye_CXCL9_or_10", "sensitivity", "CD8_Tex", "Mye_CXCL9_or_10", "Myeloid", True),
        ("SENS_E3_CD4_CXCL13__Mye_CXCL9_or_10", "sensitivity", "CD4_CXCL13", "Mye_CXCL9_or_10", "Myeloid", True),
        ("SENS_E2_CD8_Tex__MonoMac_CXCL9", "sensitivity", "CD8_Tex", "MonoMac_CXCL9", "MonoMac", False),
        ("SENS_E3_CD4_CXCL13__MonoMac_CXCL9", "sensitivity", "CD4_CXCL13", "MonoMac_CXCL9", "MonoMac", False),
        ("SENS_TNK_E1_CD4_CXCL13__CD8_Tex", "sensitivity", "TNK_CD4_CXCL13", "TNK_CD8_Tex", "CD8T_TNK", True),
        ("SENS_TNK_E2_CD8_Tex__Mye_CXCL9", "sensitivity", "TNK_CD8_Tex", "Mye_CXCL9", "Myeloid", False),
        ("SENS_L2_CD4T_CXCL13__CD8T_Tex", "sensitivity", "L2_CD4T_CXCL13", "L2_CD8T_Tex", "CD8T", True),
        ("SENS_L2_CD4T_CXCL13__Mye_CXCL9", "sensitivity", "L2_CD4T_CXCL13", "Mye_CXCL9", "Myeloid", False),
        ("SENS_L2_CD8T_Tex__Mye_CXCL9", "sensitivity", "L2_CD8T_Tex", "Mye_CXCL9", "Myeloid", False),
    ]

    # 3-way triad specs: (name, family, a_key, b1_key, pool1_key, b2_key, pool2_key, do_g43_ctrl)
    TRIAD_SPECS = [
        ("T3_Triad_CD4_anchor", "primary", "CD4_CXCL13", "Mye_CXCL9", "Myeloid", "CD8_Tex", "CD8T", True),
        ("SENS_T3_Triad_CD8_anchor", "sensitivity", "CD8_Tex", "CD4_CXCL13", "CD4T", "Mye_CXCL9", "Myeloid", True),
        ("CTRL_T3_Treg_anchor", "specificity_ctrl", "CD4_FOXP3_no13", "Mye_CXCL9", "Myeloid", "CD8_Tex", "CD8T", True),
        ("CTRL_T3_TypeI_ISG_partner", "specificity_ctrl", "CD4_CXCL13", "Mye_TypeI_ISG", "Myeloid", "CD8_Tex", "CD8T", True),
        ("SENS_T3_L2_CD4_anchor", "sensitivity", "L2_CD4T_CXCL13", "Mye_CXCL9", "Myeloid", "L2_CD8T_Tex", "CD8T", False),
        ("SENS_T3_TNK_CD4_anchor", "sensitivity", "TNK_CD4_CXCL13", "Mye_CXCL9", "Myeloid", "TNK_CD8_Tex", "CD8T_TNK", False),
    ]

    # Lineage negative controls (at r30, section mode)
    LIN_NEG_SPECS = [
        ("LINNEG_CD4_CXCL13__B_naive", "CD4_CXCL13", "B_naive", "CD8T"),
        ("LINNEG_CD4_CXCL13__Str_Pericyte", "CD4_CXCL13", "Str_Pericyte", "CD8T"),
        ("LINNEG_CD8_Tex__B_naive", "CD8_Tex", "B_naive", "Myeloid"),
        ("LINNEG_CD8_Tex__Str_Pericyte", "CD8_Tex", "Str_Pericyte", "Myeloid"),
    ]

    # Pre-select G-43 matched random control genes globally on primary-eligible cells inside each B pool
    ctrl_sel_cache: dict[tuple[str, str], np.ndarray] = {}
    for _, _, _, b_key, pb_key, do_ctrl in PAIR_SPECS:
        if not do_ctrl or (b_key, pb_key) in ctrl_sel_cache:
            continue
        pm = primary_cell & P_DEF[pb_key]
        if pm.sum() == 0:
            ctrl_sel_cache[(b_key, pb_key)] = np.zeros(0, dtype=int)
            continue
        t_frac = float((M_DEF[b_key] & pm).sum() / pm.sum())
        sel, _ = L.pick_matched_controls(cpos[pm], cgenes, t_frac, EXCLUDE_CTRL_GENES, n_ctrl=args.n_ctrl)
        ctrl_sel_cache[(b_key, pb_key)] = sel
        say(f"G-43 matched {len(sel)} genes for {b_key} in {pb_key} (target_frac={t_frac:.4f})")

    for _, _, _, b1_key, p1_key, b2_key, p2_key, do_ctrl in TRIAD_SPECS:
        if not do_ctrl:
            continue
        for bk, pk in ((b1_key, p1_key), (b2_key, p2_key)):
            if (bk, pk) not in ctrl_sel_cache:
                pm = primary_cell & P_DEF[pk]
                t_frac = float((M_DEF[bk] & pm).sum() / max(int(pm.sum()), 1))
                sel, _ = L.pick_matched_controls(cpos[pm], cgenes, t_frac, EXCLUDE_CTRL_GENES, n_ctrl=args.n_ctrl)
                ctrl_sel_cache[(bk, pk)] = sel
                say(f"G-43 matched {len(sel)} genes for {bk} in {pk} (target_frac={t_frac:.4f})")

    sec_rows, ctrl_rows, linneg_rows, grid_rows = [], [], [], []
    pooled_nulls: dict[tuple[str, str, str], dict[str, list[tuple[float, np.ndarray]]]] = {}
    grid_nulls_raw: dict[str, dict[str, list[tuple[float, np.ndarray]]]] = {}
    grid_nulls_part: dict[str, dict[str, list[tuple[float, np.ndarray]]]] = {}

    sec_groups = list(m.groupby([ucol, scol], sort=True).indices.items())
    child_seeds = np.random.SeedSequence(args.seed).spawn(len(sec_groups))
    payloads = []
    for ((u_val, s_val), idx), cseed in zip(sec_groups, child_seeds):
        u_str, s_str = str(u_val), str(s_val)
        payloads.append(
            dict(
                u_str=u_str,
                s_str=s_str,
                is_prim=(u_str not in excl_units),
                xy=xy_all[idx],
                cpos_s=cpos[idx],
                cgenes=cgenes,
                m_loc={k: v[idx] for k, v in M_DEF.items()},
                p_loc={k: v[idx] for k, v in P_DEF.items()},
                imm_loc=immune_all[idx],
                pair_specs=PAIR_SPECS,
                triad_specs=TRIAD_SPECS,
                lin_neg_specs=LIN_NEG_SPECS,
                ctrl_sel_cache=ctrl_sel_cache,
                nperm=args.nperm,
                nperm_ctrl=args.nperm_ctrl,
                child_seed=cseed,
            )
        )

    n_workers = max(1, min(args.workers, len(payloads)))
    say(f"processing {len(payloads)} (unit, section) blocks with workers={n_workers}...")
    if n_workers == 1:
        results = [_run_block(pl) for pl in payloads]
    else:
        results = []
        with ProcessPoolExecutor(max_workers=n_workers) as ex:
            for done_i, res in enumerate(ex.map(_run_block, payloads), 1):
                results.append(res)
                if done_i % 5 == 0 or done_i == len(payloads):
                    say(f"done {done_i}/{len(payloads)} blocks ({res['block']})")

    for res in results:
        sec_rows.extend(res["sec_rows"])
        ctrl_rows.extend(res["ctrl_rows"])
        linneg_rows.extend(res["linneg_rows"])
        grid_rows.extend(res["grid_rows"])
        for key, u_str, e, nl_e in res["pnull_entries"]:
            pooled_nulls.setdefault(key, {}).setdefault(u_str, []).append((e, nl_e))
        for gname, u_str, o, nl in res["gn_raw_entries"]:
            grid_nulls_raw.setdefault(gname, {}).setdefault(u_str, []).append((o, nl))
        for gname, u_str, o, nl in res["gn_part_entries"]:
            grid_nulls_part.setdefault(gname, {}).setdefault(u_str, []).append((o, nl))

    # Save section-level PRIVATE tables (kept on server only, never pushed to public repo)
    sec_df = pd.DataFrame(sec_rows)
    ctrl_df = pd.DataFrame(ctrl_rows)
    linneg_df = pd.DataFrame(linneg_rows)
    grid_df = pd.DataFrame(grid_rows)

    sec_df.to_csv(out / "sections_PRIVATE.tsv", sep="\t", index=False)
    ctrl_df.to_csv(out / "marker_controls_PRIVATE.tsv", sep="\t", index=False)
    linneg_df.to_csv(out / "lineage_controls_PRIVATE.tsv", sep="\t", index=False)
    grid_df.to_csv(out / "grid200_sections_PRIVATE.tsv", sep="\t", index=False)

    # Aggregate pooled nulls per (test, scale, mode) on primary-eligible units
    pooled_map: dict[tuple[str, str, str], tuple[float, np.ndarray]] = {}
    for key, by_unit in pooled_nulls.items():
        if len(by_unit) < 2:
            continue
        u_obs = np.array([np.median([o for o, _ in v]) for v in by_unit.values()], dtype=np.float64)
        u_null = np.vstack([np.median(np.vstack([nl for _, nl in v]), axis=0) for v in by_unit.values()])
        pooled_map[key] = (float(np.median(u_obs)), np.median(u_null, axis=0))

    if pooled_map:
        pkeys = sorted(pooled_map)
        np.savez_compressed(
            out / "pooled_null.npz",
            keys=np.array([f"{a}|{b}|{c}" for a, b, c in pkeys]),
            obs=np.array([pooled_map[k][0] for k in pkeys]),
            null=np.vstack([pooled_map[k][1] for k in pkeys]),
        )

    # Per-panel summary table (aggregate ONLY — safe for public snapshot)
    sum_rows = []
    if len(sec_df):
        prim_df = sec_df[sec_df.primary_eligible]
        for (tname, fam, sc_name, mode), g in prim_df.groupby(["test", "family", "scale", "mode"], sort=True):
            per_u = g.groupby("unit").log2_enrich.median().dropna()
            sub_c = (
                ctrl_df[(ctrl_df["test"] == tname) & (ctrl_df["scale"] == sc_name) & (ctrl_df["mode"] == mode)]
                if len(ctrl_df)
                else pd.DataFrame()
            )
            q_gene, q_gu, n_cg = L.control_q95(sub_c)
            p_obs, p_null = pooled_map.get((tname, sc_name, mode), (np.nan, None))
            p_unadj = L.perm_p(p_obs, p_null) if p_null is not None else np.nan
            med = float(per_u.median()) if len(per_u) else np.nan
            sum_rows.append(
                dict(
                    panel=args.panel, test=tname, family=fam, scale=sc_name, mode=mode,
                    sections=int(len(g)), units=int(len(per_u)),
                    median_log2_enrich=med,
                    iqr_lo=float(per_u.quantile(0.25)) if len(per_u) else np.nan,
                    iqr_hi=float(per_u.quantile(0.75)) if len(per_u) else np.nan,
                    units_positive=int((per_u > 0).sum()),
                    frac_units_positive=float((per_u > 0).mean()) if len(per_u) else np.nan,
                    sections_p05=int((g.p_section < 0.05).sum()),
                    pooled_obs=float(p_obs) if np.isfinite(p_obs) else np.nan,
                    pooled_p_unadj=float(p_unadj) if np.isfinite(p_unadj) else np.nan,
                    control_q95_gene=q_gene,
                    control_q95_gu=q_gu,
                    control_genes=n_cg,
                    beats_ctrl_gene=bool(med > q_gene) if (np.isfinite(med) and np.isfinite(q_gene)) else None,
                    beats_ctrl_gu=bool(med > q_gu) if (np.isfinite(med) and np.isfinite(q_gu)) else None,
                )
            )
    sum_df = pd.DataFrame(sum_rows)
    sum_df.round(5).to_csv(out / "summary.tsv", sep="\t", index=False)

    # Lineage negative control aggregate summary
    ln_rows = []
    if len(linneg_df):
        for lname, g in linneg_df[linneg_df.primary_eligible].groupby("test"):
            pu = g.groupby("unit").log2_enrich.median().dropna()
            ln_rows.append(
                dict(
                    panel=args.panel, test=lname, units=int(len(pu)),
                    median_log2_enrich=float(pu.median()) if len(pu) else np.nan,
                    frac_units_positive=float((pu > 0).mean()) if len(pu) else np.nan,
                )
            )
    pd.DataFrame(ln_rows).round(5).to_csv(out / "lineage_controls_summary.tsv", sep="\t", index=False)

    # Grid 200 um regional aggregate summary
    gr_rows = []
    if len(grid_df):
        for gname, g in grid_df[grid_df.primary_eligible].groupby("test"):
            pu_raw = g.groupby("unit").rho_raw.median().dropna()
            pu_part = g.groupby("unit").rho_partial_isg_imm.median().dropna()
            p_raw, p_part = np.nan, np.nan
            if gname in grid_nulls_raw and len(grid_nulls_raw[gname]) >= 2:
                uo = np.array([np.median([o for o, _ in v]) for v in grid_nulls_raw[gname].values()])
                un = np.vstack([np.median(np.vstack([nl for _, nl in v]), axis=0) for v in grid_nulls_raw[gname].values()])
                p_raw = L.perm_p(float(np.median(uo)), np.median(un, axis=0))
            if gname in grid_nulls_part and len(grid_nulls_part[gname]) >= 2:
                uo = np.array([np.median([o for o, _ in v]) for v in grid_nulls_part[gname].values()])
                un = np.vstack([np.median(np.vstack([nl for _, nl in v]), axis=0) for v in grid_nulls_part[gname].values()])
                p_part = L.perm_p(float(np.median(uo)), np.median(un, axis=0))
            gr_rows.append(
                dict(
                    panel=args.panel, test=gname, units_raw=int(len(pu_raw)),
                    median_rho_raw=float(pu_raw.median()) if len(pu_raw) else np.nan,
                    frac_pos_raw=float((pu_raw > 0).mean()) if len(pu_raw) else np.nan,
                    pooled_p_raw=p_raw,
                    units_partial=int(len(pu_part)),
                    median_rho_partial_isg_imm=float(pu_part.median()) if len(pu_part) else np.nan,
                    frac_pos_partial=float((pu_part > 0).mean()) if len(pu_part) else np.nan,
                    pooled_p_partial=p_part,
                )
            )
    pd.DataFrame(gr_rows).round(5).to_csv(out / "grid200_summary.tsv", sep="\t", index=False)

    # Descriptive side report for excluded post-ICB units (e.g., RCC DI10)
    if excl_units and len(sec_df):
        ex_df = sec_df[~sec_df.primary_eligible]
        if len(ex_df):
            ex_sum = (
                ex_df[ex_df.family == "primary"]
                .groupby(["test", "scale", "mode"])["log2_enrich"]
                .median()
                .reset_index()
            )
            ex_sum.insert(0, "panel", args.panel)
            ex_sum.round(5).to_csv(out / "excluded_postICB_descriptive.tsv", sep="\t", index=False)

    receipt = dict(
        panel=args.panel,
        cells=int(len(m)),
        unit_col=ucol,
        section_col=scol,
        excluded_units=sorted(excl_units),
        nperm=args.nperm,
        nperm_ctrl=args.nperm_ctrl,
        n_ctrl=args.n_ctrl,
        seed=args.seed,
        summary_rows=int(len(sum_df)),
        seconds=int(time.time() - t0),
    )
    (out / "COMPLETED.json").write_text(json.dumps(receipt, indent=2))
    say("COMPLETED:", json.dumps(receipt))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
