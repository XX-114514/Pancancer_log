#!/usr/bin/env python
"""Cell-level Kontextual-style partitioned permutation at 15, 30 and 15-50 um (section 4.3).

Implements docs/ICI_TRIAD_SPATIAL_SCALE_REANALYSIS_PREREG_20261227.md section 4.3.

The 12-26 run permuted the B-end marker label inside the section's lineage pool. Here the
permutation is confined further, to one side of the B-cell aggregate proxy mask, so a
candidate cannot be carried by the difference between aggregate and non-aggregate regions.
This is the context-restricted permutation Ameen et al. use in Kontextual, as described in
the discussion of Schiller et al. 2026 (Nature Communications).

Mechanically this reuses the 12-26 proximity machinery unchanged: its tile200 mode already
permutes within groups given as an integer id per pool cell, so passing the aggregate
stratum in place of the 200 um tile id gives exactly the partitioned permutation, with the
same statistic, the same self-pairing exclusion and the same admission thresholds.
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

import grid_g43_lib as L  # noqa: E402
import tls_proxy_lib as T  # noqa: E402
import triad_spatial_lib as V1  # noqa: E402
from run_grid_g43_baseline import GENES_NEED, read_gene_pos  # noqa: E402
from run_tls_proxy import frames_with_tiles  # noqa: E402

SCALES = [("r15", 15.0, 0.0), ("r30", 30.0, 0.0), ("ring15_50", 50.0, 15.0)]
PAIRS = [
    ("E1_CD4_CXCL13__CD8_Tex", "candidate", "CD4_CXCL13", "CD8T", "CD8_Tex"),
    ("E2_CD8_Tex__Mye_CXCL9", "candidate", "CD8_Tex", "Myeloid", "Mye_CXCL9"),
    ("E3_CD4_CXCL13__Mye_CXCL9", "candidate", "CD4_CXCL13", "Myeloid", "Mye_CXCL9"),
    ("CTRL_Treg__CD8_Tex", "control", "CD4_FOXP3_no13", "CD8T", "CD8_Tex"),
    ("CTRL_Treg__Mye_CXCL9", "control", "CD4_FOXP3_no13", "Myeloid", "Mye_CXCL9"),
    ("CTRL_CD4_CXCL13__Mye_LAMP3", "control", "CD4_CXCL13", "Myeloid", "Mye_LAMP3"),
]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--panel", required=True)
    ap.add_argument("--annot-dir", required=True)
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--exclude-units", default="")
    ap.add_argument("--nperm", type=int, default=1000)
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
    gpos, gfound = read_gene_pos(Path(args.h5ad), GENES_NEED, keep_idx)
    gi_ = {g: i for i, g in enumerate(gfound)}
    say(f"loaded {len(m):,} cells")

    ucol = "patient_key" if "patient_key" in m else ("sample_key" if "sample_key" in m else "section_key")
    scol = "section_key" if "section_key" in m else ucol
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

    rows = []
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
        imm_loc, b_loc = immune_all[idx], b_cell[idx]

        # One mask for the whole section, built on the same eligible tiles as the grid work.
        fr = frames_with_tiles(
            xy, p_loc["CD4T"], p_loc["Myeloid"], p_loc["Myeloid"], m_loc["Mye_TypeI_ISG"], imm_loc
        )
        if fr is None:
            continue
        cnt, frac = T.tile_b_counts(fr["idx_all"], b_loc, fr["n_cells"])
        bagg = T.bagg_flags(cnt, frac)[T.MAIN_TIER]
        strata_all = T.partition_ids(fr["cell_pos"], bagg)
        n_in = int((strata_all == 1).sum())

        for name, fam, a_key, pb_key, b_key in PAIRS:
            a_mask = m_loc[a_key]
            pool = p_loc[pb_key]
            b_mask = m_loc[b_key]
            pool_eff = pool & ~a_mask
            strata_pool = strata_all[np.flatnonzero(pool_eff)]
            for sname, rmax, rmin in SCALES:
                # mode tile200 with the stratum id in place of the tile id: the label is
                # shuffled only inside one side of the mask.
                groups_cache = V1.build_tile_groups(strata_pool)
                got = V1.prox_test(
                    xy, a_mask, b_mask, pool, r_max=rmax, r_min=rmin,
                    nperm=args.nperm, rng=rng, mode="tile200",
                    tile_cache=(strata_pool, groups_cache),
                )
                if got is None:
                    continue
                obs, nullmean, null = got
                rows.append(dict(
                    test=name, family=fam, scale=sname, unit=u_str, section=s_str,
                    n_cells_in_aggregate=n_in,
                    obs=float(obs), null_mean=float(nullmean),
                    log2_enrich=float(np.log2((obs + 1e-9) / (nullmean + 1e-9))),
                    p_partition=L.perm_p(obs, null),
                ))
        if bi % 10 == 0 or bi == len(groups):
            say(f"block {bi}/{len(groups)}")

    df = pd.DataFrame(rows)
    df.to_csv(out / "cell_partition_sections_PRIVATE.tsv", sep="\t", index=False)
    srows = []
    if len(df):
        for (name, fam, scale), g in df.groupby(["test", "family", "scale"]):
            per_u = g.groupby("unit")["log2_enrich"].median().dropna()
            srows.append(dict(
                panel=args.panel, test=name, family=fam, scale=scale,
                sections=int(len(g)), units=int(len(per_u)),
                median_log2_enrich=float(per_u.median()) if len(per_u) else np.nan,
                frac_pos=float((per_u > 0).mean()) if len(per_u) else np.nan,
                median_p_partition=float(g.p_partition.median()),
                frac_sections_p_lt_05=float((g.p_partition < 0.05).mean()),
            ))
    pd.DataFrame(srows).round(5).to_csv(out / "cell_partition_summary.tsv", sep="\t", index=False)
    receipt = dict(panel=args.panel, cells=int(len(m)), nperm=args.nperm, seed=args.seed,
                   main_tier=T.MAIN_TIER, rows=int(len(df)), seconds=int(time.time() - t0))
    (out / "COMPLETED_CELL.json").write_text(json.dumps(receipt, indent=2))
    say("COMPLETED:", json.dumps(receipt))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
