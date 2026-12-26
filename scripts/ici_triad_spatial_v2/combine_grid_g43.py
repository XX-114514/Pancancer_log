#!/usr/bin/env python
"""Combine the per-panel grid G-43 baseline into cross-panel verdicts (prereg section 2.2)."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

CANDIDATES = ["G_E1_CD4_CXCL13__CD8_Tex", "G_E2_CD8_Tex__Mye_CXCL9", "G_E3_CD4_CXCL13__Mye_CXCL9"]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--panel-dirs", nargs="+", required=True)
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)

    sums, maxts = [], []
    for d in args.panel_dirs:
        p = Path(d)
        if (p / "grid_g43_summary.tsv").exists():
            sums.append(pd.read_csv(p / "grid_g43_summary.tsv", sep="\t"))
        for tag in ("cand3", "all7"):
            for kind in ("raw", "partial"):
                f = p / f"maxT_{tag}_{kind}.tsv"
                if f.exists():
                    t = pd.read_csv(f, sep="\t")
                    t.insert(0, "panel", p.name)
                    t.insert(1, "family_tag", tag)
                    t.insert(2, "kind", kind)
                    maxts.append(t)
    if not sums:
        print("no panel summaries found")
        return 1
    S = pd.concat(sums, ignore_index=True)
    S.round(5).to_csv(out / "grid_g43_all.tsv", sep="\t", index=False)
    M = pd.concat(maxts, ignore_index=True) if maxts else pd.DataFrame()
    if len(M):
        M.round(5).to_csv(out / "maxT_all.tsv", sep="\t", index=False)

    # Prereg 2.2: per-panel pass needs units>=3, median>0, frac_pos>=0.60,
    # maxT_p_panel<0.05 (candidates: the 3-test family), median > ctrl_q95_gene.
    mp = {}
    if len(M):
        for _, r in M[(M.family_tag == "cand3")].iterrows():
            mp[(r.panel, r.test, r.kind)] = float(r.maxT_p)
    rows = []
    for test in CANDIDATES:
        passes = {"raw": [], "partial": []}
        for _, r in S[S.test == test].iterrows():
            for kind in ("raw", "partial"):
                units = r.get(f"units_{kind}", np.nan)
                med = r.get(f"median_rho_{kind}", np.nan)
                fpos = r.get(f"frac_pos_{kind}", np.nan)
                q = r.get(f"ctrl_q95_gene_{kind}", np.nan)
                mt = mp.get((r.panel, test, kind), np.nan)
                ok = (
                    np.isfinite(units) and units >= 3
                    and np.isfinite(med) and med > 0
                    and np.isfinite(fpos) and fpos >= 0.60
                    and np.isfinite(mt) and mt < 0.05
                    and np.isfinite(q) and med > q
                )
                if ok:
                    passes[kind].append(r.panel)
        n_part = len(passes["partial"])
        if n_part >= 2:
            # Level 1 also requires prereg section 3 (autocorrelation-preserving null),
            # which this run does not execute, so it can only be reached provisionally.
            verdict = "Grid_Level_1_pending_section3"
        elif n_part == 1:
            verdict = "Grid_Level_2_single_panel"
        else:
            verdict = "Grid_Level_0_not_separable"
        rows.append(
            dict(
                test=test,
                platform="Xenium_Prime_5K_only",
                panels_pass_partial=n_part,
                panels_pass_partial_list=",".join(passes["partial"]),
                panels_pass_raw=len(passes["raw"]),
                panels_pass_raw_list=",".join(passes["raw"]),
                verdict=verdict,
            )
        )
    V = pd.DataFrame(rows)
    V.to_csv(out / "grid_verdicts.tsv", sep="\t", index=False)
    (out / "complete.json").write_text(
        json.dumps(
            dict(
                panels=[Path(d).name for d in args.panel_dirs],
                platform_cap="single_platform_Xenium_Prime_5K",
                note="Level 1 cannot be finalised without prereg section 3 (autocorrelation-preserving null).",
                verdicts=rows,
            ),
            indent=2,
        )
    )
    print(V.to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
