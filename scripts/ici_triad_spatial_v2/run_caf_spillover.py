"""§5.1 + §5.3: is CD4T CXCL13 positivity inflated next to FAP+ stroma?

Per panel, per section:
  * split CD4T cells by whether a FAP+ stromal cell sits within 15 um,
  * compare CXCL13 positivity between the two sides,
  * do the same for 30 random genes matched on within-CD4T positivity rate,
    which is what makes the comparison discriminative (G-43, prereg R2 item 2),
  * report the transcript depth of both sides, because a depth difference would
    lift every gene at once and is the first thing to rule out,
  * repeat at CXCL13 >= 2 (prereg §5 item 3, sensitivity only).

Writes per-section rows; the pooling and the verdict are done by the combiner.
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd

from caf_spillover_lib import (
    ADJ_UM,
    MIN_CD4_PER_SIDE,
    STROMAL_MAIN,
    STROMAL_WIDE,
    adjacent_to,
    contrast,
    perm_contrast,
    perm_p,
    read_gene_counts,
    total_depth,
)
from grid_g43_lib import pick_matched_controls

GENES_NEED = ["CXCL13", "FAP"]

# Same exclusion list as §2, so the control genes cannot include anything that
# defines a candidate end or sits in the same immune program.
EXCLUDE_CTRL = set(
    GENES_NEED
    + [
        "CXCL9", "CXCL10", "CXCL11", "GBP1", "IDO1", "STAT1", "LAG3", "PDCD1",
        "HAVCR2", "TIGIT", "ENTPD1", "TOX", "CTLA4", "ICOS", "TOX2", "IL21",
        "IFNG", "CD4", "CD8A", "CD8B", "FOXP3", "LAMP3", "MS4A1", "CD19",
        "IFIT1", "IFIT2", "IFIT3", "MX1", "RSAD2", "OAS1",
    ]
)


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
    say("cells", len(m))

    cz = np.load(annot / "control_positivity.npz")
    cpos, cgenes = cz["pos"][keep_idx], np.array([str(g) for g in cz["genes"]])
    del cz
    cnt, found = read_gene_counts(Path(args.h5ad), GENES_NEED, keep_idx)
    gi = {g: i for i, g in enumerate(found)}
    if "CXCL13" not in gi or "FAP" not in gi:
        raise SystemExit(f"panel is missing {set(GENES_NEED) - set(found)}")
    cx_cnt = cnt[:, gi["CXCL13"]]
    fap_pos = cnt[:, gi["FAP"]] > 0
    depth = total_depth(Path(args.h5ad), keep_idx)
    say("genes read; FAP+ cells", int(fap_pos.sum()))

    broad = m.broad_label.astype(str).to_numpy()
    x, y = m.x.to_numpy(float), m.y.to_numpy(float)
    ucol = "patient_key" if "patient_key" in m else ("sample_key" if "sample_key" in m else "section_key")
    units, secs = m[ucol].astype(str).to_numpy(), m.section_key.astype(str).to_numpy()

    is_cd4 = broad == "CD4T"
    rng = np.random.default_rng(args.seed)

    rows, ctrl_rows = [], []
    for sec in pd.unique(secs):
        sm = secs == sec
        unit = units[sm][0]
        if unit in excl:
            continue
        for pool_name, pool in (("main", STROMAL_MAIN), ("wide", STROMAL_WIDE)):
            is_str = np.isin(broad, pool)
            q = np.flatnonzero(sm & is_cd4)
            s = np.flatnonzero(sm & is_str & fap_pos)
            if q.size < 2 * MIN_CD4_PER_SIDE:
                continue
            adj = adjacent_to(x, y, q, s, ADJ_UM)
            n_adj, n_oth = int(adj.sum()), int((~adj).sum())
            base = dict(
                panel=args.panel, unit=unit, section=sec, stromal_pool=pool_name,
                n_cd4=int(q.size), n_fap_stromal=int(s.size),
                n_adj=n_adj, n_other=n_oth,
                depth_adj=float(np.median(depth[q][adj])) if n_adj else np.nan,
                depth_other=float(np.median(depth[q][~adj])) if n_oth else np.nan,
            )
            if n_adj < MIN_CD4_PER_SIDE or n_oth < MIN_CD4_PER_SIDE:
                rows.append({**base, "usable": False})
                continue

            for thr in (1, 2):
                flag = cx_cnt[q] >= thr
                ra, ro, d = contrast(flag, adj)
                null = perm_contrast(flag, adj, args.nperm, rng)
                rows.append({
                    **base, "usable": True, "cxcl13_thr": thr,
                    "rate_adj": ra, "rate_other": ro, "diff": d,
                    "p_perm": perm_p(d, null),
                    "n_pos": int(flag.sum()),
                })

            # Matched random genes, at the main CXCL13 >= 1 threshold only: the
            # baseline answers "would any gene of this abundance do the same?",
            # and the abundance match is defined on that threshold.
            rate = float((cx_cnt[q] >= 1).mean())
            sub = cpos[q]
            pick, _frac = pick_matched_controls(sub, cgenes, rate, EXCLUDE_CTRL, args.n_ctrl)
            for ci in pick:
                g = cgenes[ci]
                cf = sub[:, ci]
                _ra, _ro, cd = contrast(cf, adj)
                ctrl_rows.append({
                    "panel": args.panel, "unit": unit, "section": sec,
                    "stromal_pool": pool_name, "gene": str(g),
                    "ctrl_rate": float(cf.mean()), "diff": cd,
                })
        say("section", sec, "done")

    df, dc = pd.DataFrame(rows), pd.DataFrame(ctrl_rows)
    df.to_csv(out / "caf_sections_PRIVATE.tsv", sep="\t", index=False)
    dc.to_csv(out / "caf_controls_PRIVATE.tsv", sep="\t", index=False)
    json.dump(
        {
            "panel": args.panel, "seed": args.seed, "nperm": args.nperm,
            "n_ctrl": args.n_ctrl, "adj_um": ADJ_UM,
            "stromal_main": list(STROMAL_MAIN), "stromal_wide": list(STROMAL_WIDE),
            "result_rows": len(df), "control_rows": len(dc),
            "seconds": int(time.time() - t0),
        },
        open(out / "receipt_caf.json", "w"), indent=1,
    )
    say("wrote", len(df), "rows and", len(dc), "control rows")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
