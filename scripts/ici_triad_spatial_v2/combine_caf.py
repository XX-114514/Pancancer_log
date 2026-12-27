"""Pool the §5 panels and apply the frozen §5 verdict.

The verdict in the pre-registration is short: if the main grade does not change
after the exclusion, record "CAF spillover does not change the verdict"; if it
drops, record "the verdict partly depends on possible CAF spillover" and take the
exclusion version as primary.  This script writes the inputs to that sentence and
the sentence itself; it does not invent a new threshold.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def pool(df: pd.DataFrame, value: str, by: list) -> pd.DataFrame:
    """Per-unit median, then median across units: the 12-26 pooling."""
    u = df.groupby(by + ["unit"])[value].median().reset_index()
    g = u.groupby(by)[value].agg(["median", "count"]).reset_index()
    return g.rename(columns={"median": f"{value}_pooled", "count": "units"})


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--panels", nargs="+", required=True)
    a = ap.parse_args()
    R = Path(a.run_dir)

    def cat(name):
        fs = [R / p / name for p in a.panels]
        fs = [f for f in fs if f.exists()]
        return pd.concat([pd.read_csv(f, sep="\t") for f in fs], ignore_index=True) if fs else pd.DataFrame()

    # ---- §5.1 diagnostic ----
    d = cat("caf_sections_PRIVATE.tsv")
    c = cat("caf_controls_PRIVATE.tsv")
    diag = pd.DataFrame()
    if len(d):
        ok = d[d.get("usable", False) == True]  # noqa: E712
        if len(ok):
            g = ok.groupby(["panel", "stromal_pool", "cxcl13_thr", "unit"]).agg(
                diff=("diff", "median"), rate_adj=("rate_adj", "median"),
                rate_other=("rate_other", "median"), p=("p_perm", "median"),
                depth_adj=("depth_adj", "median"), depth_other=("depth_other", "median"),
                n_adj=("n_adj", "sum"), n_other=("n_other", "sum"),
            ).reset_index()
            diag = g.groupby(["panel", "stromal_pool", "cxcl13_thr"]).agg(
                units=("unit", "nunique"),
                diff=("diff", "median"), rate_adj=("rate_adj", "median"),
                rate_other=("rate_other", "median"), p_med=("p", "median"),
                frac_p05=("p", lambda s: float((s < 0.05).mean())),
                depth_adj=("depth_adj", "median"), depth_other=("depth_other", "median"),
                n_adj=("n_adj", "sum"), n_other=("n_other", "sum"),
            ).reset_index()
            # matched-gene baseline for the same contrast
            if len(c):
                cu = c.groupby(["panel", "stromal_pool", "gene", "unit"])["diff"].median().reset_index()
                cg = cu.groupby(["panel", "stromal_pool", "gene"])["diff"].median().reset_index()
                base = cg.groupby(["panel", "stromal_pool"])["diff"].agg(
                    ctrl_q95=lambda s: float(np.percentile(s.dropna(), 95)) if s.notna().any() else np.nan,
                    ctrl_median="median", n_ctrl_genes="count",
                ).reset_index()
                diag = diag.merge(base, on=["panel", "stromal_pool"], how="left")
                diag["beats_ctrl"] = diag["diff"] > diag["ctrl_q95"]
            diag["depth_ratio"] = diag.depth_adj / diag.depth_other
    diag.to_csv(R / "combined_caf_diagnostic.tsv", sep="\t", index=False)

    # ---- §5.2 exclusion, cell level ----
    cell = cat("excl_cell_PRIVATE.tsv")
    cp = pd.DataFrame()
    if len(cell):
        cp = pool(cell, "log2_enrich", ["panel", "version", "test", "scale"])
        pp = pool(cell, "p", ["panel", "version", "test", "scale"])
        cp = cp.merge(pp.drop(columns=["units"]), on=["panel", "version", "test", "scale"])
        w = cp.pivot_table(index=["panel", "test", "scale"], columns="version",
                           values=["log2_enrich_pooled", "p_pooled"]).reset_index()
        w.columns = ["_".join([x for x in t if x]) for t in w.columns.to_flat_index()]
        w.to_csv(R / "combined_caf_cell.tsv", sep="\t", index=False)

    # ---- §5.2 exclusion, grid level ----
    gp = cat("excl_pooled.tsv")
    mt = pd.concat(
        [cat(f"excl_maxT_{v}.tsv") for v in ("keep", "drop")], ignore_index=True
    ) if (R / a.panels[0] / "excl_maxT_keep.tsv").exists() else pd.DataFrame()
    if len(gp) and len(mt):
        key = ["panel", "version", "test"]
        mtc = mt.rename(columns={c: c for c in mt.columns})
        lab = "label" if "label" in mtc.columns else mtc.columns[2]
        mtc = mtc.rename(columns={lab: "test"})
        pcol = [c for c in mtc.columns if c.startswith("maxT")]
        gp = gp.merge(mtc[key + pcol].drop_duplicates(key), on=key, how="left")
    if len(gp):
        pc = [c for c in gp.columns if c.startswith("maxT")]
        pc = pc[0] if pc else None
        gp["passes"] = gp.beats_gene_baseline & (gp[pc] < 0.05 if pc else False)
        w = gp.pivot_table(index=["panel", "test"], columns="version",
                           values=["pooled_partial_rho", "control_q95_gene", "passes"],
                           aggfunc="first").reset_index()
        w.columns = ["_".join([str(x) for x in t if x != ""]) for t in w.columns.to_flat_index()]
        w.to_csv(R / "combined_caf_grid.tsv", sep="\t", index=False)

        # ---- frozen verdict ----
        v = []
        for t in sorted(gp.test.unique()):
            k = int(gp[(gp.test == t) & (gp.version == "keep")].passes.sum())
            dd = int(gp[(gp.test == t) & (gp.version == "drop")].passes.sum())
            v.append(dict(
                test=t, panels_pass_keep=k, panels_pass_drop=dd,
                verdict=("CAF_spillover_does_not_change_verdict" if dd >= k
                         else "verdict_partly_depends_on_CAF_spillover"),
                primary_version="drop",
            ))
        pd.DataFrame(v).to_csv(R / "combined_caf_verdict.tsv", sep="\t", index=False)

    print("wrote combined_caf_{diagnostic,cell,grid,verdict}.tsv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
