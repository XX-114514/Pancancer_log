#!/usr/bin/env python3
"""Convert private ICI unit scores into clinical.py input and aggregate raw AUCs.

The exported table contains patient-level rows and is intended only for a private
server path. The command's stdout contains source aggregates, never patient rows.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score
from statsmodels.stats.multitest import multipletests


def prepare(score_path: Path, unit_path: Path) -> pd.DataFrame:
    scores = pd.read_csv(score_path, sep="\t", index_col=0, low_memory=False)
    units = pd.read_csv(unit_path, sep="\t", index_col=0, low_memory=False)
    needed_u = {
        "source",
        "patient_key",
        "phase",
        "response",
        "endpoint_family",
        "eligible_primary",
        "n_CD8",
        "n_TNK",
    }
    needed_s = {"s_CD4_Tph_CXCL13", "s_terminal_exhaustion", "s_cytotoxic_effector"}
    if needed_u - set(units.columns):
        raise ValueError(
            f"unit table missing columns: {sorted(needed_u - set(units.columns))}"
        )
    if needed_s - set(scores.columns):
        raise ValueError(
            f"score table missing columns: {sorted(needed_s - set(scores.columns))}"
        )
    if not units.index.is_unique or not scores.index.is_unique:
        raise ValueError("unit index must be unique in both input tables")
    u = units.loc[
        units.eligible_primary.astype(str).str.lower().isin(["true", "1", "yes"])
    ]
    z = u.join(scores[list(needed_s)], how="inner", validate="one_to_one")
    z = z.loc[
        z.phase.astype(str).str.lower().eq("pre")
        & z.response.isin(["R", "NR"])
        & z.endpoint_family.isin(["imaging_clinical", "pathological"])
    ].copy()
    z["cd8"] = pd.to_numeric(z.n_CD8, errors="coerce") / pd.to_numeric(
        z.n_TNK, errors="coerce"
    ).replace(0, np.nan)
    z["tph"] = pd.to_numeric(z.s_CD4_Tph_CXCL13, errors="coerce")
    z["tex"] = pd.to_numeric(z.s_terminal_exhaustion, errors="coerce")
    # Explicit proxy mapping requested for the IFNG-like baseline; preserve its name in report.
    z["cytotoxic"] = pd.to_numeric(z.s_cytotoxic_effector, errors="coerce")
    z = z.rename(columns={"patient_key": "patient", "endpoint_family": "endpoint"})
    cols = [
        "source",
        "patient",
        "phase",
        "response",
        "endpoint",
        "tph",
        "tex",
        "cd8",
        "cytotoxic",
    ]
    return z[cols].reset_index(drop=True)


def raw_auc_summary(data: pd.DataFrame) -> pd.DataFrame:
    out = []
    variables = {
        "s_CD4_Tph_CXCL13": "tph",
        "s_terminal_exhaustion": "tex",
        "equal_mean_tph_terminal_exhaustion": "mean",
    }
    reduced = data.groupby(
        ["source", "patient", "endpoint"], as_index=False, sort=True
    ).agg(response=("response", "first"), tph=("tph", "mean"), tex=("tex", "mean"))
    for source, d in reduced.groupby("source", sort=True):
        n_r, n_nr = int(d.response.eq("R").sum()), int(d.response.eq("NR").sum())
        adequate = n_r >= 5 and n_nr >= 5
        d = d.copy()
        d["mean"] = (d.tph + d.tex) / 2
        for label, col in variables.items():
            val = d[["response", col]].dropna()
            auc = pval = np.nan
            if adequate and val.response.nunique() == 2:
                y = val.response.eq("R").to_numpy()
                x = val[col].to_numpy(float)
                auc = float(roc_auc_score(y, x))
                # Two-sided patient-label permutation, without fitting or threshold selection.
                rng = np.random.default_rng(3107)
                null = np.array(
                    [roc_auc_score(rng.permutation(y), x) for _ in range(10000)]
                )
                pval = float((1 + np.sum(np.abs(null - 0.5) >= abs(auc - 0.5))) / 10001)
            out.append(
                dict(
                    source=source,
                    n=len(d),
                    R=n_r,
                    NR=n_nr,
                    signal=label,
                    AUC=auc,
                    p_permutation=pval,
                    status="evaluated"
                    if np.isfinite(auc)
                    else "counts_only (<5 per class)",
                )
            )
    result = pd.DataFrame(out)
    result["q_BH_within_source"] = np.nan
    for _, idx in result.groupby("source").groups.items():
        ok = result.loc[idx, "p_permutation"].notna()
        if ok.any():
            result.loc[np.asarray(idx)[ok.to_numpy()], "q_BH_within_source"] = (
                multipletests(
                    result.loc[np.asarray(idx)[ok.to_numpy()], "p_permutation"],
                    method="fdr_bh",
                )[1]
            )
    return result


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--scores", required=True, type=Path)
    ap.add_argument("--units", required=True, type=Path)
    ap.add_argument(
        "--out", required=True, type=Path, help="private server output path"
    )
    args = ap.parse_args()
    data = prepare(args.scores, args.units)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    data.to_csv(args.out, sep="\t", index=False)
    print("descriptive signals: cd8=n_CD8/n_TNK; cytotoxic=s_cytotoxic_effector")
    print(raw_auc_summary(data).to_csv(sep="\t", index=False, na_rep="NA").rstrip())


if __name__ == "__main__":
    main()
