#!/usr/bin/env python3
"""Aggregate comparison of paired and v13 fixed-K module fits; never writes sample rows."""

from __future__ import annotations

import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from sklearn.metrics import adjusted_rand_score


def read(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", index_col=0)


def center(df: pd.DataFrame, groups: pd.Series) -> pd.DataFrame:
    g = groups.reindex(df.index)
    return df - df.groupby(g, dropna=False).transform("mean")


def compare(
    old: pd.DataFrame,
    new: pd.DataFrame,
    meta: pd.DataFrame,
    factors: pd.DataFrame,
    old_members: pd.DataFrame,
    new_members: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    ix = (
        old.index.intersection(new.index)
        .intersection(meta.index)
        .intersection(factors.index)
    )
    old, new, meta, factors = old.loc[ix], new.loc[ix], meta.loc[ix], factors.loc[ix]
    if not len(ix):
        raise ValueError(
            "no shared aggregate units across activities, metadata, and factors"
        )
    if len(ix) != 1085:
        raise ValueError(f"expected 1085 shared aggregate units, found {len(ix)}")
    old, new = old.loc[:, old.std() > 0], new.loc[:, new.std() > 0]
    # Explicit pairwise module correlations, then one-to-one maximum activity matching.
    mat = pd.DataFrame(index=old.columns, columns=new.columns, dtype=float)
    for a in old:
        for b in new:
            mat.loc[a, b] = old[a].corr(new[b])
    oi, ni = linear_sum_assignment(-mat.to_numpy())
    pairs = [(old.columns[i], new.columns[j]) for i, j in zip(oi, ni)]
    old_dom = old.to_numpy().argmax(axis=1)
    new_dom = new.to_numpy().argmax(axis=1)
    # Translate new module IDs through Hungarian match into old module IDs for label agreement/ARI.
    n_to_o = {new.columns[j]: old.columns[i] for i, j in zip(oi, ni)}
    new_as_old = np.array(
        [old.columns.get_loc(n_to_o[new.columns[j]]) for j in new_dom]
    )
    agreement = float(np.mean(old_dom == new_as_old))
    ari = float(adjusted_rand_score(old_dom, new_as_old))
    src = meta["source"]
    old_src, new_src = center(old, src), center(new, src)
    factors_src = center(factors, src)
    rows, factor_rows = [], []
    om = old_members.set_index("cm") if "cm" in old_members.columns else old_members
    nm = new_members.set_index("cm") if "cm" in new_members.columns else new_members
    for a, b in pairs:
        r = float(old[a].corr(new[b]))
        rs = float(old_src[a].corr(new_src[b]))
        f_old = factors_src.corrwith(old_src[a])
        f_new = factors_src.corrwith(new_src[b])
        common = f_old.index.intersection(f_new.index)
        if len(common):
            k = (f_new[common] - f_old[common]).abs().idxmax()
            max_delta, max_factor = float(abs(f_new[k] - f_old[k])), str(k)
        else:
            max_delta, max_factor = np.nan, ""

        def member_count(table: pd.DataFrame, key: str) -> int:
            z = table.loc[key]
            if isinstance(z, pd.DataFrame) and "subCluster" in z:
                return int(z.subCluster.nunique())
            return int(pd.notna(z.get("subCluster"))) if isinstance(z, pd.Series) else 0

        rows.append(
            {
                "paired_module": a,
                "v13_module": b,
                "activity_r": r,
                "within_source_r": rs,
                "CMT_dominant_agreement": agreement,
                "CMT_ARI": ari,
                "max_abs_MOFA_factor_r_change": max_delta,
                "factor_at_max_change": max_factor,
                "paired_members": member_count(om, a) if a in om.index else 0,
                "v13_members": member_count(nm, b) if b in nm.index else 0,
            }
        )
        for factor in common:
            factor_rows.append(
                {
                    "paired_module": a,
                    "v13_module": b,
                    "factor": factor,
                    "paired_r": float(f_old[factor]),
                    "v13_r": float(f_new[factor]),
                    "delta_r": float(f_new[factor] - f_old[factor]),
                }
            )
    return pd.DataFrame(rows), pd.DataFrame(factor_rows)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--paired", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--meta", type=Path, default=Path("compose/unit_meta.tsv"))
    ap.add_argument(
        "--factors", type=Path, default=Path("mofacell/main_K10/factors.tsv")
    )
    a = ap.parse_args()
    base = a.paired
    out = a.out
    paths = [
        base / "assemble/sample_CM_activity.tsv",
        out / "assemble/sample_CM_activity.tsv",
    ]
    old, new = [read(p) for p in paths]
    meta, factors = read(a.meta), read(a.factors)
    members = [
        pd.read_csv(p, sep="\t")
        for p in [
            base / "assemble/CM_members_after_author_network_filter.tsv",
            out / "assemble/CM_members_after_author_network_filter.tsv",
        ]
    ]
    summary, factor_summary = compare(old, new, meta, factors, *members)
    summary.to_csv(out / "v13_module_comparison.tsv", sep="\t", index=False)
    factor_summary.to_csv(out / "v13_mofa_factor_changes.tsv", sep="\t", index=False)
    print(
        f"shared_units={len(old.index.intersection(new.index).intersection(meta.index).intersection(factors.index))} matched_modules={len(summary)}"
    )


if __name__ == "__main__":
    main()
