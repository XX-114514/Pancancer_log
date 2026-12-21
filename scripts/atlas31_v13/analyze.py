#!/usr/bin/env python3
"""Summarize v13 labels and build subtype-level frequency input (no cell rows)."""

from __future__ import annotations

import argparse
from pathlib import Path
import pandas as pd


def build(
    labels: pd.DataFrame, freq: pd.DataFrame
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    required = {
        "group",
        "cluster",
        "cells",
        "subtype",
        "grade",
        "review_flag",
        "l3_name_v12",
    }
    missing = required - set(labels.columns)
    if missing:
        raise ValueError(f"labels missing columns: {sorted(missing)}")
    x = labels.copy()
    x["group"] = x.group.astype(str)
    x["cluster"] = x.cluster.astype(str)
    x["cells"] = pd.to_numeric(x.cells, errors="raise").astype("int64")
    if x.duplicated(["group", "cluster"]).any():
        raise ValueError("duplicate (group, cluster) label keys")
    if "group" not in freq.columns:
        raise ValueError("paired frequency must retain its group column")
    units = [c for c in freq.columns if c != "group"]
    f = freq.copy()
    if f.index.duplicated().any():
        raise ValueError("duplicate paired frequency cluster keys")
    f["group"] = f.group.astype(str)
    # Input index is group:cluster; frequency cells are fractional values.
    rows = []
    for key, row in f.iterrows():
        g, sep, cl = str(key).partition(":")
        if not sep:
            raise ValueError(f"invalid paired frequency key: {key}")
        rows.append((g, cl, row))
    keyed = {(g, c): r for g, c, r in rows}
    lookup = x.set_index(["group", "cluster"])
    missing_keys = [k for k in keyed if k not in lookup.index]
    if missing_keys:
        raise ValueError(
            f"paired frequency contains {len(missing_keys)} unknown cluster keys"
        )
    # Every old cluster key must map exactly once; its cell count is carried forward.
    proof = []
    for k, row in keyed.items():
        expected = int(lookup.loc[k, "cells"])
        proof.append(
            {
                "group": k[0],
                "cluster": k[1],
                "cells": expected,
                "cluster_key_count_unchanged": True,
                "v12_name": lookup.loc[k, "l3_name_v12"],
            }
        )
    extra_keys = set(lookup.index) - set(keyed)
    if extra_keys:
        raise ValueError(
            f"labels contain {len(extra_keys)} clusters absent from paired frequency"
        )
    agg: dict[tuple[str, str], pd.Series] = {}
    for (g, c), row in keyed.items():
        rec = lookup.loc[(g, c)]
        sub = str(rec.subtype).strip()
        # Empty and generic/no-specific subtype labels fall back to the original cluster identity.
        state_only = str(rec.get("label_type", "")).strip() == "状态"
        if (
            state_only
            or not sub
            or sub.lower()
            in {
                "na",
                "nan",
                "none",
                "unknown",
                "unassigned",
                "unresolved",
                "mixed",
                "no specific subtype",
                "未定",
            }
        ):
            sub = f"cluster_{c}"
        target = (g, sub)
        agg[target] = agg.get(target, pd.Series(0.0, index=units)) + pd.to_numeric(
            row[units], errors="raise"
        ).astype(float)
    out = pd.DataFrame(
        [{"group": g, "subtype": s, **v.to_dict()} for (g, s), v in agg.items()]
    )
    out = (
        out[["group", "subtype", *units]]
        .sort_values(["group", "subtype"], kind="stable")
        .reset_index(drop=True)
    )
    # Aggregation changes row labels only: the per-group, per-unit values are conserved.
    before = (
        pd.DataFrame(
            [
                {"group": g, **pd.to_numeric(r[units], errors="raise").to_dict()}
                for (g, _), r in keyed.items()
            ]
        )
        .groupby("group", as_index=True)[units]
        .sum()
    )
    after = out.groupby("group", as_index=True)[units].sum()
    import numpy as np

    if not np.allclose(before.to_numpy(), after.to_numpy(), rtol=1e-10, atol=1e-12):
        raise ValueError("subtype aggregation failed to conserve frequency values")
    sens = (
        x.assign(
            needs_review=x.needs_review.fillna(False)
            .astype(str)
            .str.lower()
            .isin(["true", "1", "yes", "y"])
        )
        .groupby(
            ["group", "subtype", "grade", "review_flag", "needs_review"],
            dropna=False,
            as_index=False,
        )
        .agg(cluster_count=("cluster", "nunique"), cells=("cells", "sum"))
    )
    return out, pd.DataFrame(proof), sens


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--labels", required=True, type=Path)
    ap.add_argument("--paired", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=False)
    labels = pd.read_csv(a.labels, sep="\t", dtype={"group": str, "cluster": str})
    freq = pd.read_csv(a.paired / "frequency.tsv", sep="\t", index_col=0)
    out, proof, sens = build(labels, freq)
    out.index = out.group + ":" + out.subtype
    out = out.drop(columns="subtype")
    out.to_csv(a.out / "frequency.tsv", sep="\t", index=True, index_label="")
    proof.to_csv(a.out / "cluster_key_count_check.tsv", sep="\t", index=False)
    sens.to_csv(a.out / "v13_members_grade_review.tsv", sep="\t", index=False)
    print(
        f"clusters={len(proof)} subtype_rows={len(out)} unit_columns={out.shape[1] - 1} key_counts_unchanged=True"
    )


if __name__ == "__main__":
    main()
