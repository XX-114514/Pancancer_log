#!/usr/bin/env python3
"""Source-held-out clinical score comparison; emits aggregate metrics only."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import brier_score_loss, roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

SCORES = ("tph", "tex", "cd8")
REQUIRED = {"source", "patient", "phase", "response", "endpoint", *SCORES}


def load_patient_data(path: Path) -> tuple[pd.DataFrame, int]:
    raw = pd.read_csv(
        path,
        sep="\t",
        dtype={
            "source": str,
            "patient": str,
            "phase": str,
            "response": str,
            "endpoint": str,
        },
    )
    missing = REQUIRED - set(raw.columns)
    if not ({"ifng", "cytotoxic"} & set(raw.columns)):
        missing.add("ifng or cytotoxic")
    if missing:
        raise ValueError(f"input missing columns: {sorted(missing)}")
    for col in ("source", "patient", "phase", "response", "endpoint"):
        raw[col] = raw[col].astype("string").str.strip()
        if raw[col].isna().any() or raw[col].eq("").any():
            raise ValueError(f"{col} contains blank values")
    raw["phase"] = raw.phase.str.lower()
    raw["response"] = raw.response.str.upper()
    raw["endpoint"] = raw.endpoint.str.lower()
    if not raw.response.isin(["R", "NR"]).all():
        raise ValueError("response must be R or NR")
    if not raw.endpoint.isin(["imaging_clinical", "pathological"]).all():
        raise ValueError("endpoint must be imaging_clinical or pathological")
    # Patient keys are expected to be stable across sources. Reject ambiguity before filtering.
    if (raw.groupby("patient", dropna=False).source.nunique() > 1).any():
        raise ValueError(
            "patient ID occurs in multiple sources; refusing possible cross-source leakage"
        )
    score_cols = (*SCORES, "ifng" if "ifng" in raw.columns else "cytotoxic")
    for col in score_cols:
        raw[col] = pd.to_numeric(raw[col], errors="coerce")
        if np.isinf(raw[col].dropna()).any():
            raise ValueError(f"{col} contains infinite scores")
    pre = raw.loc[raw.phase.eq("pre")].copy()
    keys = ["source", "patient", "endpoint"]
    labels = pre.groupby(keys).response.nunique()
    conflicted = set(labels.index[labels > 1])
    keep = ~pre.set_index(keys).index.isin(conflicted)
    excluded = len(conflicted)
    pre = pre.loc[keep]
    if pre.empty:
        return pd.DataFrame(columns=[*keys, "response", *SCORES]), excluded
    # Multiple pre-treatment records are collapsed to one patient within source and endpoint.
    grouped = pre.groupby(keys, as_index=False, sort=True).agg(
        response=("response", "first"), **{c: (c, "mean") for c in score_cols}
    )
    return grouped, excluded


def compare(
    data: pd.DataFrame, endpoint: str, excluded_conflicts: int = 0
) -> pd.DataFrame:
    baseline = "ifng" if "ifng" in data.columns else "cytotoxic"
    features = {
        f"baseline_cd8_{baseline}": ("cd8", baseline),
        "plus_tph": ("cd8", baseline, "tph"),
        "plus_tex": ("cd8", baseline, "tex"),
        "plus_tph_tex": ("cd8", baseline, "tph", "tex"),
    }
    q = data.loc[data.endpoint.eq(endpoint)].copy()
    # Keep one identical complete-case cohort for all four nested feature sets.
    q = q.dropna(subset=["cd8", "tph", "tex", baseline])
    q["y"] = q.response.eq("R").astype(int)
    records = []
    sources = sorted(q.source.unique())
    for test_source in sources:
        test = q.loc[q.source.eq(test_source)]
        train = q.loc[~q.source.eq(test_source)]
        nr, r = int((test.y == 0).sum()), int((test.y == 1).sum())
        evaluable = len(sources) >= 3 and r >= 5 and nr >= 5 and train.y.nunique() == 2
        if not evaluable:
            reason = (
                f"only {len(sources)} sources; need at least 3"
                if len(sources) < 3
                else "test source has fewer than 5 R or 5 NR"
                if r < 5 or nr < 5
                else "training sources lack one response class"
            )
            for name in features:
                records.append(
                    dict(
                        endpoint=endpoint,
                        held_out_source=test_source,
                        model=name,
                        n=len(test),
                        R=r,
                        NR=nr,
                        AUC=np.nan,
                        Brier=np.nan,
                        delta_AUC_vs_baseline=np.nan,
                        delta_Brier_vs_baseline=np.nan,
                        status=f"not_evaluable: {reason}",
                    )
                )
            continue
        scores = {}
        for name, feature_set in features.items():
            model = make_pipeline(
                StandardScaler(),
                LogisticRegression(
                    C=1.0, penalty="l2", solver="lbfgs", max_iter=2000, random_state=0
                ),
            )
            model.fit(train[list(feature_set)], train.y)
            prob = model.predict_proba(test[list(feature_set)])[:, 1]
            scores[name] = (
                float(roc_auc_score(test.y, prob)),
                float(brier_score_loss(test.y, prob)),
            )
        base_auc, base_brier = scores[f"baseline_cd8_{baseline}"]
        for name in features:
            auc, brier = scores[name]
            records.append(
                dict(
                    endpoint=endpoint,
                    held_out_source=test_source,
                    model=name,
                    n=len(test),
                    R=r,
                    NR=nr,
                    AUC=auc,
                    Brier=brier,
                    delta_AUC_vs_baseline=auc - base_auc,
                    delta_Brier_vs_baseline=brier - base_brier,
                    status="evaluated",
                )
            )
    result = pd.DataFrame(records)
    result.attrs["excluded_conflicted_patients"] = excluded_conflicts
    result.attrs["complete_case_patients"] = len(q)
    return result


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", required=True, type=Path)
    args = ap.parse_args()
    patients, conflicts = load_patient_data(args.input)
    for endpoint in ("imaging_clinical", "pathological"):
        try:
            result = compare(patients, endpoint, conflicts)
        except ValueError as exc:
            print(f"endpoint={endpoint}\tstatus=not_evaluable\treason={exc}")
            continue
        print(
            f"# endpoint={endpoint} complete_case_patients={result.attrs['complete_case_patients']} "
            f"excluded_conflicted_patients={result.attrs['excluded_conflicted_patients']} "
            "scaling=training_only logistic_ridge_C=1.0"
        )
        print(result.to_csv(sep="\t", index=False, na_rep="NA").rstrip())


if __name__ == "__main__":
    main()
