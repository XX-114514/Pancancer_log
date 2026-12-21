#!/usr/bin/env python3
"""Aggregate-only clinical validation from the private expanded response table."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import brier_score_loss, roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

SCORES = ("s_cytotoxic_effector", "s_CD4_Tph_CXCL13", "s_terminal_exhaustion")
MODEL_FEATURES = {
    "cytotoxic_baseline": ("s_cytotoxic_effector",),
    "plus_tph": ("s_cytotoxic_effector", "s_CD4_Tph_CXCL13"),
    "plus_tex": ("s_cytotoxic_effector", "s_terminal_exhaustion"),
    "plus_tph_tex": (
        "s_cytotoxic_effector",
        "s_CD4_Tph_CXCL13",
        "s_terminal_exhaustion",
    ),
}


def read_aggregate(path: Path, endpoint: str) -> pd.DataFrame:
    d = pd.read_csv(path, sep="\t", compression="infer", low_memory=False)
    response_col = "resp_img" if endpoint == "imaging" else "resp_path"
    required = {"source", "patient_key", "phase", response_col, *SCORES}
    missing = required - set(d.columns)
    if missing:
        raise ValueError(f"missing columns for {endpoint}: {sorted(missing)}")
    for col in ("source", "patient_key", "phase"):
        d[col] = d[col].astype("string").str.strip()
    d = d.loc[d.phase.str.lower().eq("pre")].copy()
    d["response"] = d[response_col].astype("string").str.upper().str.strip()
    d = d.loc[d.response.isin(["R", "NR"])].copy()
    for col in SCORES:
        d[col] = pd.to_numeric(d[col], errors="coerce")
    d = d.dropna(subset=["source", "patient_key"])
    if (d.groupby("patient_key").source.nunique() > 1).any():
        raise ValueError(
            "patient_key occurs in multiple sources; refusing possible leakage"
        )
    keys = ["source", "patient_key"]
    conflict = d.groupby(keys).response.nunique()
    bad = conflict.index[conflict > 1]
    d = d.loc[~d.set_index(keys).index.isin(bad)]
    # One pre-treatment score row per source-patient; do not emit these rows.
    return d.groupby(keys, as_index=False, sort=True).agg(
        response=("response", "first"), **{c: (c, "mean") for c in SCORES}
    )


def permutation_auc(
    y: np.ndarray, x: np.ndarray, reps: int, seed: int
) -> tuple[float, float]:
    y = np.asarray(y, dtype=bool)
    ranks = rankdata(np.asarray(x, dtype=float), method="average")
    n_pos = int(y.sum())
    n_neg = len(y) - n_pos
    auc = float((ranks[y].sum() - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg))
    rng = np.random.default_rng(seed)
    shuffled = rng.permuted(np.tile(y, (reps, 1)), axis=1)
    rank_sums = shuffled @ ranks
    null = (rank_sums - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)
    p = float(
        (1 + np.count_nonzero(np.abs(null - 0.5) + 1e-12 >= abs(auc - 0.5)))
        / (reps + 1)
    )
    return auc, p


def run_endpoint(
    data: pd.DataFrame, endpoint: str, reps: int = 10000, seed: int = 3107
) -> tuple[pd.DataFrame, pd.DataFrame]:
    descriptive = []
    for source, d in data.groupby("source", sort=True):
        d = d.dropna(subset=list(SCORES)).copy()
        n_r, n_nr = int(d.response.eq("R").sum()), int(d.response.eq("NR").sum())
        adequate = n_r >= 5 and n_nr >= 5
        d["equal_mean_tph_tex"] = (
            d["s_CD4_Tph_CXCL13"] + d["s_terminal_exhaustion"]
        ) / 2
        for i, (name, col) in enumerate(
            (
                ("cytotoxic", "s_cytotoxic_effector"),
                ("tph", "s_CD4_Tph_CXCL13"),
                ("tex", "s_terminal_exhaustion"),
                ("equal_mean_tph_tex", "equal_mean_tph_tex"),
            )
        ):
            if adequate:
                y = d.response.eq("R").to_numpy()
                auc, pval = permutation_auc(y, d[col].to_numpy(float), reps, seed + i)
                status = "descriptive_only"
            else:
                auc = pval = np.nan
                status = "counts_only: need at least 5 R and 5 NR"
            descriptive.append(
                dict(
                    endpoint=endpoint,
                    source=source,
                    n=len(d),
                    R=n_r,
                    NR=n_nr,
                    signal=name,
                    AUC=auc,
                    p_permutation=pval,
                    status=status,
                )
            )
    desc = pd.DataFrame(descriptive)
    desc["q_BH_within_source"] = np.nan
    desc["q_BH_endpoint_all_sources"] = np.nan
    for _, indexes in desc.groupby("source").groups.items():
        vals = desc.loc[indexes, "p_permutation"]
        valid = vals.notna()
        if valid.any():
            p = vals.loc[valid].to_numpy()
            order = np.argsort(p)
            q = np.minimum.accumulate(
                (p[order] * len(p) / np.arange(1, len(p) + 1))[::-1]
            )[::-1]
            adjusted = np.empty(len(p))
            adjusted[order] = np.minimum(q, 1)
            desc.loc[vals.loc[valid].index, "q_BH_within_source"] = adjusted
    valid_all = desc.p_permutation.notna()
    p = desc.loc[valid_all, "p_permutation"].to_numpy()
    if len(p):
        order = np.argsort(p)
        q = np.minimum.accumulate((p[order] * len(p) / np.arange(1, len(p) + 1))[::-1])[
            ::-1
        ]
        adjusted = np.empty(len(p))
        adjusted[order] = np.minimum(q, 1)
        desc.loc[valid_all, "q_BH_endpoint_all_sources"] = adjusted

    metrics = []
    q = data.dropna(subset=list(SCORES)).copy()
    q["y"] = q.response.eq("R").astype(int)
    sources = sorted(q.source.unique())
    for held in sources:
        test, train = q.loc[q.source.eq(held)], q.loc[~q.source.eq(held)]
        n_r, n_nr = int(test.y.sum()), int((test.y == 0).sum())
        ok = len(sources) >= 3 and n_r >= 5 and n_nr >= 5 and train.y.nunique() == 2
        reason = (
            "fewer than 3 sources"
            if len(sources) < 3
            else "test source has fewer than 5 R or 5 NR"
            if n_r < 5 or n_nr < 5
            else "training data lack one response class"
        )
        if ok:
            values = {}
            for name, feats in MODEL_FEATURES.items():
                model = make_pipeline(
                    StandardScaler(),
                    LogisticRegression(
                        C=1, penalty="l2", solver="lbfgs", max_iter=2000, random_state=0
                    ),
                )
                model.fit(train[list(feats)], train.y)
                prob = model.predict_proba(test[list(feats)])[:, 1]
                values[name] = (
                    float(roc_auc_score(test.y, prob)),
                    float(brier_score_loss(test.y, prob)),
                )
            base_auc, base_brier = values["cytotoxic_baseline"]
            for name, (auc, brier) in values.items():
                metrics.append(
                    dict(
                        endpoint=endpoint,
                        held_out_source=held,
                        model=name,
                        n=len(test),
                        R=n_r,
                        NR=n_nr,
                        AUC=auc,
                        Brier=brier,
                        delta_AUC_vs_baseline=auc - base_auc,
                        delta_Brier_vs_baseline=brier - base_brier,
                        status="evaluated",
                    )
                )
        else:
            for name in MODEL_FEATURES:
                metrics.append(
                    dict(
                        endpoint=endpoint,
                        held_out_source=held,
                        model=name,
                        n=len(test),
                        R=n_r,
                        NR=n_nr,
                        AUC=np.nan,
                        Brier=np.nan,
                        delta_AUC_vs_baseline=np.nan,
                        delta_Brier_vs_baseline=np.nan,
                        status=f"not_evaluable: {reason}",
                    )
                )
    return pd.DataFrame(metrics), desc


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("input", type=Path, help="single private expanded TSV or TSV.gz")
    ap.add_argument("--permutations", type=int, default=10000)
    args = ap.parse_args()
    for endpoint in ("imaging", "pathological"):
        data = read_aggregate(args.input, endpoint)
        metrics, desc = run_endpoint(data, endpoint, args.permutations)
        print(f"# endpoint={endpoint} patient_rows_suppressed=true")
        print("# LOSO fitted comparisons; cytotoxic score is the baseline")
        print(metrics.to_csv(sep="\t", index=False, na_rep="NA").rstrip())
        print(
            "# Within-source univariate raw-score AUC; descriptive only; permutation p and source-wise BH q"
        )
        print(desc.to_csv(sep="\t", index=False, na_rep="NA").rstrip())


if __name__ == "__main__":
    main()
