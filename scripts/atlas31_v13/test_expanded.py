"""Synthetic-only tests for expanded response validation."""

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

SPEC = importlib.util.spec_from_file_location(
    "expanded", Path(__file__).with_name("expanded.py")
)
e = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(e)


def synthetic():
    rows = []
    for si, source in enumerate(("s1", "s2", "s3")):
        for i in range(12):
            y = i % 2
            x = (1 if y else -1) + si * 0.02 + i * 0.001
            rows.append(
                dict(
                    unit=f"{source}_{i}",
                    source=source,
                    patient_key=f"{source}_p{i}",
                    phase="pre",
                    resp_path="R" if y else "NR",
                    resp_img="R" if y else "NR",
                    cancer_type="synthetic",
                    origin="synthetic",
                    s_terminal_exhaustion=x * 0.8,
                    s_cytotoxic_effector=x * 0.4,
                    s_CD4_Tph_CXCL13=x,
                )
            )
            rows.append(
                dict(
                    rows[-1],
                    unit=f"{source}_{i}_post",
                    phase="post",
                    resp_img="NR" if y else "R",
                    resp_path="NR" if y else "R",
                )
            )
    return pd.DataFrame(rows)


def test_aggregate_ignores_post_and_outputs_only_aggregate_metrics(tmp_path):
    path = tmp_path / "expanded.tsv.gz"
    synthetic().to_csv(path, sep="\t", index=False, compression="gzip")
    data = e.read_aggregate(path, "imaging")
    assert len(data) == 36
    models, desc = e.run_endpoint(data, "imaging", reps=99)
    assert set(models.status) == {"evaluated"}
    assert len(models) == 12
    assert len(desc) == 12
    assert "patient_key" not in models.columns and "patient_key" not in desc.columns
    assert set(desc.signal) == {"cytotoxic", "tph", "tex", "equal_mean_tph_tex"}


def test_two_source_data_reports_counts_without_loso_fit():
    data = synthetic().query("source != 's3'")
    data = (
        data.loc[data.phase.eq("pre")]
        .groupby(["source", "patient_key"], as_index=False)
        .agg(response=("resp_img", "first"), **{c: (c, "mean") for c in e.SCORES})
    )
    models, _ = e.run_endpoint(data, "imaging", reps=9)
    assert models.status.str.startswith("not_evaluable:").all()
    assert models.R.eq(6).all() and models.NR.eq(6).all()


def test_cross_source_patient_key_is_rejected(tmp_path):
    d = synthetic().iloc[:1].copy()
    other = d.copy()
    other.loc[:, "unit"] = "other_unit"
    other.loc[:, "source"] = "other"
    d = pd.concat([d, other], ignore_index=True)
    path = tmp_path / "leak.tsv.gz"
    d.to_csv(path, sep="\t", index=False, compression="gzip")
    try:
        e.read_aggregate(path, "imaging")
    except ValueError as exc:
        assert "multiple sources" in str(exc)
    else:
        raise AssertionError("expected cross-source ID guard")
