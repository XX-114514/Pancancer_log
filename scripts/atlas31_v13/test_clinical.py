"""Offline synthetic safety and smoke checks for clinical.py."""

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

SPEC = importlib.util.spec_from_file_location(
    "clinical", Path(__file__).with_name("clinical.py")
)
c = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(c)


def synthetic():
    rows = []
    for si, source in enumerate(("s1", "s2", "s3")):
        for i in range(20):
            response = "R" if i % 2 else "NR"
            signal = (1 if response == "R" else -1) + si * 0.03 + (i % 5) * 0.01
            row = dict(
                source=source,
                patient=f"{source}_p{i}",
                phase="pre",
                response=response,
                endpoint="imaging_clinical",
                tph=signal,
                tex=signal * 0.8,
                cd8=signal * 0.35,
                ifng=signal * 0.3,
            )
            rows.append(row)
            post = dict(
                row,
                phase="post",
                response="NR" if response == "R" else "R",
                tph=1000,
                tex=1000,
                cd8=1000,
                ifng=1000,
            )
            rows.append(post)
    rows.append(
        dict(
            rows[0], phase="pre", response="R" if rows[0]["response"] == "NR" else "NR"
        )
    )
    return pd.DataFrame(rows)


def test_post_rows_excluded_and_conflicts_removed(tmp_path):
    path = tmp_path / "synthetic.tsv"
    synthetic().to_csv(path, sep="\t", index=False)
    patients, conflicts = c.load_patient_data(path)
    assert conflicts == 1
    assert len(patients) == 59
    out = c.compare(patients, "imaging_clinical", conflicts)
    assert set(out.status) == {"evaluated"}
    assert len(out) == 12
    assert "patient" not in out.columns
    assert out.loc[out.held_out_source.eq("s1"), "n"].eq(19).all()
    assert out.loc[out.held_out_source.ne("s1"), "n"].eq(20).all()


def test_missing_columns_guard(tmp_path):
    path = tmp_path / "bad.tsv"
    pd.DataFrame({"source": ["s1"]}).to_csv(path, sep="\t", index=False)
    with pytest.raises(ValueError, match="missing columns"):
        c.load_patient_data(path)


def test_cross_source_patient_id_rejected(tmp_path):
    frame = synthetic().iloc[:2].copy()
    frame.loc[frame.index[1], "source"] = "other"
    path = tmp_path / "leak.tsv"
    frame.to_csv(path, sep="\t", index=False)
    with pytest.raises(ValueError, match="multiple sources"):
        c.load_patient_data(path)


def test_insufficient_class_counts_are_reported():
    patients, _ = c.load_patient_data(_write_temp_synthetic())
    q = patients.loc[~((patients.source == "s1") & (patients.response == "R"))].copy()
    out = c.compare(q, "imaging_clinical")
    s1 = out.loc[out.held_out_source.eq("s1")]
    assert s1.status.str.startswith("not_evaluable:").all()
    assert s1.AUC.isna().all()


def _write_temp_synthetic():
    import tempfile

    # Keep temporary file alive for the following read by materializing module-level path.
    global _tmp
    _tmp = tempfile.TemporaryDirectory()
    path = Path(_tmp.name) / "synthetic.tsv"
    synthetic().to_csv(path, sep="\t", index=False)
    return path
