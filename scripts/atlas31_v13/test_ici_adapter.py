"""Synthetic adapter checks; no private input is used."""

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

SPEC = importlib.util.spec_from_file_location(
    "ici_adapter", Path(__file__).with_name("ici_adapter.py")
)
a = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(a)


def test_maps_scores_and_reports_small_sources_as_counts_only(tmp_path):
    units, scores = [], []
    for i in range(12):
        patient = f"p{i}"
        resp = "R" if i % 2 else "NR"
        units.append(
            dict(
                unit=f"u{i}",
                source="s1",
                patient_key=patient,
                phase="pre",
                response=resp,
                endpoint_family="pathological",
                eligible_primary=True,
                n_CD8=4,
                n_TNK=10,
            )
        )
        scores.append(
            dict(
                unit=f"u{i}",
                s_CD4_Tph_CXCL13=float(i),
                s_terminal_exhaustion=float(i) / 2,
                s_cytotoxic_effector=float(i) / 3,
            )
        )
    up, sp = tmp_path / "units.tsv", tmp_path / "scores.tsv"
    pd.DataFrame(units).set_index("unit").to_csv(up, sep="\t")
    pd.DataFrame(scores).set_index("unit").to_csv(sp, sep="\t")
    d = a.prepare(sp, up)
    assert np.allclose(d.cd8, 0.4)
    assert d.cytotoxic.name == "cytotoxic"
    summary = a.raw_auc_summary(d)
    assert summary.R.eq(6).all() and summary.NR.eq(6).all()
    assert summary.status.eq("evaluated").all()
    assert set(summary.signal) == {
        "s_CD4_Tph_CXCL13",
        "s_terminal_exhaustion",
        "equal_mean_tph_terminal_exhaustion",
    }
