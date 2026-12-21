"""Synthetic checks for vascular.py; no patient data required."""

import importlib.util
from pathlib import Path
import numpy as np
import pandas as pd

SPEC = importlib.util.spec_from_file_location(
    "vascular", Path(__file__).with_name("vascular.py")
)
v = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(v)


def test_crossproduct_center_adjust_bootstrap():
    x = np.tile(np.arange(5, dtype=float), 4)
    cov = np.repeat(np.arange(4), 5)
    y = 2 * x + 3 * cov
    df = pd.DataFrame(
        {
            "source": np.repeat(list("abcd"), 5),
            "oncotree": "C",
            "x": x,
            "y": y,
            "cov": cov,
        }
    )
    src, mats = v.source_crossproducts(df, ["x", "y", "cov"])
    assert np.isclose(v.cross_r(mats.sum(axis=0), 0, 1), 1)
    assert np.isfinite(v.cross_r(mats.sum(axis=0), 0, 1, [2]))
    weights = v.bootstrap_weights(100, len(src), 17)
    ci = v.bootstrap_ci(mats, weights, lambda c: v.cross_r(c, 0, 1))
    assert ci == (1.0, 1.0)


def test_analyze_synthetic_files(tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    (tmp_path / "compose").mkdir()
    paired = tmp_path / "paired"
    paired.mkdir()
    rng = np.random.default_rng(5)
    units = [f"u{i}" for i in range(40)]
    meta = pd.DataFrame(
        {
            "source": np.repeat(["s1", "s2", "s3", "s4"], 10),
            "oncotree": ["C"] * 40,
            "patient": [f"p{i}" for i in range(40)],
            "EC": 100,
            "FibMural": 100,
            "CD8T": 100,
            "CD4T": 100,
        },
        index=units,
    )
    meta.to_csv(tmp_path / "compose/unit_meta.tsv", sep="\t")
    nodes = [
        "EC:4",
        "EC:10",
        "FibMural:12",
        "FibMural:4",
        "FibMural:0",
        "FibMural:1",
        "FibMural:3",
    ]
    nodes += [f"CD8T:{i}" for i in (3, 8, 9, 10, 17)] + [
        f"CD4T:{i}" for i in (3, 7, 10, 11)
    ]
    rows = [[node, "all", *rng.uniform(0.01, 0.2, len(units))] for node in nodes]
    pd.DataFrame(rows, columns=["node", "group", *units]).to_csv(
        paired / "frequency.tsv", sep="\t", index=False
    )
    v.analyze(paired, bootstrap=20, seed=2)
    output = capsys.readouterr().out
    assert "vascular_primary 20" in output and "vascular_pair_difference 20" in output
    assert "immune_control new Treg 40" in output
