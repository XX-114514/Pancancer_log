"""Audit aggregate outputs and publish only summary statistics."""

from pathlib import Path
import pandas as pd
import numpy as np
import hashlib

r = pd.read_csv("results.tsv", sep="\t").set_index("arm")
assert list(r.index) == ["main", "same", "native", "d80", "d200", "section", "ring"]
for arm, t in r.iterrows():
    controls = pd.read_csv(arm + "_controls.tsv", sep="\t")
    assert len(controls) == controls.gene.nunique() == 99
    assert controls.rate.between(
        t.min_control_rate - 1e-12, t.max_control_rate + 1e-12
    ).all()
    exceed = (~controls.valid) | (controls.log2_enrichment >= t.median_log2 - 1e-12)
    assert np.isclose((1 + sum(exceed)) / 100, t.gene_p)
    assert 0.001 <= t.perm_p <= 1 and 3 <= t.patients <= 9
for col in ["sections", "CD8", "Mye", "patients"]:
    assert r.loc[["same", "section", "ring"], col].eq(r.loc["main", col]).all()
    assert (r[col] <= r.loc["native", col]).all()
# Selection and marker detection change in opposite directions across depths.
from verify_eligibility import verify
verify(r)
for col in ["expected_Tex", "expected_CXCL9"]:
    assert r.loc["same", col] >= r.loc["main", col]
t = r.loc["main"]
loo = pd.read_csv("omit.tsv", sep="\t")
assert len(loo) == t.patients and (loo.patients == len(loo) - 1).all()
loo.agg(["min", "max"]).to_csv("loo_range.tsv", sep="\t", index_label="bound")
print("All aggregate checks passed")
print(
    "Primary support:",
    bool(
        t.patients >= 5
        and t.positive / t.patients >= 0.60
        and t.median_log2 > 0
        and t.perm_p < 0.05
        and t.gene_p < 0.05
        and r.loc["same", "median_log2"] > 0
    ),
)
for kind, paths in [
    ("public", ["public%d/done" % i for i in range(42)]),
    ("annotations", ["part%d.xz" % i for i in range(22)]),
]:
    print(
        kind, hashlib.sha256(b"".join(Path(p).read_bytes() for p in paths)).hexdigest()
    )
