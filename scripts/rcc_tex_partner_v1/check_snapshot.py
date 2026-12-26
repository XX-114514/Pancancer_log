"""Validate public RCC partner aggregates without private inputs."""
from pathlib import Path
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parents[2] / "runs/snapshots/20261227_rcc_tex_partner_v1"
x = pd.read_csv(root / "pairs.tsv", sep="\t")
s = pd.read_csv(root / "summary.tsv", sep="\t").iloc[0]
assert len(x) == 100 and not x.isna().any().any()
assert (x.cx_gene[0], x.lamp_gene[0]) == ("CXCL9", "LAMP3")
assert len(set(x.cx_gene) | set(x.lamp_gene)) == 200
skip = set("LAG3 PDCD1 HAVCR2 TIGIT ENTPD1 TOX CXCL9 CXCL10 CXCL11 LAMP3".split())
assert not (set(x.cx_gene[1:]) | set(x.lamp_gene[1:])) & skip
for rates in (x.cx_rate, x.lamp_rate):
    assert rates.between(0, 1, inclusive="neither").all()
    assert (np.diff(abs(rates - rates[0])) >= -1e-12).all()
assert np.isclose(s.delta, x.mean_delta[0])
assert s.gene_p == (x.mean_delta >= s.delta - 1e-12).mean()
assert 5 <= s.patients <= 9 and s.patients <= s.sections <= 36
assert 0 < s.perm_p <= 1 and (s.perm_p * 2**s.patients).is_integer()
assert s.loo_min <= s.delta <= s.loo_max
assert bool(s.support) == (
    s.delta > 0 and s.positive / s.patients >= 0.6 and max(s.perm_p, s.gene_p) < 0.05
)
print("Partner snapshot checks passed")
