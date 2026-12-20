"""Coverage-artifact check for the L3 CoVarNet designs, run BEFORE reading any module.

A third of the node x unit entries in the main design are structurally zero: the node's sub-lineage is below the
cell threshold in that unit, so no frequency can be computed. nsNMF cannot tell such a zero from a true absence,
so a module could simply encode which sub-lineages a unit captured. This script quantifies the risk and writes a
null expectation to compare the fitted modules against; it does not fit anything.

Outputs in covarnet/<design>/coverage/:
  unit_group_coverage.tsv    per unit: which sub-lineages pass the threshold
  group_cooccurrence.tsv     pairwise fraction of units in which two sub-lineages are both deep enough
  coverage_pcs.tsv           PCs of the 0/1 unit x group coverage matrix (to correlate with module activity later)
  summary.json               mean coverage, units by number of groups passed, source/oncotree association
"""
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd

W = Path('<PANCANCER_DATA4>/atlas31_l3_figures_20261220')
GROUPS = ['CD4T', 'CD8T', 'NKILC', 'MonoMac', 'DC', 'Gran', 'B', 'Plasma', 'FibMural', 'EC']
design = sys.argv[1] if len(sys.argv) > 1 else 'main'
D = W / 'covarnet' / design
thr = json.load(open(W / 'covarnet' / 'designs.json'))[design]['threshold']
O = D / 'coverage'; O.mkdir(parents=True, exist_ok=True)

meta = pd.read_csv(D / 'unit_meta.tsv', sep='\t', index_col=0)
cov = (meta[GROUPS] >= thr).astype(int)
cov.to_csv(O / 'unit_group_coverage.tsv', sep='\t')
n = len(cov)
co = pd.DataFrame(index=GROUPS, columns=GROUPS, dtype=float)
for a in GROUPS:
    for b in GROUPS:
        co.loc[a, b] = round(float((cov[a] & cov[b]).mean()), 3)
co.to_csv(O / 'group_cooccurrence.tsv', sep='\t')

X = cov.values - cov.values.mean(0)
U, S, Vt = np.linalg.svd(X, full_matrices=False)
pcs = pd.DataFrame(U[:, :5] * S[:5], index=cov.index, columns=[f'covPC{i + 1}' for i in range(5)])
pcs.to_csv(O / 'coverage_pcs.tsv', sep='\t')
var = (S ** 2 / (S ** 2).sum()).round(3)


def eta2(values, labels):
    """Fraction of variance of `values` explained by the grouping `labels` (one-way, no inference)."""
    v = np.asarray(values, float); g = pd.Series(labels).values
    gm = pd.Series(v).groupby(g).transform('mean').values
    sst = ((v - v.mean()) ** 2).sum()
    return round(float(((gm - v.mean()) ** 2).sum() / sst), 3) if sst > 0 else float('nan')


summary = dict(
    design=design, threshold=thr, units=n, nodes=int(pd.read_csv(D / 'nodes.tsv', sep='\t').shape[0]),
    mean_group_coverage=round(float(cov.values.mean()), 3),
    units_by_n_groups={int(k): int(v) for k, v in cov.sum(1).value_counts().sort_index().items()},
    group_coverage={g: round(float(cov[g].mean()), 3) for g in GROUPS},
    coverage_pc_var=[float(x) for x in var[:5]],
    covPC_eta2_source={c: eta2(pcs[c], meta.source) for c in pcs.columns},
    covPC_eta2_oncotree={c: eta2(pcs[c], meta.oncotree) for c in pcs.columns},
    n_groups_eta2_source=eta2(cov.sum(1), meta.source),
    n_groups_eta2_oncotree=eta2(cov.sum(1), meta.oncotree))
json.dump(summary, open(O / 'summary.json', 'w'), indent=1)
print(json.dumps(summary, indent=1))
print('\ncoverage by sub-lineage pair (fraction of units where both pass):')
print(co.to_string())
print('PASS coverage_check', design)
