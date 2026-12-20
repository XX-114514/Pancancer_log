"""Stage-1 evaluation of a fitted L3 CoVarNet design: criteria 3 and the coverage-artifact test.

usage: evaluate.py <design>     (run after export.R has written W.tsv / H.tsv for that design)

For every module it reports, from H (module x unit activity):
  eta2_source / eta2_oncotree   share of activity variance explained by source / cancer type. Criterion 3 of the
                                shared standard: a module whose activity is mostly explained by source is a batch
                                effect, not a module.
  cov_pc_r                      Spearman correlation with each coverage PC, and the strongest absolute value.
                                The main design has a third of its node x unit entries structurally zero and that
                                missingness is itself source-driven, so a module that tracks a coverage PC is
                                recording which sub-lineages a unit captured, not covariation between cell types.
  top_nodes                     the 15 highest-weight nodes from W, with their L3 v1.1 names.
Inference rule of the project: no model SE or Wald z is computed or read here; eta2 and rho are descriptive, and
the permutation tests are a separate pre-registered step.
"""
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

W = Path('<PANCANCER_DATA4>/atlas31_l3_figures_20261220')
design = sys.argv[1] if len(sys.argv) > 1 else 'main'
D = W / 'covarnet' / design
OUT = D / 'eval'; OUT.mkdir(parents=True, exist_ok=True)

H = pd.read_csv(D / 'export/H.tsv', sep='\t', index_col=0)          # modules x units
Wm = pd.read_csv(D / 'export/W.tsv', sep='\t', index_col=0)         # nodes x modules
nodes = pd.read_csv(D / 'nodes.tsv', sep='\t').set_index('node')
meta = pd.read_csv(D / 'unit_meta.tsv', sep='\t', index_col=0).loc[H.columns]
pcs = pd.read_csv(D / 'coverage/coverage_pcs.tsv', sep='\t', index_col=0).loc[H.columns]
survey = pd.read_csv(D / 'export/rank_survey.tsv', sep='\t')
K = int(survey.loc[survey.selected, 'rank'].iat[0])
assert len(H) == K == Wm.shape[1], 'rank mismatch between survey, W and H'


def eta2(v, labels):
    v = np.asarray(v, float); gm = pd.Series(v).groupby(pd.Series(labels).values).transform('mean').values
    sst = ((v - v.mean()) ** 2).sum()
    return round(float(((gm - v.mean()) ** 2).sum() / sst), 3) if sst > 0 else float('nan')


rows = []
for cm in H.index:
    a = H.loc[cm].values
    r = {f'r_{c}': round(float(spearmanr(a, pcs[c]).statistic), 3) for c in pcs.columns}
    w = Wm[cm].sort_values(ascending=False)
    top = [f'{nodes.l3_name.get(n, n)}' for n in w.index[:15]]
    rows.append(dict(module=cm, eta2_source=eta2(a, meta.source), eta2_oncotree=eta2(a, meta.oncotree),
                     max_abs_cov_pc_r=round(float(max(abs(v) for v in r.values())), 3), **r,
                     top_nodes='; '.join(top),
                     groups='; '.join(pd.Series([nodes.l3_group.get(n) for n in w.index[:15]]).value_counts()
                                      .head(4).to_string(header=False).split('\n'))))
E = pd.DataFrame(rows)
E.to_csv(OUT / 'module_evaluation.tsv', sep='\t', index=False)
summary = dict(design=design, selected_rank=K, selection=str(survey.selection.iat[0]),
               cophenetic=float(survey.loc[survey.selected, 'cophenetic'].iat[0]),
               modules_eta2_source_ge_0_3=int((E.eta2_source >= 0.3).sum()),
               modules_cov_pc_r_ge_0_4=int((E.max_abs_cov_pc_r >= 0.4).sum()),
               median_eta2_source=float(E.eta2_source.median()), median_eta2_oncotree=float(E.eta2_oncotree.median()))
json.dump(summary, open(OUT / 'summary.json', 'w'), indent=1)
print(json.dumps(summary, indent=1))
print(E[['module', 'eta2_source', 'eta2_oncotree', 'max_abs_cov_pc_r', 'top_nodes']].to_string(index=False, max_colwidth=90))
print('PASS evaluate', design)
