"""Stage 1 of the pre-registered L3 downstream plan: build the CoVarNet frequency matrices.

Reads compose/ (nodes.tsv, counts.tsv.gz, unit_meta.tsv) and writes one design directory per variant, each holding
frequency.tsv in the layout the frozen author code expects: rows = nodes, first column = a node annotation column
that rank.R drops, remaining columns = units.

Designs (pre-registered in docs/ATLAS31_L3_DOWNSTREAM_MODULES_PREREG_20261220.md):
  main            freq within sub-lineage, >=20 cells per sub-lineage per unit, 141 nodes
  s_global        same units, denominator = all L3 cells of the unit
  s_thr50         >=50 cells per sub-lineage per unit
  s_nosingle      main minus the 8 singlesource nodes
  s_deep          only the five sub-lineages whose per-unit coverage is >=0.6 (CD4T, CD8T, NKILC, MonoMac,
                  FibMural), added after the coverage check showed that which sub-lineages a unit captures is
                  itself strongly source-driven (covPC1 eta2_source 0.47); it trades node breadth for far fewer
                  structural zeros. Added post hoc and reported as such, alongside the main design, never instead.
A node value is set to missing (0 after min-max, and the unit is reported) when its sub-lineage is below threshold
in that unit, so a unit never contributes a frequency computed from a handful of cells.
"""
import json
from pathlib import Path
import numpy as np
import pandas as pd

W = Path('<PANCANCER_DATA4>/atlas31_l3_figures_20261220')
C, OUT = W / 'compose', W / 'covarnet'
GROUPS = ['CD4T', 'CD8T', 'NKILC', 'MonoMac', 'DC', 'Gran', 'B', 'Plasma', 'FibMural', 'EC']

nodes = pd.read_csv(C / 'nodes.tsv', sep='\t')
cnt = pd.read_csv(C / 'counts.tsv.gz', sep='\t', index_col=0)
meta = pd.read_csv(C / 'unit_meta.tsv', sep='\t', index_col=0)
cnt = cnt.reindex(columns=nodes.node.values, fill_value=0)
grp = meta[GROUPS]
assert (cnt.index == meta.index).all()
report = {}


def build(name, keep_nodes, thr, denom):
    nd = nodes[nodes.node.isin(keep_nodes)]
    sub = cnt[nd.node.values]
    ok = (grp >= thr)[nd.l3_group.values].values  # unit x node: is this node's sub-lineage deep enough here?
    if denom == 'parent':
        den = grp[nd.l3_group.values].values
    else:
        den = np.repeat(meta.cells.values[:, None], len(nd), axis=1)
    f = np.divide(sub.values, den, out=np.zeros(sub.shape, float), where=den > 0)
    f[~ok] = 0.0
    units = ok.any(1)
    F = pd.DataFrame(f[units], index=sub.index[units], columns=sub.columns).T
    F.insert(0, 'l3_name', nd.set_index('node').l3_name.reindex(F.index).values)
    d = OUT / name
    d.mkdir(parents=True, exist_ok=True)
    F.round(6).to_csv(d / 'frequency.tsv', sep='\t', index_label='node')
    nd.to_csv(d / 'nodes.tsv', sep='\t', index=False)
    mm = meta.loc[F.columns[1:] if F.columns[0] == 'l3_name' else F.columns]
    mm.to_csv(d / 'unit_meta.tsv', sep='\t')
    cov = pd.DataFrame(ok[units], index=sub.index[units], columns=sub.columns)
    report[name] = dict(nodes=len(nd), units=int(units.sum()), patients=int(mm.patient.nunique()),
                        sources=int(mm.source.nunique()), oncotree=int(mm.oncotree.nunique()), threshold=thr,
                        denominator=denom, mean_node_coverage=round(float(cov.values.mean()), 3),
                        units_all_groups=int((grp.loc[cov.index] >= thr).all(1).sum()))
    print(name, report[name], flush=True)


allnodes = nodes.node.values
build('main', allnodes, 20, 'parent')
build('s_global', allnodes, 20, 'global')
build('s_thr50', allnodes, 50, 'parent')
build('s_nosingle', nodes.node[~nodes.flagged].values, 20, 'parent')
DEEP = ['CD4T', 'CD8T', 'NKILC', 'MonoMac', 'FibMural']
build('s_deep', nodes.node[nodes.l3_group.isin(DEEP)].values, 20, 'parent')
OUT.mkdir(parents=True, exist_ok=True)
json.dump(report, open(OUT / 'designs.json', 'w'), indent=1)
print('PASS covarnet_prep')
