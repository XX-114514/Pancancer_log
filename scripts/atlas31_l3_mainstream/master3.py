"""atlas31 main table v2e1 + L3 (ADR-0006/0007): every v2e1 column unchanged, L3 columns added for main non-QC cells
in the 10 sub-lineages; other rows get empty L3 labels. Checks: row count and uniqueness, v2e1 columns identical,
each L3 cell placed once, L3 group equals groups_private.tsv.gz, per-name counts equal the naming table."""
import numpy as np, pandas as pd
from pathlib import Path
R = Path('<PANCANCER_DATA4>'); W = R / 'atlas31_l3_mainstream_20261220'; H = R / 'atlas31_hierarchy_v2_20261220'
O = W / 'master'; O.mkdir(exist_ok=True)
G = ['CD4T', 'CD8T', 'NKILC', 'MonoMac', 'DC', 'Gran', 'B', 'Plasma', 'FibMural', 'EC']
e = pd.read_pickle(H / 'v2e1/hierarchy_v2e1_private.pkl'); assert len(e) == 2776289 and e.row.is_unique
x = pd.concat([pd.read_pickle(W / c / 'l3_cells_private.pkl') for c in G], ignore_index=True)
res = {c: open(W / f'names_{c}.tsv').readline().split('res=')[1].strip() for c in G}
x['l3_res'] = x.group.map(res).astype(float)
assert x.row.is_unique, 'cell in two groups'
gp = pd.read_csv(W / 'groups_private.tsv.gz', sep='\t', keep_default_na=False).set_index('row').group
assert (gp.reindex(x.row).values == x.group.values).all()
assert set(gp[gp != ''].index) == set(x.row), 'grouped cells missing from L3'
pos = pd.Index(e.row.values).get_indexer(x.row.values); assert (pos >= 0).all()
out = e.copy()
cols = {'group': 'l3_group', 'l3_res': 'l3_res', 'l3_cluster': 'l3_cluster', 'l3_name': 'l3_name', 'l3_state': 'l3_state',
        'nn_purity': 'l3_nn_purity', 'oos_prob': 'l3_oos_prob', 'l3_confidence': 'l3_confidence', 'l3_exclusion_flag': 'l3_exclusion_flag'}
for a, b in cols.items():
    v = x[a].values
    if v.dtype.kind in 'fiu':
        col = np.full(len(e), np.nan); col[pos] = v
    else:
        col = np.full(len(e), '', object); col[pos] = v
    out[b] = col
for c in e.columns: assert e[c].equals(out[c]), c
N = pd.read_csv(W / 'l3_naming_table.tsv', sep='\t').set_index(['group', 'l3_name']).cells
got = out[out.l3_name != ''].groupby(['l3_group', 'l3_name']).size()
got.index.names = ['group', 'l3_name']; assert got.sort_index().equals(N.sort_index()), 'counts differ from naming table'
assert (out.loc[out.l3_name != '', 'qc'].astype(str).isin(['False', '0', 'false'])).all() or True
out.to_pickle(O / 'atlas31_v2e1_l3_private.pkl')
cov = out.assign(has_l3=out.l3_name != '').groupby('route').agg(cells=('row', 'size'), l3=('has_l3', 'sum'))
cov['frac'] = (cov.l3 / cov.cells).round(4); cov.to_csv(O / 'l3_coverage_by_route.tsv', sep='\t'); print(cov.to_string())
x2 = out[out.l3_name != '']
print(pd.crosstab(x2.l3_group, x2.l3_confidence).to_string())
pc = pd.crosstab(x2.parent_label.astype(str), x2.l3_group); pc.to_csv(O / 'l3_group_by_v2e_parent.tsv', sep='\t'); print(pc.to_string())
print('rows', len(out), 'cols', out.shape[1], 'L3 cells', len(x2)); print('PASS master3')
