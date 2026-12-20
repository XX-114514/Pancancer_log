"""v2e1 (ADR-0007 A1/A2): v2e main table plus v2f continuous CD8score.* and TNKstate.* columns. Label columns untouched.
A2: max single-source share of the CD8 clusters chosen in v2f (selection failure record)."""
import numpy as np, pandas as pd
from pathlib import Path
R = Path('<PANCANCER_DATA4>'); H = R / 'atlas31_hierarchy_v2_20261220'; O = H / 'v2e1'
e = pd.read_pickle(H / 'v2e/hierarchy_v2_private.pkl'); f = pd.read_pickle(H / 'cd8_states/hierarchy_v2_private.pkl')
assert len(e) == len(f) == 2776289 and np.array_equal(e.row.values, f.row.values) and e.row.is_unique
new = [c for c in f.columns if c.startswith(('CD8score.', 'TNKstate.'))]; assert len(new) == 17
out = e.copy()
for c in new: out[c] = f[c].values
for c in e.columns:
    a, b = e[c], out[c]
    assert (a.equals(b)), c
miss = out.groupby('route')[new].apply(lambda d: d.isna().mean()).round(4)
miss.to_csv(O / 'v2e1_new_column_missing_by_route.tsv', sep='\t')
out.to_pickle(O / 'hierarchy_v2e1_private.pkl')
print('rows', len(out), 'cols', out.shape[1], 'new', len(new)); print(miss.iloc[:, [0, 7, 10]].to_string())
# A2
co = pd.read_pickle(R / 'atlas31_hierarchy_20261220/screen/cohort.pkl').set_index('row')
src = co.source.reindex(f.row.values).astype(str).values
m = f.CD8_cluster.notna().values & (f.CD8_cluster.astype(str).values != '') & (f.CD8_cluster.astype(str).values != 'nan')
d = pd.DataFrame({'cluster': f.CD8_cluster.values[m], 'label': f.CD8_label.astype(str).values[m], 'src': src[m]})
t = d.groupby('cluster').agg(cells=('src', 'size'), n_sources=('src', 'nunique'),
                             max_single_source_share=('src', lambda s: s.value_counts(normalize=True).iloc[0]),
                             top_label=('label', lambda s: s.value_counts().index[0])).sort_values('max_single_source_share', ascending=False)
t.round(3).to_csv(O / 'v2f_cd8_cluster_source_share.tsv', sep='\t'); print(t.round(3).to_string())
print('PASS v2e1')
