"""atlas31 L3 v1.1 revision_1 (post hoc, ADR-0008 section 5): per-cell lineage where UMI counts override the v2e parent.
Order: counts (ADR-0007 E2 thresholds, zero requires measured) > v2e parent > cluster default. Writes a sidecar
(row, l3_lineage_r1) instead of a second 2.3 GB main table; l3_lineage (v1.1) is unchanged."""
import numpy as np, pandas as pd, scipy.sparse as sp, json
from pathlib import Path
R = Path('<PANCANCER_DATA4>'); L = R / 'atlas31_l3_mainstream_20261220'; O = R / 'atlas31_l3_v1_1_20261220'
M = pd.read_pickle(O / 'atlas31_v2e1_l3_v1_1_private.pkl')[['row', 'parent_label', 'l3_group', 'l3_name_v1_1', 'l3_lineage']].set_index('row')
out = []
for g, default, special in [('CD4T', 'CD4', {'T_CD8like_ZNF683': 'CD8'}), ('CD8T', 'CD8', {'T_Tn_Tcm_CCR7': 'unresolved'})]:
    c = pd.read_pickle(L / g / 'l3_cells_private.pkl'); o = pd.read_pickle(L / g / 'obs.pkl')
    X = sp.load_npz(L / g / 'counts_markers.npz').tocsc(); gn = list(np.load(L / g / 'marker_genes.npy', allow_pickle=True))
    mm = np.load(L / g / 'marker_measured.npz', allow_pickle=True); meas = np.asarray(mm['measured']); units = mm['units'].astype(str)
    if meas.shape == (len(gn), len(units)): meas = meas.T
    ui = pd.Index(units).get_indexer(o.unit.astype(str).values); assert (ui >= 0).all()
    cnt = lambda ge: np.asarray(X[:, gn.index(ge)].todense()).ravel(); ms = lambda ge: meas[ui, gn.index(ge)].astype(bool)
    cd4p = (cnt('CD4') >= 2) | (cnt('FOXP3') >= 2); cd8p = (cnt('CD8A') >= 2) | (cnt('CD8B') >= 2)
    cd4z = (cnt('CD4') == 0) & ms('CD4') & (cnt('FOXP3') == 0) & ms('FOXP3'); cd8z = (cnt('CD8A') == 0) & ms('CD8A') & (cnt('CD8B') == 0) & ms('CD8B')
    m = M.reindex(c.row.values); p = m.parent_label.astype(str).values
    v = np.array([special.get(n, default) for n in m.l3_name_v1_1.values], object); b = np.full(len(c), 'cluster_default', object)
    for sel, lab, bs in [(p == 'TNK.CD4_T', 'CD4', 'v2e_parent'), (p == 'TNK.CD8_T', 'CD8', 'v2e_parent'), (cd4p & cd8z, 'CD4', 'counts'), (cd8p & cd4z, 'CD8', 'counts')]:
        v[sel] = lab; b[sel] = bs
    out.append(pd.DataFrame({'row': c.row.values, 'group': g, 'l3_name_v1_1': m.l3_name_v1_1.values, 'l3_lineage': m.l3_lineage.values, 'l3_lineage_r1': v, 'basis_r1': b}))
S = pd.concat(out, ignore_index=True); assert S.row.is_unique
t = M[M.l3_group.isin(['CD4T', 'CD8T'])]; assert set(S.row) == set(t.index)
assert (S.l3_lineage.values == t.l3_lineage.reindex(S.row).values).all()
chg = S.l3_lineage != S.l3_lineage_r1
assert (S.basis_r1[chg] == 'counts').all(), 'only count-based changes allowed'
S[['row', 'l3_lineage_r1']].to_pickle(O / 'l3_lineage_r1_private.pkl')
S.groupby(['group', 'l3_name_v1_1', 'l3_lineage_r1']).size().unstack(fill_value=0).to_csv(O / 'l3_lineage_r1_by_name.tsv', sep='\t')
tr = pd.crosstab([S.group, S.l3_lineage], S.l3_lineage_r1); tr.to_csv(O / 'l3_lineage_v11_vs_r1.tsv', sep='\t')
summ = {'changed_cells': int(chg.sum()), 'r1_total': S.l3_lineage_r1.value_counts().to_dict(),
        'r1_by_group': {f'{a}|{b}': int(n) for (a, b), n in S.groupby(['group', 'l3_lineage_r1']).size().items()}}
json.dump(summ, open(O / 'summary_r1.json', 'w'), indent=1); print(json.dumps(summ, indent=1)); print(tr.to_string())
print(pd.read_csv(O / 'l3_lineage_r1_by_name.tsv', sep='\t').query("l3_name_v1_1 in ['T_Tn_Tcm_CCR7','T_CD8like_ZNF683','CD4_Tn_TCF7','CD4_TfhTh1_IFNG','CD4_Temra_CX3CR1']").to_string())
print('PASS r1')
