"""atlas31 L3 downstream input layer: unit x L3-node composition, keyed by (group, l3_cluster).

Nodes are keyed by cluster id, not by name, so a later renaming of L3 labels does not invalidate this matrix;
the current name is carried as a column of the node table only.

Writes to <W>/compose/:
  nodes.tsv              one row per node: group, l3_cluster, l3_name, flagged, cells, sources, patients
  unit_meta.tsv          one row per unit: source, oncotree, patient, treatment, site, cells per sub-lineage
  freq_parent.tsv.gz     node frequency within its own sub-lineage (denominator = that unit's cells in the group)
  freq_global.tsv.gz     node frequency over all L3-labelled cells of the unit
  coverage.tsv           per sub-lineage: units above 20 / 50 cells, patients, sources, oncotree codes
No per-cell rows and no patient identifiers leave the server through this script's printed summaries.
"""
from pathlib import Path
import numpy as np
import pandas as pd

R = Path('<PANCANCER_DATA4>')
MASTER = R / 'atlas31_l3_v1_1_20261220/atlas31_v2e1_l3_v1_1_private.pkl'
JOIN = R / 'atlas31_l2_fine_20261219/tissue_join_private.tsv.gz'
OUT = R / 'atlas31_l3_figures_20261220/compose'
GROUPS = ['CD4T', 'CD8T', 'NKILC', 'MonoMac', 'DC', 'Gran', 'B', 'Plasma', 'FibMural', 'EC']
OUT.mkdir(parents=True, exist_ok=True)

_raw = pd.read_pickle(MASTER)
_cols = ['row', 'l3_group', 'l3_cluster', 'l3_name_v1_1', 'l3_confidence', 'l3_review_flag', 'l3_main_analysis',
         'l3_lineage'] + (['l3_lineage_r1'] if 'l3_lineage_r1' in _raw.columns else [])
m = _raw[_cols].rename(columns={'l3_name_v1_1': 'l3_name'})
del _raw
# ADR-0008 section 5 (revision_1): CD4/CD8 comes from l3_lineage_r1, where UMI counts win over the v2e parent call,
# because the v2e CD4/CD8 panels are confounded (naive CD8 scores on the CD4 panel, effector CD4 on the CD8 panel).
# l3_lineage is kept only for the v1.1-vs-r1 comparison.
if 'l3_lineage_r1' not in m.columns:  # before the column was folded into the main table it lived in a side table
    r1 = pd.read_pickle(R / 'atlas31_l3_v1_1_20261220/l3_lineage_r1_private.pkl')
    assert set(r1.columns) == {'row', 'l3_lineage_r1'} and r1.row.is_unique
    m = m.merge(r1, on='row', how='left')
assert m.loc[m.l3_group.isin(['CD4T', 'CD8T']), 'l3_lineage_r1'].notna().all(), 'CD4T/CD8T cell without r1 lineage'
m = m[m.l3_name != ''].copy()
# ADR-0008 section 3: the main composition matrix drops doublet_like and unresolved cells from numerator AND
# denominator; they are written to a separate sensitivity matrix. singlesource labels stay, marked in nodes.tsv.
m['l3_main_analysis'] = m.l3_main_analysis.astype(bool)
off = m[~m.l3_main_analysis].copy()
print('cells dropped by l3_main_analysis == False:', len(off), 'labels:', off.l3_name.nunique())
m = m[m.l3_main_analysis]
m['l3_cluster'] = m.l3_cluster.astype(int)
j = pd.read_csv(JOIN, sep='\t', dtype=str,
                usecols=['row', 'source', 'sample_id', 'patient_id', 'oncotree_code', 'sampling_site', 'treatment_status'])
j['row'] = j.row.astype(int)
x = m.merge(j, on='row', how='left')
print('L3 cells', len(x), 'with unit metadata', int(x.sample_id.notna().sum()))
x = x[x.sample_id.notna() & x.patient_id.notna()].copy()
x['unit'] = x.source + '|' + x.sample_id
x['node'] = x.l3_group + ':' + x.l3_cluster.astype(str)

nodes = (x.groupby(['l3_group', 'l3_cluster'])
         .agg(l3_name=('l3_name', lambda s: s.mode().iat[0]), cells=('row', 'size'),
              sources=('source', 'nunique'), patients=('patient_id', 'nunique'),
              high_conf_frac=('l3_confidence', lambda s: round((s == 'high').mean(), 3)),
              review_flag=('l3_review_flag', lambda s: s.mode().iat[0])).reset_index())
nodes['node'] = nodes.l3_group + ':' + nodes.l3_cluster.astype(str)
nodes['flagged'] = nodes.review_flag != ''  # singlesource only, by construction
nodes.to_csv(OUT / 'nodes.tsv', sep='\t', index=False)

cnt = x.pivot_table(index='unit', columns='node', values='row', aggfunc='size', fill_value=0)
cnt = cnt.reindex(columns=nodes.node.values, fill_value=0)
grp = x.pivot_table(index='unit', columns='l3_group', values='row', aggfunc='size', fill_value=0).reindex(
    columns=GROUPS, fill_value=0)
meta = (x.groupby('unit').agg(source=('source', 'first'), patient=('patient_id', 'first'),
                             oncotree=('oncotree_code', 'first'), site=('sampling_site', 'first'),
                             treatment=('treatment_status', 'first'), cells=('row', 'size')))
for c in ('source', 'patient', 'oncotree'):
    assert x.groupby('unit')[{'source': 'source', 'patient': 'patient_id', 'oncotree': 'oncotree_code'}[c]].nunique().max() == 1, c
meta = meta.join(grp)
meta.to_csv(OUT / 'unit_meta.tsv', sep='\t')

den_parent = grp.reindex(columns=nodes.l3_group.values).values
fp = np.divide(cnt.values, den_parent, out=np.zeros(cnt.shape), where=den_parent > 0)
pd.DataFrame(fp, index=cnt.index, columns=cnt.columns).round(6).to_csv(OUT / 'freq_parent.tsv.gz', sep='\t')
fg = cnt.values / meta.cells.values[:, None]
pd.DataFrame(fg, index=cnt.index, columns=cnt.columns).round(6).to_csv(OUT / 'freq_global.tsv.gz', sep='\t')
cnt.to_csv(OUT / 'counts.tsv.gz', sep='\t')

# CD4/CD8 ratio by l3_lineage (ADR-0008 section 2): unresolved reported on its own, never split across CD4/CD8.
lin = x[x.l3_group.isin(['CD4T', 'CD8T'])]
lr = lin.pivot_table(index='unit', columns='l3_lineage_r1', values='row', aggfunc='size', fill_value=0)
lr.to_csv(OUT / 'unit_cd4_cd8_lineage.tsv', sep='\t')  # denominator: cells with unit metadata, after ADR-0008 exclusion
print('CD4/CD8 by l3_lineage_r1 (cells):', lin.l3_lineage_r1.value_counts().to_dict())
print('v1.1 vs r1 disagreement among these cells:', int((lin.l3_lineage != lin.l3_lineage_r1).sum()))
pd.crosstab(lin.l3_lineage, lin.l3_lineage_r1).to_csv(OUT / 'lineage_v11_vs_r1.tsv', sep='\t')

cov = []
for g in GROUPS:
    s = grp[g]
    for thr in (20, 50):
        u = s.index[s >= thr]
        mm = meta.loc[u]
        cov.append(dict(group=g, threshold=thr, units=len(u), patients=mm.patient.nunique(),
                        sources=mm.source.nunique(), oncotree=mm.oncotree.nunique(),
                        nodes=int(nodes[nodes.l3_group == g].shape[0]),
                        units_untreated=int((mm.treatment == 'untreated_or_pretreatment').sum()),
                        units_treated=int((mm.treatment == 'on_or_after_treatment').sum())))
C = pd.DataFrame(cov)
C.to_csv(OUT / 'coverage.tsv', sep='\t', index=False)
allten = (grp >= 20).all(1).sum(), (grp >= 50).all(1).sum()
five = (grp[['CD4T', 'CD8T', 'MonoMac', 'B', 'FibMural']] >= 20).all(1).sum()
print(C.to_string(index=False))
print('units', len(meta), 'patients', meta.patient.nunique(), 'sources', meta.source.nunique(),
      'oncotree', meta.oncotree.nunique(), 'nodes', len(nodes), 'flagged nodes', int(nodes.flagged.sum()))
print('units with >=20 cells in all 10 groups', allten[0], '; >=50:', allten[1], '; >=20 in five main groups', five)
print('PASS compose')
