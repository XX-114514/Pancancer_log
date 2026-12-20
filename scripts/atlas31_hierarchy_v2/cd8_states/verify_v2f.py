import sys; sys.path.insert(0, '..')
"""v2f copy of verify_v2.py: only the CD8 parent-child check differs (cd8_rules.json parent_gate_change).
Overlay checks (plan 3): row uniqueness, frozen L2 untouched, parent-child conservation, every rejection traceable;
label support with source/patient hold-out counts; transitions from L2; author-label overlap with patient-bootstrap
intervals (exact synonym maps only, as in the first pass)."""
from common_v2 import *
from sklearn.metrics import precision_recall_fscore_support as prf
co = cohort(); o = pd.read_pickle('hierarchy_v2_private.pkl')
assert o.row.equals(co.row) and o.row.is_unique and len(o) == 2776289
assert (o.l2_label.astype(str) == co.l2_label.astype(str)).all()
f = o.fine_label.astype(str)
for k, p in CHILD_OF.items():
    m = f.str.startswith(k + '.')
    if k == 'CD8':   # v2f parent gate (cd8_rules.json): no passed TNK identity other than CD8_T; parent is TNK.CD8_T
        tp = o.TNK_tier.isin(['high', 'medium'])
        assert not (m & tp & (o.TNK_label != p)).any(), k
        assert (o.parent_label[m] == p).all(), k
    else:
        assert (o.TNK_label[m] == p).all(), k
assert not (o.qc & o.fine_tier.ne('qc')).any()
assert not (o.route_sensitive & o.fine_tier.isin(['high', 'medium'])).any()
assert o.fine_reason.notna().all()
for k in BR:
    m = o[f'{k}_tier'].notna()
    assert o.loc[m, f'{k}_reason'].notna().all()
    assert (o.loc[m & o[f'{k}_tier'].eq('parent'), f'{k}_reason'] != 'pass').all()
print('checks passed')
rs = pd.concat({k: o[f'{k}_reason'].value_counts() for k in BR}, axis=1).fillna(0).astype(int).T
rs.to_csv('reasons_v2.tsv', sep='\t'); print(rs.to_string())
rows = []
for (lab, tier), g in o[o.fine_tier.isin(['high', 'medium'])].groupby(['fine_label', 'fine_tier']):
    c = co.loc[g.index]
    rows.append([lab, tier, len(g), c.source.nunique(), c.patient_id.nunique(), c.oncotree_code.nunique(),
                 c.source.value_counts(normalize=True).iloc[0], (c.split == 'source').sum(), c.source[c.split == 'source'].nunique(),
                 (c.split == 'patient').sum(), c.patient_id[c.split == 'patient'].nunique()])
sup = pd.DataFrame(rows, columns='label tier cells sources patients cancers top_source hold_source_cells hold_sources hold_patient_cells hold_patients'.split())
sup.to_csv('label_support_v2.tsv', sep='\t', index=False)
print(sup.to_string(index=False))
pd.crosstab(o.l2_label, o.fine_label).to_csv('migration_v2.tsv', sep='\t')
pd.crosstab([o.route, o.fine_tier], o.fine_reason).to_csv('tier_by_route_v2.tsv', sep='\t')
mapped = {'Gran': {'neutrophils': 'Neutrophil', 'neutrophil': 'Neutrophil', 'mastcells': 'Mast', 'mast': 'Mast'},
          'Mural': {'pericytes': 'Pericyte', 'pericyte': 'Pericyte', 'smoothmusclecells': 'SMC', 'smc': 'SMC'},
          'DC': {'cdc1': 'cDC1', 'cdc2': 'cDC2', 'pdc': 'pDC', 'plasmacytoiddendriticcells': 'pDC'},
          'B': {'naiveb': 'Naive', 'naivebcells': 'Naive', 'memoryb': 'Memory', 'memorybcells': 'Memory', 'gcb': 'GC'}}
a = co.author_cell_type.astype('string').str.lower().str.replace('[^a-z0-9]', '', regex=True)
rng = np.random.default_rng(31); met = []
for k, lk in mapped.items():
    truth = a.map(lk)
    for split in ['source', 'patient']:
        keep = (co.split == split) & truth.notna() & o[f'{k}_label'].notna()
        if not keep.any(): continue
        y = truth[keep].values; pr = o.loc[keep, f'{k}_label'].astype(str).str.split('.').str[-1].values
        ok = o.loc[keep, f'{k}_tier'].isin(['high', 'medium']).values
        pr = np.where(ok, pr, 'rejected'); pid = co.patient_id[keep].astype(str).values; up = np.unique(pid)
        for name in sorted(set(y)):
            p, r, f1, s = prf(y, pr, labels=[name], zero_division=0)
            bs = []
            for _ in range(200):
                take = np.isin(pid, rng.choice(up, len(up)))
                bs.append(prf(y[take], pr[take], labels=[name], zero_division=0)[2][0])
            met.append([split, k, name, int(s[0]), int((pr == name).sum()), float((pr[y == name] == 'rejected').mean()), p[0], r[0], f1[0], *np.percentile(bs, [2.5, 97.5]), len(up)])
pd.DataFrame(met, columns='split branch name labeled predicted reject_rate precision recall f1 f1_lo f1_hi patients'.split()).to_csv('author_overlap_v2.tsv', sep='\t', index=False)
print(pd.read_csv('author_overlap_v2.tsv', sep='\t').round(3).to_string(index=False))
print('PASS verify_v2')
