"""Gene identity layer report (plan section 1.1-1.2), aggregate tables only.
Control 1: fixed cells, original L0 anchor list, synonym-corrected columns (identity_changed).
Control 1b: same plus measured-column mask (anchor_changed).
Control 2: fixed routing, branch HVG re-selected on the corrected space vs the L2 hvg3000 list.
Control 3: L1 decision replay with corrected marker calls (route.py output), routes frozen otherwise."""
from common_v2 import *
from collections import Counter, defaultdict
co = cohort()
n = len(co)
meta = pd.read_pickle(R / 'meta.pkl')
orig = meta.marker.values[co.row.values].astype(int)
new = co.anchor_new.values.astype(int)
z = np.load(C / 'decision_sensitivity.npy')
assert len(z) == n and np.array_equal(z[:, 0], co.l1_label.values)
src = co.source.astype(str).values
# per-source UMI identity audit from the per-unit cache (all base cells of each unit)
usrc = co.groupby('unit').source.first().astype(str)
aud = defaultdict(Counter); hv = defaultdict(lambda: np.zeros(3))
for i in range(1139):
    with np.load(C / f'cache/{i}.npz') as f:
        s = json.loads(str(f['stats']))
    if i not in usrc.index: continue
    aud[usrc[i]].update(s['audit'])
    for k, cells, comp, changed, delta in s['changes']:
        hv[(usrc[i], k)] += [cells, changed, delta]
A = pd.DataFrame(aud).T.fillna(0)
A = A.div(A.sum(1), axis=0)
A.columns = ['umi_frac_' + c for c in A.columns]
H = pd.DataFrame([[s, k, *v] for (s, k), v in hv.items()], columns=['source', 'comp', 'cells', 'hvg_changed_cells', 'abs_delta'])
H['comp'] = H.comp.map(dict(enumerate(['Myeloid', 'TNK', 'BPlasma', 'Stroma'])))
H['hvg_changed_frac'] = H.hvg_changed_cells / H.cells
routes = np.array(['TNK', 'BPlasma', 'Myeloid', 'Stroma', 'Tissue', 'Rare', 'Pending'])
t = pd.DataFrame(dict(source=src, patient=co.patient_id.astype(str).values,
                      anchor_gain=(orig < 0) & (new >= 0), anchor_loss=(orig >= 0) & (new < 0),
                      anchor_switch=(orig >= 0) & (new >= 0) & (orig != new),
                      control1_identity_changed=co.identity_changed.values, control1b_mask_changed=co.anchor_changed.values,
                      l1_changed=z[:, 0] != z[:, 2], unknown_before=z[:, 0] == 21, unknown_after=z[:, 2] == 21,
                      route_migrated=z[:, 3] != z[:, 5]))
per = t.groupby('source').agg(cells=('patient', 'size'), patients=('patient', 'nunique'),
      **{c: (c, 'sum') for c in t.columns if c not in ('source', 'patient')})
# patient composition change across the 4 main routes + other, before vs after replay
comp = []
for (s, p), g in t.assign(b=routes[z[:, 3]], a=routes[z[:, 5]]).groupby(['source', 'patient']):
    if p in ('nan', 'None'): continue
    b = g.b.value_counts(normalize=True); a = g.a.value_counts(normalize=True)
    comp.append([s, b.subtract(a, fill_value=0).abs().max()])
comp = pd.DataFrame(comp, columns=['source', 'd']).groupby('source').d.agg(patient_prop_change_median='median', patient_prop_change_max='max')
per = per.join(comp).join(A)
per.to_csv('identity_by_source.tsv', sep='\t')
H.to_csv('identity_hvg_control1.tsv', sep='\t', index=False)
# control 2: re-selected branch HVG vs old per-compartment hvg3000
old = {c: set(np.load(L / c / 'hvg3000.npy').astype(str)) for c in ['Myeloid', 'TNK', 'BPlasma', 'Stroma']}
comp_of = {'DC': 'Myeloid', 'Mono': 'Myeloid', 'Mac': 'Myeloid', 'Gran': 'Myeloid', 'TNK': 'TNK', 'CD4': 'TNK', 'CD8': 'TNK',
           'NK': 'TNK', 'B': 'BPlasma', 'Plasma': 'BPlasma', 'Fib': 'Stroma', 'EC': 'Stroma', 'Mural': 'Stroma'}
c2 = []
for k in BR:
    r = pd.read_csv(C / k / 'rank.tsv', sep='\t')
    for m in (2000, 3000, 4000):
        h = set(r.symbol.values[:m]); o = old[comp_of[k]]
        c2.append([k, m, len(h), len(h & o), len(h & o) / len(h | o)])
pd.DataFrame(c2, columns=['branch', 'n_hvg', 'selected', 'shared_with_l2_hvg3000', 'jaccard']).to_csv('identity_hvg_control2.tsv', sep='\t', index=False)
# control 3 cross tables
pd.crosstab(pd.Series(routes[z[:, 3]], name='route_before'), pd.Series(routes[z[:, 5]], name='route_after')).to_csv('identity_route_control3.tsv', sep='\t')
au = json.load(open(C / 'audit.json'))
pd.Series(au['excluded'], name='umi').sort_values(ascending=False).rename_axis('unresolved_model_or_panel_feature').to_csv('identity_unresolved_features.tsv', sep='\t')
pd.Series(au['umi'], name='umi').to_frame().assign(frac=lambda d: d.umi / d.umi.sum()).to_csv('identity_umi_audit.tsv', sep='\t')
# cohort accounting incl. routes not used for training
tj = pd.read_csv(L / 'tissue_join_private.tsv.gz', sep='\t', usecols=['route', 'source', 'patient_id'], dtype={'patient_id': str})
acc = tj.groupby('route').agg(cells=('source', 'size'), sources=('source', 'nunique'), patients=('patient_id', 'nunique'))
acc.to_csv('cohort_accounting.tsv', sep='\t')
pid = tj.patient_id.dropna()
scoped = pid.str.contains(':').mean()
print('patient ids source-scoped fraction', round(scoped, 4), '; cross-source duplicates detectable by id:', int((tj.dropna().groupby('patient_id').source.nunique() > 1).sum()))
print(acc)
print('totals', per[['cells', 'anchor_gain', 'anchor_loss', 'anchor_switch', 'control1_identity_changed', 'control1b_mask_changed', 'l1_changed', 'unknown_before', 'unknown_after', 'route_migrated']].sum().to_dict())
print('PASS identity_report')
