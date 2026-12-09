#!/usr/bin/env python
"""Reconcile the cell sets of integration_v2.zarr and tme_v1.zarr. Aggregate output only (no cell rows).
args: integration_v2.zarr tme_v1.zarr malignancy_v1_dir out_dir"""
import sys, os, glob, json
import numpy as np, pandas as pd, zarr
A, B, MALDIR, OUT = sys.argv[1:5]; os.makedirs(OUT, exist_ok=True)
def col(obs, k):
    a = obs[k]
    if hasattr(a, 'keys') and 'codes' in a:
        cats = a['categories'][:].astype(str); codes = a['codes'][:]
        return pd.Categorical.from_codes(codes, cats) if (codes >= 0).all() else pd.Series(np.where(codes >= 0, cats[np.clip(codes, 0, None)], 'NA'))
    return a[:].astype(str)
ga, gb = zarr.open(A, mode='r')['obs'], zarr.open(B, mode='r')['obs']
a = pd.DataFrame({k: np.asarray(col(ga, k)) for k in ['cell_id', 'source', 'sample_id', 'unit_id']})
b = pd.DataFrame({k: np.asarray(col(gb, k)) for k in ['cell_id', 'source', 'malignancy_call', 'scope_excluded', 'tme_flag', 'covarnet_v1_include', 'compartment'] if k in gb})
print('integration_v2', len(a), 'unique ids', a.cell_id.nunique(), '| tme_v1', len(b), 'unique ids', b.cell_id.nunique(), flush=True)
calls = []
for f in sorted(glob.glob(os.path.join(MALDIR, '*.tsv.gz'))):
    calls.append(pd.read_csv(f, sep='\t', usecols=['cell_id', 'malignancy_call', 'malignancy_rule'], dtype=str))
calls = pd.concat(calls, ignore_index=True)
print('malignancy_v1 rows', len(calls), 'unique ids', calls.cell_id.nunique(), flush=True)
dup_calls = int(calls.cell_id.duplicated().sum())
calls = calls.drop_duplicates('cell_id').set_index('cell_id')
a['in_tme_v1'] = a.cell_id.isin(set(b.cell_id))
a['malignancy_call'] = calls.malignancy_call.reindex(a.cell_id).fillna('no_malignancy_v1_row').to_numpy()
a['malignancy_rule'] = calls.malignancy_rule.reindex(a.cell_id).fillna('NA').to_numpy()
only_b = b[~b.cell_id.isin(set(a.cell_id))]
only_a = a[~a.in_tme_v1]
t1 = pd.crosstab(a.malignancy_call, a.in_tme_v1.map({True: 'in_tme_v1', False: 'integration_v2_only'}), margins=True)
t1.to_csv(os.path.join(OUT, 'call_by_membership.tsv'), sep='\t')
t2 = pd.crosstab(only_a.source, only_a.malignancy_call, margins=True)
t2.to_csv(os.path.join(OUT, 'integration_v2_only_by_source_and_call.tsv'), sep='\t')
whole = a.groupby('source').in_tme_v1.agg(['size', 'sum']); whole.columns = ['cells_integration_v2', 'cells_in_tme_v1']
whole['source_absent_from_tme_v1'] = whole.cells_in_tme_v1 == 0
whole.to_csv(os.path.join(OUT, 'source_membership.tsv'), sep='\t')
# samples wholly absent from tme_v1 inside sources that are otherwise present
smp = a.groupby(['source', 'sample_id']).in_tme_v1.agg(['size', 'sum']).reset_index(); smp.columns = ['source', 'sample_id', 'cells', 'in_tme_v1']
absent_smp = smp[(smp.in_tme_v1 == 0) & ~smp.source.isin(whole.index[whole.source_absent_from_tme_v1])]
absent_smp.groupby('source').agg(samples=('sample_id', 'size'), cells=('cells', 'sum')).to_csv(os.path.join(OUT, 'samples_absent_from_tme_v1.tsv'), sep='\t')
absent_src = set(whole.index[whole.source_absent_from_tme_v1]); absent_key = set(map(tuple, absent_smp[['source', 'sample_id']].to_numpy()))
grp = np.where(only_a.source.isin(absent_src), 'whole_source_absent',
      np.where([(s, x) in absent_key for s, x in zip(only_a.source, only_a.sample_id)], 'whole_sample_absent',
      np.where(only_a.malignancy_call == 'malignant', 'malignant_call', 'other')))
only_a = only_a.assign(reason=grp)
t3 = pd.crosstab(only_a.reason, only_a.malignancy_call, margins=True); t3.to_csv(os.path.join(OUT, 'integration_v2_only_reason_by_call.tsv'), sep='\t')
oth = only_a[only_a.reason == 'other']
t4 = oth.groupby(['source', 'malignancy_call', 'malignancy_rule']).size().rename('cells').reset_index().sort_values('cells', ascending=False)
t4.to_csv(os.path.join(OUT, 'unexplained_other_by_source_call_rule.tsv'), sep='\t', index=False)
mal_in_b = a[a.in_tme_v1 & (a.malignancy_call == 'malignant')]
info = dict(integration_v2=len(a), tme_v1=len(b), difference=len(a) - len(b), integration_v2_only=int(len(only_a)), tme_v1_only=int(len(only_b)),
            duplicate_ids_integration_v2=int(a.cell_id.duplicated().sum()), duplicate_ids_tme_v1=int(b.cell_id.duplicated().sum()),
            duplicate_ids_malignancy_v1=dup_calls, malignancy_v1_rows_not_in_integration_v2=int((~calls.index.isin(set(a.cell_id))).sum()),
            reasons=only_a.reason.value_counts().to_dict(), malignant_called_cells_inside_tme_v1=int(len(mal_in_b)),
            malignant_inside_tme_v1_by_source=mal_in_b.source.value_counts().head(20).to_dict(),
            tme_v1_obs_flags={k: b[k].value_counts().head(8).to_dict() for k in b.columns if k not in ('cell_id', 'source')})
json.dump(info, open(os.path.join(OUT, 'reconcile_summary.json'), 'w'), indent=1, default=str)
print(json.dumps(info, indent=1, default=str)); print(t3.to_string()); print(t4.head(40).to_string(index=False))
