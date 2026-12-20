"""v2e = v2d with the DC pilot (dc_pilot/, run3) backfilled into the DC columns, then the final hierarchical label
recomputed with the v2d rule (unchanged code below). Only the rows in v2d DC clusters 0 and 3 change.
Pilot reasons kept: mono_overlap, mac_overlap, weak_cell_evidence, weak_vote; parent cells whose pilot subcluster was
not tested (too few paired patients) get reason untested_cluster. New columns: DC_pilot_decision, DC_mreg_origin."""
import sys; sys.path.insert(0, '..')
from common_v2 import *
PARENT = {k: (v if k in CHILD_OF or k == 'TNK' else v + '.' + k) for k, v in PARENT.items()}
co = cohort(); n = len(co)
over = pd.read_pickle('../v2d/hierarchy_v2_private.pkl')
dc = pd.read_pickle('../dc_pilot/dc_pilot_private.pkl')
assert (over.row.values[dc.index] == dc.row.values).all()
before = over[['DC_label', 'DC_tier', 'DC_reason', 'fine_label', 'fine_tier']].copy()
reason = dc.dc_reason.values.astype(object)
pp = (reason == 'pass') & (dc.dc_tier.values == 'parent')
reason[pp] = np.where(dc.dc_decision.values[pp] == 'untested', 'untested_cluster', 'unnamed_cluster')
ix = over.index[dc.index]
over.loc[ix, 'DC_label'] = dc.dc_label.values
over.loc[ix, 'DC_tier'] = dc.dc_tier.values
over.loc[ix, 'DC_reason'] = reason
over['DC_pilot_decision'] = None; over.loc[ix, 'DC_pilot_decision'] = dc.dc_decision.values
over['DC_mreg_origin'] = None; over.loc[ix, 'DC_mreg_origin'] = dc.mreg_origin.values
qc = over.qc.values
# ---- final hierarchical label: identical to adjudicate_v2d.py ----
lab = pd.DataFrame({k: over[f'{k}_label'] for k in BR}); tr = pd.DataFrame({k: over[f'{k}_tier'] for k in BR})
ok = tr.isin(['high', 'medium'])
for c in CHILD_OF:
    ok.loc[ok[c], 'TNK'] = False
cnt = ok.sum(1).values
first = ok.values.argmax(1)
fine = np.where(cnt == 1, lab.values[np.arange(n), first], None)
ftier = np.where(cnt == 1, tr.values[np.arange(n), first], 'parent')
memb = pd.DataFrame({k: over[f'{k}_label'].notna() for k in BR if k not in CHILD_OF and k != 'TNK'})
one = memb.sum(1).values == 1
parent = np.where(over.TNK_tier.isin(['high', 'medium']), over.TNK_label,
                  np.where(one, np.array([PARENT[k] for k in memb.columns])[memb.values.argmax(1)], over.route.astype(str)))
fine = np.where(cnt == 1, fine, parent)
freason = np.select([qc, cnt > 1, cnt == 1], ['qc', 'branch_conflict', 'pass'], 'insufficient_evidence')
fine = np.where(qc, 'QC', fine)
over['parent_label'] = parent; over['fine_label'] = fine; over['fine_tier'] = np.where(qc, 'qc', ftier); over['fine_reason'] = freason
mnames = np.load(C / 'screen/marker_names.npy'); mav = np.load(C / 'screen/marker_availability.npy'); units = co.unit.values
br_of = np.where(cnt == 1, np.array(BR)[first], None)
amf = np.full(n, np.nan)
for k in BR:
    gi = np.isin(mnames, sum(PANELS[k].values(), []))
    m = br_of == k
    amf[m] = mav[units[m]][:, gi].mean(1)
over['available_marker_fraction'] = amf
# ---- checks specific to the backfill ----
assert over.row.is_unique and len(over) == 2776289
changed = (before.fine_label.astype(str) != over.fine_label.astype(str))
outside = np.ones(n, bool); outside[dc.index] = False
assert not changed[outside].any(), 'rows outside the DC pilot scope changed'
assert (over.parent_label.isin(['QC']).sum() == 0)
over.to_pickle('hierarchy_v2_private.pkl')
t = pd.crosstab(before.fine_label.astype(str) + '|' + before.fine_tier.astype(str), over.fine_label.astype(str) + '|' + over.fine_tier.astype(str))
t = t.loc[t.index.str.contains('DC|Myeloid'), t.columns.str.contains('DC|Myeloid')]
t = t.loc[t.sum(1) > 0, t.sum(0) > 0]; t.to_csv('v2d_to_v2e_dc.tsv', sep='\t'); print(t.to_string())
print('changed rows', int(changed.sum()))
print(pd.crosstab(over.route, over.fine_tier))
print('PASS backfill_dc')
