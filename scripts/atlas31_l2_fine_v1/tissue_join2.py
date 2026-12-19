"""v3.1 cell -> integration_v2 cell_id: same unit_id, then exact last-field match, else unique barcode-core
match inside the unit (core = first run of >=10 nt [ACGTN] to the end, or inDrop 'bc' code). Then attach
integration_v2 obs (oncotree, patient, site, treatment, author label) and Annotation-1 joint malignancy evidence."""
from base2 import *
import zarr, re
offset = np.load(O / 'offset.npy')
z = zarr.open(str(W.parent / 'from_WEHI_20261107/zarr/integration_v2.zarr'), mode='r')
def col(k):
    g = z['obs'][k]
    if hasattr(g, 'keys'):
        cats = np.asarray(g['categories'][:], dtype=object); codes = g['codes'][:]
        v = cats[codes]; v[codes < 0] = None; return v
    return g[:]
keys = ['cell_id', 'unit_id', 'origin_cell_name', 'patient_id', 'sample_id', 'oncotree_code', 'sampling_site', 'treatment_status', 'author_cell_type']
o = pd.DataFrame({k: col(k) for k in keys})
print('integration_v2 rows', len(o), flush=True)
pat = re.compile(r'([ACGTN]{10,}.*|bc[A-Z]{4,}.*)$')
def last(x): return x.rsplit('|', 1)[-1]
def core(x):
    m = pat.search(x); return m.group(1) if m else x
groups = {u: g for u, g in o.groupby('unit_id', sort=False)}
match = np.full(offset[-1], None, dtype=object); how = np.zeros(offset[-1], np.int8)
units_hit = 0
for i in range(len(a)):
    q = pd.read_csv(path(i) / 'qc.tsv.gz', sep='\t', usecols=['cell', 'base'], dtype=str)
    q = q[q.base.eq('True')]; lo = offset[i]
    g = groups.get(a.unit_id[i])
    if g is None: continue
    units_hit += 1
    ol = g.origin_cell_name.astype(str).map(last).values; ids = g.cell_id.values
    d1 = pd.Series(ids, index=ol); d1 = d1[~d1.index.duplicated(keep=False)]
    vl = q.cell.map(last).values
    m1 = d1.reindex(vl).values
    oc = pd.Series(ol).map(core).values
    d2 = pd.Series(ids, index=oc); d2 = d2[~d2.index.duplicated(keep=False)]
    vc = pd.Series(vl).map(core).values
    m2 = d2.reindex(vc).values
    m = np.where(pd.notna(m1), m1, m2)
    match[lo:lo + len(q)] = m
    how[lo:lo + len(q)] = np.where(pd.notna(m1), 1, np.where(pd.notna(m2), 2, 0))
print('units with integration_v2 counterpart', units_hit, 'of', len(a), flush=True)
dup = pd.Series(match[pd.notna(match)]).duplicated(keep=False)
print('matched', pd.notna(match).sum(), 'duplicate targets', int(dup.sum()), flush=True)
J = W.parent / 'from_WEHI_20261107/joint_1797479227'
jt = pd.concat([pd.read_csv(f, sep='\t', dtype=str, usecols=lambda c: c in {'cell_id', 'malignancy_call', 'malignancy_rule', 'scATOMIC_tumour', 'cnv_call', 'cell_cnv', 'label_major', 'class8', 'review'})
                for f in sorted(J.glob('GSE*.tsv.gz'))], ignore_index=True).drop_duplicates('cell_id').set_index('cell_id')
print('joint rows', len(jt), flush=True)
r = pd.read_csv(PILOT / 'routing_private.tsv.gz', sep='\t', usecols=['row', 'route', 'l1_label'])
out = pd.DataFrame(dict(row=r.row, route=r.route, l1_label=r.l1_label, v2_cell_id=match, match_rule=how))
out = out.join(o.set_index('cell_id').drop(columns=['unit_id', 'origin_cell_name']), on='v2_cell_id').join(jt, on='v2_cell_id')
out['source'] = sources[batch[meta_unit]] if False else sources[batch[pd.read_pickle(O / 'meta.pkl').unit.values]]
out.to_csv(W / 'tissue_join_private.tsv.gz', sep='\t', index=False)
names = ['T', 'NK', 'B', 'Plasma', 'Monocyte', 'Macrophage', 'DC', 'pDC', 'Neutrophil', 'Mast', 'Endothelial', 'Fibroblast', 'Pericyte_SMC', 'Epithelial', 'Melanocytic', 'Glial', 'Neuroendocrine', 'Hepatocyte', 'Mesothelial', 'Erythroid', 'Platelet', 'Unknown']
out['l1'] = np.array(names)[out.l1_label.values]
print(out.groupby('route').v2_cell_id.apply(lambda x: x.notna().mean()).round(3).to_string())
t = out[out.route == 'Tissue']
s = t.groupby('source').agg(cells=('row', 'size'), matched=('v2_cell_id', lambda x: x.notna().mean()), with_call=('malignancy_call', lambda x: x.notna().mean()))
s.sort_values('cells', ascending=False).round(3).to_csv(W / 'tissue_source_coverage.tsv', sep='\t'); print(s.sort_values('cells', ascending=False).round(3).to_string())
print(pd.crosstab(t.l1, t.malignancy_call.fillna('NA'), margins=True).to_string())
oc = pd.crosstab(t.oncotree_code.fillna('NA'), t.malignancy_call.fillna('NA'), margins=True)
oc.to_csv(W / 'tissue_oncotree_by_malignancy.tsv', sep='\t'); print(oc.to_string())
print(pd.crosstab(t.l1, t.oncotree_code.fillna('NA')).T.to_string())
print('PASS tissue_join2')
