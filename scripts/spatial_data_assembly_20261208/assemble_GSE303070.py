"""Assemble GSE303070 (CRC CosMx, 9 slides, 352 FOVs) into one AnnData on the union feature set."""
import hashlib, json, sys
from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad

S = Path('${PANCANCER_ROOT}/Project_v5/data_expansion_20260909')
I = S / 'processed/GSE303070/export_intermediate'
out = S / 'processed/GSE303070/GSE303070_CRC_CosMx.raw_spatial.h5ad'
if out.exists():
    sys.exit(f'{out} already exists; not overwriting')

with open(I / 'counts.mtx') as f:
    assert f.readline().startswith('%%MatrixMarket matrix coordinate integer general')
    line = f.readline()
    while line.startswith('%'):
        line = f.readline()
    n_feat, n_cells, nnz = map(int, line.split())
    trip = pd.read_csv(f, sep=' ', header=None, names=['g', 'c', 'v'], dtype=np.int32)
assert len(trip) == nnz and trip.v.min() > 0
X = sp.csr_matrix((trip.v.to_numpy(), (trip.c.to_numpy() - 1, trip.g.to_numpy() - 1)), shape=(n_cells, n_feat), dtype=np.int32)
del trip
cells = pd.read_csv(I / 'cells.csv', low_memory=False)
fd = pd.read_csv(I / 'features_by_slide.csv')
assert len(cells) == n_cells and len(fd) == n_feat and cells.Barcode.is_unique and fd.feature.is_unique

meta = pd.read_csv(S / 'raw/spatial/GSE303070/GSE303070_All_cells_metadata.csv.gz', low_memory=False)
assert meta.Barcode.is_unique and set(meta.Barcode) == set(cells.Barcode)
meta = meta.set_index('Barcode').loc[cells.Barcode]
row_sum = np.asarray(X.sum(1)).ravel()
assert (row_sum == cells.counts_sum.to_numpy()).all()

slides = [c for c in fd.columns if c != 'feature']
pres = fd[slides].to_numpy(bool)
def ftype(n):
    for p, t in (('NegPrb', 'negative_probe'), ('SystemControl', 'system_control'), ('FalseCode', 'false_code'), ('Negative', 'negative_probe')):
        if n.startswith(p):
            return t
    return 'gene'
var = pd.DataFrame({'feature_type': [ftype(n) for n in fd.feature], 'n_slides_measured': pres.sum(1),
                    'measured_on_all_slides': pres.all(1)}, index=pd.Index(fd.feature, name='feature'))
for j, s in enumerate(slides):
    var['measured__' + s] = pres[:, j]
# counts on a slide for features not on that slide's panel must be zero
slide_of_cell = cells.Slide.astype(str).to_numpy()
leak = 0
for j, s in enumerate(slides):
    idx = np.flatnonzero(slide_of_cell == s)
    leak += int(X[idx][:, np.flatnonzero(~pres[:, j])].sum())

obs = meta.copy()
obs.index = 'GSE303070_' + obs.index.astype(str)
obs['dataset_id'] = 'GSE303070'
obs['patient_key'] = obs['Donor'].astype(str)
obs['sample_key'] = obs['Sample'].astype(str)
obs['section_key'] = obs['Slide'].astype(str)
obs['fov_key'] = obs['Sample'].astype(str) + '|' + obs['Slide'].astype(str) + '|' + obs['fov'].astype(str)
obs['source_file'] = cells.source_file.to_numpy()
obs['counts_sum_all_features'] = row_sum
gene_mask = (var.feature_type == 'gene').to_numpy()
obs['counts_sum_genes'] = np.asarray(X[:, gene_mask].sum(1)).ravel()
obs['panel_n_features'] = pd.Series(slide_of_cell).map(dict(zip(slides, pres.sum(0)))).to_numpy()
for col in obs.columns:
    if obs[col].dtype == object:
        obs[col] = obs[col].astype(str).astype('category')
xy = obs[['CenterX_global_px', 'CenterY_global_px']].to_numpy(np.float64)
assert np.isfinite(xy).all()
px = np.sqrt(pd.to_numeric(obs['Area.um2'], errors='coerce') / pd.to_numeric(obs['Area'], errors='coerce'))
px_by_slide = px.groupby(obs.section_key.astype(str)).agg(['median', 'min', 'max', 'count']).round(5)

a = ad.AnnData(X=X, obs=obs, var=var)
a.layers['counts'] = X.copy()
a.obsm['spatial'] = xy
a.uns['source'] = {'accession': 'GSE303070', 'platform': 'CosMx SMI 1k (two panel revisions)',
                   'coordinate_note': 'CenterX/Y_global_px; one coordinate frame per slide (section_key); build graphs within fov_key or section_key',
                   'feature_note': 'union of two panel revisions; a feature not on a slide panel is structurally zero there, see var measured__<slide>'}
tmp = out.with_suffix('.tmp'); a.write_h5ad(tmp, compression='gzip'); tmp.rename(out)
h = hashlib.sha256()
with out.open('rb') as f:
    for b in iter(lambda: f.read(1 << 23), b''):
        h.update(b)
b = ad.read_h5ad(out, backed='r')
dup = int(pd.DataFrame({'s': obs.section_key.astype(str).to_numpy(), 'x': xy[:, 0], 'y': xy[:, 1]}).duplicated().sum())
tum = obs[obs.Sample_type.astype(str) == 'T']
receipt = {
    'cells': n_cells, 'features_union': n_feat, 'nnz': nnz, 'total_counts': int(row_sum.sum()),
    'feature_types': var.feature_type.value_counts().to_dict(),
    'genes_measured_on_all_slides': int((gene_mask & pres.all(1)).sum()), 'genes_union': int(gene_mask.sum()),
    'features_per_slide': dict(zip(slides, map(int, pres.sum(0)))),
    'counts_outside_slide_panel': leak,
    'author_nCount_RNA_equals_gene_sum_fraction': float((pd.to_numeric(meta.nCount_RNA, errors='coerce').to_numpy() == obs.counts_sum_genes.to_numpy()).mean()),
    'author_nCount_RNA_equals_all_feature_sum_fraction': float((pd.to_numeric(meta.nCount_RNA, errors='coerce').to_numpy() == row_sum).mean()),
    'zero_count_cells': int((row_sum == 0).sum()),
    'median_gene_counts_per_cell': float(np.median(obs.counts_sum_genes)),
    'donors': int(obs.patient_key.nunique()), 'samples': int(obs.sample_key.nunique()), 'slides': int(obs.section_key.nunique()), 'fovs': int(obs.fov_key.nunique()),
    'cells_by_sample_type': obs.Sample_type.astype(str).value_counts().to_dict(),
    'tumour_donors_by_MMR': tum.groupby('patient_key')['MMR status'].first().astype(str).value_counts().to_dict(),
    'samples_per_slide': obs.groupby('section_key').sample_key.nunique().to_dict(),
    'duplicate_xy_within_slide': dup,
    'pixel_size_um_from_area_by_slide': {k: v for k, v in px_by_slide.to_dict('index').items()},
    'author_labels': {'Manual_toplevel_pred': obs['Manual_toplevel_pred'].astype(str).value_counts().head(15).to_dict(), 'niches': obs['niches'].astype(str).value_counts().head(15).to_dict()},
    'output': str(out), 'bytes': out.stat().st_size, 'sha256': h.hexdigest(),
    'readback': {'shape': list(b.shape), 'layers': list(b.layers), 'obsm': list(b.obsm), 'n_obs_columns': len(b.obs.columns)},
}
(out.parent / 'assembly_receipt.json').write_text(json.dumps(receipt, indent=1, ensure_ascii=False, default=str))
print(json.dumps(receipt, indent=1, ensure_ascii=False, default=str))
