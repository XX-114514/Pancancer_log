"""Assemble SCP2510 (NSCLC MERFISH, 479 genes) into one AnnData with raw counts and per-patient coordinates."""
import gzip, hashlib, json, sys
from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad

P = Path('${PANCANCER_ROOT}')
D = P / 'Project_v5/runs/20261020_CM02_spatial_panel_bridge_v1/SCP2510_author_processed_server_ranges_v3/single_cell_portal'
O = P / 'Project_v5/data_expansion_20260909/processed/SCP2510'
out = O / 'SCP2510_NSCLC_MERFISH.raw_spatial.h5ad'
if out.exists():
    sys.exit(f'{out} already exists; not overwriting')
O.mkdir(parents=True, exist_ok=True)

barcodes = pd.read_csv(D / 'counts/barcodes.tsv.gz', header=None, dtype=str)[0].to_numpy()
genes = pd.read_csv(D / 'counts/features.tsv.gz', header=None, dtype=str, sep='\t')[0].to_numpy()
with gzip.open(D / 'counts/counts.mtx.gz', 'rt') as f:
    assert f.readline().startswith('%%MatrixMarket matrix coordinate integer general')
    line = f.readline()
    while line.startswith('%'):
        line = f.readline()
    n_genes, n_cells, nnz = map(int, line.split())
    trip = pd.read_csv(f, sep=' ', header=None, names=['g', 'c', 'v'], dtype=np.int32)
assert (n_genes, n_cells) == (len(genes), len(barcodes)) and len(trip) == nnz
assert trip.v.min() > 0 and not trip.duplicated(['g', 'c']).any()
X = sp.csr_matrix((trip.v.to_numpy(), (trip.c.to_numpy() - 1, trip.g.to_numpy() - 1)), shape=(n_cells, n_genes), dtype=np.int32)

meta = pd.read_csv(D / 'metadata.txt.gz', sep='\t', dtype=str, skiprows=[1]).set_index('NAME')
assert meta.index.is_unique and set(meta.index) == set(barcodes)
meta = meta.loc[barcodes]
for col in ('ntx', 'ngene'):
    meta[col] = meta[col].astype(np.int64)

xy = []
for pt in sorted(meta.donor_id.unique()):
    s = pd.read_csv(D / f'spatial_{pt}.txt.gz', sep='\t', skiprows=[1], dtype={'NAME': str}).set_index('NAME')
    assert set(s.index) == set(meta.index[meta.donor_id == pt]), pt
    xy.append(s)
xy = pd.concat(xy)
assert xy.index.is_unique
xy = xy.loc[barcodes]
assert np.isfinite(xy[['X', 'Y']].to_numpy()).all()

row_sum = np.asarray(X.sum(1)).ravel(); row_genes = np.diff(X.indptr)
checks = {
    'cells': int(n_cells), 'genes': int(n_genes), 'nnz': int(nnz),
    'author_ntx_equals_row_sum_fraction': float((row_sum == meta.ntx.to_numpy()).mean()),
    'author_ngene_equals_detected_genes_fraction': float((row_genes == meta.ngene.to_numpy()).mean()),
    'zero_count_cells': int((row_sum == 0).sum()),
    'cells_per_donor': meta.donor_id.value_counts().to_dict(),
    'libraries_per_donor': meta.groupby('donor_id').library.nunique().to_dict(),
    'biosamples_per_donor': meta.groupby('donor_id').biosample_id.nunique().to_dict(),
    'duplicate_xy_within_donor': int(pd.concat([meta.donor_id, xy], axis=1).duplicated(['donor_id', 'X', 'Y']).sum()),
    'xy_range_per_donor': {d: [float(g.X.min()), float(g.X.max()), float(g.Y.min()), float(g.Y.max())]
                           for d, g in pd.concat([meta.donor_id, xy], axis=1).groupby('donor_id')},
    'median_counts_per_cell': float(np.median(row_sum)), 'median_genes_per_cell': float(np.median(row_genes)),
}
obs = meta.copy()
obs.index = 'SCP2510_' + obs.index
for col in obs.columns:
    if obs[col].dtype == object:
        obs[col] = obs[col].astype('category')
obs['dataset_id'] = 'SCP2510'; obs['patient_key'] = obs['donor_id']; obs['section_key'] = obs['library']
a = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=pd.Index(genes, name='gene')))
assert a.var_names.is_unique
a.layers['counts'] = X.copy()
a.obsm['spatial'] = xy[['X', 'Y']].to_numpy(dtype=np.float64)
a.uns['source'] = {'accession': 'SCP2510', 'platform': 'MERFISH', 'disease': 'non-small cell lung carcinoma',
                   'coordinate_note': 'author X/Y; each donor has its own coordinate frame; unit not stated in source files',
                   'input_dir': str(D)}
tmp = out.with_suffix('.tmp')
a.write_h5ad(tmp, compression='gzip'); tmp.rename(out)
h = hashlib.sha256()
with out.open('rb') as f:
    for b in iter(lambda: f.read(1 << 23), b''):
        h.update(b)
checks.update(output=str(out), bytes=out.stat().st_size, sha256=h.hexdigest())
b = ad.read_h5ad(out, backed='r')
checks['readback'] = {'shape': list(b.shape), 'layers': list(b.layers), 'obsm': list(b.obsm), 'obs_columns': list(b.obs.columns)}
(O / 'assembly_receipt.json').write_text(json.dumps(checks, indent=1, ensure_ascii=False))
print(json.dumps(checks, indent=1, ensure_ascii=False))
