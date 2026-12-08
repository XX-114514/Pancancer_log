"""把 S-BIAD4387 的 42 张 Xenium 切片合并成一个 raw_spatial.h5ad。只读 inputs，只写 processed/S-BIAD4387。"""
import csv, json, hashlib, time
from pathlib import Path
import h5py, numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad

B = Path('${PANCANCER_ROOT}')
T = B / 'Project_v5/runs/20261203_tex_spatial_validation'
IN = T / 'inputs/S-BIAD4387'
OUT = B / 'Project_v5/data_expansion_20260909/processed/S-BIAD4387'
OUT.mkdir(parents=True, exist_ok=True)
H5AD = OUT / 'S-BIAD4387_RCC_Xenium.raw_spatial.h5ad'
t0 = time.time()

rows = list(csv.DictReader(open(T / 'code/S-BIAD4387_samples.tsv'), delimiter='\t'))
rows.sort(key=lambda r: (r['patient'], r['bundle']))
keys = [r['bundle'].split('__')[2] for r in rows]
if len(set(keys)) != len(keys):  # 切片名不唯一时加上 slide 编号
    keys = [r['bundle'].split('__')[2] + '_' + r['bundle'].split('__')[1] for r in rows]
assert len(set(keys)) == len(keys)

Xs, obs_list, var0, per_section = [], [], None, []
for r, key in zip(rows, keys):
    d = IN / r['bundle']
    with h5py.File(d / 'cell_feature_matrix.h5', 'r') as f:
        g = f['matrix']
        bc = np.array([b.decode() for b in g['barcodes'][:]])
        ids = np.array([b.decode() for b in g['features/id'][:]])
        names = np.array([b.decode() for b in g['features/name'][:]])
        ftype = np.array([b.decode() for b in g['features/feature_type'][:]])
        X = sp.csc_matrix((g['data'][:], g['indices'][:], g['indptr'][:]), shape=tuple(g['shape'][:]))
    gene = ftype == 'Gene Expression'
    var = pd.DataFrame({'gene_id': ids[gene]}, index=names[gene])
    if var0 is None: var0 = var
    assert var.index.equals(var0.index) and (var.gene_id.values == var0.gene_id.values).all()
    X = X[gene, :].T.tocsr().astype(np.int32)
    cells = pd.read_parquet(d / 'cells.parquet')
    assert (cells['cell_id'].astype(str).to_numpy() == bc).all()
    assert (np.asarray(X.sum(1)).ravel() == cells['transcript_counts'].to_numpy()).all()
    parts = r['bundle'].split('__')
    cells = cells.assign(patient_key=r['patient'], section_key=key, fov_key=key, sample_key=key,
                         treatment=r['treatment'], region=r['region'],
                         instrument=parts[0].replace('output-', ''), slide_id=parts[1], run_date=parts[3], bundle=r['bundle'])
    cells.index = key + '_' + cells['cell_id'].astype(str)
    Xs.append(X); obs_list.append(cells)
    per_section.append(dict(section_key=key, patient=r['patient'], treatment=r['treatment'], region=r['region'],
                            n_cells=int(X.shape[0]), total_counts=int(X.sum())))
    print(key, X.shape, flush=True)

X = sp.vstack(Xs, format='csr'); del Xs
obs = pd.concat(obs_list); del obs_list
assert obs.index.is_unique
obs.index.name = None
for c in obs.columns:
    if obs[c].dtype == object: obs[c] = obs[c].astype('category')
A = ad.AnnData(X=X, obs=obs, var=var0)
A.layers['counts'] = A.X
A.obsm['spatial'] = obs[['x_centroid', 'y_centroid']].to_numpy(dtype=np.float64)
A.uns['source'] = dict(accession='S-BIAD4387', platform='Xenium Prime 5K', cancer='ccRCC',
                       coordinate_unit='micron; each section has its own slide coordinate system',
                       note='Gene Expression features only; control probe/codeword totals are in obs. Raw integer counts in X and layers[counts].')
print('assembled', A.shape, 'nnz', X.nnz, 'max', int(X.data.max()), flush=True)
A.write_h5ad(H5AD, compression='gzip')

sha = hashlib.sha256()
with open(H5AD, 'rb') as f:
    for chunk in iter(lambda: f.read(1 << 24), b''): sha.update(chunk)
B2 = ad.read_h5ad(H5AD, backed='r')
receipt = dict(file=str(H5AD), bytes=H5AD.stat().st_size, sha256=sha.hexdigest(),
               n_obs=int(B2.n_obs), n_vars=int(B2.n_vars), nnz=int(X.nnz), total_counts=int(X.sum()),
               max_count=int(X.data.max()), n_patients=int(obs.patient_key.nunique()), n_sections=int(obs.section_key.nunique()),
               obs_columns=list(obs.columns), obsm=list(B2.obsm.keys()), layers=list(B2.layers.keys()),
               coord_nan=int(np.isnan(A.obsm['spatial']).sum()),
               checks=dict(barcodes_match_cells_parquet=True, per_cell_sum_equals_transcript_counts=True,
                           same_gene_panel_all_sections=True, obs_names_unique=True,
                           reread_shape_matches=bool(B2.shape == A.shape)),
               per_section=per_section, built='2026-12-08', seconds=round(time.time() - t0))
json.dump(receipt, open(OUT / 'assembly_receipt.json', 'w'), indent=1, ensure_ascii=False)
print(json.dumps({k: v for k, v in receipt.items() if k != 'per_section'}, ensure_ascii=False, indent=1))
print('ASSEMBLY_DONE')
