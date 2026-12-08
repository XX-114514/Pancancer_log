"""只读核对 S-BIAD4387 的 42 张 Xenium 切片：文件大小、矩阵与坐标的细胞对应、计数一致性。"""
import csv, sys, hashlib
from pathlib import Path
import h5py, numpy as np, pandas as pd
import scipy.sparse as sp

T = Path('${PANCANCER_ROOT}/Project_v5/runs/20261203_tex_spatial_validation')
IN = T / 'inputs/S-BIAD4387'
rows = list(csv.DictReader(open(T / 'code/S-BIAD4387_samples.tsv'), delimiter='\t'))
print('manifest columns:', list(rows[0].keys()))
out, panels = [], {}
for r in rows:
    d = IN / r['bundle']; m = d / 'cell_feature_matrix.h5'; c = d / 'cells.parquet'
    rec = dict(bundle=r['bundle'], patient=r.get('patient'), treatment=r.get('treatment'), region=r.get('region'))
    rec['size_ok'] = (m.stat().st_size == int(r['matrix_bytes'])) and (c.stat().st_size == int(r['centroid_bytes']))
    try:
        with h5py.File(m, 'r') as f:
            g = f['matrix']
            bc = np.array([b.decode() for b in g['barcodes'][:]])
            names = np.array([b.decode() for b in g['features/name'][:]])
            ftype = np.array([b.decode() for b in g['features/feature_type'][:]])
            shape = tuple(g['shape'][:])
            data = g['data'][:]
            X = sp.csc_matrix((data, g['indices'][:], g['indptr'][:]), shape=shape)
        cells = pd.read_parquet(c)
        cid = cells['cell_id'].astype(str).to_numpy()
        gene = ftype == 'Gene Expression'
        per_cell = np.asarray(X[gene, :].sum(axis=0)).ravel()
        rec.update(n_cells=shape[1], n_features=shape[0], n_genes=int(gene.sum()),
                   n_cells_parquet=len(cells),
                   ids_same_order=bool(len(bc) == len(cid) and (bc == cid).all()),
                   ids_same_set=set(bc) == set(cid), ids_unique=len(set(bc)) == len(bc),
                   integer_counts=bool(np.issubdtype(data.dtype, np.integer) or (data == np.round(data)).all()),
                   coord_nan=int(cells[['x_centroid', 'y_centroid']].isna().sum().sum()),
                   tx_match=float((per_cell == cells['transcript_counts'].to_numpy()).mean()) if len(bc) == len(cid) else np.nan,
                   median_tx=float(np.median(per_cell)), zero_cells=int((per_cell == 0).sum()),
                   x_range=round(float(cells.x_centroid.max() - cells.x_centroid.min())),
                   y_range=round(float(cells.y_centroid.max() - cells.y_centroid.min())))
        panels.setdefault(hashlib.md5('|'.join(names[gene]).encode()).hexdigest()[:8], []).append(r['bundle'])
        rec['error'] = ''
    except Exception as e:
        rec['error'] = repr(e)[:200]
    out.append(rec)
df = pd.DataFrame(out)
pd.set_option('display.width', 250, 'display.max_rows', 100, 'display.max_columns', 30)
df.to_csv(sys.stdout, sep='\t', index=False)
print('\n== summary')
print('sections', len(df), 'errors', int((df.error != '').sum()))
for k in ['size_ok', 'ids_same_order', 'ids_same_set', 'ids_unique', 'integer_counts']:
    print(k, int(df[k].sum()), '/', len(df))
print('coord_nan total', int(df.coord_nan.sum()), '| min tx_match', df.tx_match.min())
print('total cells', int(df.n_cells.sum()), '| zero-count cells', int(df.zero_cells.sum()))
print('gene panels:', {k: len(v) for k, v in panels.items()}, '| n_genes', sorted(df.n_genes.unique()), '| n_features', sorted(df.n_features.unique()))
print(df.groupby('patient').agg(sections=('bundle', 'size'), cells=('n_cells', 'sum')))
print(df.groupby(['treatment', 'region']).agg(sections=('bundle', 'size'), patients=('patient', 'nunique'), cells=('n_cells', 'sum')))
