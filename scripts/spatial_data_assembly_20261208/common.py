"""2026-12-08 组装脚本公用函数。约定：X 与 layers['counts'] 为原始整数计数，obsm['spatial'] 为坐标，
obs 带 patient_key / section_key / fov_key / sample_key，输出 *.raw_spatial.h5ad + assembly_receipt.json。"""
import hashlib, json, time, os
from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad, h5py
B = Path('${SERVER_ROOT}'); P = B / 'Pan-cancer/python/PanCancer'
E = P / 'Project_v5/data_expansion_20260909'; OUT = E / 'processed'
L = P / 'Project_v2/Spatial/Spatial'; J = L / 'CM_validation_spatial_expansion_20260731'

def read_10x_h5(path, genes_only=True):
    with h5py.File(path, 'r') as f:
        g = f['matrix']
        bc = np.array([b.decode() for b in g['barcodes'][:]])
        ids = np.array([b.decode() for b in g['features/id'][:]]); names = np.array([b.decode() for b in g['features/name'][:]])
        ft = np.array([b.decode() for b in g['features/feature_type'][:]])
        X = sp.csc_matrix((g['data'][:], g['indices'][:], g['indptr'][:]), shape=tuple(g['shape'][:])).T.tocsr()
    var = pd.DataFrame({'gene_id': ids, 'feature_type': ft}, index=names)
    if genes_only:
        k = ft == 'Gene Expression'; X = X[:, k]; var = var[k]
    var.index = ad.utils.make_index_unique(pd.Index(var.index.astype(str)))
    return X.astype(np.int32), bc, var

def finish(A, path, extra=None):
    t = time.time(); path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    A.obs.index.name = None; A.var.index.name = None
    X = A.X; d = X.data if sp.issparse(X) else np.asarray(X)
    assert (d == np.round(d)).all(), 'non-integer counts'
    assert A.obs_names.is_unique and A.var_names.is_unique
    assert not np.isnan(A.obsm['spatial']).any()
    for c in A.obs.columns:
        if A.obs[c].dtype == object: A.obs[c] = A.obs[c].astype(str).astype('category')
    A.layers['counts'] = A.X
    A.write_h5ad(path, compression='gzip')
    sha = hashlib.sha256()
    with open(path, 'rb') as f:
        for ch in iter(lambda: f.read(1 << 24), b''): sha.update(ch)
    R = ad.read_h5ad(path, backed='r')
    rec = dict(file=str(path), bytes=path.stat().st_size, sha256=sha.hexdigest(), n_obs=int(R.n_obs), n_vars=int(R.n_vars),
               total_counts=int(d.sum()), max_count=int(d.max()), zero_count_obs=int((np.asarray(X.sum(1)).ravel() == 0).sum()),
               obs_columns=list(A.obs.columns), obsm=list(R.obsm.keys()), layers=list(R.layers.keys()),
               n_patients=int(A.obs['patient_key'].nunique()), n_sections=int(A.obs['section_key'].nunique()),
               reread_shape_matches=bool(R.shape == A.shape), built='2026-12-08')
    rec.update(extra or {})
    rp = path.parent / 'assembly_receipt.json'
    allr = json.load(open(rp)) if rp.exists() else {}
    if 'file' in allr: allr = {}
    allr[path.name] = rec
    json.dump(allr, open(rp, 'w'), indent=1, ensure_ascii=False)
    print('WROTE', path.name, R.shape, f'{rec["bytes"]/2**20:.0f}MB', 'patients', rec['n_patients'], 'sections', rec['n_sections'],
          'zero', rec['zero_count_obs'], json.dumps(extra or {}, ensure_ascii=False)[:400], flush=True)
    return rec
