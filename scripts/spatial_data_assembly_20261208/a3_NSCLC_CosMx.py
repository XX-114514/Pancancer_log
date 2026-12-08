"""NanoString NSCLC CosMx (He 2022)：从 8 个 flat 包里只取 exprMat / metadata / fov_positions（不解图像和转录本）。"""
from common import *
import tarfile, io, glob
D = P / 'Project_v5/xenium_cosmx_20260904/raw/cosmx_nsclc'; Xs, obs, var0, per = [], [], None, {}
for tp in sorted(glob.glob(str(D / '*_flat.tar.gz'))):
    s = os.path.basename(tp).replace('_flat.tar.gz', ''); got = {}
    with tarfile.open(tp) as tf:
        for mem in tf:
            for k in ('exprMat_file.csv', 'metadata_file.csv', 'fov_positions_file.csv'):
                if mem.name.endswith(k): got[k] = pd.read_csv(io.BytesIO(tf.extractfile(mem).read()))
            if len(got) == 3: break
    c, m = got['exprMat_file.csv'], got['metadata_file.csv']
    c = c[c['cell_ID'] != 0]; m = m[m['cell_ID'] != 0]
    key = lambda d: d['fov'].astype(int).astype(str) + '_' + d['cell_ID'].astype(int).astype(str)
    c.index = key(c); m.index = key(m); assert c.index.is_unique and m.index.is_unique
    common = m.index.intersection(c.index); n_c, n_m = len(c), len(m); c = c.loc[common]; m = m.loc[common]
    genes = [g for g in c.columns if g not in ('fov', 'cell_ID')]
    if var0 is None: var0 = genes
    assert genes == var0, 'panel differs'
    pat = s.split('_')[0]
    m = m.assign(patient_key=pat, section_key=s, sample_key=s, fov_key=s + '_F' + m['fov'].astype(int).astype(str))
    m.index = s + '_' + m.index
    Xs.append(sp.csr_matrix(c[genes].to_numpy(np.int32))); obs.append(m)
    per[s] = dict(cells=len(common), fov=int(m['fov'].nunique()), counts_only=n_c - len(common), meta_only=n_m - len(common))
    print(s, per[s], flush=True)
obs = pd.concat(obs); var = pd.DataFrame(index=var0)
var['feature_type'] = np.where(var.index.str.contains(r'^(?:NegPrb|Negative|SystemControl|FalseCode)', regex=True), 'control', 'gene')
A = ad.AnnData(sp.vstack(Xs, format='csr'), obs=obs, var=var)
A.obsm['spatial'] = obs[['CenterX_global_px', 'CenterY_global_px']].to_numpy(float)
A.obsm['spatial_fov'] = obs[['CenterX_local_px', 'CenterY_local_px']].to_numpy(float)
A.uns['source'] = dict(dataset='NanoString CosMx NSCLC FFPE (He et al. 2022)', platform='CosMx 960-plex', cancer='NSCLC',
    coordinate_unit='pixels (global, per section; 0.18 um per pixel per the dataset README)', note='patient_key = Lung5/6/9/12/13; Lung5 has 3 serial sections, Lung9 has 2')
finish(A, OUT / 'COSMX_NSCLC_He2022/COSMX_NSCLC_He2022.raw_spatial.h5ad', dict(n_gene=int((var.feature_type == 'gene').sum()), n_control=int((var.feature_type == 'control').sum()), per_section=per))
