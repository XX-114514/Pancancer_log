"""GSE310352 胰腺癌 CosMx：8 张 slide 的计数表 + 细胞元数据。文件里没有患者键，patient_key 记为 unknown_<slide>。"""
from common import *
import glob, re
D = E / 'raw/spatial/GSE310352'; Xs, obs, var0 = [], [], None
for mf in sorted(glob.glob(str(D / '**/*_cell_metadata.csv.gz'), recursive=True)):
    gsm, slide = re.match(r'(GSM\d+)_(slide\w+?)_cell_metadata', os.path.basename(mf)).groups()
    m = pd.read_csv(mf); c = pd.read_csv(mf.replace('_cell_metadata', '_cell_by_gene_counts'))
    c = c[c['cell_ID'] != 0]; m = m[m['cell_ID'] != 0]
    key = lambda d: d['fov'].astype(int).astype(str) + '_' + d['cell_ID'].astype(int).astype(str)
    c.index = key(c); m.index = key(m); assert c.index.is_unique and m.index.is_unique
    common = c.index.intersection(m.index); n_c, n_m = len(c), len(m); c = c.loc[common]; m = m.loc[common]
    genes = [g for g in c.columns if g not in ('fov', 'cell_ID')]
    if var0 is None: var0 = genes
    assert genes == var0, 'panel differs'
    m = m.assign(slide=slide, gsm_id=gsm, patient_key='unknown_' + slide, section_key=slide, sample_key=slide, fov_key=slide + '_F' + m['fov'].astype(int).astype(str))
    m.index = slide + '_' + m.index
    Xs.append(sp.csr_matrix(c[genes].to_numpy(np.int32))); obs.append(m)
    print(slide, len(common), 'counts-only', n_c - len(common), 'meta-only', n_m - len(common), flush=True)
obs = pd.concat(obs); var = pd.DataFrame(index=var0)
var['feature_type'] = np.where(var.index.str.contains(r'^(?:NegPrb|Negative|SystemControl|FalseCode)', regex=True), 'control', 'gene')
A = ad.AnnData(sp.vstack(Xs, format='csr'), obs=obs, var=var)
A.obsm['spatial'] = obs[['CenterX_global_px', 'CenterY_global_px']].to_numpy(float)
A.obsm['spatial_fov'] = obs[['CenterX_local_px', 'CenterY_local_px']].to_numpy(float)
A.uns['source'] = dict(accession='GSE310352', platform='CosMx 1k', cancer='PDAC',
    coordinate_unit='pixels (global, per slide); CosMx pixel is nominally 0.12 um, not stated in the files', note='no patient key in deposited files; patient_key = unknown_<slide>')
finish(A, OUT / 'GSE310352/GSE310352_PDAC_CosMx.raw_spatial.h5ad', dict(n_gene=int((var.feature_type == 'gene').sum()), n_control=int((var.feature_type == 'control').sum()),
       cells_per_slide=obs['slide'].value_counts().sort_index().to_dict(), n_fov=int(obs['fov_key'].nunique())))
