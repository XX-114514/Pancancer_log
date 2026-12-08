"""GSE280315 结直肠 Visium HD（8 um bin）：3 例 CRC + 2 例癌旁，每例一个对象，带作者的 bin 注释。"""
from common import *
import glob, gzip, io, json
for d in sorted(glob.glob(str(E / 'raw/spatial/GSE280315/GSM*'))):
    h5 = glob.glob(d + '/*filtered_feature_bc_matrix.h5')[0]; name = os.path.basename(h5).replace('_filtered_feature_bc_matrix.h5', ''); gsm, lab = name.split('_')
    X, bc, var = read_10x_h5(h5)
    rd = lambda pat: pd.read_parquet(io.BytesIO(gzip.open(glob.glob(d + '/' + pat)[0]).read())).set_index('barcode')
    pos = rd('*tissue_positions.parquet.gz').loc[bc]; sf = json.loads(gzip.open(glob.glob(d + '/*scalefactors*')[0]).read())
    obs = pos.copy()
    mp = glob.glob(d + '/*Metadata.parquet.gz')
    if mp:
        md = rd('*Metadata.parquet.gz').reindex(bc).drop(columns=['tissue'], errors='ignore')
        obs = obs.join(md.rename(columns={'X': 'author_X', 'Y': 'author_Y'}))
    obs = obs.assign(patient_key=lab[:2], section_key=name, sample_key=name, fov_key=name, tissue_state='tumour' if lab.endswith('CRC') else 'normal adjacent', gsm_id=gsm)
    obs.index = name + '_' + obs.index
    A = ad.AnnData(X, obs=obs, var=var)
    A.obsm['spatial'] = pos[['pxl_col_in_fullres', 'pxl_row_in_fullres']].to_numpy(float) * sf['microns_per_pixel']
    A.obsm['spatial_array'] = pos[['array_col', 'array_row']].to_numpy(float)
    A.uns['source'] = dict(accession='GSE280315', platform='Visium HD 8 um bins', cancer='colorectal', coordinate_unit='micron (full-res pixel x microns_per_pixel)', scalefactors=sf)
    finish(A, OUT / f'GSE280315/{name}.raw_spatial.h5ad', dict(tissue_state=str(obs.tissue_state.iloc[0]), has_author_annotation=bool(mp), all_in_tissue=bool((pos.in_tissue == 1).all())))
