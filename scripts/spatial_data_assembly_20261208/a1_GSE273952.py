"""GSE273952：把 obs 里的坐标写进 obsm['spatial']，另存新对象；原对象不动。"""
from common import *
src = P / 'Project_v2/Downstream/0716_Data/raw_geo_supplements/QC_adata/GSE273952_QC_adata.h5ad'
A = ad.read_h5ad(src)
same = (A.X != A.layers['counts']).nnz == 0
A.X = A.layers['counts'].astype(np.int32)
lab = A.obs['sample_label'].astype(str).str.replace('_filtered_feature_bc_matrix', '', regex=False)
A.obs['patient_key'] = lab.values; A.obs['section_key'] = (A.obs['gsm_id'].astype(str) + '_' + lab).values
A.obs['fov_key'] = A.obs['section_key'].values; A.obs['sample_key'] = A.obs['section_key'].values
A.obsm['spatial'] = A.obs[['pxl_col_in_fullres', 'pxl_row_in_fullres']].to_numpy(float)
A.obsm['spatial_array'] = A.obs[['array_col', 'array_row']].to_numpy(float)
A.uns['source'] = dict(accession='GSE273952', platform='Visium', cancer='ccRCC', derived_from=src.name,
    coordinate_unit='obsm/spatial = full-resolution image pixels (x=pxl_col, y=pxl_row), per library; obsm/spatial_array = Visium array col/row (100 um centre-to-centre). No scalefactors on disk.')
dup = int(A.obs.assign(x=A.obsm['spatial'][:, 0], y=A.obsm['spatial'][:, 1]).duplicated(['section_key', 'x', 'y']).sum())
finish(A, OUT / 'GSE273952/GSE273952_ccRCC_Visium.raw_spatial.h5ad', dict(X_equalled_counts_layer_in_source=bool(same), duplicate_coords_within_section=dup,
       spots_per_section=A.obs['section_key'].value_counts().sort_index().to_dict()))
