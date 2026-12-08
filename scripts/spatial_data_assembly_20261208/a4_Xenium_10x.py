"""10x 公开 Xenium：结肠 4 套（outs.zip 里只取矩阵和 cells.parquet）+ IO 面板 3 套（结直肠/肺/卵巢）。每套一个对象。"""
from common import *
import zipfile, io, glob, gzip
def build(name, h5, cells, meta):
    X, bc, var = read_10x_h5(h5)
    cells['cell_id'] = cells['cell_id'].astype(str); assert (cells['cell_id'].to_numpy() == bc).all()
    assert (np.asarray(X.sum(1)).ravel() == cells['transcript_counts'].to_numpy()).all()
    obs = cells.assign(patient_key=meta['patient'], section_key=name, sample_key=name, fov_key=name, tissue_state=meta['state'], panel=meta['panel'])
    obs.index = name + '_' + obs['cell_id']
    A = ad.AnnData(X, obs=obs, var=var); A.obsm['spatial'] = obs[['x_centroid', 'y_centroid']].to_numpy(float)
    A.uns['source'] = dict(dataset=name, platform='Xenium v1', cancer=meta['cancer'], coordinate_unit='micron', note=meta['note'])
    finish(A, OUT / f'XENIUM_10X_PUBLIC/{name}.raw_spatial.h5ad', dict(cancer=meta['cancer'], tissue_state=meta['state'], panel=meta['panel']))
C = L / 'Covarnet_ST/raw_data/10x'
for z in sorted(glob.glob(str(C / 'Xenium_V1_hColon_*_outs.zip'))):
    name = os.path.basename(z).replace('_outs.zip', '')
    with zipfile.ZipFile(z) as zf:
        n = {os.path.basename(i): i for i in zf.namelist()}
        h5 = io.BytesIO(zf.read(n['cell_feature_matrix.h5'])); cells = pd.read_parquet(io.BytesIO(zf.read(n['cells.parquet'])))
    cancer = 'Cancer' in name
    build(name, h5, cells, dict(patient='10x_hColon_' + ('Cancer' if cancer else 'Non_diseased'), state='tumour' if cancer else 'non-diseased', cancer='colorectal',
          panel='hColon base + add-on' if 'Add_on' in name else 'hColon base', note='10x demo; Base and Add-on are separate runs of the same donor block; do not count as independent patients'))
I = P / 'Project_v5/xenium_cosmx_20260904/raw/xenium_io'
for d, cancer in (('Xenium_V1_Human_Colorectal_Cancer_Addon_FFPE', 'colorectal'), ('Xenium_V1_Human_Lung_Cancer_Addon_FFPE', 'NSCLC'), ('Xenium_V1_Human_Ovarian_Cancer_Addon_FFPE', 'ovarian HGSOC')):
    build(d, I / d / f'{d}_cell_feature_matrix.h5', pd.read_csv(I / d / f'{d}_cells.csv.gz'),
          dict(patient='10x_IO_' + d.split('_')[3], state='tumour', cancer=cancer, panel='Immuno-Oncology + add-on', note='10x demo, single donor'))
