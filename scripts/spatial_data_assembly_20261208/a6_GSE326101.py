"""GSE326101 转移性结直肠癌 Visium：原包没有 tissue_positions。Visium v1 载玻片的条码→阵列位置是固定的，
用盘上 10x V1 淋巴结样本的 tissue_positions_list.csv 还原阵列行列，再换算成微米。没有图像配准，像素坐标无法还原。"""
from common import *
import tarfile, io, glob, re
with tarfile.open(L / 'Covarnet_ST/raw_data/10x/V1_Human_Lymph_Node_spatial.tar.gz') as tf:
    mem = [m for m in tf if 'tissue_positions' in m.name][0]
    wl = pd.read_csv(io.BytesIO(tf.extractfile(mem).read()), header=None, index_col=0).iloc[:, 1:3]; wl.columns = ['array_row', 'array_col']
print('whitelist', wl.shape, flush=True)
for h5 in sorted(glob.glob(str(J / 'raw_data/GSE326101/unpacked/*_filtered_feature_bc_matrix.h5'))):
    name = os.path.basename(h5).replace('_filtered_feature_bc_matrix.h5', ''); gsm, pid = name.split('_')[:2]
    tp = name.split('_')[2] if len(name.split('_')) > 2 else 'unspecified'
    X, bc, var = read_10x_h5(h5); missing = int((~pd.Index(bc).isin(wl.index)).sum()); assert missing == 0, f'{missing} barcodes not in v1 whitelist'
    obs = wl.loc[bc].copy().assign(patient_key='P' + pid, timepoint=tp, section_key=name, sample_key=name, fov_key=name, gsm_id=gsm)
    obs.index = name + '_' + obs.index
    A = ad.AnnData(X, obs=obs, var=var)
    A.obsm['spatial'] = np.c_[obs.array_col * 50.0, obs.array_row * 50.0 * np.sqrt(3)]
    A.obsm['spatial_array'] = obs[['array_col', 'array_row']].to_numpy(float)
    A.uns['source'] = dict(accession='GSE326101', platform='Visium v1', cancer='MSS metastatic colorectal',
        coordinate_unit='micron, reconstructed from the fixed Visium v1 barcode-to-array map (100 um centre-to-centre hexagonal grid); orientation relative to the H&E image is unknown')
    finish(A, OUT / f'GSE326101/{name}.raw_spatial.h5ad', dict(timepoint=tp, barcodes_missing_from_whitelist=missing))
