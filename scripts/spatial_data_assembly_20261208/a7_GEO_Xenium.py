"""GEO 原生 Xenium：GSE320142（2 NSCLC + 2 HGSOC）与 GSE316387（黑色素瘤 15 个区域，2 张玻片）。每个系列一个对象。"""
from common import *
import glob, gzip, io, re
def soft(path):
    out, cur = {}, None
    for line in gzip.open(path, 'rt', errors='replace'):
        if line.startswith('^SAMPLE'): cur = line.split('=')[1].strip(); out[cur] = {}
        elif cur and line.startswith('!Sample_title'): out[cur]['title'] = line.split('=', 1)[1].strip()
        elif cur and line.startswith('!Sample_characteristics_ch1'):
            k, v = line.split('=', 1)[1].split(':', 1); out[cur][k.strip().replace(' ', '_')] = v.strip()
    return out
def series(G, cancer_of, patient_of, fname, note):
    D = E / f'raw/spatial/{G}/native'; S = soft(D / f'{G}_family.soft.gz'); Xs, obs, var0, per = [], [], None, {}
    for h5 in sorted(glob.glob(str(D / '*_cell_feature_matrix.h5'))):
        name = os.path.basename(h5).replace('_cell_feature_matrix.h5', ''); gsm = name.split('_')[0]
        X, bc, var = read_10x_h5(h5)
        cells = pd.read_parquet(io.BytesIO(gzip.open(h5.replace('_cell_feature_matrix.h5', '_cells.parquet.gz')).read()))
        cells['cell_id'] = cells['cell_id'].astype(str); assert (cells['cell_id'].to_numpy() == bc).all()
        assert (np.asarray(X.sum(1)).ravel() == cells['transcript_counts'].to_numpy()).all()
        if var0 is None: var0 = var
        assert var.index.equals(var0.index), 'panel differs'
        meta = S.get(gsm, {})
        o = cells.assign(gsm_id=gsm, section_key=name, sample_key=name, fov_key=name, patient_key=patient_of(name, meta), cancer=cancer_of(name, meta),
                         **{k: v for k, v in meta.items() if k in ('title', 'treatment', 'genotype', 'tissue')})
        o.index = name + '_' + o['cell_id']; Xs.append(X); obs.append(o); per[name] = int(X.shape[0])
    obs = pd.concat(obs); A = ad.AnnData(sp.vstack(Xs, format='csr'), obs=obs, var=var0)
    A.obsm['spatial'] = obs[['x_centroid', 'y_centroid']].to_numpy(float)
    A.uns['source'] = dict(accession=G, platform='Xenium', coordinate_unit='micron; each section has its own slide coordinate system', note=note)
    finish(A, OUT / f'{G}/{fname}', dict(cells_per_section=per, note=note))
series('GSE320142', lambda n, m: 'NSCLC' if 'NSCLC' in n else 'ovarian HGSOC', lambda n, m: 'unknown_' + n.split('_', 1)[1], 'GSE320142_NSCLC_HGSOC_Xenium.raw_spatial.h5ad',
       'GEO titles are NSCLC_rep1/2 and HGSOC_rep1/2; whether replicates share a patient is not stated, patient_key = unknown_<sample>')
series('GSE316387', lambda n, m: 'melanoma', lambda n, m: 'unknown_' + n.split('_', 1)[1], 'GSE316387_melanoma_Xenium.raw_spatial.h5ad',
       'slide R1 has 7 regions, R2 has 8; GEO gives NF1 genotype per region but no patient key, patient_key = unknown_<slide_region>')
