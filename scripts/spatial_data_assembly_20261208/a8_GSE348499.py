"""GSE348499 TNBC Xenium Prime 5K：44 名患者的原生矩阵合并为一个对象。
每人一套 cell_feature_matrix.h5 + cells.parquet.gz（质心，微米）+ 作者细胞类型表；疗效标签取自 GEO series matrix。
37 人用 5,101 基因面板，7 人用 5,001 基因基础面板（前者的子集）；合并取并集，7 人缺的 100 个基因为补零，var['measured_in_all_patients'] 标出共有的 5,001 个。
不过滤细胞：零计数细胞和没有作者注释的细胞都保留，分别用 total_counts 和 author_celltype='unannotated' 标出。"""
import glob, gzip, io, re, sys
sys.path.insert(0, str(__import__('pathlib').Path(__file__).parent))
from common import *
G = P / 'Project_v5/runs/20261203_tex_spatial_validation/inputs/GSE348499'
M = E / 'raw/spatial/GSE348499_meta/series_matrix.txt.gz'
rows = {}
for ln in gzip.open(M, 'rt'):
    if ln.startswith('!Sample_'):
        k, *v = ln.rstrip('\n').split('\t'); v = [x.strip('"') for x in v]
        if k == '!Sample_characteristics_ch1': k = k + ':' + v[0].split(':')[0]
        rows[k] = v
meta = pd.DataFrame({'gsm': rows['!Sample_geo_accession'], 'patient': rows['!Sample_title'],
                     'outcome': [x.split(': ', 1)[1] for x in rows['!Sample_characteristics_ch1:outcome']],
                     'preservation': [x.split(': ', 1)[1] for x in rows['!Sample_characteristics_ch1:tissue preservation method']]}).set_index('gsm')
meta['response'] = meta.outcome.map(lambda s: 'pCR' if 'pCR' in s else ('RD' if 'RD' in s else 'unknown'))
assert len(meta) == 44 and set(meta.response) == {'pCR', 'RD'}, meta.response.value_counts()
parts = []; var0 = None; n_ann = 0
for m in sorted(glob.glob(str(G / '*_cell_feature_matrix.h5'))):
    gsm, pt = re.match(r'(GSM\d+)_(P\d+)_', Path(m).name).groups()
    assert meta.loc[gsm, 'patient'] == pt
    X, bc, var = read_10x_h5(m)
    c = pd.read_parquet(io.BytesIO(gzip.open(G / f'{gsm}_{pt}_cells.parquet.gz').read()))
    assert (c.cell_id.values == bc).all(), pt
    a = pd.read_csv(G / f'TNBC_{pt}_author_type.csv'); assert a.cellname.is_unique and a.cellname.isin(bc).all(), pt
    if var0 is None: var0 = var; assert len(var0) == 5101
    panel = f'{len(var)}_genes'
    if len(var) != len(var0):  # 7 名患者用的是 5,001 基因的基础面板，是 5,101 面板的子集；缺的 100 个基因列补零并在 var 里标出
        assert var.index.isin(var0.index).all() and (var0.loc[var.index, 'gene_id'] == var.gene_id).all(), pt
        idx = var0.index.get_indexer(var.index); X = sp.csr_matrix((X.data, idx[X.indices], X.indptr), shape=(X.shape[0], len(var0))); X.sort_indices()
        base_genes = set(var.index) if 'base_genes' not in globals() else base_genes & set(var.index)
    else: assert (var.index == var0.index).all() and (var.gene_id == var0.gene_id).all(), pt
    obs = pd.DataFrame({'patient_key': pt, 'section_key': pt, 'fov_key': pt, 'sample_key': gsm,
                        'response': meta.loc[gsm, 'response'], 'panel': panel, 'author_celltype': pd.Series(bc).map(a.set_index('cellname').celltype).fillna('unannotated').values,
                        'x_centroid': c.x_centroid.values, 'y_centroid': c.y_centroid.values, 'cell_area': c.cell_area.values,
                        'nucleus_area': c.nucleus_area.values, 'transcript_counts': c.transcript_counts.values,
                        'total_counts': np.asarray(X.sum(1)).ravel().astype(np.int64)}, index=[f'{pt}_{b}' for b in bc])
    A = ad.AnnData(X, obs=obs, var=var0.copy()); A.obsm['spatial'] = c[['x_centroid', 'y_centroid']].values.astype(np.float64)
    parts.append(A); n_ann += len(a)
    print(pt, gsm, A.shape, meta.loc[gsm, 'response'], 'annotated', len(a), 'zero', int((obs.total_counts == 0).sum()), flush=True)
assert len(parts) == 44
A = ad.concat(parts, axis=0, join='inner', merge='same'); del parts
A.var = var0.copy(); A.var['measured_in_all_patients'] = A.var.index.isin(base_genes)
A.uns['dataset'] = dict(accession='GSE348499', platform='Xenium Prime 5K', cancer='TNBC', coords='micron cell centroids, per-patient slide frame',
                        note='pretreatment, treatment-naive, neoadjuvant chemotherapy; response from GEO (pCR / RD)')
pp = A.obs.drop_duplicates('patient_key').response.value_counts().to_dict()
finish(A, OUT / 'GSE348499/GSE348499_TNBC_Xenium5K.raw_spatial.h5ad',
       dict(source='GEO GSE348499 native matrices', patients_by_response=pp, author_annotated_cells=int(n_ann),
            unannotated_cells=int((A.obs.author_celltype == 'unannotated').sum()),
            author_celltype_counts=A.obs.author_celltype.value_counts().to_dict(), patients_by_panel=A.obs.drop_duplicates('patient_key').panel.value_counts().to_dict(),
            genes_measured_in_all_patients=int(A.var.measured_in_all_patients.sum())))
