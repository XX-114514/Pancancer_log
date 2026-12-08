"""Read-only status check of spatial datasets on the server: existence, object shape, counts layer, coordinates, sample keys."""
import glob, json, os, sys, collections
import h5py, numpy as np
B='${SERVER_ROOT}'; P=B+'/Pan-cancer/python/PanCancer'; W=B+'/from_WEHI_20261107'
L=P+'/Project_v2/Spatial/Spatial'; J=L+'/CM_validation_spatial_expansion_20260731'
V=P+'/Project_v5/spatial_expansion_20260903'; T=P+'/Project_v5/runs/20261203_tex_spatial_validation'
E=P+'/Project_v5/data_expansion_20260909'
def shape(g):
    if isinstance(g,h5py.Dataset): return list(g.shape)
    s=g.attrs.get('shape', g.attrs.get('h5sparse_shape')); return [int(x) for x in s] if s is not None else None
def h5ad(p):
    try:
        with h5py.File(p,'r') as f:
            sh=shape(f['X']); lay=list(f['layers'].keys()) if 'layers' in f else []
            om=list(f['obsm'].keys()) if 'obsm' in f else []
            obs=[k for k in f['obs'].keys() if not k.startswith('_')]
            xdt=None
            x=f['layers/counts'] if 'counts' in lay else f['X']
            d=x['data'] if isinstance(x,h5py.Group) else x
            samp=d[:20000] if d.shape[0] else np.array([0])
            integer=bool(np.all(samp==np.round(samp))) ; mx=float(np.max(samp))
            return dict(shape=sh,counts_layer='counts' in lay,spatial='spatial' in om,int_like=integer,max_sampled=mx,obs=obs)
    except Exception as e:
        return dict(error=str(e)[:120])
def objs(name, pattern, keys=('patient','donor','sample','section','slide','fov','response','library','pathology')):
    fs=sorted(glob.glob(pattern)); tot=0; bad=[]; ok=0; shapes=[]; kcols=set(); genes=set()
    for p in fs:
        r=h5ad(p)
        if 'error' in r or not r['shape']: bad.append((os.path.basename(p),r.get('error','noshape'))); continue
        tot+=r['shape'][0]; genes.add(r['shape'][1]); shapes.append(r['shape'][0])
        if r['spatial'] and r['int_like']: ok+=1
        else: bad.append((os.path.basename(p),'spatial=%s counts_layer=%s int=%s'%(r['spatial'],r['counts_layer'],r['int_like'])))
        kcols|={c for c in r['obs'] if any(k in c.lower() for k in keys)}
    print(f"{name}\tfiles={len(fs)}\tok={ok}\tobs_total={tot}\tgenes={sorted(genes)[:4]}\tper_file_min_max={[min(shapes),max(shapes)] if shapes else None}\tkeys={sorted(kcols)[:10]}\tproblems={bad[:3]}")
def files(name, pattern, show=0):
    fs=sorted(glob.glob(pattern, recursive=True)); fs=[f for f in fs if os.path.isfile(f)]
    sz=sum(os.path.getsize(f) for f in fs)
    print(f"{name}\tfiles={len(fs)}\tGB={sz/2**30:.2f}\t{[os.path.basename(f) for f in fs[:show]]}")
print('### h5ad objects (ok = has obsm/spatial and integer-like counts)')
objs('BRCA Wu combined', L+'/Wu2021_BRCA_atlas/processed/scanpy_visium_annotation_20260630/h5ad/*.h5ad')
objs('BRCA Wu per-sample', L+'/Wu2021_BRCA_atlas/processed/scanpy_visium_annotation_20260630/h5ad/samples/*.h5ad')
objs('BRCA HER2ST combined', L+'/Andersson_et_al_2020/extracted/processed/scanpy_baseline_20260629/h5ad/*.h5ad')
objs('BRCA HER2ST sections', L+'/Andersson_et_al_2020/extracted/processed/scanpy_baseline_20260629/h5ad/sections/*.h5ad')
objs('GSE203612 (multi-cancer)', V+'/processed/GSE203612/*.h5ad')
objs('RCC GSE175540', V+'/processed/GSE175540/*.h5ad')
objs('cSCC GSE144239', V+'/processed/GSE144239/*.h5ad')
objs('BRCA 10x Xenium Rep1/2', V+'/processed/XENIUM_BREAST_10X/*.h5ad')
objs('ccRCC GSE273952', P+'/Project_v2/Downstream/0716_Data/raw_geo_supplements/QC_adata/GSE273952_QC_adata.h5ad')
for g in ('GSE210041','GSE238264','GSE301720','GSE238145','TENX_VISIUM_HD_PROSTATE_FFPE','ZENODO_RCC_COSMX_ICI'):
    objs('J '+g, J+f'/prepared/anndata/{g}/*.h5ad')
objs('MEL Thrane', P+'/Project_v5/spatial_expansion_20260904/processed/melanoma_thrane__*.h5ad')
objs('TNBC NeoTRIP IMC', T+'/inputs/NeoTRIP_QUICHE/nt_preprocessed.h5ad')
objs('NSCLC SCP2510', E+'/processed/SCP2510/*.h5ad')
objs('CRC GSE303070', E+'/processed/GSE303070/*.h5ad')
objs('RCC S-BIAD4387 Xenium', E+'/processed/S-BIAD4387/*.h5ad')
objs('prostate HD 16/32um', P+'/Project_v3/runs/20260725_120105_unified_pancancer_covarnet/10_spatial_deconvolution/20260802_direct_inputs_v1/objects/hd_aggregated/*.h5ad')
print('\n### native / tabular inputs')
files('TNBC GSE348499 matrices', T+'/inputs/GSE348499/*cell_feature_matrix.h5')
files('TNBC GSE348499 all files', T+'/inputs/GSE348499/*')
print('  GSE348499 name patterns:', dict(collections.Counter(os.path.basename(f).split('_',2)[-1] for f in glob.glob(T+'/inputs/GSE348499/*') if os.path.isfile(f)).most_common(8)))
files('RCC S-BIAD4387 matrices', T+'/inputs/S-BIAD4387/*/cell_feature_matrix.h5')
files('RCC S-BIAD4387 centroids', T+'/inputs/S-BIAD4387/*/cells.parquet')
files('RCC S-BIAD4387 leftover .part', T+'/inputs/S-BIAD4387/*/*.part')
files('MEL Xiao IMC', T+'/inputs/Melanoma_Xiao_baseline/*', 8)
files('MEL Chakraborty IMC', T+'/inputs/Melanoma_IMC_15124735/*', 8)
files('HCC SPARC CODEX', T+'/inputs/HCC_SPARC_baseline/*', 8)
files('MEL GSE316387', T+'/inputs/GSE316387/**', 3)
files('nicheverse', T+'/inputs/nicheverse_public_pilot/**')
files('RCC Manley Rds', P+'/Project_v5/spatial_expansion_20260904/raw/ccrcc_cosmx_manley2024/*', 5)
files('NSCLC CosMx tars', P+'/Project_v5/xenium_cosmx_20260904/raw/cosmx_nsclc/*', 8)
files('colon Xenium outs', L+'/Covarnet_ST/raw_data/10x/Xenium_V1_hColon_*', 6)
files('CRC VisiumHD GSE280315', E+'/raw/spatial/GSE280315/**')
files('MERFISH GSE327192', E+'/raw/spatial/GSE327192/**')
files('PDAC GSE310352', E+'/raw/spatial/GSE310352/**')
files('lung Prime5K', W+'/CM_validation_20261118_v1/sources/lung_prime5k_10x/*', 6)
files('GSE320142 anywhere', P+'/Project_v5/runs/20261203_tex_spatial_validation/**/*GSM9535605*', 5)
files('breast 6-donor dir', P+'/Project_v3/runs/20261107_V4_breast_vascular_v1/spatial/**', 6)
print('  breast 6-donor subdirs:', sorted(os.listdir(P+'/Project_v3/runs/20261107_V4_breast_vascular_v1/spatial'))[:20] if os.path.isdir(P+'/Project_v3/runs/20261107_V4_breast_vascular_v1/spatial') else 'missing')

print('\n### receipts')
for d in ('SCP2510','GSE303070','S-BIAD4387'):
    r=json.load(open(E+f'/processed/{d}/assembly_receipt.json')); p=glob.glob(E+f'/processed/{d}/*.h5ad')[0]
    print(d, 'receipt_bytes_match=', r.get('bytes', r.get('size_bytes'))==os.path.getsize(p), os.path.getsize(p), sorted(os.listdir(E+f'/processed/{d}')))
