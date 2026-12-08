"""只读重新统计：服务器上全部空间对象的数量、观测数、基因数、计数/坐标是否齐、患者与切片数；外加原始目录、残留 .part、配额。"""
import glob, os, subprocess, h5py, numpy as np
B=os.environ['SERVER_ROOT']; P=B+'/Pan-cancer/python/PanCancer'; W=B+'/from_WEHI_20261107'
L=P+'/Project_v2/Spatial/Spatial'; J=L+'/CM_validation_spatial_expansion_20260731'
V=P+'/Project_v5/spatial_expansion_20260903'; T=P+'/Project_v5/runs/20261203_tex_spatial_validation'
E=P+'/Project_v5/data_expansion_20260909'; O=E+'/processed'
PK=('patient_key','patient','patient_id','Patient','donor','donor_id','subject','case','Patient_ID','PatientID')
SK=('section_key','section','sample_key','sample','sample_id','library_id','slide','Sample','orig.ident','fov_key')
def shape(g):
    if isinstance(g,h5py.Dataset): return list(g.shape)
    s=g.attrs.get('shape', g.attrs.get('h5sparse_shape')); return [int(x) for x in s] if s is not None else None
def col(f,c):
    g=f['obs'][c]
    if isinstance(g,h5py.Group) and 'categories' in g:
        cats=g['categories'][:]; codes=np.unique(g['codes'][:]); return {str(cats[i].decode() if isinstance(cats[i],bytes) else cats[i]) for i in codes if i>=0}
    if isinstance(g,h5py.Dataset):
        v=g[:]
        if '__categories' in f['obs'] and c in f['obs/__categories']:
            cats=f['obs/__categories'][c][:]; return {str(cats[i].decode() if isinstance(cats[i],bytes) else cats[i]) for i in np.unique(v)}
        return {x.decode() if isinstance(x,bytes) else str(x) for x in np.unique(v)}
    return set()
def one(p):
    with h5py.File(p,'r') as f:
        sh=shape(f['X']); lay=list(f['layers'].keys()) if 'layers' in f else []; om=list(f['obsm'].keys()) if 'obsm' in f else []
        x=f['layers/counts'] if 'counts' in lay else f['X']; d=x['data'] if isinstance(x,h5py.Group) else x
        n=d.shape[0]; s=d[max(0,n-50000):n] if d.ndim==1 else d[:200]
        integer=bool(np.all(s==np.round(s))) and float(np.max(s))>=1
        obs=[k for k in f['obs'].keys() if not k.startswith('_')]
        pk=next((c for c in PK if c in obs),None); sk=next((c for c in SK if c in obs),None)
        return sh,'counts' in lay,'spatial' in om,integer,pk,(col(f,pk) if pk else set()),sk,(col(f,sk) if sk else set())
def objs(name, pattern):
    fs=sorted(glob.glob(pattern)); tot=0; genes=set(); pats=set(); secs=set(); pk=sk=None; ok=0; bad=[]; gb=0
    for p in fs:
        try: sh,cl,sp,it,pk,pv,sk,sv=one(p)
        except Exception as e: bad.append(os.path.basename(p)+':'+str(e)[:60]); continue
        tot+=sh[0]; genes.add(sh[1]); pats|=pv; secs|={os.path.basename(p)+'|'+x for x in sv} if sk in ('fov_key',) else sv; gb+=os.path.getsize(p)
        if sp and it: ok+=1
        else: bad.append(f'{os.path.basename(p)}: spatial={sp} counts_layer={cl} int={it}')
    unk=sum(1 for x in pats if x.startswith('unknown'))
    print(f"{name}\tobjects={len(fs)}\tok={ok}\tobs={tot}\tgenes={sorted(genes)[:3]}\tpatients={len(pats)}({pk};unknown={unk})\tsections={len(secs)}({sk})\tGB={gb/2**30:.2f}\tproblems={bad[:2]}")
print('### 已成对象 (ok = obsm/spatial + 整数计数)')
objs('BRCA_Wu2021_Visium', L+'/Wu2021_BRCA_atlas/processed/scanpy_visium_annotation_20260630/h5ad/samples/*.h5ad')
objs('BRCA_HER2ST', L+'/Andersson_et_al_2020/extracted/processed/scanpy_baseline_20260629/h5ad/sections/*.h5ad')
objs('GSE203612', V+'/processed/GSE203612/*.h5ad')
objs('RCC_GSE175540', V+'/processed/GSE175540/*.h5ad')
objs('cSCC_GSE144239', V+'/processed/GSE144239/*.h5ad')
objs('BRCA_Xenium_10x', V+'/processed/XENIUM_BREAST_10X/*.h5ad')
for g in ('GSE210041','GSE238264','GSE301720','GSE238145','TENX_VISIUM_HD_PROSTATE_FFPE','ZENODO_RCC_COSMX_ICI'):
    objs('J_'+g, J+f'/prepared/anndata/{g}/*.h5ad')
objs('MEL_Thrane', P+'/Project_v5/spatial_expansion_20260904/processed/melanoma_thrane__*.h5ad')
objs('NeoTRIP_IMC(蛋白)', T+'/inputs/NeoTRIP_QUICHE/nt_preprocessed.h5ad')
for d in sorted(os.listdir(O)):
    if os.path.isdir(f'{O}/{d}') and glob.glob(f'{O}/{d}/*.h5ad'):
        if d=='XENIUM_10X_PUBLIC':
            for p in sorted(glob.glob(f'{O}/{d}/*.h5ad')): objs('E_10x:'+os.path.basename(p).replace('.raw_spatial.h5ad',''), p)
        elif d=='GSE280315':
            for p in sorted(glob.glob(f'{O}/{d}/*.h5ad')): objs('E_GSE280315:'+os.path.basename(p).replace('.raw_spatial.h5ad',''), p)
        else: objs('E_'+d, f'{O}/{d}/*.h5ad')
def files(name, pattern):
    fs=[f for f in glob.glob(pattern, recursive=True) if os.path.isfile(f)]
    print(f"{name}\tfiles={len(fs)}\tGB={sum(os.path.getsize(f) for f in fs)/2**30:.2f}")
print('\n### 原生/表格输入（未成统一对象）')
files('TNBC_GSE348499 矩阵', T+'/inputs/GSE348499/*cell_feature_matrix.h5')
files('MEL_Xiao_IMC', T+'/inputs/Melanoma_Xiao_baseline/*'); files('MEL_Chakraborty_IMC', T+'/inputs/Melanoma_IMC_15124735/*')
files('HCC_SPARC_CODEX', T+'/inputs/HCC_SPARC_baseline/*'); files('RCC_Manley_Rds', P+'/Project_v5/spatial_expansion_20260904/raw/ccrcc_cosmx_manley2024/*')
files('lung_Prime5K', W+'/CM_validation_20261118_v1/sources/lung_prime5k_10x/*')
files('breast_6donor', P+'/Project_v3/runs/20261107_V4_breast_vascular_v1/spatial/**')
files('nicheverse', T+'/inputs/nicheverse_public_pilot/**')
print('\n### E/raw/spatial 各目录')
for d in sorted(os.listdir(E+'/raw/spatial')):
    q=E+'/raw/spatial/'+d
    if os.path.isdir(q): files(d, q+'/**')
print('\n### 残留 .part / 旧碎片')
for root in (E,T):
    for p in glob.glob(root+'/**/*.part', recursive=True): print(p.replace(P,'P'), os.path.getsize(p))
files('T/inputs/GSE316387 旧碎片', T+'/inputs/GSE316387/**'); files('T/inputs/S-BIAD4387 原生', T+'/inputs/S-BIAD4387/**')
print('\n### 配额'); print(subprocess.run('quota -g "$PROJECT_GROUP" 2>/dev/null | tail -2; df -h "$SERVER_ROOT" | tail -1; df -h /home | tail -1',shell=True,capture_output=True,text=True).stdout)
