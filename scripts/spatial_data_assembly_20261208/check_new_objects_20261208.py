"""只读复核 2026-12-08 新建的对象：形状、整数计数、X 与 counts 层一致、坐标、键、回执大小。"""
import glob, json, os, h5py, numpy as np
O='${PANCANCER_ROOT}/Project_v5/data_expansion_20260909/processed'
tot={}
for d in ['GSE273952','GSE326101','GSE310352','XENIUM_10X_PUBLIC','GSE280315','COSMX_NSCLC_He2022','GSE320142','GSE316387','S-BIAD4387','SCP2510','GSE303070']:
    rec=json.load(open(f'{O}/{d}/assembly_receipt.json')); n=0; ok=0; cells=0; size=0
    for p in sorted(glob.glob(f'{O}/{d}/*.h5ad')):
        b=os.path.basename(p); r=rec.get(b, rec if rec.get('file','').endswith(b) else None)
        with h5py.File(p,'r') as f:
            sh=[int(x) for x in f['X'].attrs['shape']]; x=f['X/data']; c=f['layers/counts/data']
            k=min(200000,x.shape[0]); s=slice(x.shape[0]-k,x.shape[0])
            good=(x.shape==c.shape and (x[s]==c[s]).all() and (x[s]==np.round(x[s])).all() and f['obsm/spatial'].shape==(sh[0],2)
                  and not np.isnan(f['obsm/spatial'][:]).any() and all(q in f['obs'] for q in ('patient_key','section_key','fov_key','sample_key'))
                  and r is not None and r.get('bytes', r.get('size_bytes'))==os.path.getsize(p))
        n+=1; ok+=bool(good); cells+=sh[0]; size+=os.path.getsize(p)
        if not good: print('  PROBLEM', b, sh, 'receipt' , r is not None)
    print(f'{d}\tobjects={n}\tok={ok}\tobs={cells}\tGB={size/2**30:.2f}')
