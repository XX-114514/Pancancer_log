"""Run from the project runs directory. Source-blocked exploratory bipartite analysis."""
from pathlib import Path
import re
import numpy as np
import pandas as pd
import networkx as nx
from scipy.stats import spearmanr

out = Path(__file__).resolve().parent
base = Path("20261207_integration_v2_tumor_covarnet_v1")
alt = Path("20261209_integration_v2_tumor_covarnet_robustness_v1/outputs/variants/posfrac24")
orig = base / "outputs/gavish2023/covarnet/tumor_units"
fold = pd.read_table("20261212_T43_covarnet_loso_v1/folds.tsv").set_index("source").fold
genes = pd.read_table(base/"resources/gavish2023/gavish2023_malignant_MPs_long.tsv")
sets = {int(re.match(r"MP(\d+)",name)[1]): set(g.gene) for name,g in genes.groupby("mp")}
meta = pd.read_table(orig/"unit_metadata.tsv",index_col=0)
meta.index = meta.index.astype(str).str.removeprefix("unit:")
assert meta.index.is_unique and len(meta)==901
def read(d):
    frame = pd.read_table(d/"frequency.tsv",index_col=0).iloc[:,1:].T
    frame.index = frame.index.str.removeprefix("unit:")
    return frame.loc[meta.index]

pos, old = read(alt), read(orig)
np.testing.assert_allclose(pos.iloc[:,:44],old.iloc[:,:44])
mps = list(pos.columns[44:68])
ids = [int(p[6:8]) for p in mps]
tme = list(pos.columns[:44])
caf, tip, tex, treg = "Str_CAF-inflam_CXCL8","Endo_tip_ESM1","CD8T_Tex_LAG3","CD4T_Treg_FOXP3"
pairs = np.triu_indices(24,1)
overlap = np.array([len(sets[ids[i]] & sets[ids[j]]) for i,j in zip(*pairs)])
source = meta.source.to_numpy()
folds = meta.source.map(fold).to_numpy()
assert np.isfinite(folds).all()
def groups(s):
    return [np.flatnonzero(s==name) for name in np.unique(s)]
def center(a,s):
    b=a.copy()
    for g in groups(s):
        b[g]-=b[g].mean(0)
    return b
def norm(a):
    return a/np.maximum(np.linalg.norm(a,axis=0),1e-12)
def project(x,mode,train):
    z=x/np.maximum(x[train].std(0),1e-12)
    if mode=="pc":
        v=np.linalg.svd(z[train],full_matrices=False)[2][0]
        z=z-np.outer(z@v,v)
    return z
from pathlib import Path
import numpy as np,pandas as pd,anndata as ad,scipy.sparse as sp
root=Path('../data_expansion_20260909/processed')
out=Path(__file__).resolve().parent

from scipy.stats import rankdata
rows=[];coverage=[]
for folder in ['GSE280315','SCP2510','GSE303070','COSMX_NSCLC_He2022']:
 for path in sorted((root/folder).glob('*.raw_spatial.h5ad')):
    if folder not in ['GSE280315','GSE303070'] or 'NAT' in path.name:continue
    a=ad.read_h5ad(path);x=a.layers['counts'].tocsr();o=a.obs
    def counts(gs):
        return np.asarray(x[:,a.var_names.isin(gs)].sum(1)).ravel()
    hd=folder=='GSE280315';mf=folder=='SCP2510'
    if hd:
        l=o.DeconvolutionLabel1.astype(str);print(path.name,l.unique())
        masks=[l.str.startswith('Tumor'),l=='Macrophage',l=='CAF',l=='Endothelial',l.str.contains('CD8')]
    elif mf:
        l=o.type_lvl1;t=o.type_lvl2.astype(str)
        masks=[l=='Epithelial',t.str.endswith('Macrophage'),l=='Fibroblast',l=='Endothelial',t.str.contains('CD8')]
    elif folder=='GSE303070':
        masks=[(o.Sample_type=='T')&(o.Manual_toplevel_pred==k) for k in ['Epi','Macro','Fibro','Endo','TCD8']]
    else:
        mat=np.array([counts(s.split()) for s in ['EPCAM KRT8 KRT18 KRT19','CD68 C1QA CD163 CSF1R TYROBP','COL1A1 DCN PDGFRA','PECAM1 VWF','CD3D CD3E CD8A']])
        masks=[(v>0)&(v==mat.max(0))&((mat==mat.max(0)).sum(0)==1) for v in mat]
    masks.append(l=='CD4 T cell' if hd else (o.Sample_type=='T')&(o.Manual_toplevel_pred=='TCD4'))
    print(folder,[m.sum() for m in masks])
    spec={'MHCII':(0,'HLA-DRA HLA-DRB1 HLA-DPA1 HLA-DPB1 HLA-DQA1 HLA-DQB1 CD74'),'CD4CXCL13':(5,'CXCL13'),'Treg':(5,'FOXP3'),'SPP1':(1,'SPP1'),'CAF':(2,'CXCL8'),'tip':(3,'ESM1'),'CXCL':(1,'CXCL9 CXCL10 CXCL11'),'APC':(1,'CD74 HLA-DRA HLA-DPA1'),'Tex':(4,'LAG3 PDCD1 HAVCR2'),'MHC1':(0,'HLA-A HLA-B HLA-C TAP1 TAP2 B2M')}
    drop=set(' '.join(v for i,v in spec.values()).split())
    for k,j in [('Hyp',6),('IFN',17)]:spec[k]=(0,' '.join(sorted(sets[j]-drop)))
    data={}
    for i,m in enumerate(masks):
        data['n'+str(i)]=np.asarray(m,dtype=float)
        data['d'+str(i)]=data['n'+str(i)]*np.asarray(x.sum(1)).ravel()
    for k,(i,v) in spec.items():
        hits=sorted(set(a.var_names)&set(v.split()))
        coverage.append((folder,k,len(hits),','.join(hits)))
        data[k]=counts(hits)*data['n'+str(i)]
    for scale in ([128,256] if hd else [200,400] if mf else [0]):
        df=pd.DataFrame(data)
        df['p']=o.patient_key.astype(str).values;df['s']=o.section_key.astype(str).values
        if scale:
            xy=o[['array_row','array_col']].values*8 if hd else np.asarray(a.obsm['spatial'])[:,:2]
            df['x'],df['y']=(xy//scale).T
        else:df['x']=o.fov_key.astype(str).values;df['y']=0
        z=df.groupby(['p','s','x','y']).sum()
        for k,(i,v) in spec.items():
            z[k]=(z[k]/z['d'+str(i)].replace(0,np.nan)).where(z['n'+str(i)]>=(5 if i==0 else 3))
        for p,b in z.groupby(level=0):
            for prog,targets in [('MHCII',['CD4CXCL13','Treg','Tex','CXCL','APC'])]:
                for target in targets:
                    q=b[[prog,target]].dropna()
                    if len(q)<8 or q.nunique().min()<3:continue
                    r=q.corr(method='spearman').iloc[0,1]
                    rows.append([folder,p,scale,prog,target,len(q),r])
    pd.DataFrame(coverage,columns=['dataset','node','n','genes']).drop_duplicates().to_csv(out/'coverage2.tsv',sep='\t',index=False)
    f=pd.DataFrame(rows,columns=['dataset','patient','scale','axis','target','regions','rho'])
    f.to_csv(out/'geo2_PRIVATE.tsv',sep='\t',index=False)
    f.groupby(['dataset','scale','axis','target']).rho.agg(['size','median',lambda s:(s>0).sum()]).to_csv(out/'spatial2.tsv',sep='\t')
    del a,x
