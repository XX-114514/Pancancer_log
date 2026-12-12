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

from scipy.stats import false_discovery_control
print(tme,sets[17])
keys=pd.read_table(out/'keys_PRIVATE.tsv',dtype=str).drop_duplicates('unit').set_index('unit')
a=pd.read_table(out/'states_PRIVATE.tsv',index_col=0).join(keys[['patient_id','patient_id_rule']]).join(meta[['source','cancer','malignant_cells']])
a['mac']=pd.read_table('20261212_T45_heterogeneity_myeloid_v1/mac_PRIVATE.tsv',index_col=0).mac
for k in ['cluster12','cluster20','SPP1hi']:
 a[k]*=a.mac/pd.read_table(out/'mye_PRIVATE.tsv',index_col=0).iloc[:,0]
for k,v in dict(Hyp=mps[ids.index(6)],MP17=mps[ids.index(17)],CAF=caf,tip=tip,Tex=tex,Treg=treg,cDC1='Mye_cDC1_CLEC9A').items():a[k]=pos[v]
for v in tme:
 if 'CXCL13' in v and 'CD4' in v:a['Tph']=pos[v]
a=a.join(pd.read_table(out/"split_PRIVATE.tsv",index_col=0))
rng=np.random.default_rng(47);rows=[];detail=[]
for ca,d in a.groupby('cancer'):
 u=d[(d.mac>=20)&(d.malignant_cells>=50)&(d.patient_id_rule!='assumed_one_unit_per_patient')]
 h=u.groupby(['source','patient_id']).mean(numeric_only=True).reset_index()
 h=h[h.groupby('source').source.transform('size')>=3]
 h=h[h.source!='GSE178341']
 s=h.source.to_numpy();gs=groups(s)
 perm=np.empty((9999,len(h)),int)
 for g in gs:perm[:,g]=g[rng.random((9999,len(g))).argsort(1)]

 cols=['MHCII','ISG','MHCI','Tex','Tph','Treg','Hyp','cluster20','SPP1expr','CAF','tip']
 v=h[cols].values
 def corr(arr):
    c=sum((lambda z:z.transpose(0,2,1)@z)(b-b.mean(1,keepdims=True)) for b in arr)
    d=np.sqrt(c.diagonal(axis1=1,axis2=2))
    return c/(d[:,None,:]*d[:,:,None])
 b=corr([v[rng.choice(g,(10000,len(g)))] for g in gs])
 r=corr([v[g][None] for g in gs])
 def calc(m):
    return {'II-CD4 minus II-Treg':m[:,0,4]-m[:,0,5],'II-Tex minus II-Treg':m[:,0,3]-m[:,0,5],'II-CD4 minus ISG-CD4':m[:,0,4]-m[:,1,4],'II-Tex minus ISG-Tex':m[:,0,3]-m[:,1,3],'Hyp-cluster20':m[:,6,7],'Hyp-SPP1expr':m[:,6,8],'Hyp-CAF':m[:,6,9],'Hyp-tip':m[:,6,10]}
 for k,x in calc(b).items():rows.append([ca,k,calc(r)[k][0],*np.nanquantile(x,[.025,.975])])
 for t in ['Tex','Tph','Treg']:
    z=center(h[['ISG','MHCI','Hyp']].values,s);w=center(h[['MHCII',t]].values,s)
    print(ca,t,np.corrcoef((w-z@np.linalg.lstsq(z,w,rcond=None)[0]).T)[0,1])
f=pd.DataFrame(rows,columns=['cancer','test','estimate','low','high'])
print(f);f.to_csv(out/'exclude.tsv',sep='\t',index=False)
