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

import zarr,scipy.sparse as sp
from concurrent.futures import ThreadPoolExecutor
g=zarr.open(str(Path(__import__('os').environ['T4_REFERENCE_ROOT']) / 'zarr/integration_v2.zarr'),'r')
l=pd.read_table(base/'outputs/gavish2023/malignant_states/malignant_cell_states_PRIVATE.tsv.gz',usecols=['cell_id','unit_id'],dtype=str)
l=l[l.unit_id.isin(meta.index[meta.cancer.isin(['Colorectal_cancer','NSCLC'])])].copy()
l['row']=pd.Index(g.obs.cell_id[:]).get_indexer(l.cell_id)
print(len(l),l.row.min())
assert l.row.min()>=0
l=l.sort_values('row')
v=pd.Index(g.var['_index'][:])
sig={'MHCI':'HLA-A HLA-B HLA-C TAP1 TAP2 B2M'.split(),'MHCII':'HLA-DRA HLA-DRB1 HLA-DPA1 HLA-DPB1 HLA-DQA1 HLA-DQB1 CD74'.split(),'ISG':sorted(i for i in sets[17] if not i.startswith(('HLA','PSMB','TAP','CXCL')) and i not in ['CD74','B2M'])}
print(sig)
weights=np.stack([v.isin(s)/v.isin(s).sum() for s in sig.values()],1)
def block(start):
    rows=l.row.values
    lo,hi=rows.searchsorted([start,start+50000])
    if hi==lo:return np.zeros((0,3))
    x=g.X
    ptr=x.indptr[start:start+50001].astype('int64')
    a,b=ptr[0],ptr[-1]
    mat=sp.csr_matrix((x.data[a:b],x.indices[a:b],ptr-a),shape=(len(ptr)-1,len(v)))
    return mat[rows[lo:hi]-start]@weights
with ThreadPoolExecutor(4) as pool:
    e=np.vstack(list(pool.map(block,range(0,g.obs.cell_id.shape[0],50000))))
pd.DataFrame(e,columns=list(sig),index=l.unit_id).groupby(level=0).mean().to_csv(out/'split_PRIVATE.tsv',sep='\t')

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
 s=h.source.to_numpy();gs=groups(s)
 perm=np.empty((9999,len(h)),int)
 for g in gs:perm[:,g]=g[rng.random((9999,len(g))).argsort(1)]
 for k,targets in {k:'Tex Treg Tph CXCL9 cDC1' for k in sig}.items():
    for t in targets.split():
        if t not in h:continue
        v=center(h[[k,t]].values,s)
        if min(v.std(0))<1e-10:continue
        x,y=norm(v).T;r=x@y
        p=(1+(abs(x[perm]@y)>=abs(r)-1e-12).sum())/10000
        drops=[]
        for g in gs:
            w=np.delete(v,g,0)
            drops.append(np.corrcoef(w.T)[0,1])
            detail.append([ca,k,t,s[g[0]],len(g),np.corrcoef(v[g].T)[0,1],drops[-1]])
        z=center(h[['MP17','Hyp']].values,s)
        adj=np.corrcoef((v-z@np.linalg.lstsq(z,v,rcond=None)[0]).T)[0,1] if k=='Tex' else np.nan
        rows.append([ca,k,t,len(h),r,p,min(drops),max(drops),adj])
f=pd.DataFrame(rows,columns='cancer axis target n r p min max adjusted'.split())
f['q']=false_discovery_control(f.p)
print(f.round(3).to_string(index=False))
f.to_csv(out/'split.tsv',sep='\t',index=False)
pd.DataFrame(detail,columns='cancer axis target source n r omitted'.split()).to_csv(out/'splitdetail.tsv',sep='\t',index=False)
