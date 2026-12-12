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
sig['immuneHits']='PTPRC CD3D CD3E LST1 TYROBP CD68 CD79A'.split()
sig['epiHits']='EPCAM KRT8 KRT18 KRT19'.split()
weights=np.stack([v.isin(s)/v.isin(s).sum() for s in sig.values()],1)
def block(start):
    rows=l.row.values
    lo,hi=rows.searchsorted([start,start+50000])
    if hi==lo:return np.zeros((0,5))
    x=g.X
    ptr=x.indptr[start:start+50001].astype('int64')
    a,b=ptr[0],ptr[-1]
    mat=sp.csr_matrix((x.data[a:b],x.indices[a:b],ptr-a),shape=(len(ptr)-1,len(v)))
    return mat[rows[lo:hi]-start]@weights
with ThreadPoolExecutor(4) as pool:
    e=np.vstack(list(pool.map(block,range(0,g.obs.cell_id.shape[0],50000))))

import anndata as ad
d=pd.DataFrame(e,columns=list(sig),index=l.unit_id)
ok=(d.immuneHits==0)&(d.epiHits>0)
print('kept',ok.sum(),len(d))
clean=d[ok].groupby(level=0).mean()
clean['cleanN']=d[ok].groupby(level=0).size()
units=pd.Series(np.asarray(ad.io.read_elem(g.obs['unit_id'])),dtype=str).value_counts()
clean['purity']=meta.malignant_cells/units.reindex(meta.index)
print(clean.purity.describe())
clean.to_csv(out/'clean_PRIVATE.tsv',sep='\t')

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

prev=Path('20261213_T47_spatial_v1')

from scipy.stats import false_discovery_control
local=pd.read_table(out/'local_PRIVATE.tsv')
local.groupby(['neighbors','target','MMR']).r.agg(['size','median',lambda x:(x>0).sum()]).to_csv(out/'mmr.tsv',sep='\t')
u=pd.read_pickle(out/'pred_PRIVATE.pkl')
a=u.groupby('unit',observed=True).mean(numeric_only=True)
a[['CD4','CD8']]=u.groupby('unit',observed=True)[['CD4','CD8']].sum()
keys=pd.read_table(prev/'keys_PRIVATE.tsv',dtype=str).drop_duplicates('unit').set_index('unit')
a=a.join(keys[['patient_id','patient_id_rule']]).join(meta[['source','cancer','malignant_cells']]).join(pd.read_table(out/'clean_PRIVATE.tsv',index_col=0))
a['mac']=pd.read_table('20261212_T45_heterogeneity_myeloid_v1/mac_PRIVATE.tsv',index_col=0).mac
pb=Path('20261209_T4_ifn_mhc2_tex_adjustment_v1/outputs/pseudobulk')
e=pd.DataFrame(np.load(pb/'malignant_mean_X_PRIVATE.npy',mmap_mode='r'),index=pd.read_table(pb/'units.tsv',dtype=str).unit_id,columns=(pb/'genes.txt').read_text().splitlines())
a['immune']=e['PTPRC CD3D CD3E LST1 TYROBP CD68 CD79A'.split()].mean(1)
a['epith']=e['EPCAM KRT8 KRT18 KRT19'.split()].mean(1)
a['ifng']=pd.read_table(pb/'tcell_IFNG_by_unit.tsv',index_col=0)[['CD4T_IFNG_mean','CD8T_IFNG_mean']].mean(1)
a['hyp']=pos[mps[ids.index(6)]]
print(a.isna().sum())
rng=np.random.default_rng(48);rows=[];contrasts=[]
for ca,d in a.groupby('cancer'):
 for mode in ['base','min50','noPelka','hard','lowImmune']:
    if ca=='NSCLC' and mode=='noPelka':continue
    m=50 if mode=='min50' else 20
    b=d[(d.CD4>=m)&(d.CD8>=m)&(d.mac>=20)&(d.cleanN>=30)&(d.malignant_cells>=50)&(d.patient_id_rule!='assumed_one_unit_per_patient')].dropna()
    if mode=='noPelka':b=b[b.source!='GSE178341']
    if mode=='lowImmune':b=b[b.immune<=b.groupby('source').immune.transform(lambda v:v.quantile(.8))]
    h=b.groupby(['source','patient_id']).mean(numeric_only=True).reset_index()
    h=h[h.groupby('source').source.transform('size')>=3]
    s=h.source.to_numpy();gs=groups(s)
    if len(h)<10:continue
    cols=['MHCII']+[k+('hard' if mode=='hard' else '') for k in ['Tph','Tex','Treg']]
    v=center(h[cols].values,s)
    z=center(h[['immune','epith','ifng','purity','ISG','MHCI','hyp']].values,s)
    adj=v-z@np.linalg.lstsq(z,v,rcond=None)[0]
    r=norm(v)[:,0]@norm(v)[:,1:]
    perm=np.empty((9999,len(h)),int);cov=0
    for g in gs:
        perm[:,g]=g[rng.random((9999,len(g))).argsort(1)]
        w=v[rng.choice(g,(10000,len(g)))];w-=w.mean(1,keepdims=True);cov+=w.transpose(0,2,1)@w
    rr=cov[:,0,1:]/np.sqrt(cov[:,0,:1]*cov.diagonal(axis1=1,axis2=2)[:,1:])
    p=(1+(abs(norm(v)[:,0][perm]@norm(v)[:,1:])>=abs(r)-1e-12).sum(0))/10000
    for i,k in enumerate(cols[1:]):
        rows.append([ca,mode,len(h),len(gs),k,r[i],p[i],np.corrcoef(adj.T)[0,i+1]])
        if i<2:contrasts.append([ca,mode,k,r[i]-r[2],*np.nanquantile(rr[:,i]-rr[:,2],[.025,.975])])
f=pd.DataFrame(rows,columns='cancer mode n sources target r p partial'.split())
f['q']=false_discovery_control(f.p)
print(f.round(3));f.to_csv(out/'strict.tsv',sep='\t',index=False)
pd.DataFrame(contrasts,columns='cancer mode target delta low high'.split()).to_csv(out/'strictdelta.tsv',sep='\t',index=False)
