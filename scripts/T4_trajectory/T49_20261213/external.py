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
from pathlib import Path
import numpy as np,pandas as pd,anndata as ad,scipy.sparse as sp
root=Path('../data_expansion_20260909/processed')
out=Path(__file__).resolve().parent

last=Path('20261213_T48_v1')
from scipy.stats import false_discovery_control
u=pd.read_pickle(last/'pred_PRIVATE.pkl')
a=u.groupby('unit',observed=True).mean(numeric_only=True)
a[['CD4','CD8']]=u.groupby('unit',observed=True)[['CD4','CD8']].sum()
keys=pd.read_table(prev/'keys_PRIVATE.tsv',dtype=str).drop_duplicates('unit').set_index('unit')
a=a.join(keys[['patient_id','patient_id_rule']]).join(meta[['source','cancer','malignant_cells']]).join(pd.read_table(prev/'split_PRIVATE.tsv',index_col=0))
a['mac']=pd.read_table('20261212_T45_heterogeneity_myeloid_v1/mac_PRIVATE.tsv',index_col=0).mac

a=a[a.source.isin(['GSE161277','GSE188711','GSE200997'])].copy()
print(a.groupby('source')[['CD4','CD8']].min())
a=a[(a.CD4>=20)&(a.CD8>=20)&(a.malignant_cells>=50)]
a['id']=a.patient_id.where(a.patient_id_rule!='assumed_one_unit_per_patient',a.index.to_series())
a=a.groupby(['source','id']).mean(numeric_only=True).reset_index()
a=a.join(pd.DataFrame())
rng=np.random.default_rng(49);rows=[]
for mode in ['all','exclude200997','noAssumed','strict','hard','min50']+list(a.source.unique()):
 b=a.copy()
 if mode=='exclude200997':b=b[b.source!='GSE200997']
 if mode=='noAssumed':b=b[b.source=='GSE161277']
 if mode in a.source.values:b=b[b.source==mode]
 if mode=='min50':b=b[(b.CD4>=50)&(b.CD8>=50)]
 if mode=='strict':
    z=pd.read_table(last/'clean_PRIVATE.tsv',index_col=0)
    mapping=keys.copy();mapping['id']=mapping.patient_id.where(mapping.patient_id_rule!='assumed_one_unit_per_patient',mapping.index.to_series())
    z=z.join(mapping[['source','id']]);z=z[z.cleanN>=30].groupby(['source','id']).MHCII.mean()
    b=b.drop(columns='MHCII').join(z,on=['source','id']).dropna(subset=['MHCII'])
 b=b[b.groupby('source').source.transform('size')>=3]
 if len(b)<3:continue
 s=b.source.values;gs=groups(s)
 v=center(b[['MHCII']+[k+('hard' if mode=='hard' else '') for k in ['Tph','Tex','Treg']]].values,s)
 perm=np.empty((49999,len(b)),int)
 for g in gs:perm[:,g]=g[rng.random((len(perm),len(g))).argsort(1)]
 x=norm(v)[:,0];y=norm(v)[:,1:]
 for k,w in zip(['Tph','Tex','Treg','Tph-Treg','Tex-Treg'],[*y.T,y[:,0]-y[:,2],y[:,1]-y[:,2]]):
    r=x@w;p=(1+(np.abs(x[perm]@w)>=abs(r)-1e-10).sum())/50000
    rows.append([mode,len(b),len(gs),k,r,p])
f=pd.DataFrame(rows,columns='mode n sources target estimate p'.split());f['q']=f.groupby('mode').p.transform(false_discovery_control)
print(f.round(3));f.to_csv(out/'external.tsv',sep='\t',index=False)
