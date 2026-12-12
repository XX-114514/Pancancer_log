from scipy.stats import false_discovery_control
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
import scanpy as sc
from sklearn.decomposition import PCA
from sklearn.cluster import KMeans
a=sc.read_h5ad(prev/'mac_PRIVATE.h5ad')
signatures={'SPP1':'SPP1 LGALS3 MMP9 MMP12 ITGAV','lipid':'TREM2 APOE LPL CD9 GPNMB','IFN':'CXCL9 CXCL10 CXCL11 STAT1 ISG15','APC':'HLA-DRA HLA-DPA1 CD74','C1Q':'C1QA C1QB C1QC','resident':'FOLR2 SELENOP LYVE1 MRC1','alveolar':'FABP4 PPARG MARCO','inflammatory':'CXCL8 CXCL2 CXCL3 IL1B','mono':'FCN1 VCAN S100A8 S100A9','cycling':'MKI67 TOP2A'}
use={k:[g for g in v.split() if g in a.var_names] for k,v in signatures.items()}
print(use)
rows=[]
for ca in ['Colorectal_cancer','NSCLC']:
 b=a[meta.loc[a.obs.unit,'cancer'].values==ca].copy()
 src=b.obs.source.to_numpy()
 sc.pp.highly_variable_genes(b,n_top_genes=2000,flavor='cell_ranger',batch_key='source')
 h=b.var.highly_variable&~b.var_names.str.startswith(('MT-','RPS','RPL'))
 def standard(x):
    z=center(x,src)
    return np.clip(z/np.maximum(.1,z.std(0)),-5,5)

 s=pd.DataFrame({k:standard(b[:,v].X.toarray()).mean(1) for k,v in use.items()})
 s['depth']=b.X.getnnz(axis=1)
 s['unit']=b.obs.unit.values
 hit=b[:,'SPP1'].X.toarray().ravel()>0
 core=hit&(s.SPP1>.5)
 infl=s.inflammatory>.5
 s['core']=core;s['infl_core']=core&infl;s['noninfl_core']=core&~infl
 s['lipid_core']=core&(s.lipid>.5);s['nonlipid_core']=core&(s.lipid<=.5)
 s['remodel']=hit&(b[:,use['SPP1'][1:]].X.getnnz(axis=1)>=2)
 s['infl_only']=infl&~core
 h=h&~b.var_names.isin(sum(use.values(),[]))
 pc=PCA(n_components=30,svd_solver='randomized',random_state=48).fit_transform(standard(b[:,h].X.toarray()))
 for k in [12,20]:
    lab=KMeans(n_clusters=k,n_init=8,random_state=48).fit_predict(pc)
    m=s.groupby(lab).mean(numeric_only=True);m['n']=np.bincount(lab)
    m.to_csv(out/f'{ca}_{k}_blind.tsv',sep='\t')
    s['top'+str(k)]=lab==m.core.idxmax()
    s['blind'+str(k)]=np.isin(lab,m.index[m.core>=.5])
 print(ca,len(s),s[['core','infl_core','lipid_core','blind12','blind20']].sum())
 rows.append(s)
a=pd.concat(rows).groupby('unit').mean(numeric_only=True)

keys=pd.read_table(prev/'keys_PRIVATE.tsv',dtype=str).drop_duplicates('unit').set_index('unit')
a=a.join(keys[['patient_id','patient_id_rule']]).join(meta[['source','cancer','malignant_cells']])
a['mac']=pd.read_table('20261212_T45_heterogeneity_myeloid_v1/mac_PRIVATE.tsv',index_col=0).mac

a['Hyp']=pos[mps[ids.index(6)]]
a['ratio']=a.mac/pd.read_table(prev/'mye_PRIVATE.tsv',index_col=0).iloc[:,0]
rng=np.random.default_rng(47);rows=[];detail=[]
for ca,d in a.groupby('cancer'):
 u=d[(d.mac>=20)&(d.malignant_cells>=50)&(d.patient_id_rule!='assumed_one_unit_per_patient')]
 h=u.groupby(['source','patient_id']).mean(numeric_only=True).reset_index()
 h=h[h.groupby('source').source.transform('size')>=3]
 s=h.source.to_numpy();gs=groups(s)
 perm=np.empty((9999,len(h)),int)
 for g in gs:perm[:,g]=g[rng.random((9999,len(g))).argsort(1)]

 for t in 'core infl_core noninfl_core lipid_core nonlipid_core remodel infl_only blind12 blind20 top12 top20'.split():
    for den in ['mac','mye']:
        y=h[t].values if den=='mac' else u.assign(f=u[t]*u.ratio).groupby(['source','patient_id']).f.mean().reindex(pd.MultiIndex.from_frame(h[['source','patient_id']])).values
        v=center(np.column_stack([h.Hyp,y]),s)
        if v[:,1].std()<1e-10:continue
        x,y=norm(v).T;r=x@y
        p=(1+(abs(x[perm]@y)>=abs(r)-1e-12).sum())/10000
        z=center(h[['depth','alveolar','lipid','inflammatory','ratio']].values,s)
        adj=np.corrcoef((v-z@np.linalg.lstsq(z,v,rcond=None)[0]).T)[0,1]
        rows.append([ca,t,den,len(h),r,p,adj])
f=pd.DataFrame(rows,columns='cancer state denom n r p partial'.split())
f['q']=false_discovery_control(f.p)
f.to_csv(out/'mac.tsv',sep='\t',index=False);print(f.round(3))
