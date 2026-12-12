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

from scipy.spatial import cKDTree
from scipy.stats import false_discovery_control,binomtest
a=ad.read_h5ad(next((root/'GSE303070').glob('*.raw_spatial.h5ad')))
o=a.obs.reset_index(drop=True);x=a.layers['counts'].tocsr()
tot=np.asarray(x.sum(1)).ravel()
def score(genes):
 return np.asarray(x[:,a.var_names.isin(genes)].sum(1)).ravel()/np.maximum(tot,1)
y=np.array([score(sets[6]-{'SPP1','FAP','CXCL8'}),score('HLA-DRA HLA-DRB1 HLA-DPA1 HLA-DPB1 HLA-DQA1 HLA-DQB1 CD74'.split())]).T
targets={'SPP1':('Macro','SPP1'),'FAP':('Fibro','FAP'),'CXCL8':('Fibro','CXCL8'),'Endo':('Endo',''),'CXCL13':('TCD4','CXCL13'),'FOXP3':('TCD4','FOXP3'),'Tex':('TCD8','LAG3 HAVCR2 PDCD1')}
vals={k:score(g.split()) for k,(l,g) in targets.items()}
rng=np.random.default_rng(48);rows=[]
for p,d in o[(o.Sample_type=='T')&(o.Manual_toplevel_pred!='QC_fail')].groupby('patient_key',observed=True):
 acc={}
 for _,b in d.groupby(['section_key','fov_key'],observed=True):
    ix=b.index.to_numpy();epi=np.flatnonzero(b.Manual_toplevel_pred.values=='Epi')
    if len(epi)<20 or len(ix)<52:continue
    coords=np.asarray(a.obsm['spatial'])[ix,:2]
    if not np.isfinite(coords).all():coords=b[['CenterX_global_px','CenterY_global_px']].values
    assert np.isfinite(coords).all() and len(np.unique(coords,axis=0))>len(ix)*.9
    nn=cKDTree(coords).query(coords[epi],k=51)[1][:,1:]
    for k,(l,g) in targets.items():
        j=int(k in ['CXCL13','FOXP3','Tex'])
        for size in [20,50]:
            nb=ix[nn[:,:size]];mask=(b.Manual_toplevel_pred.to_numpy()[nn[:,:size]]==l)
            n=mask.sum(1)
            w=(vals[k][nb]*mask).sum(1)/np.maximum(n,1) if g else n/size
            ok=n>=1 if g else np.ones(len(n),bool)
            ind=np.flatnonzero(ok)
            if len(ind)<10:continue
            for block in np.array_split(ind[np.argsort(tot[ix[epi[ind]]])],3):
                xx=y[ix[epi[block]],j];zz=w[block]
                xx=xx-xx.mean();zz=zz-zz.mean()
                if not xx.std()*zz.std():continue
                key=(size,k)
                if key not in acc:acc[key]=[0.,0.,0.,np.zeros(999),0]
                z=acc[key];z[0]+=xx@zz;z[1]+=xx@xx;z[2]+=zz@zz
                z[3]+=rng.permuted(np.broadcast_to(xx,(999,len(xx))),axis=1)@zz
                z[4]+=len(xx)
 for (size,k),(r,xx,zz,null,n) in acc.items():
    if n<50:continue
    rows.append([p,str(d['MMR status'].iloc[0]),size,k,n,r/np.sqrt(xx*zz),(1+(null>=r-1e-12).sum())/1000])
f=pd.DataFrame(rows,columns='patient MMR neighbors target n r p'.split())
f.to_csv(out/'local_PRIVATE.tsv',sep='\t',index=False)
print(f.groupby('MMR').patient.nunique())
res=[]
for (size,k),b in f.groupby(['neighbors','target']):
 n=len(b);posi=(b.r>0).sum()
 res.append([size,k,n,posi,b.r.median(),(b.p<.05).sum(),binomtest(posi,n,.5,alternative='greater').pvalue])
u=pd.DataFrame(res,columns='neighbors target donors positive median nominal signP'.split())
u['q']=false_discovery_control(u.signP);print(u);u.to_csv(out/'local.tsv',sep='\t',index=False)
