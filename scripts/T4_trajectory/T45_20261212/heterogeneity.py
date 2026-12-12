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

def corr(a,b):
    den=np.linalg.norm(a)*np.linalg.norm(b)
    return a@b/den if den>1e-10 else np.nan
rng=np.random.default_rng(4512)
results=[]
details=[]
influence=[]
for minimum in [50,200]:
    mask=meta.malignant_cells.values>=minimum
    s=source[mask]
    f=folds[mask]
    cancer=meta.cancer.values[mask]
    x=center(pos.loc[mask,mps].values,s)
    for mp,target in [(6,caf),(17,'Mye_cDC1_CLEC9A')]:
        y=pos.loc[mask,target].values
        for mode in ['positive','pc']:
            a=project(x,mode,np.ones(len(x),bool))[:,ids.index(mp)]
            for ca in np.unique(cancer):
                keep=cancer==ca
                src=s[keep]
                xx=center(a[keep],src)
                yy=center(y[keep],src)
                valid=[]
                for g in groups(src):
                    r=corr(xx[g],yy[g])
                    details.append([minimum,mp,mode,ca,src[g[0]],len(g),r])
                    if len(g)>=5 and np.isfinite(r):valid.append(g)
                if not valid: continue
                ix=np.concatenate(valid)
                r=corr(xx[ix],yy[ix])
                drop=[corr(xx[np.setdiff1d(ix,g)],yy[np.setdiff1d(ix,g)]) for g in valid] if len(valid)>1 else [np.nan]
                null=np.zeros(4999)
                for g in valid:
                    null+=xx[g][rng.random((4999,len(g))).argsort(axis=1)]@yy[g]
                p=(1+sum(abs(null)>=abs(xx[ix]@yy[ix])-1e-12))/5000
                results.append([minimum,mp,mode,ca,len(ix),len(valid),sum(xx[g]@yy[g]>0 for g in valid),r,min(drop),p])
        if mp==6:
            test=f==1
            b=center(y,s)
            v=project(x,'pc',~test)[:,ids.index(6)]
            raw=x[:,ids.index(6)]
            print(minimum,'fold2',corr(raw[test],b[test]),corr(v[test],b[test]))
            for key in [s,cancer]:
                for name in np.unique(key[test]):
                    part=test&(key==name)
                    other=test&~part
                    influence.append([minimum,'source' if key is s else 'cancer',name,','.join(np.unique(cancer[part])),part.sum(),corr(raw[part],b[part]),corr(v[part],b[part]),corr(v[other],b[other]),v[part]@b[part]/(np.linalg.norm(v[test])*np.linalg.norm(b[test]))])
d=pd.DataFrame(results,columns='minimum mp mode cancer n studies positive r min_drop p'.split())
from scipy.stats import false_discovery_control
d['q']=false_discovery_control(d.p)
d.to_csv(out/'cancers.tsv',sep='\t',index=False)
pd.DataFrame(details,columns='minimum mp mode cancer source n r'.split()).to_csv(out/'sources.tsv',sep='\t',index=False)
h=pd.DataFrame(influence,columns='minimum type name cancers n raw pc without contribution'.split())
h.to_csv(out/'influence.tsv',sep='\t',index=False)
print(d[d.studies>=2].round(3).to_string(index=False))
print(h[h.type=='source'].sort_values('contribution').head(8).round(3).to_string(index=False))
