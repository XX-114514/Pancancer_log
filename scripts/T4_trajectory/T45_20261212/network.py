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

def correlation(a,b):
    return norm(a).T @ norm(b)
counts=pd.read_table(out/'mac_PRIVATE.tsv',index_col=0).reindex(meta.index)
nodes=['SPP1','TREM2','CXCL','CXCL_IFN','SPP1_support','TREM2_support','CXCL_support']
records=[]
for minimum,depth,denom in [(50,20,'mye'),(200,20,'mye'),(50,50,'mye'),(50,20,'mac')]:
    mask=(meta.malignant_cells.values>=minimum)&(counts.mac.values>=depth)
    s=source[mask]
    f=folds[mask]
    gs=groups(s)
    target=pos[tme].join(counts[nodes].div(counts[denom],axis=0))
    y=center(target.loc[mask].values,s)
    assert np.isfinite(y).all()
    for mode in ['positive','pc']:
        x=center(pos.loc[mask,mps].values,s)
        z=project(x,mode,np.ones(len(x),bool))
        train_r,test_r=[],[]
        for k in range(5):
            test=f==k
            u=project(x,mode,~test)
            train_r.append(correlation(u[~test],y[~test]))
            test_r.append(correlation(u[test],y[test]))
        train_r,test_r=map(np.array,[train_r,test_r])
        a,b=norm(z),norm(y)
        obs=a.T@b
        # Exact variance of a dot product under independent within-source permutations.
        var=sum(np.outer((a[g]**2).sum(0),(b[g]**2).sum(0))/(len(g)-1) for g in gs if len(g)>1)
        sd=np.sqrt(np.maximum(var,1e-30))
        rng=np.random.default_rng(20261212)
        anchors=np.argsort(s,kind="stable")
        codes=pd.factorize(s,sort=True)[0]
        index=np.arange(len(s))
        maxima=[]
        for _ in range(4999):
            index[anchors]=np.lexsort((rng.random(len(s)),codes))
            maxima.append(np.max(np.abs(a[index].T@b)/sd))
        p=(1+len(maxima)-np.searchsorted(np.sort(maxima),np.abs(obs)/sd))/5000
        train_hits=(train_r>=.10).sum(0)
        test_hits=(test_r>0).sum(0)
        keep=(obs>=.10)&(p<=.05)&(train_hits>=4)&(test_hits==5)
        print(minimum,depth,denom,mode,len(s),len(gs),flush=True)
        for i,j in np.ndindex(obs.shape):
            node=target.columns[j]
            records.append([minimum,depth,denom,mode,ids[i],node,obs[i,j],p[i,j],train_hits[i,j],test_hits[i,j],keep[i,j]])
            if keep[i,j] and (node in nodes or node in [caf,tip,'Mye_cDC1_CLEC9A'] and ids[i] in [6,12,13,14,15,17]):
                print(ids[i],node,round(obs[i,j],3),p[i,j])
        if depth==20 and denom=='mye':
            for n in nodes[:3]:
                j=list(target.columns).index(n)
                i=max([ids.index(k) for k in [6,12,13,14,15]],key=lambda k:obs[k,j])
                print('best',ids[i],n,round(obs[i,j],3),p[i,j],test_hits[i,j])
pd.DataFrame(records,columns='min depth denominator mode mp node r p train test keep'.split()).to_csv(out/'extended_edges.tsv',sep='\t',index=False)
