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

counts=pd.read_table(out/'mac_PRIVATE.tsv',index_col=0).reindex(meta.index)
rows=[]
for minimum,depth,denom in [(50,20,'mye'),(200,20,'mye'),(50,50,'mye'),(50,20,'mac')]:
    mask=(meta.malignant_cells.values>=minimum)&(counts.mac.values>=depth)
    s=source[mask]
    f=folds[mask]
    c=meta.cancer.values[mask]
    x=center(pos.loc[mask,mps].values,s)
    y=center(pos[[caf,tip]].join(counts.SPP1.div(counts[denom]).rename('SPP1')).loc[mask].values,s)
    for mode in ['positive','pc']:
        a=project(x,mode,np.ones(len(x),bool))[:,ids.index(6)]
        vals=[]
        for g in groups(s):
            if len(g)<5 or min(y[g].std(0))<1e-10 or a[g].std()<1e-10:continue
            r=norm(a[g])@norm(y[g])
            vals.append(r)
            rows.append([minimum,depth,denom,mode,s[g[0]],len(g),*r])
        foldvals=[]
        for k in range(5):
            test=f==k
            u=project(x,mode,~test)[test,ids.index(6)]
            foldvals.append(norm(u)@norm(y[test]))
        print(minimum,depth,denom,mode,len(vals),sum(np.min(vals,axis=1)>0),np.round(np.min(foldvals,axis=0),3),np.round(np.array(foldvals)[:,2],3))
        if mode=='positive' and denom=='mye' and depth==20:
            for ca in np.unique(c):
                ix=c==ca
                sub=s[ix]
                good=np.isin(sub,[sub[g[0]] for g in groups(sub) if len(g)>=5])
                if len(set(sub[good]))<2 or sum(good)<20:continue
                v=center(a[ix][good],sub[good])
                w=center(y[ix][good],sub[good])
                print(ca,sum(good),np.round(norm(v)@norm(w),3))
pd.DataFrame(rows,columns='minimum depth denom mode source n CAF ESM1 SPP1'.split()).to_csv(out/'joint_sources.tsv',sep='\t',index=False)
