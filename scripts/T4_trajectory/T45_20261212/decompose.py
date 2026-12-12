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

for n in [50,200]:
    mask=meta.malignant_cells.values>=n
    s=source[mask]
    test=folds[mask]==1
    x=center(pos.loc[mask,mps].values,s)
    y=center(pos.loc[mask,caf].values,s)
    a=project(x,'positive',~test)[:,ids.index(6)]
    v=project(x,'pc',~test)[:,ids.index(6)]
    def r(b,m):return round(np.corrcoef(b[m],y[m])[0,1],3)
    for exclude in [[],['GSE161529'],['GSE173278'],['GSE161529','GSE173278'],['GSE161529','GSE173278','GSE165897']]:
        m=test&~np.isin(s,exclude)
        print(n,exclude,m.sum(),r(a,m),r(v,m),r(a-v,m))
    for name in ['GSE161529','GSE173278','GSE165897']:
        m=s==name
        print(name,'raw/common/residual contributions',*[round(z[m]@y[m]/(np.linalg.norm(a[test])*np.linalg.norm(y[test])),4) for z in (a,a-v,v)])
d=pd.read_table(out/'sources.tsv')
print(d[(d.minimum==50)&(d.n>=5)&(((d.mp==6)&d.cancer.isin(['NSCLC','Breast_cancer']))|((d.mp==17)&d.cancer.isin(['Diffuse_glioma','Bladder_cancer'])))].pivot(index=['cancer','source','n'],columns='mode',values='r').round(3))
