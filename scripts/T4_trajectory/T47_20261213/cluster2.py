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

import scanpy as sc
from sklearn.decomposition import PCA
from sklearn.cluster import KMeans
a=sc.read_h5ad(out/'mac_PRIVATE.h5ad')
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
 pcs=PCA(n_components=30,svd_solver='randomized',random_state=47).fit_transform(standard(b[:,h].X.toarray()))
 scores=pd.DataFrame({k:standard(b[:,v].X.toarray()).mean(1) for k,v in use.items()})
 for k in (12,20):
    labels=KMeans(n_clusters=k,n_init=10,random_state=47).fit_predict(pcs)
    means=scores[list(use)].groupby(labels).mean()
    calls=means.idxmax(axis=1).where(means.max(axis=1)>.15,'mixed')
    counts=pd.crosstab(labels,src)
    means['state']=calls
    means['cells']=counts.sum(1)
    means['max_source']=counts.max(1)/means.cells
    means['SPP1_detect']=pd.Series(b[:,'SPP1'].X.toarray().ravel()>0).groupby(labels).mean()
    means.to_csv(out/f'{ca}_{k}.tsv',sep='\t')
    print(ca,k,means.loc[calls=='SPP1',['cells','max_source','SPP1_detect']])
    scores[f'cluster{k}']=calls.loc[labels].values=='SPP1'
 scores['unit']=b.obs.unit.values
 scores['SPP1hi']=(scores.SPP1>.5)&(b[:,'SPP1'].X.toarray().ravel()>0)
 scores['CXCL9']=b[:,'CXCL9'].X.toarray().ravel()
 scores['SPP1expr']=b[:,'SPP1'].X.toarray().ravel()
 rows.append(scores)
pd.concat(rows).groupby('unit').mean().to_csv(out/'states_PRIVATE.tsv',sep='\t')
