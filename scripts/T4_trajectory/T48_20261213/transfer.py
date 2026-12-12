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

import anndata as ad
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score,average_precision_score
ref=ad.read_h5ad('20261203_tex_spatial_validation/inputs/reference/T_cells_cap1000.h5ad')
lab=pd.read_table(next(Path('20261207_treg_tex_communication_v1/incoming_manuscript_labels').glob('cells*gz')),dtype=str,index_col=0)
lab.index=lab.index.astype(str)
for idx in [ref.obs.atlas_row.astype(str),ref.obs_names]:
 if pd.Index(idx).isin(lab.index).all():break
l=lab.loc[idx].reset_index(drop=True);assert len(l)==276787
print(l.lineage.value_counts())
t=ad.read_h5ad(out/'t_PRIVATE.h5ad')
assert not set(ref.obs.dataset)&set(t.obs.source)
features='CXCL13 CXCR5 BCL6 PDCD1 ICOS MAF IL21 TOX TOX2 PRDM1 TIGIT HAVCR2 ENTPD1 LAG3 CTLA4 FOXP3 IL2RA IKZF2 TNFRSF18 TNFRSF4 TNFRSF9 CCR8 BATF GZMB GZMK NKG7 CCL5 GNLY CXCR6 CD69 ITGAE TCF7 LEF1 CCR7 IL7R KLRD1 KLRG1 CD27 CD28 CX3CR1 XCL1 XCL2 PRF1 CD40LG IL32 CD44 SELL GZMA ITGA1 CCL4 CCL3 FASLG RORA RORC CCR6 CD200 CD38 DUSP4 LAYN CD101 CD83 TXNIP ZNF683 RGS1 CD2 CD3D CD3E CD4 CD8A CD8B TRAC'.split()
genes=[v for v in features if v in ref.var_names and v in t.var_names]
print(len(genes))
X=(ref.layers['counts'][:,ref.var_names.get_indexer(genes)].toarray()>0).astype(float)
Y=(t[:,genes].X.toarray()>0).astype(float)
u=t.obs[['unit','source','name']].copy()
metrics=[]
for lin,label,k in [('CD4','CD4_CXCL13_Tph','Tph'),('CD4','Treg','Treg'),('CD8','Tex','Tex')]:
 m=l.lineage.eq(lin).values
 target=l.state.eq(label).values
 assert target[m].sum()>1000
 test=ref.obs.dataset.isin(['GSE169246','GSE176021']).values
 model=LogisticRegression(max_iter=300).fit(X[m&~test],target[m&~test])
 for src in ['GSE169246','GSE176021']:
    z=m&ref.obs.dataset.eq(src).values
    pred=model.predict_proba(X[z])[:,1]
    metrics.append([k,src,z.sum(),target[z].mean(),roc_auc_score(target[z],pred),average_precision_score(target[z],pred)])
 mask=u.name.str.startswith(lin).values
 u[k]=np.where(mask,model.predict_proba(Y)[:,1],np.nan)
 u[k+'hard']=np.where(mask,(u[k]>.5).astype(float),np.nan)
 u[lin]=mask.astype(int)
f=pd.DataFrame(metrics,columns='state source n prevalence AUC AP'.split());print(f)
f.to_csv(out/'transfer.tsv',sep='\t',index=False)
u.to_pickle(out/'pred_PRIVATE.pkl')
