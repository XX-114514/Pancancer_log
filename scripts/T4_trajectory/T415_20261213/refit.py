from pathlib import Path
import numpy as np,pandas as pd
out=Path(__file__).parent
panels={'precursor':('Tex','TCF7 SLAMF6 IL7R'),'terminal':('Tex','HAVCR2 ENTPD1 LAG3'),'reactive':('Tex','ENTPD1 ITGAE CXCL13'),'helper':('Tph','CXCL13 IL21 MAF'),'follicular':('CD4','CXCR5 BCL6 IL21'),'activated':('Treg','CCR8 TNFRSF18 TNFRSF4'),'retention':('Treg','ITGAE CD69 CXCR6')}
excluded=set(" ".join(g for k,g in panels.values()).split())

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
t=ad.read_h5ad(Path("20261213_T48_v1/t_PRIVATE.h5ad"))
assert not set(ref.obs.dataset)&set(t.obs.source)
features='CXCL13 CXCR5 BCL6 PDCD1 ICOS MAF IL21 TOX TOX2 PRDM1 TIGIT HAVCR2 ENTPD1 LAG3 CTLA4 FOXP3 IL2RA IKZF2 TNFRSF18 TNFRSF4 TNFRSF9 CCR8 BATF GZMB GZMK NKG7 CCL5 GNLY CXCR6 CD69 ITGAE TCF7 LEF1 CCR7 IL7R KLRD1 KLRG1 CD27 CD28 CX3CR1 XCL1 XCL2 PRF1 CD40LG IL32 CD44 SELL GZMA ITGA1 CCL4 CCL3 FASLG RORA RORC CCR6 CD200 CD38 DUSP4 LAYN CD101 CD83 TXNIP ZNF683 RGS1 CD2 CD3D CD3E CD4 CD8A CD8B TRAC'.split()
genes=[v for v in features if v not in excluded and v in ref.var_names and v in t.var_names]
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
f.to_csv(out/'heldout_metrics.tsv',sep='\t',index=False)
u.to_pickle(out/'heldout_PRIVATE.pkl')
