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
from sklearn.metrics import adjusted_rand_score
rows=[];markers=[];stability=[]
for ca in ['NSCLC']:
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


 from scipy import sparse
 idx=np.flatnonzero(meta.loc[a.obs.unit,'cancer'].values==ca)
 q=pd.read_pickle(out/'qc_PRIVATE.pkl').iloc[idx].reset_index(drop=True)
 assert (q.source.values==src).all()
 m='PLIN2 SLC2A3 SLAMF9 INHBA MXI1 RALA SH3BP5 FCGR2B ZNF395 SERPINE1 C15ORF48 NUPR1'.split()
 def hits(gs):
    return (b[:,b.var_names.isin(gs.split())].X>0).sum(1).A1
 s['epi']=hits('EPCAM KRT8 KRT18 KRT19 KRT7 KRT5 KRT17 CEACAM5 MUC1 MSLN CLDN4 SFTPA1 SFTPB SFTPC NAPSA')
 s['myeloid']=hits('CD68 LST1 TYROBP FCER1G CSF1R AIF1 C1QA C1QB C1QC CD14')
 s['immuneMix']=hits('CD3D CD3E TRAC CD79A MS4A1 NKG7 KLRD1')
 s['decont']=q.decontX_contamination.astype(float)
 s['nonmal']=q.malignancy_call.eq('non_malignant')&q.malig_cnv_call.ne('cnv_positive')
 s['idx']=idx;s['src']=src
 s['depthRank']=s.groupby('unit').depth.rank(pct=True)
 s['score']=standard(b[:,m].X.toarray()).mean(1)
 b=b[core.values].copy();s=s[core].reset_index(drop=True);src=b.obs.source.to_numpy()
 h=h&~b.var_names.isin(sum(use.values(),[])+list(sets[6]))&~b.var_names.str.startswith(('HLA-','IGK','IGH','IGL','KRT'))
 mat=standard(b[:,h].X.toarray().astype(float))
 depth=center(np.log1p(s.depth.values.astype(float))[:,None],src)
 mat-=depth@np.linalg.lstsq(depth,mat,rcond=None)[0]
 pc=PCA(n_components=25,random_state=49,svd_solver='randomized').fit_transform(mat)
 for k in [5]:
    lab=KMeans(n_clusters=k,n_init=20,random_state=49).fit_predict(pc)

    s['cluster']=lab==2
 assert s.cluster.sum()==1012
 s.to_pickle(out/'frozen_PRIVATE.pkl')
 print(s.groupby('cluster')[['epi','myeloid','decont','nonmal','depth','score']].mean())
