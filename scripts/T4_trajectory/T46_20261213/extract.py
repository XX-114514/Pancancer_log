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

import zarr, scipy.sparse as sp
from concurrent.futures import ThreadPoolExecutor
root=Path(str(Path(__import__('os').environ['T4_REFERENCE_ROOT']) / ''))
g=zarr.open(str(root/'zarr/tme_v1.zarr'),mode='r')
labels=root/'w2o_annotation_r4_covarnet_k15_20261115_v1/annotation/cell_labels_r4.tsv.gz'
parts=[]
for chunk in pd.read_table(labels,dtype=str,usecols=['cell_id','unit_id','name','is_node','source'],chunksize=200000):
    parts.append(chunk[chunk.name.str.startswith('Mye_',na=False)&chunk.is_node.eq('True')])
l=pd.concat(parts,ignore_index=True)
u=l.unit_id
for key in [u,u.str.split('::').str[-1],l.source+'::'+u]:
    print('key matches',key.isin(meta.index).sum(),key[key.isin(meta.index)].nunique())
l['unit']=u.where(u.isin(meta.index),u.str.split('::').str[-1])
l['unit']=l.unit.where(l.unit.isin(meta.index),l.source+'::'+u)
l=l[l.unit.isin(meta.index[meta.cancer.isin(['Colorectal_cancer','NSCLC'])])].copy()
print('source mismatch',(meta.loc[l.unit,'source'].values!=l.source.values).sum())
assert l.cell_id.is_unique
mac=l[l.name.str.startswith('Mye_Mac_')].copy()
axis=pd.Index(g['obs']['cell_id'][:])
idx=axis.get_indexer(mac.cell_id)
import anndata as ad
for field in ['patient_id','patient_id_rule','sample_id']:
    arr=ad.io.read_elem(g['obs'][field])
    l[field]=np.asarray(arr)[axis.get_indexer(l.cell_id)]
print(l.groupby(['source','patient_id_rule'],dropna=False).unit.nunique())
l[['unit','source','patient_id','patient_id_rule','sample_id']].drop_duplicates().to_csv(out/'keys_PRIVATE.tsv',sep='\t',index=False)
l.groupby('unit').size().to_csv(out/'mye_PRIVATE.tsv',sep='\t')
assert idx.min()>=0
mac['row']=idx
mac=mac.sort_values('row')
genes='SPP1 TREM2 CXCL1 CXCL2 CXCL3 CXCL8 CXCL9 CXCL10 CXCL11 GPNMB APOE LPL CD9 IL1B CCL3 CCL4 FOLR2 LYVE1 SELENOP CD163 MARCO C1QA C1QB C1QC APOC1 FABP5 MMP9 CTSB LGALS3 FCN1 S100A8 S100A9 VCAN ISG15 STAT1 HLA-DRA HLA-DPA1 CD74 MKI67 TOP2A CD68 LST1 TYROBP CSTA MSR1 MRC1 FABP4 PPARG INHBA LAMP3 CLEC9A EPCAM KRT19 PECAM1 COL1A1'.split()
var=pd.Index(g['var']['_index'][:])
col=var.get_indexer(genes)
print('mac',len(mac),'missing',np.array(genes)[col<0])
genes=np.array(genes)[col>=0].tolist()
col=col[col>=0]
def block(start):
    rows=mac.row.values
    lo,hi=rows.searchsorted([start,start+50000])
    if hi==lo:return np.empty((0,len(col)))
    x=g['X']
    ptr=x['indptr'][start:start+50001].astype('int64')
    a,b=ptr[0],ptr[-1]
    mat=sp.csr_matrix((x['data'][a:b],x['indices'][a:b],ptr-a),shape=(len(ptr)-1,len(var)))
    return mat[rows[lo:hi]-start][:,col].toarray()
with ThreadPoolExecutor(6) as pool:
    expr=np.vstack(list(pool.map(block,range(0,g['obs']['cell_id'].shape[0],50000))))
assert len(expr)==len(mac)
pd.concat([mac[['unit','source','name']].reset_index(drop=True),pd.DataFrame(expr,columns=genes)],axis=1).to_pickle(out/'expr_PRIVATE.pkl')
print(expr.shape)
