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
    parts.append(chunk[chunk.is_node.eq('True')])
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

assert idx.min()>=0
mac['row']=idx;mac=mac.sort_values('row')
a=ad.read_h5ad('20261213_T47_spatial_v1/mac_PRIVATE.h5ad')
assert np.array_equal(a.obs.unit.values,mac.unit.values)

import scrublet as scr
ids=mac.cell_id.to_numpy()
g=zarr.open(str(root/'zarr/integration_v2.zarr'),mode='r')
axis=pd.Index(g.obs.cell_id[:])
mi=axis.get_indexer(ids);assert mi.min()>=0
src=np.asarray(ad.io.read_elem(g.obs.source));sample=np.asarray(ad.io.read_elem(g.obs.sample_id))
ss=pd.MultiIndex.from_arrays([src,sample]).factorize()[0]
wanted=np.isin(src[mi],['GSE127465','GSE131907','GSE207422','GSE288479'])
sel=np.flatnonzero(np.isin(ss,np.unique(ss[mi[wanted]])))
print(len(sel),wanted.sum(),len(np.unique(ss[sel])))
var=pd.Index(g.var['_index'][:])
def block(start):
    rows=sel
    lo,hi=rows.searchsorted([start,start+20000])
    if hi==lo:return sp.csr_matrix((0,len(var)),dtype='float32')
    x=g.layers.counts
    ptr=x.indptr[start:start+20001].astype('int64');i,j=ptr[0],ptr[-1]
    mat=sp.csr_matrix((x.data[i:j],x.indices[i:j],ptr-i),shape=(len(ptr)-1,len(var)))
    return mat[rows[lo:hi]-start]
with ThreadPoolExecutor(3) as pool:
 X=sp.vstack(list(pool.map(block,range(0,len(axis),20000))),format='csr')


cat=pd.Series('other',index=axis[sel])
lab=l.set_index('cell_id').name.reindex(cat.index).fillna('')
for key,prefix in {'Mac':'Mye_Mac','Mye':'Mye_','T':'CD','B':'B_','Plasma':'Plasma','Stroma':'Str_','Endo':'Endo_','NK':'ILC_','Mast':'Mye_Mast'}.items():
 cat.loc[lab.str.startswith(prefix)&cat.eq('other')]=key
mal=pd.read_table(base/'outputs/gavish2023/malignant_states/malignant_cell_states_PRIVATE.tsv.gz',usecols=['cell_id'])
cat.loc[cat.index.isin(mal.cell_id)]='Tumor'
s=pd.read_pickle('20261213_T410_v1/frozen_PRIVATE.pkl')
print(cat.value_counts())
for j,k in [(True,'Candidate'),(False,'OtherSPP1')]:
 cat.loc[cat.index.isin(ids[s.idx[s.cluster==j]])]=k
print(cat.value_counts())
by={};rows=[]
for key in sorted(set(cat)-{'other'}):
 z=[]
 for so in sorted(set(src[sel])):
    idx=np.flatnonzero((cat.values==key)&(src[sel]==so))
    if len(idx)<20:continue
    m=X[idx];m=sp.diags(1e4/np.maximum(m.sum(1).A1,1))@m
    z.append(np.asarray(m.mean(0)).ravel());by[so+'_'+key]=z[-1]
 if z:rows.append(pd.Series(np.mean(z,axis=0),index=var,name=key))
r=pd.concat(rows,axis=1);r=r[~r.index.duplicated()]
genes='PLIN2 SLC2A3 SLAMF9 INHBA MXI1 RALA SH3BP5 FCGR2B ZNF395 SERPINE1 C15ORF48 NUPR1 SPP1 EPCAM KRT8 KRT18 KRT19 CD68 C1QA CD3D LST1 PECAM1 VWF COL1A1 DCN'.split()
top=set(genes)
for k in r:
 top.update(((r[k]+.01)/(r.drop(columns=k).mean(1)+.01))[r[k]>.25].nlargest(100).index)
r.reindex(sorted(top)).dropna().to_csv(out/'reference.tsv',sep='\t',float_format='%.6g')
pd.DataFrame(by,index=var).reindex(sorted(top)).dropna().to_csv(out/'calibration.tsv',sep='\t',float_format='%.5g')
