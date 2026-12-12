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
from pathlib import Path
import numpy as np,pandas as pd,anndata as ad,scipy.sparse as sp
root=Path('../data_expansion_20260909/processed')
out=Path(__file__).resolve().parent

last=Path('20261213_T48_v1')

from scipy.spatial import cKDTree
from scipy.stats import binomtest,false_discovery_control,spearmanr
rows=[];cov=[];patients=[]
for folder in ['GSE303070']:
 crc=folder=='GSE303070'
 for path in (root/folder).glob('*.raw_spatial.h5ad'):
    a=ad.read_h5ad(path);o=a.obs.reset_index(drop=True);x=a.layers['counts'].tocsr()
    depth=np.asarray(x.sum(1)).ravel()
    def score(genes):
        return np.asarray(x[:,a.var_names.isin(genes)].sum(1)).ravel()/np.maximum(depth,1)
    spec=dict(lipid='APOE GPNMB CD9 TREM2 LPL',infl='CXCL8 CXCL2 CXCL3 IL1B',remodel='MMP9 MMP12',IFN='CXCL9 CXCL10 CXCL11',SPP1='SPP1',Hyp=' '.join(sorted(sets[6]-{'LGALS3','SPP1','MMP9','MMP12','CXCL8'})),II='HLA-DRA HLA-DRB1 HLA-DPA1 HLA-DPB1 HLA-DQA1 HLA-DQB1 CD74',CD4='CXCL13',Treg='FOXP3',Tex='LAG3 PDCD1 HAVCR2')
    v={k:score(g.split()) for k,g in spec.items()}
    for k,g in spec.items():cov.append([folder,k,','.join(sorted(set(g.split())&set(a.var_names)))])
    if crc:
        o=o[(o.Sample_type=='T')&(o.Manual_toplevel_pred!='QC_fail')].copy();o['lab']=o.Manual_toplevel_pred.astype(str)
    else:
        o['lab']=o.type_lvl1.astype(str).replace({'Epithelial':'Epi','Endothelial':'Endo','Fibroblast':'Fibro'})
        o.loc[o.type_lvl2.astype(str).str.endswith('Macrophage'),'lab']='Macro'
        xy=np.asarray(a.obsm['spatial'])[:,:2]
        o['fov_key']=pd.Series(xy[:,0]//400).astype(str)+'_'+pd.Series(xy[:,1]//400).astype(str)
    for p,d in o.groupby('patient_key',observed=True):
        if crc:
            def bulk(l,k):
                idx=d.index[d.lab==l];return (depth[idx]@v[k][idx])/max(1,depth[idx].sum())
            patients.append([str(d['MMR status'].iloc[0]),bulk('Epi','II'),bulk('TCD4','CD4'),bulk('TCD4','Treg'),bulk('TCD8','Tex')])
        acc={}
        for _,b in d.groupby(['section_key','fov_key'],observed=True):
            ix=b.index.to_numpy();mac=np.flatnonzero(b.lab.values=='Macro')
            if len(mac)<6 or len(ix)<102:continue
            coords=np.asarray(a.obsm['spatial'])[ix,:2]
            if not np.isfinite(coords).all():continue
            nn=cKDTree(coords).query(coords[mac],k=101)[1][:,1:]
            m=ix[mac];hit=v['SPP1'][m]>0

            vals=[];ok=hit.copy()
            for nb in [nn[:,:20],nn[:,50:100]]:
                mask=b.lab.values[nb]=='Epi';n=mask.sum(1);ok&=n>=3
                vals.extend([(v[k][ix[nb]]*mask).sum(1)/np.maximum(n,1) for k in ['Hyp','SPP1']]+[n/nb.shape[1]])
            if ok.sum()<6:continue
            z=np.stack([v['SPP1'][m],np.log1p(depth[m])]+vals,1)[ok]
            acc.setdefault('dist',[]).append(z-z.mean(0))
        if len(acc.get('dist',[]))<2:continue
        z=np.vstack(acc['dist'])
        if len(z)<30:continue
        w=z[:,[1,3,4,6,7]]
        a0=z[:,[0,2,5]];a0-=w@np.linalg.lstsq(w,a0,rcond=None)[0]
        r=np.corrcoef(a0.T)[0,1:]
        rows.append([len(z),*r,r[0]-r[1]])
f=pd.DataFrame(rows,columns='cells near far difference'.split())
print(f.describe())
res=[]
from scipy.stats import wilcoxon
for k in ['near','far','difference']:
 r=f[k];res.append([k,len(r),(r>0).sum(),r.median(),wilcoxon(r).pvalue])
t=pd.DataFrame(res,columns='test donors positive median p'.split())
print(t);t.to_csv(out/'distance.tsv',sep='\t',index=False)
