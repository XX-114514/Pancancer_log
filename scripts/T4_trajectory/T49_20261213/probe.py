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
for folder in ['GSE303070','SCP2510']:
 crc=folder=='GSE303070'
 for path in (root/folder).glob('*.raw_spatial.h5ad'):
    a=ad.read_h5ad(path);o=a.obs.reset_index(drop=True);x=a.layers['counts'].tocsr()
    depth=np.asarray(x.sum(1)).ravel()
    def score(genes):
        return np.asarray(x[:,a.var_names.isin(genes)].sum(1)).ravel()/np.maximum(depth,1)
    spec=dict(lipid='APOE GPNMB CD9 TREM2 LPL',infl='CXCL8 CXCL2 CXCL3 IL1B',remodel='MMP9 MMP12',IFN='CXCL9 CXCL10 CXCL11',SPP1='SPP1',Hyp=' '.join(sorted(sets[6]-{'LGALS3','SPP1','MMP9','MMP12','CXCL8'})),II='HLA-DRA HLA-DRB1 HLA-DPA1 HLA-DPB1 HLA-DQA1 HLA-DQB1 CD74',CD4='CXCL13',Treg='FOXP3',Tex='LAG3 PDCD1 HAVCR2')
    top='SLC2A1 ENO2 ADM PLIN2 HK2 NDRG1 ERO1A SLC2A3 BNIP3 MXI1 SLAMF9 NUPR1'
    spec['Hyp']=' '.join(sorted(set(spec['Hyp'].split())-set(top.split())))
    spec['signature']=top
    print(folder,{k:set(spec[k].split())&set(a.var_names) for k in ['Hyp','signature']})
    if not set(top.split())&set(a.var_names):continue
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
            if len(mac)<6 or len(ix)<52:continue
            coords=np.asarray(a.obsm['spatial'])[ix,:2]
            if not np.isfinite(coords).all():continue
            nn=cKDTree(coords).query(coords[mac],k=51)[1][:,1:]
            m=ix[mac];hit=v['SPP1'][m]>0
            for size in [20,50]:
                nb=nn[:,:size];mask=b.lab.values[nb]=='Epi'
                n=mask.sum(1)
                hyp=(v['Hyp'][ix[nb]]*mask).sum(1)/np.maximum(n,1)
                for k in ['signature','negative']:
                    keep=(n>=3)&(True if k=='detected' else ~hit if k=='negative' else hit)
                    if keep.sum()<5:continue
                    pred=hit.astype(float) if k=='detected' else v['signature'][m]
                    z=np.stack([pred,hyp,np.log1p(depth[m]),n/size,v['SPP1'][m]],1)[keep]
                    acc.setdefault((size,k),[]).append(z-z.mean(0))
        for (size,k),arr in acc.items():
            z=np.vstack(arr)
            if len(z)<30 or len(arr)<2 or z[:,0].std()<1e-10:continue
            w=z[:,2:4 if k in ['detected','SPP1'] else 5]
            q=z[:,:2]-w@np.linalg.lstsq(w,z[:,:2],rcond=None)[0]
            r=np.corrcoef(q.T)[0,1]
            if np.isfinite(r):rows.append([folder,p,size,k,len(z),len(arr),r])
    del a,x
 f=pd.DataFrame(rows,columns='dataset patient size feature cells areas r'.split())
 f.to_csv(out/'probe_sp_PRIVATE.tsv',sep='\t',index=False)
 pd.DataFrame(cov,columns=['dataset','feature','genes']).drop_duplicates().to_csv(out/'probe_panel.tsv',sep='\t',index=False)
 res=[]
 for (ds,size,k),b in f.groupby(['dataset','size','feature']):
    n=len(b);j=(b.r>0).sum()
    res.append([ds,size,k,n,j,b.cells.sum(),b.r.median(),binomtest(j,n).pvalue])
 r=pd.DataFrame(res,columns='dataset size feature donors positive cells median p'.split())
 r['q']=false_discovery_control(r.p);print(r.round(4));r.to_csv(out/'probe_ecology.tsv',sep='\t',index=False)
 if crc:
    t=pd.DataFrame(patients,columns='MMR II CXCL13 FOXP3 Tex'.split());results=[]
    for group,b in [('all',t),('pMMR',t[t.MMR=='pMMR'])]:
        for k in ['CXCL13','FOXP3','Tex']:
            rr,pp=spearmanr(b.II,b[k]);results.append([group,k,len(b),rr,pp])
    j=pd.DataFrame(results,columns='group target n rho p'.split());print(j);j.to_csv(out/'probe_cosmx.tsv',sep='\t',index=False)
