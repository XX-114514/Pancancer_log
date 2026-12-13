"""Within-section/FOV contrasts in annotated tumour CD4 cells."""
from pathlib import Path
import numpy as np,pandas as pd,anndata as ad
from scipy.spatial import cKDTree
from scipy.stats import wilcoxon,false_discovery_control
o=Path(__file__).parent
frames=[]
for file in Path('../data_expansion_20260909/processed/GSE303070').glob('*.raw_spatial.h5ad'):
 a=ad.read_h5ad(file);obs=a.obs.reset_index(drop=True)
 x=a.layers['counts'].tocsr();xy=np.asarray(a.obsm['spatial'])[:,:2]
 depth=x.sum(axis=1).A1
 def total(gs):
    ix=a.var_names.isin(gs.split()); assert ix.sum()>0
    return x[:,ix].sum(1).A1
 ii=total('HLA-DRA HLA-DRB1 HLA-DPA1 HLA-DPB1 HLA-DQA1 HLA-DQB1 CD74')
 tex=total('PDCD1 LAG3 HAVCR2')
 cx,fo=total('CXCL13')>0,total('FOXP3')>0
 obs=obs[(obs.Sample_type=='T')&(obs.Manual_toplevel_pred!='QC_fail')]
 for (p,sec,fov),b in obs.groupby(['patient_key','section_key','fov_key'],observed=True):
    ix=b.index.to_numpy();lab=b.Manual_toplevel_pred.values
    focus=np.flatnonzero((lab=='TCD4')&(cx[ix]^fo[ix]))
    if len(ix)<102 or not len(focus) or not np.isfinite(xy[ix]).all():continue
    nb=cKDTree(xy[ix]).query(xy[ix[focus]],k=101)[1][:,1:]
    for typ,mark in [('Epi',ii),('TCD8',tex)]:
        for scale,nbr in [('near',nb[:,:20]),('far',nb[:,80:100])]:
            valid=lab[nbr]==typ
            den=(depth[ix[nbr]]*valid).sum(1)
            val=(mark[ix[nbr]]*valid).sum(1)
            for target,y in [('presence',valid.mean(1)),('expression',np.where(den>0,val/np.maximum(den,1)*1000,np.nan))]:
                u=y[cx[ix[focus]]];v=y[fo[ix[focus]]]
                u=u[np.isfinite(u)];v=v[np.isfinite(v)]
                if len(u)*len(v)==0:continue
                frames.append([p,sec,fov,typ,target,scale,len(u),len(v),u.mean()-v.mean()])
f=pd.DataFrame(frames,columns='p sec fov typ target scale nH nR delta'.split())
f.to_csv(o/'fov_PRIVATE.tsv',sep='\t',index=False)
rows=[]
for (typ,target),b in f.groupby(['typ','target']):
 g=b.pivot(index=['p','sec','fov'],columns='scale',values='delta').dropna()
 g['diff']=g.near-g.far
 for minimum in [1,3]:
    h=g.groupby(level=0).mean()
    h=h.loc[g.groupby(level=0).size()>=minimum]
    for k,v in h.items():
        rows.append([typ,target,minimum,k,len(v),int((v>0).sum()),v.median(),wilcoxon(v).pvalue if len(v)>=5 and v.abs().sum()>0 else np.nan])
r=pd.DataFrame(rows,columns='compartment endpoint minFOV scale donors positive median p'.split())
r['q']=false_discovery_control(r.p.fillna(1))
r.to_csv(o/'spatial.tsv',sep='\t',index=False)
print(r.round(4).to_string(index=False))
