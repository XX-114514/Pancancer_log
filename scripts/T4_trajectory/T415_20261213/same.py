"""Compare non-exclusive marker detection within a common CD4 population."""
import pandas as pd,numpy as np,anndata as ad
from scipy.stats import false_discovery_control
t=ad.read_h5ad('../20261213_T48_v1/t_PRIVATE.h5ad')
u=pd.read_pickle('../20261213_T48_v1/pred_PRIVATE.pkl')
assert t.obs.unit.tolist()==u.unit.tolist()
d=pd.read_pickle('data_PRIVATE.pkl')
k=pd.read_table('../20261213_T47_spatial_v1/keys_PRIVATE.tsv',dtype=str).drop_duplicates('unit').set_index('unit')
a=u.loc[u.CD4==1,['unit','source']].copy()
a['depth']=np.log1p(t.X.getnnz(axis=1)[u.CD4.to_numpy()==1])
for name,genes in [('helper','CXCL13 IL21 MAF'),('follicular','CXCR5 BCL6 IL21'),('reg','FOXP3 IL2RA IKZF2'),('CXCL13','CXCL13'),('CXCR5','CXCR5')]:
 x=t[:,genes.split()].X.toarray()[u.CD4.to_numpy()==1]>0
 a[name]=x.any(1)
a=a.groupby(['source','unit'],observed=True).mean(numeric_only=True).reset_index()
a['patient_id']=a.unit.map(k.patient_id)
a.loc[~a.source.isin(d[d.set=='CRC'].source),'patient_id']=a.unit
# Only include units passing the original selection.
valid=pd.read_pickle('qualified_PRIVATE.pkl')
a=a[a.unit.isin(valid)].groupby(['source','patient_id']).mean(numeric_only=True).reset_index()
b=d.merge(a,on=['source','patient_id'],suffixes=('','_direct'),validate='one_to_one')
assert len(b)==len(d)
rng=np.random.default_rng(4154);rows=[]
for cohort,c in [('CRC',b[b.set=='CRC']),('noTrial',b[(b.set=='CRC')&(b.source!='GSE205506')]),('extension',b[b.set=='extension'])]:
 c=c.reset_index(drop=True)
 gs=list(c.groupby('source').indices.values())
 cols=['MHCII','helper_direct','follicular_direct','reg','CXCL13','CXCR5','depth']
 vs=[]
 for g in gs:
    x=c.iloc[g][cols].values
    ix=np.vstack([np.arange(len(g)),rng.choice(len(g),(5000,len(g)))])
    z=x[ix];vs.append(z-z.mean(1,keepdims=True))
 z=np.concatenate(vs,axis=1)
 for mode in ['raw','depth']:
    v=z[:,:,:-1]
    if mode=='depth':
        w=z[:,:,[-1]]
        v=v-w*(w*v).sum(1,keepdims=True)/np.maximum(1e-10,(w*w).sum(1,keepdims=True))
    v=v/np.maximum(1e-10,np.linalg.norm(v,axis=1,keepdims=True))
    r=(v[:,:,[0]]*v[:,:,1:]).sum(1)
    for name,vals in zip(cols[1:-1]+['helper_minus_follicular','helper_minus_reg'],[*r.T,r[:,0]-r[:,1],r[:,0]-r[:,2]]):
        rows.append([cohort,mode,name,len(c),vals[0],*np.quantile(vals[1:],[.025,.975])])
pd.DataFrame(rows,columns='cohort mode readout n r low high'.split()).to_csv('same.tsv',sep='\t',index=False)
