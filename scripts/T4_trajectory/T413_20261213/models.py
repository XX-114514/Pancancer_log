from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import false_discovery_control
h=pd.read_pickle('analysis_PRIVATE.pkl')
rng=np.random.default_rng(413)
rows=[]
for k,b in [('CRC',h),('other3',h[h.mmr=='NA']),('Pelka',h[h.mmr!='NA']),('MMRd',h[h.mmr=='MMRd']),('MMRp',h[h.mmr=='MMRp'])]+list(h[h.mmr=='NA'].groupby('source')):
 for mode in ['raw','mmr','adjust','tex','hard','CIITA','CIITA_adj']:
    if k.startswith('GSE') and mode!='raw':continue
    if k in ['MMRd','MMRp'] and mode not in ['raw','tex']:continue
    if mode=='mmr' and k=='other3':continue
    s=(b.source if mode=='raw' else b.source+b.mmr).to_numpy()
    gs=[np.where(s==i)[0] for i in np.unique(s)]
    z=pd.get_dummies(s,dtype=float).values
    if mode in ['adjust','tex','hard','CIITA_adj']:
        z=np.c_[z,b[['immune','epith','ifng','purity','ISG','MHCI','hyp']]]
    if mode in ['tex','hard']:z=np.c_[z,b['Texhard' if mode=='hard' else 'Tex']]
    v=b[['CIITA' if mode.startswith('CIITA') else 'MHCII']+[g+('hard' if mode=='hard' else '') for g in ['Tph','Treg']]].values
    def fit(z,v):
        y=v-z@np.linalg.lstsq(z,v,rcond=None)[0]
        return y/np.maximum(1e-12,np.linalg.norm(y,axis=0))
    x=fit(z,v);r=x[:,0]@x[:,1:]
    perm=np.empty((9999,len(b)),int)
    for g in gs:perm[:,g]=g[rng.random((len(perm),len(g))).argsort(1)]
    u=x[perm,0];u-=u@z@np.linalg.pinv(z)
    null=u@x[:,1:]/np.maximum(1e-12,np.linalg.norm(u,axis=1,keepdims=True))
    boot=[]
    for j in range(3000):
        i=np.concatenate([rng.choice(g,len(g)) for g in gs])
        w=fit(z[i],v[i]);boot.append(w[:,0]@w[:,1:])
    boot=np.array(boot)
    for name,obs,nulls,vals in zip(['Tph','Treg','difference'],[*r,r[0]-r[1]],[*null.T,null[:,0]-null[:,1]],[*boot.T,boot[:,0]-boot[:,1]]):
        rows.append([k,mode,name,len(b),obs,*np.quantile(vals,[.025,.975]),(1+sum(abs(nulls)>=abs(obs)-1e-10))/10000])
f=pd.DataFrame(rows,columns='sample model target n r low high p'.split())
f['q']=false_discovery_control(f.p)
f.to_csv('models.tsv',sep='\t',index=False)
print(f.query("target=='difference'").round(3).to_string(index=False))
