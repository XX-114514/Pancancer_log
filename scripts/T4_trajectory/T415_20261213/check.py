from analyze import run
import numpy as np,pandas as pd
from scipy.stats import false_discovery_control
rng=np.random.default_rng(4152)
out=[]
for label in ('data','refit'):
 d=pd.read_pickle(label+'_PRIVATE.pkl')
 if label=='refit':
    f,c=run(d)
    f.to_csv('refit_edges.tsv',sep='\t',index=False)
    c.to_csv('refit_contrast.tsv',sep='\t',index=False)
 for name,b in [('CRC',d[d.set=='CRC']),('noTrial',d[(d.set=='CRC')&(d.source!='GSE205506')]),('extension',d[d.set=='extension'])]:
    b=b.reset_index(drop=True)
    gs=list(b.groupby('source').indices.values())
    perm=np.empty((9999,len(b)),int)
    for g in gs:perm[:,g]=g[rng.random((len(perm),len(g))).argsort(1)]
    for x,y,z in [('Tph','Treg','Tex'),('Tex','Tph','Treg'),('Tex','Treg','Tph'),('MHCII','Tph','Tex'),('MHCII','Treg','Tex')]:
        a=np.c_[pd.get_dummies(b.source,dtype=float),b[z]]
        r=np.eye(len(b))-a@np.linalg.pinv(a)
        u,v=r@b[x].values,r@b[y].values
        v/=np.linalg.norm(v);u/=np.linalg.norm(u)
        obs=u@v
        null=u[perm]@r
        vals=null@v/np.linalg.norm(null,axis=1)
        out.append([label,name,x,y,z,len(b),obs,(1+(abs(vals)>=abs(obs)-1e-10).sum())/10000])
f=pd.DataFrame(out,columns='classification cohort x y condition n partial p'.split())
f['q']=false_discovery_control(f.p)
f.to_csv('conditional.tsv',sep='\t',index=False)
