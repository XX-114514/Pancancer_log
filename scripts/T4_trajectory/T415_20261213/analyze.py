"""Within-source patient associations, exploratory sensitivity and replication checks."""
import pandas as pd,numpy as np
from scipy.stats import false_discovery_control
rng=np.random.default_rng(415)
def run(d):
 out=[];ans=[]
 main=d[d.set=='CRC'];ext=d[d.set=='extension']
 assert len(main)==72 and len(ext)==13 and not set(main.source)&set(ext.source)
 for cohort,b in [('CRC',main),('noTrial',main[main.source!='GSE205506']),('trial',main[main.source=='GSE205506']),('extension',ext),('linked',ext[ext.source!='GSE200997'])]:
    assert not b.duplicated(['source','patient_id']).any()
    b=b.reset_index(drop=True)
    gs=list(b.groupby('source').indices.values())
    perm=np.empty((9999,len(b)),int)
    for g in gs:perm[:,g]=g[rng.random((len(perm),len(g))).argsort(1)]
    boot=np.hstack([rng.choice(g,(3000,len(g))) for g in gs])
    def z(x):
        v=b[x].to_numpy(float).copy()
        assert np.isfinite(v).all(),x
        for g in gs:v[g]-=v[g].mean()
        return v/np.linalg.norm(v) if np.linalg.norm(v)>1e-12 else np.full(len(v),np.nan)
    def bootz(x):
        v=b[x].to_numpy(float)[boot]
        start=0
        for g in gs:
            a=v[:,start:start+len(g)];a-=a.mean(1,keepdims=True);start+=len(g)
        return v/np.maximum(1e-12,np.linalg.norm(v,axis=1,keepdims=True))
    for mode in ['base','joint','within','two']:
        suffix={'joint':'','within':'In','two':'2'}.get(mode)
        pairs=[('Tex','Tph'),('Tex','Treg'),('Tph','Treg'),('MHCII','Tph'),('MHCII','Treg'),('MHCII','Tex')] if mode=='base' else [(k+suffix,y) for k in ['precursor','terminal','reactive'] for y in ['Tph','Treg']]+[(x,k+suffix) for x in ['Tex','MHCII'] for k in ['helper','follicular','activated','retention']]
        for x,y in pairs:
            u,v=z(x),z(y)
            r=u@v
            p=(1+(abs(u[perm]@v)>=abs(r)-1e-12).sum())/10000 if np.isfinite(r) else np.nan
            out.append([cohort,mode,x,y,len(b),r,p])
    for x in ['MHCII','Tex','precursor','terminal','reactive','precursorIn','terminalIn','reactiveIn']:
        vals=(bootz(x)*(bootz('Tph')-bootz('Treg'))).sum(1)
        ans.append([cohort,x,len(b),z(x)@(z('Tph')-z('Treg')),*np.quantile(vals,[.025,.975])])
 f=pd.DataFrame(out,columns='cohort family x y n r p'.split())
 f['q']=f.groupby(['cohort','family']).p.transform(lambda p:false_discovery_control(p.fillna(1)))
 return f,pd.DataFrame(ans,columns='cohort x n delta low high'.split())
if __name__=='__main__':
 d=pd.read_pickle('data_PRIVATE.pkl')
 print('trial treated',d[d.source=='GSE205506'].treated.value_counts())
 f,c=run(d)
 assert np.isclose(f.iloc[3].r,.5223963900635539)
 f.to_csv('edges.tsv',sep='\t',index=False)
 c.to_csv('contrast.tsv',sep='\t',index=False)
