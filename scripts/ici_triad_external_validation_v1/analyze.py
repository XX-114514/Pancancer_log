"""Run in private cache directory. Export only aggregate TSVs."""
import json,re,sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import rankdata,norm,chi2
rng=np.random.default_rng(20261226)
out=Path('summary')
out.mkdir(exist_ok=True)
def save(name,cols,rows):
    pd.DataFrame(rows,columns=cols.split()).to_csv(out/(name+'.tsv'),sep='\t',index=False,float_format='%.7g',na_rep='NA')
t=Path('repro').read_text()
assert Path('repro.exit').read_text().strip()=='0' and '100 patients across 7 sources' in t
got=np.array(re.findall(r'third \w+ r,p \(([\d.]+),',t)[:6],float)
ref=[.5154,.4652,.5667,.3383,.1626,.4735]
assert max(abs(got-ref))<=.000051
save('original_result_reproduction','stage edge n sources reference observed',[(2+i//3,i%3+1,100,7,r,got[i]) for i,r in enumerate(ref)])
src=['GSE314906','GSE232240']
P=json.load(open('feature_contract.json'))['legacy_candidates_contract']['programs']
def genes(prefix):
    a,=[v['genes'] for k,v in P.items() if k.startswith(prefix)]
    return a
A=list(map(genes,['H1_CD8_terminal','H1_CD4','H2_Mye_CX','H5_shared_ISG']))
B=[[g for g in v if sum(g in w for w in A)==1] for v in A]
assert list(map(len,B))==[10,7,8,11]
data=[];coverage=[];changes=[]
for s in src:
    u=pd.read_csv(s+'.csv',dtype={'lineage':str})
    X=np.load(s+'.npz')
    g={k:i for i,k in enumerate(X['genes'])}
    if 'WARS1' not in g:g['WARS1']=g.pop('WARS')
    q=u[u.lineage.isin(['8','4','M'])].set_index(['patient','phase','lineage'])
    ids=q.n.unstack(['phase','lineage']).fillna(0).min(axis=1)
    ids=ids[ids>=20].index
    ix=u.set_index(['patient','phase','lineage']).index.get_indexer(pd.MultiIndex.from_product([ids,['pre','post'],['8','4','M']])).reshape(-1,2,3)
    assert ix.min()>=0
    E,D=X['E'][ix],X['D'][ix]
    def score(l,v):
        j=[g[k] for k in v if k in g]
        if len(j)<max(3,.8*len(v)):return np.full(ix.shape[:2],np.nan)
        return E[:,:,l,j].mean(-1)
    def tri(v):return np.stack([score(l,x) for l,x in enumerate(v[:3])],-1)
    for version,V in zip('AB',[A,B]):
        for l,v in enumerate(V):
            coverage.append([s,version,l,len(v),len(set(v)&g.keys()),','.join(sorted(set(A[l])-set(v))) or '-'])
    a,b=tri(A),tri(B)
    isg=np.stack([score(l,B[3]) for l in range(3)],-1)
    assert np.isfinite([a,b,isg]).all()
    for l in range(3):
        y=a[:,:,l]
        changes.append([s,l,len(y),*y.mean(0),np.diff(y).mean(),*(np.quantile(np.diff(y),[.25,.5,.75]))])
    arm=u.arm.values[ix[:,0,0]]
    batch=u.batch.values[ix[:,:,0]]
    comp=u.n/u.groupby(['patient','phase']).n.transform('sum')
    controls={k:np.diff(v.values[ix],axis=1)[:,0] for k,v in dict(count=np.log(u.n),depth=np.log1p(u.depth),detected=u.det,composition=comp).items()}
    controls['stress']=np.stack([np.diff(score(l,genes('C0_stress')))[:,0] for l in range(3)],1)
    controls['arm']=pd.get_dummies(arm,drop_first=True).values.astype(float)
    controls['batch']=pd.get_dummies(pd.Series(batch[:,0])+'_'+batch[:,1],drop_first=True).values.astype(float)
    alt={}
    for l,k in enumerate(['H3_CD4_Treg','H4_Mye_SPP','H4_Mye_C1','H2_Mye_mreg','H2_Mye_cDC','H1_CD8_pre','H3_CD8_prolif']):
        j=[1,2,2,2,2,0,0][l]
        z=a.copy()
        z[:,:,j]=score(j,genes(k))
        alt[k]=z
    alt['ISG']=np.stack([score(l,A[3]) for l in range(3)],-1)
    data.append(dict(a=a,b=b,z=isg,g=g,E=E,D=D,arm=arm,batch=batch,n=u.n.values[ix].min(1),controls=controls,alt=alt,ids=ids))
save('assay_gene_coverage','source version program full measured removed',coverage)
save('changes','source lineage n pre post delta q25 median q75',changes)
edges=[(0,1),(0,2),(1,2)]
def mat(d,h,idx=slice(None),custom=None,mode='main'):
    x=(custom if custom is not None else d['a' if h==1 else 'b'])[idx]
    if h==1 and mode=='main':
        x=norm.ppf(rankdata(x.reshape(-1,3),axis=0)/(2*len(x)+1)).reshape(x.shape)
    y=x[:,1]-x[:,0]
    if mode=='spearman':y=rankdata(y,axis=0)
    c=np.ones((len(x),1))
    if h>1:c=np.c_[c,np.diff(d['z'][idx],axis=1)[:,0]]
    if mode in d['controls']:c=np.c_[c,d['controls'][mode][idx]]
    return y,c
def block(y,c,e,h):
    i,j=edges[e]
    if h==3:c=np.c_[c,y[:,3-i-j]]
    m=np.eye(len(y))-c@np.linalg.pinv(c)
    return m@y[:,[i,j]],m,int(round(m.trace()))
def corr(z):
    a,b=z.T
    return a@b/np.linalg.norm(a)/np.linalg.norm(b)
def estimate(ms,h):
    return np.array([corr(np.vstack([block(*m,e,h)[0] for m in ms])) for e in range(3)])
def holm(p):
    p=np.array(p)
    j=p.argsort()
    return np.minimum(1,np.maximum.accumulate(p[j]*np.arange(len(j),0,-1)))[j.argsort()]
def prob(x,y):return (1+(x>=y).sum(0))/(1+len(x))
def stats(r):return np.r_[r,np.arctanh(r).mean(),min(r)]
def perms(d):
    n=len(d['a'])
    ind=np.tile(np.arange(n),(20000,1))
    for arm in np.unique(d['arm']):
        j=np.where(d['arm']==arm)[0]
        ind[:,j]=j[rng.random((len(ind),len(j))).argsort(1)]
    return ind
perm=list(map(perms,data))
source=[];pool=[];results={};sens=[]
for h in [1,2,3]:
    ms=[mat(d,h) for d in data]
    r=estimate(ms,h)
    # Refit ranks and nuisance regressions in each source bootstrap.
    boot=[]
    for d in data:
        n=len(d['a'])
        ix=rng.integers(n,size=(10000,n))
        x=d['a' if h==1 else 'b'][ix]
        if h==1:x=norm.ppf(rankdata(x.reshape(len(ix),-1,3),axis=1)/(2*n+1)).reshape(x.shape)
        y=x[:,:,1]-x[:,:,0]
        c=np.ones((len(ix),n,1))
        if h>1:c=np.concatenate([c,np.diff(d['z'][ix],axis=2)[:,:,0]],2)
        vv=[]
        for i,j in edges:
            w=np.concatenate([c,y[:,:,[3-i-j]]],2) if h==3 else c
            z=y[:,:,[i,j]]
            z-=w@(np.linalg.pinv(w)@z)
            vv.append(np.stack([(z[:,:,0]*z[:,:,1]).sum(1),*(z**2).sum(1).T],1))
        boot.append(np.array(vv))
    def bc(v):return (v[:,:,0]/np.sqrt(v[:,:,1]*v[:,:,2])).T
    br=bc(sum(boot))
    rows=[]
    for e in range(3):
        sim=0;den=0;rot=0;df=[];rs=[];ss=0
        for j,m in enumerate(ms):
            z,M,k=block(*m,e,h)
            assert k>=2
            df.append(k)
            rs.append(corr(z))
            a,b=z.T
            bp=b[perm[j]]@M
            sim+=bp@a
            den+=(bp**2).sum(1)
            ss+=a@a
            rot+=(2*rng.beta((k-1)/2,(k-1)/2,20000)-1)*np.linalg.norm(a)*np.linalg.norm(b)
            source.append([h,e+1,src[j],len(z),k,rs[-1],*np.quantile(bc(boot[j])[:,e],[.025,.975])])
        p=prob(abs(sim/np.sqrt(den*ss)),abs(r[e]))
        pr=prob(abs(rot/np.sqrt(ss*sum(np.sum(block(*m,e,h)[0][:,1]**2) for m in ms))),abs(r[e]))
        rows.append([h,e+1,42,2,sum(df),r[e],*np.quantile(br[:,e],[.025,.975]),p,pr,p if h==1 else max(p,pr)])
        w=np.array(df)-2
        f=np.arctanh(rs)
        mu=np.average(f,weights=w)
        Q=w@((f-mu)**2)
        pool.append([h,e+1,np.tanh(mu),*np.tanh(mu+np.array([-1,1])*1.96/np.sqrt(w.sum())),np.mean(rs),Q,chi2.sf(Q,1),max(0,1-1/Q),*rs[::-1]])
    results[h]=rows
    if h==3:
        diff=r[[0,2]]-r[1]
        bd=br[:,[0,2]]-br[:,[1]]
        pv=prob(abs(bd-diff),abs(diff))
        adj=holm([v[-1] for v in rows]+list(pv))
        save('edge_difference_tests','test difference lo hi p holm',[[j+1,diff[j],*np.quantile(bd[:,j],[.025,.975]),pv[j],adj[j+3]] for j in range(2)])
    else:adj=holm([v[-1] for v in rows])
    for j,v in enumerate(rows):v.append(adj[j])
    for mode in ['raw','spearman','50','100','strict','same_batch','count','depth','detected','composition','stress','arm','batch']:
        mm=[];ns=[]
        for d in data:
            n=d['n']
            mask=np.ones(len(n),bool)
            if mode.isdigit():mask=n.min(1)>=int(mode)
            if mode=='strict':mask=n[:,:2].min(1)>=100
            if mode in ['same_batch','batch'] and d['batch'][0,0]=='unknown':continue
            if mode=='same_batch':mask=d['batch'][:,0]==d['batch'][:,1]
            if sum(mask)<5:continue
            m=mat(d,h,mask,mode=mode if mode in ['raw','spearman'] else 'main')
            if mode in d['controls']:m=(m[0],np.c_[m[1],d['controls'][mode][mask]])
            if np.isfinite(m[1]).all() and min(block(*m,e,h)[2] for e in range(3))>=2:
                mm.append(m);ns.append(sum(mask))
        if mm:sens.append([h,mode,sum(ns),len(ns),*estimate(mm,h)])
save('sensitivity_summary','stage mode n sources E1 E2 E3',sens)
save('source_specific_effects','stage edge source n df r lo hi',source)
save('pooled_effects','stage edge fisher lo hi equal Q Q_p I2 omit314906 omit232240',pool)
print('bootstrap OK',flush=True)
common=sorted(set.intersection(*(set(d['g']) for d in data)))
poolgenes=sorted(set(common)-set(sum(A,[])))
nullrows=[];comp=[]
for h,V in enumerate([A,B],1):
    draws=[]
    for l,v in enumerate(V[:3]):
        features=[]
        for d in data:
            ix=[d['g'][k] for k in common]
            for key in ['E','D']:
                features.append(rankdata(d[key][:,:,l,:].mean((0,1))[ix])/len(common))
        f=np.stack(features,1)
        pi=np.array([common.index(k) for k in poolgenes])
        near=[pi[np.argsort(np.linalg.norm(f[pi]-f[common.index(k)],axis=1))[:50]] for k in v]
        def sample():
            used=[]
            for options in near:
                used.append(rng.choice([k for k in options if k not in used]))
            return used
        draws.append(np.array([sample() for _ in range(1000)]))
    null=[]
    for j in range(1000):
        ms=[]
        for d in data:
            custom=np.stack([d['E'][:,:,l,:][:,:,[d['g'][common[k]] for k in draws[l][j]]].mean(2) for l in range(3)],2)
            ms.append(mat(d,h,custom=custom))
        null.append(stats(estimate(ms,h)))
    obs=stats(np.array([v[5] for v in results[h]]))
    null=np.array(null)
    assert np.isfinite(null).all()
    p=prob(null,obs)
    adj=holm(p[:3])
    for j,k in enumerate(['E1','E2','E3','T_triad','T_min']):
        nullrows.append([h,k,len(null),obs[j],*np.quantile(null[:,j],[.025,.5,.975]),p[j],adj[j] if j<3 else np.nan])
        if j<3:results[h][j].extend([p[j],adj[j]])
    comp.append([h,'target',42,*obs])
    for name in data[0]['alt']:
        if h==2 and name=='ISG':continue
        ms=[]
        for d in data:
            x=d['alt'][name].copy()
            if h==2 and name.startswith(('H3','H1')):x[:,:,2]=d['b'][:,:,2]
            ms.append(mat(d,h,custom=x))
        comp.append([h,name,42,*stats(estimate(ms,h))])
save('competing_triads','stage program n E1 E2 E3 T_triad T_min',comp)
save('matched_gene_null','stage test draws obs lo median hi p holm_edges',nullrows)
for h,name in enumerate(['paired_delta_correlations','isg_adjusted_correlations','conditional_correlations'],1):
    save(name,'stage edge n sources df r lo hi perm rotation p holm'+(' gene_p gene_holm' if h<3 else ''),results[h])
import h5py
h=h5py.File(sys.argv[1])
def obs(k):
    x=h['obs/'+k]
    if isinstance(x,h5py.Group):return np.where(x['codes'][:]>=0,x['categories'].asstr()[:][x['codes'][:]],'missing')
    return x[:]
raw=pd.DataFrame({k:obs(k) for k in ['patient','mandard_score','prognosis']})
m=pd.read_csv(sys.argv[2],sep='\t')
clinical=[]
for j,d in enumerate(data):
    ids=d['ids']
    if not j:
        t=raw.groupby('patient').first().reindex(ids)
        resp={'path':(t.mandard_score<=2).astype(float).where(t.mandard_score.notna()),'image':t.prognosis.map(dict(CR=1,PR=1,SD=0,PD=0))}
    else:resp={'path':m.groupby('patient').response.first().reindex(ids).map(dict(RE=1,NR=0))}
    x=d['a']
    z=(x-x[:,0].mean(0))/x[:,0].std(0)
    for endpoint,v in resp.items():
        for arm in np.unique(d['arm']):
            ix=(d['arm']==arm)&v.notna().values
            if ix.sum()<5 or arm=='mono':continue
            y=v.values[ix]
            if min(y.sum(),len(y)-y.sum())<2:continue
            tri=z[ix].mean(2)
            tex=z[ix,:,0]
            for mode in ['pre','delta','adjusted_post']:
                def metric(a):
                    if mode=='pre':return a[:,0]
                    if mode=='delta':return a[:,1]-a[:,0]
                    return a[:,1]-np.polyval(np.polyfit(a[:,0],a[:,1],1),a[:,0])
                a,b=metric(tri),metric(tex)
                def contrast(t):return t[y==1].mean()-t[y==0].mean()
                clinical.append([src[j],arm,endpoint,mode,len(y),contrast(a),contrast(b),contrast(a-np.polyval(np.polyfit(b,a,1),b))])
save('clinical','source arm endpoint mode n joint_R_minus_NR Tex_R_minus_NR beyond_Tex',clinical)
print('complete')
