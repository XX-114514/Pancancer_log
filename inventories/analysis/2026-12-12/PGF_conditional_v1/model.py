import numpy as np, pandas as pd
from scipy.stats import t
from statsmodels.stats.multitest import multipletests
b=pd.read_pickle('bulk_PRIVATE.pkl').reset_index()
print(b.patient.isin(['nan','None','','NA','unknown']).sum(),b.patient.nunique(),b.unit.nunique())
v=b.groupby('gate')[['n','positive','FLT1','depth','PGF']].sum()
v['cpm']=1e6*v.FLT1/v.depth
v.to_csv('lineages.tsv',sep='\t')
rows=[]
def residual(x,z):
    return x-z@np.linalg.lstsq(z,x,rcond=None)[0]
def cor(x,y):
    return x@y/np.sqrt((x@x)*(y@y))
for level in ['unit','patient']:
    h=b.groupby(['source',level,'gate']).sum(numeric_only=True).reset_index().set_index(['source',level])
    def data(key,n):
        a=h[(h.gate==key)&(h.n>=n)]
        d=np.log1p(a[['PGF','VEGFA','FLT1','ANGPT2','ESM1','DLL4','APLN']].div(a.depth,axis=0)*1e6)
        d['sprout']=d.iloc[:,3:7].mean(axis=1)
        d['size']=np.log(a.n)
        d['coverage']=np.log(a.depth/a.n)
        return d
    for send in ['Mal','Stroma','Mural','Pericyte','SMC','iCAF','mCAF','nonMural','EC']:
        for rec in ['EC','Myeloid','paired']:
            parts={'s':data(send,10),'m':data('Mal',10)}
            if rec!='Myeloid': parts['e']=data('EC',20)
            if rec!='EC': parts['y']=data('Myeloid',20)
            a=pd.concat(parts,axis=1,join='inner')
            a=a[a.groupby(level=0).transform('size')>=5]
            g,idx=np.unique(a.index.get_level_values(0),return_inverse=True)
            if len(g)<4:continue
            def center(d):return d-d.groupby(level=0).transform('mean')
            c=center(a)
            x=c.s.PGF.values
            Z=[c.s.VEGFA,c.m.VEGFA] if send!='Mal' else [c.m.VEGFA]
            for mode in ['base','depth','half','decline','rise']:
                if mode!='base' and (level!='unit' or rec=='paired'):continue
                z=np.column_stack(Z+([c.s['size'],c.s.coverage,c['e' if rec=='EC' else 'y']['size'],c['e' if rec=='EC' else 'y'].coverage] if mode=='depth' else []))
                u=residual(x,z)
                if u.std()<1e-9:continue
                outcomes={}
                if rec!='Myeloid':
                    frac={'half':.5,'decline':np.clip(.5-.05*u/u.std(),.25,.75),'rise':np.clip(.5+.05*u/u.std(),.25,.75)}.get(mode,1)
                    outcomes['EC_FLT1']=center(np.log1p(frac*np.expm1(a.e.FLT1))).values
                    if mode in ['base','depth']: outcomes['sprout']=c.e.sprout.values
                if rec!='EC' and mode in ['base','depth']:outcomes['My_FLT1']=c.y.FLT1.values
                if rec=='paired':outcomes['EC_minus_My']=outcomes['EC_FLT1']-outcomes['My_FLT1']
                for name,y in outcomes.items():
                    w=residual(y,z)
                    beta=u@w/(u@u)
                    scores=np.bincount(idx,u*(w-beta*u))
                    se=np.linalg.norm(scores)/(u@u)*np.sqrt(len(g)/(len(g)-1)*(len(x)-1)/(len(x)-len(g)-np.linalg.matrix_rank(z)-1))
                    p=2*t.sf(abs(beta/se),len(g)-1)
                    loo=[]; signs=[]
                    for i in range(len(g)):
                        k=idx!=i
                        loo.append(cor(residual(x[k],z[k]),residual(y[k],z[k])))
                        if (~k).sum()>=10 and np.std(x[~k])>0 and np.std(y[~k])>0:
                            signs.append(cor(residual(x[~k],z[~k]),residual(y[~k],z[~k])))
                    rows.append([level,send,rec,name,mode,len(x),len(g),cor(x,y),cor(u,w),(u@w)**2/(u@u)/(y@y),beta,se,p,min(loo),max(loo),sum(r>0 for r in signs),len(signs)])
r=pd.DataFrame(rows,columns='level sender receiver endpoint mode n sources raw_r partial_r added_R2 beta se p loo_min loo_max positive eligible'.split())
k=(r.level=='unit')&(r['mode']=='base')&(r.receiver!='paired')
r.loc[k,'q']=multipletests(r.loc[k,'p'],method='fdr_bh')[1]
r.to_csv('models.tsv',sep='\t',index=False,float_format='%.7g')
print('DONE',len(r))
