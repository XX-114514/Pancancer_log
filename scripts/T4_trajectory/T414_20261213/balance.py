"""Patient-level CD4 balance checks. Input must be a trusted local dataframe."""
import numpy as np
import pandas as pd
from scipy.stats import t, false_discovery_control

def analyze(h):
    assert not h.duplicated(['source','patient_id']).any()
    assert (h[['Tph','Treg','Tex']].min()>0).all()
    assert (h[['Tph','Treg','Tex']].max()<=1).all()
    rows=[]; folds=[]
    for label,b in [('all',h),('nonPelka',h[h.mmr=='NA']),('Pelka',h[h.mmr!='NA'])]:
        for mode in ['source','mmr','ifn','full','rank']:
            block=b.source if mode=='source' else b.source+'_'+b.mmr
            v=b[['MHCII','Tex']].copy()
            if mode in ['ifn','full','rank']:
                v=v.join(b[['ISG','ifng','MHCI']])
            if mode in ['full','rank']:
                v=v.join(b[['immune','epith','purity','hyp']])
            v['logTph']=np.log(b.Tph)
            v['logTreg']=np.log(b.Treg)
            v['balance']=v.logTph-v.logTreg
            if mode=='rank':v=v.groupby(block).rank(pct=True)
            v-=v.groupby(block).transform('mean')
            v/=v.std()
            assert np.isfinite(v.values).all()
            nuisance=v.iloc[:,1:-3].values
            x=v.MHCII.values
            z=np.column_stack([pd.get_dummies(block,dtype=float),nuisance,x])
            assert np.linalg.matrix_rank(z)==z.shape[1]
            u,s,vt=np.linalg.svd(z,full_matrices=False)
            inv=np.einsum('ij,jk->ik',vt.T/s,u.T)
            lev=(inv.T*z).sum(1)
            for key in ['logTph','logTreg','balance']:
                y=v[key].values
                coef=np.einsum('ij,j->i',inv,y)
                se=np.linalg.norm(inv[-1]*(y-np.einsum('ij,j->i',z,coef))/(1-lev))
                df=len(y)-len(coef)
                m=t.ppf(.975,df)*se
                rows.append([label,mode,key,len(y),coef[-1],coef[-1]-m,coef[-1]+m,2*t.sf(abs(coef[-1])/se,df)])
            if label!='all':continue
            # Held-out centering uses cohort means. Only relative contrasts are evaluated.
            y=v.balance.values
            for source in sorted(b.source.unique()):
                test=(b.source==source).values
                errors=[]
                for a in [nuisance,np.column_stack([nuisance,x])]:
                    pred=np.einsum('ij,j->i',a[test],np.linalg.lstsq(a[~test],y[~test],rcond=None)[0])
                    errors.append(np.sum((y[test]-pred)**2))
                folds.append([mode,source,test.sum(),*errors,1-errors[1]/errors[0]])
    f=pd.DataFrame(rows,columns='subset model outcome n beta low high p'.split())
    f['q']=false_discovery_control(f.p)
    return f,pd.DataFrame(folds,columns='model source n baseSSE addedSSE gain'.split())

if __name__=='__main__':
    import sys
    f,g=analyze(pd.read_pickle(sys.argv[1]))
    f.to_csv('balance.tsv',sep='\t',index=False)
    g.to_csv('folds.tsv',sep='\t',index=False)
