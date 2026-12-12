import numpy as np,pandas as pd
from scipy.stats import t,false_discovery_control
h=pd.read_pickle('analysis_PRIVATE.pkl')
rows=[]
for k,b in [('CRC',h),('Pelka',h[h.mmr!='NA']),('other3',h[h.mmr=='NA'])]+[('omit_'+s,h[h.source!=s]) for s in h.source.unique()]:
 for mode in ['source','mmr','IFN','full','rank']:
    if k.startswith('omit') and mode!='full':continue
    s=b.source if mode=='source' else b.source+b.mmr
    terms=['MHCII','Tex','Tph','Treg']
    if mode in ['IFN','full','rank']:terms+=['ifng','ISG','MHCI']
    if mode in ['full','rank']:terms+=['immune','epith','purity','hyp']
    v=b[terms]
    if mode=='rank':v=v.groupby(s).rank(pct=True)
    v=v-v.groupby(s).transform('mean')
    v=v/v.std()
    z=np.c_[pd.get_dummies(s,dtype=float),v.iloc[:,4:],v.MHCII,v.Tex,v.MHCII*v.Tex]
    inv=np.linalg.pinv(z);leverage=(z*inv.T).sum(1)
    for target,y in [('Tph',v.Tph),('Treg',v.Treg),('diff',v.Tph-v.Treg)]:
        coef=inv@y.values;err=(y.values-z@coef)/(1-leverage)
        se=np.sqrt(((inv*err)**2).sum(1));df=len(b)-np.linalg.matrix_rank(z)
        for i,name in [(-3,'MHCII'),(-1,'MHCII_x_Tex')]:
            w=se[i]*t.ppf(.975,df)
            rows.append([k,mode,target,name,len(b),coef[i],coef[i]-w,coef[i]+w,2*t.sf(abs(coef[i]/se[i]),df)])
f=pd.DataFrame(rows,columns='sample model outcome term n beta low high p'.split())
f['q']=false_discovery_control(f.p);f.to_csv('edges.tsv',sep='\t',index=False)
