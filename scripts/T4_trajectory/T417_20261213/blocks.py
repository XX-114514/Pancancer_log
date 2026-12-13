import numpy as np,pandas as pd
from scipy.stats import t,false_discovery_control
rows=[]
for dataset in ['data','refit']:
 d=pd.read_pickle('../20261213_T416_v1/'+dataset+'_PRIVATE.pkl')
 d=d[d.set=='CRC'].copy()
 for target,other in [('MHCII','CXCR3L'),('CXCR3L','MHCII')]:
  for omit in ['none',*sorted(d.source.unique())]:
   h=d[d.source!=omit].copy()
   keys=['Tex','Tph','Treg']
   common=['ISG','ifng','MHCI','immune','purity']
   h=h.dropna(subset=keys+common+[target,other])
   for mode,controls in [('base',[]),('composition',common[-2:]),('ISG',common[:3]),('partner',[other]),('full',common),('joint',common+[other])]:
    s=h.source+'_'+h.mmr.fillna('unknown')
    v=h[keys+controls+[target]]
    v=v-v.groupby(s).transform('mean')
    v=v/v.std()
    a=np.c_[v.iloc[:,:-1],pd.get_dummies(s,dtype=float)]
    iv=np.linalg.pinv(a);lev=(iv.T*a).sum(1)
    if max(lev)>.9999:continue
    b=iv@v[target].values
    err=(v[target].values-a@b)/(1-lev)
    diff=b[1]-b[2];se=np.linalg.norm((iv[1]-iv[2])*err)
    df=len(v)-np.linalg.matrix_rank(a);m=t.ppf(.975,df)*se
    rows.append([dataset,target,omit,mode,len(v),*b[:3],diff,diff-m,diff+m,2*t.sf(abs(diff)/se,df)])
f=pd.DataFrame(rows,columns='dataset target omit mode n Tex Tph Treg diff lo hi p'.split())
f['q']=f.groupby(['dataset','omit']).p.transform(false_discovery_control)
f.to_csv('blocks.tsv',sep='\t',index=False)
print(f.query("dataset=='data' and omit=='none'").iloc[:,[1,3,4,8,9,10,12]].round(3))
