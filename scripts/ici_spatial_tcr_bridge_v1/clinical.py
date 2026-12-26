import pandas as pd,numpy as np
from scipy.stats import norm,rankdata
from pathlib import Path
rng=np.random.default_rng(int('20261226A1',16))
x=pd.read_pickle('units')
x=x[x.primary & (x.eligible>=20)].sort_values(['source','patient_key']).reset_index(drop=True)
x['family']=np.where(x.source.isin(['GSE286827','GSE241934']),'path','image')
def test(d,key):
    rank=[];raw=[];labels=[]
    for s,g in d.groupby('source'):
        r=rankdata(g[key])
        rank.extend(norm.ppf(r/(len(g)+1)))
        raw.extend(r-(len(g)+1)/2)
        y=(g.response=='R').to_numpy().astype(float)
        labels.append(np.vstack([y,y[rng.random((9999,len(y))).argsort(1)]]))
    y=np.hstack(labels)
    a=y/y.sum(1)[:,None]-(1-y)/(1-y).sum(1)[:,None]
    def p(v):return (1+sum(abs(v[1:])>=abs(v[0])-1e-12))/len(v)
    v=a@rank
    return [v[0],p(v),p(a@raw)]
rows=[]
for f,d in x.groupby('family'):
    n=pd.crosstab(d.source,d.response)
    print(f,n)
    if n.shape[0]<2 or n.min().min()<3 or n.sum().min()<8:continue
    for k in ['cd8','fraction','total','rate','capture']:
        rows.append([f,k,*test(d,k)])
out=pd.DataFrame(rows,columns=['family','metric','rankit_diff','p','rank_sum_p'])
out.to_csv('technical.tsv',sep='\t',index=False)
print(out)
