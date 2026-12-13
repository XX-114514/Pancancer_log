import pandas as pd,numpy as np,os
from scipy.stats import spearmanr,wilcoxon
from pathlib import Path
root=Path(os.getenv('T417_CACHE','cache'))
rows=[]
def exact(x):
 a=x[x!=0]
 ranks=a.abs().rank().values
 scores=np.array([0.])
 for v in ranks:scores=np.r_[scores+v,scores-v]
 return np.mean(abs(scores)>=abs(np.sign(a).values@ranks))
def test(family,zone,name,x,y=None):
 d=pd.DataFrame(dict(x=x,y=0 if y is None else y)).dropna()
 if len(d)<5:return
 if y is None:
    r=d.x.median();p=exact(d.x) if d.x.abs().sum() else 1
    pos=(d.x>0).sum()
 else:
    r,p=spearmanr(d.x,d.y);pos=np.nan
 rows.append([family,zone,name,len(d),r,pos,p])
def save(name):
 d=pd.DataFrame(rows,columns='family zone test n effect positive p'.split())
 def bh(x):
    u=x.dropna().sort_values()
    return (u*len(u)/np.arange(1,len(u)+1))[::-1].cummin().clip(upper=1).reindex(x.index)
 d['q']=d.groupby('family').p.transform(bh)
 d.to_csv(name+'.tsv',sep='\t',index=False)
