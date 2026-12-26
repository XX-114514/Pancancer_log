from clinical import *
assert (out.p>=.05).all()
from math import ceil
from scipy.stats import rankdata
def counts(s):
 d=pd.read_pickle(s+'.tumour')
 d=d[d.ok].copy()
 d['seq']=d.a+'|'+d.b
 d['id']=d.author.where(d.author.ne(''),d.seq)
 for k in ['seq','id']:
    d[k]=d.groupby(['unit_id',k])[k].transform('size')
 return d.groupby('unit_id').agg(n=('seq','size'),e=('id',lambda a:sum(a>=2)),e3=('id',lambda a:sum(a>=3)),seq=('seq',lambda a:sum(a>=2)),agree=('id',lambda a:sum((a>=2)==(d.seq.loc[a.index]>=2))))
u=pd.read_pickle('units')
u=u[u.source.isin(['GSE286827','GSE241934'])].copy()
u=u.join(pd.concat([counts(s) for s in u.source.unique()]),on='unit_id')
assert (u.eligible==u.n.fillna(0)).all()
u=u[u.n>=20].copy()
u['raw']=u.e/u.n
for k in ['e','e3','seq']:u[k]=np.log((u[k]+.5)/(u.n-u[k]+.5))
u['match']=u.agree/u.n
u.to_pickle('post_private')
d=u[u.primary].sort_values(['source','patient_key'])
assert len(d)==57
def auc(g):
 y=(g.response=='R').values
 v=g.e.values
 return ((v[y,None]>v[~y])+.5*(v[y,None]==v[~y])).mean()
def pool(g):return np.average([auc(v) for _,v in g.groupby('source')],weights=[len(v) for _,v in g.groupby('source')])
r=[]
def row(k,g,m='e',single=False):
 n=pd.crosstab(g.source,g.response).reindex(columns=['R','NR'],fill_value=0)
 valid=len(n)>0 and n.min().min()>=3 and (single or (len(n)>=2 and n.sum().min()>=8))
 r.append([k,len(g),*n.sum(),*(test(g,m) if valid else [np.nan]*3)])
row('main',d)
row('size3',d,'e3')
row('raw',d,'raw')
row('sequence',d,'seq')
for s,g in d.groupby('source'):row(s,g,single=True)
row('n50',d[d.n>=50])
row('high_join',d[d.rate>d.groupby('source').rate.transform('median')])
row('latest',u[u.phase.eq('post')].sort_values(['source','patient_key','tp_use']).drop_duplicates(['source','patient_key'],keep='last'))
a=d.groupby(['source','arm','response']).size().unstack(fill_value=0).min(axis=1)
g=d.set_index(['source','arm'],drop=False)
g=g[g.index.isin(a[a>=3].index)].reset_index(drop=True)
g['source']=g.source+'_'+g.arm
row('arm',g,single=True)
v=pd.DataFrame(r,columns='branch n R NR diff p rank_sum_p'.split())
p=np.r_[v.p.values[:2],out.p.values[3]]
j=p.argsort()
adj=np.maximum.accumulate(p[j]*[3,2,1]).clip(0,1)[j.argsort()]
v.to_csv('post.tsv',sep='\t',index=False,na_rep='NA')
B=[]
for _,g in d.groupby('source'):
 y=g[g.response=='R'].e.values
 n=g[g.response=='NR'].e.values
 a=rng.choice(y,(5000,len(y),1));b=rng.choice(n,(5000,1,len(n)))
 B.append(len(g)*((a>b)+.5*(a==b)).mean((1,2)))
ci=np.quantile(sum(B)/len(d),[.025,.975])
print('Holm primary, size3, join',adj,'AUC',pool(d),ci)
print(v)
d.groupby(['source','response']).agg(n=('n','size'),median_fraction=('raw','median'),median_logratio=('e','median'),mean_match=('match','mean')).reset_index().to_csv('post_groups.tsv',sep='\t',index=False)
def power(a):
 return ceil((norm.ppf(.975)+norm.ppf(.8))**2/(6*(a-.5)**2)) if a>.5 else np.inf
print('grid',[power(a) for a in [.60,.65,.70,.75]])
if pool(d)>.5:print('observed',[power(a) for a in [pool(d),*ci]])
