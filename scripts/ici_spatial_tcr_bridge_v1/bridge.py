import glob,re
import numpy as np,pandas as pd
from scipy.special import gammaln
from scipy.stats import hypergeom
rng=np.random.default_rng(20261226)
u=pd.read_csv('cache/unit_cache_meta_private.tsv.gz',sep='\t').set_index('unit_id')
v=pd.read_csv(glob.glob('../20261225_ici*L4*/p1_legacy/unit_legacy_scores_private.tsv.gz')[0],sep='\t').set_index('unit_id')
scores=['s_H1_CD4_Tph_CXCL13','s_H2_Mye_CXCL9_IFN','s_H1_CD8_terminal_exhaustion']+['s_H5_ISG_'+k for k in ['CD8','CD4','Myeloid']]
u=u.join(v[scores],validate='1:1')
u=u[u.is_true_ici&u.patient_verified&u.phase_harmonised.isin(['pre','post'])&(u[['cache_n_CD8_ab','cache_n_CD4_total','cache_n_Myeloid']].min(axis=1)>=20)].dropna(subset=scores)
def metric(c):
 n=sum(c)
 f=c/n
 # Conditional on including one cell, draw the remaining 19 without replacement.
 rare=f@(1-hypergeom.pmf(0,n-1,c-1,19))
 return [rare,f[c>=2].sum(),f[c>=3].sum(),sum(sorted(f)[-10:]),f@f,-f@np.log(f),np.log(n)]
assert np.isclose(metric(np.ones(20,int))[0],0) and np.isclose(metric(np.array([20]))[0],1)
names=['rare20','full2','full3','top10','simpson','entropy','logN']
rows=[];sharing=[]
for s in ['GSE235863','GSE236581','GSE286827','GSE246613','GSE123813']:
 d=pd.read_pickle(s+('.extra' if s in ['GSE246613','GSE123813'] else '.tumour'))
 d=d[d.ok&d.unit_id.isin(u.index)].copy()
 if s=='GSE246613':
    d['a']=d.TRA_cdr3_nt.fillna('')
    d['b']=d.TRB_cdr3_nt
 if s=='GSE123813':
    for label,chain in [('a','TRA'),('b','TRB')]:
        d[label]=d.cdr3s_nt.str.findall(chain+':([^;]+)').str.join(';')
 assert d.b.ne('').all()
 d['key2']=d.a+'|'+d.b
 for unit,g in d.groupby('unit_id'):
    if len(g)<20:continue
    pair=g[g.a.ne('')]
    paired=metric(pair.key2.value_counts().values)[0] if len(pair)>=20 else np.nan
    rows.append([unit,*metric(g.key2.value_counts().values),paired])
    if len(pair)>=20:sharing.append([s,u.loc[unit,'patient_key'],u.loc[unit,'phase_harmonised'],pair.key2.tolist()])
w=u.join(pd.DataFrame(rows,columns=['unit_id']+names+['paired']).set_index('unit_id'),how='inner')
w['order']=w.tp_use.map({'II':1,'III':2,'IV':3,'PD1':1,'RTPD1':2,'post':1,'post2':2})
def build(mode):
 frame=w.dropna(subset=['paired']) if mode=='paired' else w
 k=['source','patient_key']
 cols=scores+names+(['paired'] if mode=='paired' else [])
 pre=frame[frame.phase_harmonised=='pre'].groupby(k)[cols].mean()
 post=frame[frame.phase_harmonised=='post']
 if mode=='early':
    assert post.order.notna().all()
    post=post.sort_values('order').drop_duplicates(k)
 delta=(post.groupby(k)[cols].mean()-pre).dropna()
 delta['baseline']=pre[scores[0]]
 return delta.reset_index()
def blocks(df,metric,adj=False):
 for s,d in df.groupby('source'):
    if len(d)<5:continue
    y=d[scores[:2]+['baseline',metric]].values.copy()
    c=np.ones((len(y),1))
    if adj:c=np.c_[c,d[scores[2:]+['logN']].values]
    if len(y)-np.linalg.matrix_rank(c)<3:continue
    yield s,y-c@np.linalg.lstsq(c,y,rcond=None)[0]
def corr(y):return np.corrcoef(y.T)[:3,3]
df=build('main')
df.to_pickle('triad_private')
out=[]
for m in names[:-1]+['paired','early','adjusted']:
 b=dict(blocks(build(m),m if m in names+['paired'] else 'rare20',m=='adjusted'))
 if not b:continue
 for s,a in b.items():
    out.append([m,s,len(a),1,*corr(a)])
    if len(b)>1:out.append([m,'omit_'+s,sum(len(z) for k,z in b.items() if k!=s),len(b)-1,*corr(np.vstack([z for k,z in b.items() if k!=s]))])
 out.append([m,'pooled',sum(map(len,b.values())),len(b),*corr(np.vstack(list(b.values())))])
pd.DataFrame(out,columns='metric cohort n sources Tph Mye baseline_Tph'.split()).to_csv('bridge.tsv',sep='\t',index=False)
b=dict(blocks(df,'rare20'))
y=np.vstack(list(b.values()))
null=0;boot=0
for a in b.values():
 n=len(a)
 null+=a[rng.random((19999,n)).argsort(1),3]@a[:,:2]
 z=a[rng.integers(n,size=(5000,n))]
 z-=z.mean(1,keepdims=True)
 boot+=z.transpose(0,2,1)@z
p=(1+(abs(null)>=abs(y[:,3]@y[:,:2])-1e-13).sum(0))/20000
q=np.maximum(2*p.min(),p).clip(0,1)
ci=np.quantile(boot[:,:2,3]/np.sqrt(boot[:,3,3,None]*boot.diagonal(axis1=1,axis2=2)[:,:2]),[.025,.975],axis=0)
pd.DataFrame(dict(target=['Tph','Mye'],n=len(y),r=corr(y)[:2],lo=ci[0],hi=ci[1],p=p,holm=q)).to_csv('primary.tsv',sep='\t',index=False)
share=[]
for (s,pat),g in pd.DataFrame(sharing).groupby([0,1]):
 pre=set(sum(g.loc[g[2]=='pre',3],[]))
 post=sum(g.loc[g[2]=='post',3],[])
 if pre and post:share.append([s,len(pre&set(post))/len(pre|set(post)),np.mean([a in pre for a in post])])
a=pd.DataFrame(share,columns=['source','jaccard','post_known'])
a.groupby('source').agg(n=('jaccard','size'),median_jaccard=('jaccard','median'),median_post_known=('post_known','median')).query('n>=5').to_csv('sharing.tsv',sep='\t')
print('complete')
