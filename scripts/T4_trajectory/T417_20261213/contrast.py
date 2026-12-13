from stats17 import *
from scipy.stats import rankdata
rng=np.random.default_rng(417)
d=pd.read_csv(root/'samples_PRIVATE.tsv',sep='\t')
out=[]
def cor(x,y):
 x=x-x.mean(-1,keepdims=True);y=y-y.mean(-1,keepdims=True)
 return (x*y).sum(-1)/np.sqrt((x*x).sum(-1)*(y*y).sum(-1))
for zone,h in d.groupby('zone'):
 for x in ['Tex','strict','CD74','cancerL','ligand']:
    v=h[[x,'helper','reg','run']].dropna().reset_index(drop=True)
    n=len(v)
    if n<7:continue
    ranks=v.iloc[:,:3].rank()
    a,b,c=ranks.values.T
    diff=cor(a,b)-cor(a,c)
    vals=v.iloc[:,:3].values[rng.integers(0,n,(10000,n))]
    j,k,l=rankdata(vals,axis=1).transpose(2,0,1)
    lo,hi=np.nanquantile(cor(j,k)-cor(j,l),[.025,.975])
    a,b,c=(ranks-ranks.groupby(v.run).transform('mean')).values.T
    ix=np.tile(np.arange(n),(19999,1))
    for q in v.groupby('run').indices.values():ix[:,q]=q[rng.random((19999,len(q))).argsort(axis=1)]
    p=(1+(abs(cor(a[ix],b))>=abs(cor(a,b))-1e-10).sum())/20000
    out.append([zone,x,n,diff,lo,hi,cor(a,b),cor(a,c),p])
pd.DataFrame(out,columns='zone x n diff lo hi run_helper run_reg perm_helper'.split()).to_csv('contrast.tsv',sep='\t',index=False,float_format='%.4f')
out=[]
for key in ['Tex','strict','CD74','cancerL','ligand']:
 for mode in ['base','dropTwoLargest','CD4ge100','pairedMargin']:
    h=d[d.zone=='c'].copy()
    if mode=='dropTwoLargest':h=h.sort_values('A').iloc[:-2]
    if mode=='CD4ge100':h=h[h.CD4>=100]
    if mode=='pairedMargin':
        q=d[d.zone=='m'].set_index('patient')
        h=h.set_index('patient')
        h=h[[key,'helper','reg']]-q[[key,'helper','reg']]
    v=h[[key,'helper','reg']].dropna().values
    a,b,c=rankdata(v,axis=0).T
    out.append([key,mode,len(a),cor(a,b),cor(a,c)])
pd.DataFrame(out,columns='key mode n helper reg'.split()).to_csv('influence.tsv',sep='\t',index=False,float_format='%.4f')
