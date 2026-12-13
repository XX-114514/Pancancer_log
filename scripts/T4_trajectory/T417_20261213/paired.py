from stats17 import *
from scipy.stats import rankdata
rng=np.random.default_rng(417)
d=pd.read_csv(root/'samples_PRIVATE.tsv',sep='\t')
d['Adensity']=d.A/d.total;d['Bdensity']=d.B/d.total
d['otherL']=(d.L-d.Lm)/(d.total-d.mal)
v=d.set_index(['zone','patient']).select_dtypes('number')
diff=(v.loc['c']-v.loc['m']).dropna(subset=['cancerL','balance'])
def unit(x):
 a=rankdata(x);a-=a.mean()
 return a/np.linalg.norm(a)
for x in ['cancerL','ligand','otherL','CD74','Tex']:
 g=diff.dropna(subset=[x]);n=len(g)
 a=unit(g[x]);ix=rng.random((99999,n)).argsort(axis=1)
 for y in ['balance','helper','reg','Adensity','Bdensity']:
    b=unit(g[y]);r=(a*b).sum()
    loo=[spearmanr(g.drop(i)[x],g.drop(i)[y])[0] for i in g.index]
    p=(1+(abs((a[ix]*b).sum(1))>=abs(r)-1e-10).sum())/100000
    rows.append(['delta','c-m',x+'_'+y,n,r,np.nan,p])
    rows[-1][5]=min(loo) if r>0 else max(loo)
save('paired')
p=pd.read_csv('paired.tsv',sep='\t').rename(columns={'positive':'weakestLOO'})
p.to_csv('paired.tsv',sep='\t',index=False,float_format='%.5f')
