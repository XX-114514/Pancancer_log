from stats17 import *
from scipy.stats import rankdata
d=pd.read_csv(root/'imc.csv')
d.columns=d.columns.str.replace('_high_dim_','',regex=False)
records=[]
for (p,t),z in d.groupby(['patient','tissue']):
 k=z.cname_lumped;m=k=='Tumorcells';a=(k=='CD4+ T cells').sum();b=(k=='Tregs').sum()
 if m.sum()<100:continue
 g=m&(z.Keratin>=z.Keratin[m].median())&(z.CD45<=z.CD45[m].median())
 records.append([p,t,z.Filename.iloc[0].split('_')[0],a+b,np.log((a+.5)/(b+.5)),z['HLA.DR'][m].mean(),z['HLA.DR'][g].mean() if g.sum()>=100 else np.nan,z['HLA.DR'][k=='Macrophages'].mean(),a/len(z),b/len(z),m.mean()])
r=pd.DataFrame(records,columns='patient zone batch n ratio all clean mac CD4 Treg purity'.split())
r.to_csv(root/'check_PRIVATE.tsv',sep='\t',index=False)
rng=np.random.default_rng(417)
out=[]
for (zone,h) in r.groupby('zone'):
 for gate in ['all','clean','mac']:
  for cut in [5,10,20,30,50]:
   v=h[(h.n>=cut)&h[gate].notna()].reset_index(drop=True)
   if len(v)<6:continue
   x,y=v[gate],v.ratio
   loo=[spearmanr(x.drop(i),y.drop(i))[0] for i in range(len(v))]
   z=v[[gate,'ratio']].rank()
   w=(z-z.groupby(v.batch).transform('mean')).values
   ix=np.tile(np.arange(len(v)),(9999,1))
   for j in v.groupby('batch').indices.values():ix[:,j]=j[rng.random((9999,len(j))).argsort(axis=1)]
   perm=(w[ix,1]*w[:,0]).sum(1)
   obs=w[:,0]@w[:,1]
   out.append([zone,gate,cut,len(v),spearmanr(x,y)[0],min(loo),max(loo),np.corrcoef(w.T)[0,1],(1+(abs(perm)>=abs(obs)-1e-9).sum())/10000,*[spearmanr(x,v[key])[0] for key in ['CD4','Treg','purity']]])
pd.DataFrame(out,columns='zone gate cut n rho minLOO maxLOO batchR permP CD4 Treg tumor'.split()).to_csv('sensitivity.tsv',sep='\t',index=False,float_format='%.4f')
