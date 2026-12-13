from stats17 import *
from scipy.stats import t
r=pd.read_csv(root/'check_PRIVATE.tsv',sep='\t')
out=[]
for zone,h in r[r.n>=20].groupby('zone'):
 for gate in ['all','clean']:
    z=h.dropna(subset=[gate,'mac'])
    for adj in [[],['mac'],['mac','purity']]:
        v=z[[gate,'ratio',*adj]].rank().values
        x=np.c_[pd.get_dummies(z.batch,dtype=float),v[:,2:]]
        w=v[:,:2]-np.dot(x,np.linalg.lstsq(x,v[:,:2],rcond=None)[0])
        rho=np.corrcoef(w.T)[0,1];df=len(x)-np.linalg.matrix_rank(x)-1
        out.append([zone,gate,'TMA'+'+'.join(['']+adj),len(x),rho,df,2*t.sf(abs(rho)*np.sqrt(df/(1-rho**2)),df)])
pd.DataFrame(out,columns='zone gate model n partialR df approxP'.split()).to_csv('partial.tsv',sep='\t',index=False,float_format='%.4f')
