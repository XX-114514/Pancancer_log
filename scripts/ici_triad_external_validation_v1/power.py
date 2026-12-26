"""Gaussian design approximation. Nulls refer to residual biological links."""
import numpy as np
from scipy.stats import norm
import sys
rng=np.random.default_rng(20261226)
print('sizes\tscenario\tr\tstage\tdf\tn_sim\tE1_reject\tall_reject\tFWER_null_edges\tE1_bias\tcoverage')
for sizes in [list(map(int,sys.argv[1:])),[20]*3,[25]*4,[5,6]]:
 for scenario in ['all','ISG','Tph','one','opposite','batch','composition','shared','missing_gene','missing_lineage']:
  for r in [0,.2,.35,.45,.55,.65]:
   for h in [1,2]:
    dfs=np.array(sizes)-(1 if h==1 else 4)
    df=dfs.sum()
    row=['+'.join(map(str,sizes)),scenario,r,h,df]
    if scenario.startswith('missing') or df<=3:
        print(*row,0,*['NA']*5,sep='\t')
        continue
    cov=np.zeros((1000,3,3))
    truth=[]
    for j,k in enumerate(dfs):
        rho=r*np.ones(3)
        if scenario=='Tph': rho[1]=0
        if scenario=='one' and j: rho*=0
        if scenario=='opposite' and j%2: rho*=-.5
        if scenario in ['ISG','shared'] and h==2: rho*=0
        truth.append(rho)
        a,b,c=rho
        y=rng.normal(size=(1000,k,3))@np.linalg.cholesky([[1,a,b],[a,1,c],[b,c,1]]).T
        cov+=y.transpose(0,2,1)@y
    target=np.average(truth,weights=dfs,axis=0)
    if scenario in ['batch','composition','shared','ISG']: target*=0
    sd=np.sqrt(cov.diagonal(axis1=1,axis2=2))
    z=np.arctanh((cov/sd[:,:,None]/sd[:,None,:])[:,[0,0,1],[1,2,2]])
    se=1/np.sqrt(df-2)
    p=2*norm.sf(abs(z)/se)
    order=p.argsort(1)
    passed=np.logical_and.accumulate(np.sort(p)<.05/np.arange(3,0,-1),axis=1)
    reject=np.take_along_axis(passed,order.argsort(1),axis=1)&(z>0)
    null=np.isclose(target,0)
    print(*row,len(z),reject[:,0].mean(),reject.all(1).mean(),
          reject[:,null].any(1).mean() if null.any() else 'NA',
          np.tanh(z[:,0]).mean()-target[0],(abs(z[:,0]-np.arctanh(target[0]))<1.96*se).mean(),sep='\t')
