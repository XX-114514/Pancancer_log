"""Transfer training clusters through frozen branch PCA. Missing coordinates masked."""
import numpy as np,pandas as pd,os,json
from pathlib import Path
from sklearn.neighbors import NearestNeighbors
from multiprocessing import Pool
from screen import read,panels
df=pd.read_pickle('screen/cohort.pkl')
units=df.groupby('unit').indices
mask=np.load('availability.npy')
refs={}
for k in panels:
    if k=='States':continue
    b=Path(k)
    ix=np.load(b/'sample.npy')
    ref=ix[df.split.values[ix]=='train']
    allrows=np.load(b/'all.npy')
    n=min(len(pd.read_csv(b/'rank.tsv',sep='\t')),3000)
    model=dict(np.load(b/f'model{n}.npz'))
    pc=np.load(b/f'PCA{n}.npy')
    assert len(pc)==len(ref)
    refs[k]=ref,allrows,model,pc
Path('transfer').mkdir(exist_ok=True)
def project(i):
    r=units[i]
    dest=Path(f'transfer/{i}.npz')
    if dest.exists():return
    x=read(i)
    result={}
    for k,(ref,allrows,m,pc) in refs.items():
        lo,hi=np.searchsorted(allrows,[r[0],r[-1]+1])
        if hi==lo:continue
        ix=allrows[lo:hi]
        h=m['h']
        ok=mask[i,h]
        cov=ok.mean()
        result[k+'_cov']=cov
        if cov<.95:
            result[k]=np.full((len(ix),26),-1,'i4')
            continue
        a=x[ix-r[0]][:,h[ok]].astype('f')
        zero=a.getnnz(axis=1)==0
        a.data=np.log1p(a.data*np.repeat(1e4/df.umi.values[ix],np.diff(a.indptr)))
        v=m['V'][:,ok]
        # Least squares in observed coordinates, with training centering.
        weights=np.linalg.pinv(v).astype('f') if not ok.all() else v.T
        z=a@(weights/m['sd'][ok,None])-((m['mu'][ok]/m['sd'][ok]+m['center'][ok])@weights)
        near=NearestNeighbors(n_neighbors=26,algorithm='brute').fit(pc).kneighbors(z,return_distance=False)
        near[zero]=-1
        result[k]=near.astype('i4')
    with dest.with_suffix('.tmp').open('wb') as f:
        np.savez(f,**result)
    dest.with_suffix('.tmp').rename(dest)
if __name__=='__main__':
    with Pool(12) as pool:
        for j,_ in enumerate(pool.imap_unordered(project,units)):
            if j%100==0: print(j)
    print('PASS project')
