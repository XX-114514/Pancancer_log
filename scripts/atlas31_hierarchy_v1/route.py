"""Controlled L1 decision replay on the four L2 routes. Freeze CT, L0, and votes."""
import os,sys
from pathlib import Path
import pandas as pd,numpy as np
from multiprocessing import Pool
from screen import read,df,indices,aval,genes
L1=Path(os.environ['L']).parent/'atlas31_l1_lineage_20261219'
A=Path(os.environ['A'])/'atlas31'
sys.path.insert(0,str(L1))
import l1_rules as rules
cls=np.array((A/'classes.txt').read_text().splitlines()+[''])
fam=np.array([rules.family(c) for c in cls])
votes=[np.load(L1/f'out/vote_{s}.npy',mmap_mode='r') for s in ('PCA','scVI')]
off=np.load(Path(os.environ['R'])/'offset.npy')
ix=genes.get_indexer([s for l in (A/'markers.txt').read_text().splitlines() for s in l.split()[1:]])
assert (ix>=0).all()
def one(i):
    j=indices[i]
    rows=df.row.values[j]
    loc=rows-off[i]
    with np.load(L1/f'out/calls/{i}.npz') as z:
        c={k:z[k][loc] for k in ('ct','best','margin','top','det','mark','gap')}
        c['cov']=float(z['cov'])
    v,w=[a[rows] for a in votes]
    def decide():
        label=rules.decide(c,v[:,0],v[:,1],cls,fam)[0]
        group=np.array([0,0,1,1,2,2,2,2,2,2,3,3,3,4,4,4,4,4,4,5,5,6])
        a,b,t=map(lambda x:group[x.astype(int)],(v[:,0],w[:,0],c['top']))
        back=(a==b)&(a<6)&((t==a)|((v[:,1].round(4)>=.75)&(w[:,1].round(4)>=.75)&(c['mark']<0)))
        return label,np.where(label==21,np.where(back,a,6),group[label])
    orig,before=decide()
    assert np.array_equal(orig,df.l1_label.values[j])
    assert np.array_equal(np.array(['TNK','BPlasma','Myeloid','Stroma','Tissue','Rare','Pending'])[before],df.route.values[j])
    y=read(i)[:,ix].toarray()
    e=np.log1p(y*(1e4/df.umi.values[j])[:,None]).reshape(-1,21,8)
    c.update(rules.marker_calls(e))
    fixed,r1=decide()
    n=aval[i,ix].reshape(21,8).sum(1)
    scores=e.clip(0,3).mean(2)*8/np.maximum(n,1)
    scores[:,n<5]=0
    top=scores.argmax(1)
    gap=scores.max(1)-np.partition(scores,-2,axis=1)[:,-2]
    det=(e[np.arange(len(j)),top]>.25).sum(1)
    c.update(top=top,gap=gap,det=det,mark=np.where((gap>=.15)&(det>=2)&(scores.max(1)>=.38),top,-1))
    masked,r2=decide()
    return np.column_stack([orig,fixed,masked,before,r1,r2]).astype('i1')
with Pool(8) as p:
    z=np.vstack(p.map(one,sorted(indices)))
a,b,c,d,e,f=z.T
assert np.array_equal(df.l1_label,a)
print('L1 changes fixed,masked; route changes fixed,masked',sum(a!=b),sum(a!=c),sum(d!=e),sum(d!=f))
pd.crosstab(d,f).to_csv('route_changes.tsv',sep='\t')
np.save('decision_sensitivity.npy',z)
print('PASS decision replay')
