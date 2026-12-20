"""Frozen routing, identity effects and branch cache. Run in a private work directory."""
import os, gzip, json, hashlib
from pathlib import Path
from multiprocessing import Pool
from collections import Counter
import pandas as pd
import numpy as np
import scipy.sparse as sp
from atlas_features import Atlas

A,I,L,R = (Path(os.environ[k]) for k in 'AILR')
atlas = Atlas(A,I)
off = np.load(R/'offset.npy')
groups = ['Myeloid','TNK','BPlasma','Stroma']
route = np.full(off[-1],-1,np.int8)
features = []
for k,c in enumerate(groups):
    rows = np.load(L/c/'rows.npy')
    assert (route[rows]==-1).all()
    route[rows]=k
    features.append(np.load(L/c/'hvg3000.npy'))
assert (route>=0).sum()==2776289
markers = sum([s.split()[1:] for s in (A/'atlas31/markers.txt').read_text().splitlines()],[])
panels = json.loads((L/'panels.json').read_text())
targets = set(markers)|{g for v in panels.values() for p in v.values() for g in p}
genes = pd.Index(sorted(atlas.ref.current))
size=len(genes)
anchor=genes.get_indexer(markers)
assert (anchor>=0).all()
Path('cache').mkdir(exist_ok=True)
np.save('genes.npy',genes.to_numpy(str))

def mark(x,u,ok=None):
    e=np.log1p(x.toarray()*(1e4/np.maximum(u,1))[:,None]).reshape(len(u),21,8)
    scores=e.clip(0,3).mean(2)
    if ok is not None:
        n=ok.reshape(21,8).sum(1)
        scores=scores*8/np.maximum(n,1)
        scores[:,n<5]=0
    t=scores.argmax(1)
    gap=scores.max(1)-np.partition(scores,-2,axis=1)[:,-2]
    m=np.where((gap>=.15)&((e[np.arange(len(u)),t]>.25).sum(1)>=2)&(scores.max(1)>=.38),t,-1)
    return m,t

def process(i):
    dest=Path('cache')/f'{i}.npz'
    if dest.exists():
        return
    row=atlas.units[i]
    d=A/Path(row['corrected_rds']).parent
    idx=atlas.rows[i]
    assert hashlib.sha256(gzip.decompress((d/'features.tsv.gz').read_bytes())).hexdigest()==idx['feature_sha']
    orig=(A/'atlas31/data'/f'{i+1:04d}'/'genes').read_text().splitlines()
    names=atlas.symbols(i)
    q=pd.read_csv(R/'units'/str(i)/'qc.tsv.gz',sep='\t',usecols=['base','umi','marker'])
    with gzip.open(d/'csr.bin.gz') as f:
        b=np.frombuffer(f.read(),'<i4')
    ptr=b[:len(q)+1]
    m=int(ptr[-1])
    assert len(q)==int(row['singlets']) and len(b)==len(q)+1+2*m
    x=sp.csr_matrix((b[len(ptr)+m:],b[len(ptr):len(ptr)+m],ptr),shape=(len(q),len(orig)))
    assert np.array_equal(x.sum(1).A1,q.umi.values)
    keep=q.base.values.astype(bool)
    lo,hi=off[i:i+2]
    assert keep.sum()==hi-lo
    x=x[keep]
    u=q.umi.values[keep]
    totals=x.sum(0,dtype=np.int64).A1
    reasons=np.load(I/'maps'/(idx['feature_sha']+'.npz'))['reason']
    audit=Counter()
    exceptions=Counter()
    for g,s,n,t in zip(orig,names,totals,reasons):
        audit[t.decode()]+=int(n)
        if not s and g in targets:
            exceptions[g]+=int(n)
    assert sum(audit.values())==u.sum()
    def project(cols,space):
        j=space.get_indexer(cols)
        p=np.flatnonzero(j>=0)
        return sp.csr_matrix((np.ones(len(p),'i4'),(p,j[p])),shape=(len(cols),len(space)))
    S=project(names,genes)
    ok=S.sum(0).A1>0
    M=project(orig,genes)
    a,t=mark(x@M[:,anchor],u)
    assert np.array_equal(a,q.marker.values[keep])
    corrected=x@S[:,anchor]
    b0,t0=mark(corrected,u)
    b1,t1=mark(corrected,u,ok[anchor])
    assert sum(totals[np.array(names)!=''])==sum(audit[k] for k in ['approved','ensembl','previous'])
    r=route[lo:hi]
    changes=[]
    for k,h in enumerate(features):
        z=np.flatnonzero(r==k)
        if not len(z): continue
        T=pd.Index(h)
        keys=[atlas.ref.names[atlas.ref.resolve(g)[0]] for g in h]
        safe=np.array([j for j,g in enumerate(keys) if g and keys.count(g)==1],int)
        delta=project(orig,T)[:,safe]-S[:,genes.get_indexer([keys[j] for j in safe])]
        delta.eliminate_zeros()
        dx=x[z]@delta
        dx.eliminate_zeros()
        changes.append([k,len(z),len(safe),int(sum(dx.getnnz(axis=1)>0)),int(abs(dx).sum())])
    j=np.flatnonzero(r>=0)
    y=x[j]@S
    y.sort_indices()
    assert np.array_equal(y.sum(1).A1,x[j][:,np.array(names)!=''].sum(1).A1)
    with dest.with_suffix('.tmp').open('wb') as f:
        np.savez(f,data=y.data,indices=y.indices,indptr=y.indptr,rows=lo+j,mask=ok,
                 umi=u[j],stats=json.dumps(dict(audit=audit,exceptions=exceptions,changes=changes)),
                 marks=np.column_stack([a,t,b0,t0,b1,t1]).astype('i1'))
    dest.with_suffix('.tmp').rename(dest)

if __name__=='__main__':
    with Pool(int(os.getenv('SLURM_CPUS_PER_TASK','8'))) as pool:
        for n,_ in enumerate(pool.imap_unordered(process,range(1139))):
            if n%50==0: print('done',n,flush=True)
    print('PASS prepare')
