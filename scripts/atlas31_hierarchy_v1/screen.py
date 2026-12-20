"""Compute mask-aware panel evidence and stratified discovery samples. Never relabel QC."""
import json, os
from pathlib import Path
import pandas as pd, numpy as np
from scipy import sparse as sp
from multiprocessing import Pool

df=pd.read_pickle('cohort.pkl')
genes=pd.Index(np.load('genes.npy'))
panels=json.load(open('panels.json'))
sets={k+'.'+j:v for k,p in panels.items() for j,v in p.items()}
allgenes=sorted(set(sum(sets.values(),[])))
pos=genes.get_indexer(allgenes)
assert (pos>=0).all()
M=sp.csr_matrix(np.array([[int(g in v) for v in sets.values()] for g in allgenes],dtype='f'))
aval=np.load('availability.npy')
indices=df.groupby('unit').indices
Path('screen').mkdir(exist_ok=True)
def read(i):
    with np.load(f'cache/{i}.npz') as z:
        return sp.csr_matrix((z['data'],z['indices'],z['indptr']),shape=(len(z['rows']),len(genes)))
def score(i):
    ix=indices[i]
    x=read(i)[:,pos].astype('f')
    n=np.asarray(aval[i,pos].astype('f')@M).ravel()
    ok=n>=np.ceil(.6*np.asarray(M.sum(0)).ravel())
    det=((x>0).astype('f')@M).toarray().astype('i1')
    x.data=np.log1p(x.data*np.repeat(1e4/df.umi.values[ix],np.diff(x.indptr))).clip(0,3)
    s=(x@M).toarray()/np.maximum(1,n)
    s[:,~ok]=np.nan
    return i,s,det

def fetch(i):
    x=read(i)
    ix=indices[i]
    return i,{k:x[j] for k,a in selected.items() if len(j:=np.where(a[ix])[0])}

if __name__=='__main__':
    n=len(df)
    scores=np.empty((n,len(sets)),dtype='f')
    det=np.empty_like(scores,dtype='i1')
    with Pool(10) as pool:
        for j,(i,s,d) in enumerate(pool.imap_unordered(score,indices)):
            scores[indices[i]]=s
            det[indices[i]]=d
            if j%200==0: print('scores',j)
    S=pd.DataFrame(scores,columns=sets.keys())
    D=pd.DataFrame(det,columns=sets.keys())
    S.to_pickle('screen/scores.pkl')
    D.to_pickle('screen/det.pkl')
    def support(p):
        return (S[p]>=.35)&(D[p]>=2)
    label=df.l2_label.astype(str)
    valid=~label.str.startswith('QC_')
    def group(regex):
        return label.str.match(regex)&valid
    t=(df.route=='TNK')&valid
    branches={'DC':group('DC_|cDC1|pDC')|(group('Mono')&(support('DC.cDC2')|support('States.Migration'))),
              'TNK':t,'B':group('B_'),'Plasma':group('Plasma'),
              'Mono':group('Mono'),'Mac':group('Mac_|MonoMac'),'Gran':group('Neutrophil|Mast'),
              'Fib':group('Fib_|CAF_'),'EC':group('EC_'),'Mural':group('SMC|Pericyte')}
    for k in ['CD4','CD8','NK']:
        p='TNK.'+k+('_T' if k!='NK' else '')
        q=S.filter(regex='^TNK[.]').drop(columns=p).max(axis=1)
        branches[k]=t&support(p)&(S[p]>.1+q)
    rng=np.random.default_rng(31)
    sources=np.unique(df.source)
    test=rng.choice(sources,int(np.ceil(len(sources)*.2)),replace=False)
    held=df.source.isin(test)
    assert not set(df.patient_id[held].dropna())&set(df.patient_id[~held].dropna())
    persons=np.unique(df.patient_id[~held].dropna())
    val=df.patient_id.isin(rng.choice(persons,int(.2*len(persons)),replace=False))
    df['split']=np.select([held,val,df.patient_id.isna()],['source','patient','unknown'],'train')
    print(df.split.value_counts())
    df.to_pickle('screen/cohort.pkl')
    selected={}
    for k,mask in branches.items():
        b=Path(k)
        b.mkdir(exist_ok=True)
        np.save(b/'all.npy',np.flatnonzero(mask))
        # Blind to validation labels. Equal source cap, no duplication.
        take=np.zeros(n,bool)
        for (split,source),ix in df.loc[mask].groupby(['split','source'],observed=True).groups.items():
            cap={'source':110,'patient':40,'train':150,'unknown':0}[split]
            if cap and len(ix):
                take[rng.choice(ix,min(cap,len(ix)),replace=False)]=True
        selected[k]=take
        print(k,int(mask.sum()),sum(take),df.loc[take,'split'].value_counts().to_dict())
        np.save(b/'sample.npy',np.flatnonzero(take))
    parts={k:{} for k in branches}
    with Pool(10) as pool:
        for i,d in pool.imap_unordered(fetch,indices):
            for k,x in d.items(): parts[k][i]=x
    for k,d in parts.items():
        x=sp.vstack([d[i] for i in sorted(d)],format='csr')
        assert x.shape[0]==selected[k].sum()
        sp.save_npz(k+'/sample.npz',x,compressed=False)
    print('PASS screen')
