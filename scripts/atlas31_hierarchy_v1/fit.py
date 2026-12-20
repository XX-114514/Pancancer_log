"""Train branch references without using held-out expression or scores for tuning."""
import numpy as np, pandas as pd, os, sys, json, re
from scipy import sparse as sp
from sklearn.decomposition import PCA
from pathlib import Path
import harmonypy as hm
import scanpy as sc
from anndata import AnnData
from threadpoolctl import threadpool_limits

b=Path(sys.argv[1])
df=pd.read_pickle('screen/cohort.pkl')
sample=np.load(b/'sample.npy')
train=df.split.values[sample]=='train'
o=df.iloc[sample[train]]
x=sp.load_npz(b/'sample.npz')[train]
genes=np.load('genes.npy')
av=np.load('availability.npy')
allix=np.load(b/'all.npy')
f=df.iloc[allix]
f=f[f.split=='train']
unit=f.unit.value_counts()
present=av[unit.index]
uc=present.mean(0)
cc=unit.values@present/len(f)
by=[]
for _,g in f.groupby('source',observed=True):
    w=g.unit.value_counts()
    by.append(w.values@av[w.index]/len(g)>=.95)
scov=np.mean(by,0)
p=json.load(open('panels.json'))
exclude={s for t in p.values() for v in t.values() for s in v}
tech=re.compile(r'^(MT-|RP[SL]\d|RPLP|HLA-|HSP|IG[HLK]|TR[ABDG][CVJD]|HB[ABDEGMQZ]\d?$|LINC|MALAT1$|NEAT1$|XIST$|FOS|JUN|EGR1$|HIST|RPSA$|RPS4Y|DDX3Y|KDM5D|EIF1AY|UTY$|ZFY$|.*-AS\d)')
keep=np.array([g not in exclude and not tech.match(g) for g in genes])
for th in [.9,.95,.99,1]:
    print('coverage',th,((scov>=th)&keep).sum(),((cc>=th)&keep).sum(),((uc>=th)&keep).sum())
# Complete-panel comparator, restrict to training units only.
ix=np.flatnonzero(keep & (uc==1))
X=x[:,ix].astype('f')
ranks=[]
for s,j in o.groupby('source',observed=True).indices.items():
    if len(j)<30: continue
    y=X[j]
    use=y.getnnz(axis=0)>=5
    if use.sum()<100:continue
    a=AnnData(y[:,use])
    for span in (.3,.5,.8,1.0):
        try:
            sc.pp.highly_variable_genes(a,flavor='seurat_v3',n_top_genes=min(2000,a.n_vars),span=span)
            break
        except ValueError:
            if span==1.:raise
    ranks.append(pd.Series(a.var.highly_variable_rank.values,index=ix[use],name=s).dropna())
rank=pd.concat(ranks,axis=1)
st=pd.DataFrame(dict(n=rank.count(1),med=rank.median(1))).sort_index().sort_values(['n','med'],ascending=[False,True],kind='stable')
st['symbol']=genes[st.index]
st.to_csv(b/'rank.tsv',sep='\t')
pd.DataFrame(dict(gene=genes,unit=uc,cell=cc,source=scov)).to_csv(b/'coverage.tsv.gz',sep='\t',index=False)
print('training',len(o),len(ranks),len(st),len(ix))
assert len(st)>=2000 and len(ranks)>=3
src=o.source.astype(str).values
for n in sorted({min(len(st),n) for n in (2000,3000,4000)}):
    h=st.index.values[:n]
    z=x[:,h].toarray().astype('f')
    if n==min(len(st),3000):
        np.savez(b/'deep.npz',counts=z.astype('i4'),source=src.astype(str))
    z=np.log1p(z*(1e4/o.umi.values.astype('f'))[:,None])
    mu=z.mean(0)
    sd=z.std(0).clip(.2)
    with threadpool_limits(limits=2):
        model=PCA(n_components=35,svd_solver='randomized',random_state=31)
        pc=model.fit_transform((z-mu)/sd).astype('f')
    np.savez(b/f'model{n}.npz',h=h,mu=mu,sd=sd,center=model.mean_,V=model.components_)
    np.save(b/f'PCA{n}.npy',pc)
    if n==min(len(st),3000):
        pc.astype('<f4').tofile(b/'pc.bin')
        np.savetxt(b/'source.txt',pd.factorize(src)[0],fmt='%d')
    z=hm.run_harmony(pc,pd.DataFrame({'source':src}),'source',theta=2,nclust=min(50,len(pc)//30),ncores=2,random_state=31,max_iter_harmony=15,verbose=False).Z_corr
    if z.shape==pc.T.shape:z=z.T
    assert z.shape==pc.shape and np.isfinite(z).all()
    np.save(b/f'Harmony{n}.npy',z.astype('f'))
print('PASS fit',b)
