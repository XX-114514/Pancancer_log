from mixture import *
import time
# Fix gene controls from GSE292299 without spatial outcomes.
def prepare():
 ds=[];ms=[]
 for p in sorted(cache.glob('*NSCLC*.h5')):
    with h5py.File(p) as f:
        m=f['matrix'];a=sp.csr_matrix((m['data'][:],m['indices'][:],m['indptr'][:]),shape=tuple(m['shape'][:][::-1]))
        names=m['features']['name'].asstr()[:]
    n=a.sum(1).A1;ok=n>=500
    a=a[ok]
    ds.append(pd.Series((a>0).mean(0).A1,index=names).groupby(level=0).mean())
    ms.append(pd.Series((sp.diags(1e4/n[ok])@a).mean(0).A1,index=names).groupby(level=0).mean())
 x=pd.concat([pd.concat(ds,axis=1).mean(1),pd.concat(ms,axis=1).mean(1)],axis=1)
 x=np.log(x[x.min(axis=1)>0]);x=(x-x.mean())/x.std()
 y=x[~x.index.isin(exclude|set(cols))&~x.index.str.startswith(('MT-','RPS','RPL','HLA-','IGK','IGH','IGL','KRT'))]
 candidates={}
 for g in target:
    if g in x.index:candidates[g]=((y-x.loc[g])**2).sum(1).nsmallest(50).index
 pd.DataFrame(candidates).to_csv('matched_genes.tsv',sep='\t',index=False)
if not Path('matched_genes.tsv').exists():prepare()
match=pd.read_table('matched_genes.tsv')
extra=set(match.values.flatten())
import mixture
mixture.exclude=exclude|extra

def evaluate(path):
 X,names,b,n=load(path)
 assert len(n)>50
 xy=b[['array_row','array_col']].values*[np.sqrt(3)/2,.5]
 gs=names.intersection(cols)
 cp=sp.diags(1e4/n)@X
 fit=nnls(ref.loc[gs].values,cp[:,names.get_indexer(gs)])
 m=pd.DataFrame(fit,columns=ref.columns)
 tissue=m[['Candidate','Mac','OtherSPP1']].sum(1).values
 cp=cp.copy();cp.data=np.log1p(cp.data)
 def mat(g):
    return cp[:,names.isin(g)].toarray()
 def score(g):
    v=mat(g);assert v.shape[1]>0
    return ((v-v.mean(0))/np.maximum(.1,v.std(0))).mean(1)
 d=pd.DataFrame({k:score(g) for k,g in genes.items()})
 D=cKDTree(xy).sparse_distance_matrix(cKDTree(xy),4.1,output_type='coo_matrix')
 def ring(lo,hi):
    mask=(D.data>lo)&(D.data<=hi)
    return sp.csr_matrix((np.ones(mask.sum()),(D.row[mask],D.col[mask])),shape=D.shape)
 Z=np.column_stack([np.ones(len(n)),np.log(n),m.drop(columns=['Mac','Candidate','OtherSPP1']),tissue])
 def residual(y,z):
    return y-np.einsum('ij,j->i',z,np.linalg.lstsq(z,y,rcond=None)[0])
 h=residual(d.hyp.values,Z)
 epi=(m.Tumor.values>m.Tumor.median()).astype(float)
 def near(W):
    w=W@epi
    return W@(h*epi)/np.maximum(w,1),w>0
 y,ok=near(ring(.5,1.1));far,ok2=near(ring(2.9,4.1))
 common=ok&ok2;high=tissue>np.median(tissue)
 z=np.column_stack([Z,d.SPP1,d.NR,d.hyp])
 def cor(x,y,mask):
    return np.corrcoef(x[mask],y[mask])[0,1] if mask.sum()>=20 and x[mask].std()>1e-8 and y[mask].std()>1e-8 else np.nan

 keep=common&high;assert keep.sum()>=20
 selected=list(match.columns)+sorted(extra)
 ix=names.get_indexer(selected);assert ix.min()>=0
 A=cp[:,ix].toarray()
 R=residual2(A,z)
 def corr(B):
    x=B[keep];x-=x.mean(0)
    y0=y[keep]-y[keep].mean()
    return np.einsum('ij,i->j',x,y0)/(np.maximum(1e-8,np.linalg.norm(x,axis=0))*np.linalg.norm(y0))
 rg=corr(R)
 s=mat(target);s=(s-s.mean(0))/np.maximum(.1,s.std(0))
 # maintain gene order
 s=cp[:,names.get_indexer(match.columns)].toarray()
 s=(s-s.mean(0))/np.maximum(.1,s.std(0))
 s=residual2(s,z)
 loo=corr(s.sum(1,keepdims=True)-s)
 return pd.Series(np.r_[rg,loo],index=selected+['omit_'+k for k in match.columns])
def residual2(X,Z):
 return X-np.einsum('ij,jk->ik',Z,np.linalg.lstsq(Z,X,rcond=None)[0])
base=Path('../T4_cache/t411_lung')
def calc(p):
 f=base/(p.name+'.controls')
 if not f.exists():
    evaluate(p).to_csv(f,header=False)
    print('done',p.name,flush=True)
 return pd.read_csv(f,index_col=0,header=None).iloc[:,0]
def report():
 rng=np.random.default_rng(411);samples=[]
 while len(samples)<9999:
    a=[rng.choice(match[k].values) for k in match.columns]
    if len(set(a))==len(a):samples.append(a)
 rows=[];details=[]
 for ds,paths in [('GSE292299',sorted(cache.glob('*NSCLC*.h5'))),('GSE307534',sorted(p.parent for p in base.glob('*/ok') if 'LUAD' in p.parent.name))]:
    if not paths:continue
    t=pd.DataFrame([calc(p) for p in paths])
    if ds=='GSE307534':t=t.groupby([p.name.split('_')[1] for p in paths]).mean()
    idx=t.columns.get_indexer(np.array(samples).flatten()).reshape(-1,10)
    assert idx.min()>=0
    null=np.median(t.values[:,idx].mean(2),axis=0)
    obs=t[match.columns].mean(1)
    rows.append([ds,len(t),obs.median(),np.median(null),np.quantile(null,.975),(1+(null>=obs.median()).sum())/10000])
    for k in match.columns:
        r=t[k];omit=t['omit_'+k];details.append([ds,k,len(t),(r>0).sum(),r.median(),(omit>0).sum(),omit.median()])
 pd.DataFrame(rows,columns='dataset donors medianMeanR nullMedian null975 upperP'.split()).to_csv('null.tsv',sep='\t',index=False)
 pd.DataFrame(details,columns='dataset gene n positive median omitPositive omitMedian'.split()).to_csv('genes.tsv',sep='\t',index=False)
if __name__=='__main__':report()
