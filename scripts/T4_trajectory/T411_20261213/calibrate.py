from mixture import *
raw=pd.read_table(out/'calibration.tsv',index_col=0)
rng=np.random.default_rng(411)
with h5py.File(next(cache.glob('*NSCLC*.h5'))) as m:names=pd.Index(m['matrix/features/name'].asstr()[:])
rows=[]
for so in sorted(set(k.split('_')[0] for k in raw)):
 test=raw[[so+'_'+k for k in ref]].copy();test.columns=ref.columns
 train=(ref*4-test)/3
 common=names.intersection(cols)
 for depth in [2000,5000,20000]:
    Y=rng.dirichlet([.5,.25,.5,1.,.5,.3,.4,.35,1.,1.,3.],size=2000)
    counts=rng.poisson(np.maximum(np.einsum('ij,kj->ik',Y,test.loc[common].values)*depth/10000,0))
    est=nnls(train.loc[common].values,counts)
    for k in ['Tumor','Candidate','OtherSPP1','AllMac','Stroma','Endo']:
        idx=ref.columns.isin([k] if k!='AllMac' else ['Candidate','Mac','OtherSPP1'])
        x=Y[:,idx].sum(1);z=est[:,idx].sum(1)
        rows.append([so,depth,k,spearmanr(x,z).statistic,np.mean(np.abs(x-z)),z.mean(),x.mean(),(z==0).mean()])
f=pd.DataFrame(rows,columns='source depth component rho mae estimated true zero'.split())
f.to_csv('calibration_test.tsv',sep='\t',index=False);print(f.groupby(['depth','component']).median(numeric_only=True).round(3))
