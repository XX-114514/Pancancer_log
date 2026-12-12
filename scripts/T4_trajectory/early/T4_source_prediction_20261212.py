# Run from the project runs directory with the scanpy environment. Outputs are aggregate only.
import pandas as pd,numpy as np
from pathlib import Path
d=Path('20261207_integration_v2_tumor_covarnet_v1/outputs/gavish2023/covarnet/tumor_units')
out=Path('20261212_T4_source_prediction_audit')
out.mkdir(exist_ok=True)
f=pd.read_table(d/'frequency.tsv',index_col=0)
m=pd.read_table(d/'unit_metadata.tsv',index_col=0)
x=f.iloc[:,1:].T
x.index=x.index.str.replace('^unit:','',regex=True)
m.index=m.index.astype(str).str.replace('^unit:','',regex=True)
assert x.index.is_unique and m.index.is_unique and set(x.index)==set(m.index)
m=m.loc[x.index]
assert x.shape==(901,69) and np.isfinite(x.values).all()
assert (f.majorCluster.iloc[-25:]=='Malignant').all()
rng=np.random.default_rng(20261212)
for minimum in [50,200]:
    z=x.loc[m.malignant_cells>=minimum]
    s=m.loc[z.index,'source']
    z=z.loc[s.map(s.value_counts())>=5]
    s=s.loc[z.index]
    centered=z-z.groupby(s).transform('mean')
    groups=list(centered.groupby(s).indices.values())
    A=centered.values[:,44:]
    B=centered.values[:,:44]
    H=np.zeros((len(A),len(A)))
    for test in groups:
        train=np.setdiff1d(np.arange(len(A)),test)
        scale=A[train].std(0)
        X=A/np.where(scale>0,scale,1)
        H[np.ix_(test,train)]=X[test]@np.linalg.solve(X[train].T@X[train]+len(train)*np.eye(25),X[train].T)
    def score(y):
        pred=H@y
        return 1-((y-pred)**2).sum(0)/(y*y).sum(0)
    obs=score(B)
    null=[]
    for i in range(499):
        idx=np.arange(len(A))
        for g in groups:
            idx[g]=rng.permutation(g)
        null.append(score(B[idx]))
    null=np.array(null)
    p=(1+(null>=obs).sum(0))/500
    order=np.argsort(p)
    q=np.empty(44)
    q[order]=np.minimum.accumulate((p[order]*44/np.arange(1,45))[::-1])[::-1].clip(max=1)
    table=pd.DataFrame(dict(node=z.columns[:44],R2=obs,p=p,q=q)).sort_values('R2',ascending=False)
    print(minimum,len(A),len(groups),'median R2',np.median(obs),'positive',sum(obs>0),'BH',sum(q<.05),'mean',obs.mean(),'global p',(1+sum(null.mean(1)>=obs.mean()))/500)
    print(table.head(6).round(4).to_string(index=False))
    print('source variance fractions median', (1-centered.var()/z.var()).groupby(f.majorCluster).median().round(3).to_dict())
    table.to_csv(out/('prediction_'+str(minimum)+'.tsv'),sep='\t',index=False)
    for removed in [[],[17,18],[1,2,3,20],[1,2,3,20,17,18]]:
        keep=[j for j,k in enumerate(z.columns[44:]) if not any(k.startswith('Mal_MP%02d_'%i) for i in removed)]
        y=B[:,list(z.columns).index('CD8T_Tex_LAG3')]
        pred=np.zeros_like(y)
        for test in groups:
            train=np.setdiff1d(np.arange(len(A)),test)
            X=A[:,keep]
            scale=X[train].std(0)
            X=X/np.where(scale>0,scale,1)
            pred[test]=X[test]@np.linalg.solve(X[train].T@X[train]+len(train)*np.eye(len(keep)),X[train].T@y[train])
        print('Tex removed',removed,'R2',round(1-((y-pred)**2).sum()/(y*y).sum(),4),'better sources',sum(((y[g]-pred[g])**2).sum()<(y[g]**2).sum() for g in groups))
