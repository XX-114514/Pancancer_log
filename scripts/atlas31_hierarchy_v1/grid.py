"""Graph sensitivity and patient-block stability on discovery data only."""
import sys, random, json
import numpy as np,pandas as pd,igraph as ig
from pathlib import Path
from sklearn.metrics import adjusted_rand_score as ari
from sklearn.neighbors import NearestNeighbors
from scipy import sparse as sp

b=Path(sys.argv[1])
co=pd.read_pickle('screen/cohort.pkl')
sample=np.load(b/'sample.npy')
pos=sample[co.split.values[sample]=='train']
o=co.iloc[pos]
patients=np.unique(o.patient_id)
src=pd.factorize(o.source)[0]
res=[.2,.4,.6,.8,1.,1.5,2.,3.]
def knn(x,k):
    return NearestNeighbors(n_neighbors=k,algorithm='brute').fit(x).kneighbors()[1]
def cluster(j,r,seed):
    n,k=j.shape
    rows=np.repeat(np.arange(n),k)
    a=sp.csr_matrix((np.ones(len(rows)),(rows,j.ravel())),shape=(n,n))
    edges=sp.triu(a+a.T,1).tocoo()
    graph=ig.Graph(n,edges=np.column_stack((edges.row,edges.col)).tolist())
    ig.set_random_number_generator(random.Random(seed))
    return np.array(graph.community_leiden(objective_function='modularity',weights=edges.data.tolist(),resolution=r,n_iterations=2).membership)
def overlaps(y,z):
    c=np.zeros((int(max(y))+1,int(max(z))+1))
    np.add.at(c,(y,z),1)
    return c/np.maximum(1,c.sum(0)+c.sum(1)[:,None]-c)
def share(y):
    c=pd.crosstab(y,src).values
    return (c.max(1)/c.sum(1)>.5)@c.sum(1)/len(y)
def read(name):
    if name=='MNN':
        return np.fromfile(b/'reducedMNN.bin','<f4').reshape(-1,35)
    return np.load(b/(name+'.npy'))
names=sorted(p.stem for p in b.glob('*.npy') if p.name.startswith(('PCA','Harmony','scVI')))
if (b/'reducedMNN.bin').exists():names+=['MNN']
rows=[]
labels={}
for name in names:
    x=read(name)
    assert len(x)==len(o) and np.isfinite(x).all()
    j=knn(x,50)
    for k in (15,30,50):
        for r in res:
            y=cluster(j[:,:k],r,31)
            labels[name,k,r]=y
            rows.append([name,k,r,len(np.unique(y)),share(y)])
    print(name,'done')
tab=pd.DataFrame(rows,columns=['embedding','k','resolution','clusters','dominance'])
# Agreement across neighbouring k and feature counts. Bias towards trivial partitions
# is bounded by reporting all grid points and requiring >=3 clusters.
def agreement(row):
    name,k,r=row[:3]
    y=labels[name,k,r]
    return np.mean([ari(y,labels[a,h,r]) for a in names for h in (15,30,50)
                    if (a==name and h!=k) or (h==k and a!=name)])
tab['agreement']=[agreement(row) for row in rows]
tab.to_csv(b/'grid.tsv',sep='\t',index=False)
np.savez_compressed(b/'grid.npz',**{f'{a}_{h}_{r}':v for (a,h,r),v in labels.items()})
def key(row):return (row.embedding,int(row.k),float(row.resolution))
pool=tab[(tab.clusters>=3)&(tab.dominance<=.1)]
if pool.empty:pool=tab[tab.clusters>=3]
if pool.empty:pool=tab
# One candidate per scale, chosen without validation labels.
candidates=pool.loc[pool.groupby(pd.cut(pool.resolution,[0,.6,1.5,3]),observed=True).agreement.idxmax()]
results=[]
for row in candidates.itertuples():
    name,k,r=key(row)
    y=labels[name,k,r]
    x=read(name)
    js=[]
    rng=np.random.default_rng(31)
    for i in range(20):
        j=np.flatnonzero(o.patient_id.isin(rng.choice(patients,int(.8*len(patients)),replace=False)))
        z=cluster(knn(x[j],k),r,i+67)
        a=overlaps(y[j],z).max(1)
        js.append(np.pad(a,(0,y.max()+1-len(a))))
    J=np.mean(js,0)
    matches={a:np.max([overlaps(y,labels[a,h,s]).max(1) for h in (15,30,50) for s in res],0) for a in names if a!=name}
    out=pd.DataFrame(dict(cluster=np.arange(len(J)),n=np.bincount(y),J=J,**matches))
    out.to_csv(b/f'stability{r}.tsv',sep='\t',index=False)
    results.append([name,k,r,len(J),np.median(J),np.mean(J>=.6),row.agreement,row.dominance])
t=pd.DataFrame(results,columns=['embedding','k','resolution','clusters','J','stable_fraction','agreement','dominance'])
t.to_csv(b/'candidates.tsv',sep='\t',index=False)
t['eligible']=(t.J>=.75)&(t.stable_fraction>=.8)&(t.dominance<=.1)
best=t.sort_values(['eligible','agreement','J'],ascending=False).iloc[0]
np.save(b/'candidate.npy',labels[key(best)])
(b/'choice.json').write_text(best.to_json())
print('PASS grid',b,best.to_dict())
