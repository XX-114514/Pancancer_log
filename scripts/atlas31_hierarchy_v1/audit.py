import numpy as np, pandas as pd, json, os
from pathlib import Path
from collections import Counter
from scipy import sparse as sp
from multiprocessing import Pool

groups=['Myeloid','TNK','BPlasma','Stroma']
R=Path(os.environ['R'])
off=np.load(R/'offset.npy')
df=pd.read_pickle('meta.pkl')
units=np.searchsorted(off[1:],df.row.values,side='right')
df['unit']=units
genes=np.load('genes.npy')
meta=pd.read_pickle(R/'meta.pkl')
assert np.array_equal(meta.unit.values[df.row],units)
src=np.unique(pd.read_csv(Path(os.environ['A'])/'primary_v31/accepted.tsv',sep='\t').source)
assert np.array_equal(src[meta.source.values[df.row]],df.source.values)
stats=Counter()
exc=Counter()
h=[]
marks=[]
masks=[]
umi=[]
for i in range(1139):
    with np.load(f'cache/{i}.npz') as z:
        s=json.loads(str(z['stats']))
        stats.update(s['audit'])
        exc.update(s['exceptions'])
        h.extend(s['changes'])
        marks.append(z['marks'])
        masks.append(z['mask'])
        umi.append(z['umi'])
        assert np.array_equal(z['rows'],df.row.values[units==i])
a,t,b,u,c,v=np.vstack(marks).T
assert np.array_equal(a,meta.marker.values)
assert sum(stats.values())==meta.umi.sum()
assert np.array_equal(np.concatenate(umi),meta.umi.values[df.row])
df['umi']=np.concatenate(umi)
df['identity_changed']=a[df.row]!=b[df.row]
df['anchor_changed']=a[df.row]!=c[df.row]
df['anchor_new']=c[df.row]
df.to_pickle('cohort.pkl')
np.save('availability.npy',np.stack(masks))
print('UMI',sum(stats.values()),stats,'panel excluded',exc)
print('anchor fixed',sum(a!=b),sum(t!=u),'mask additional',sum(b!=c),'overall',sum(a!=c),'plasma',sum(a==3),sum(b==3),sum(c==3))
print(df.groupby('route',observed=True)[['identity_changed','anchor_changed']].sum())
pd.crosstab(a,c).to_csv('anchor_transition.tsv',sep='\t')
pd.DataFrame({'source':meta.source,'identity':a!=b,'combined':a!=c}).groupby('source').sum().to_csv('effect.tsv',sep='\t')
g=pd.DataFrame(h,columns=['k','cells','comparable','changed','abs_delta'])
print(g.groupby('k').agg({'cells':'sum','comparable':'min','changed':'sum','abs_delta':'sum'}))
json.dump(dict(umi=stats,excluded=exc,baseline_changes=int(sum(a!=b)),combined_changes=int(sum(a!=c))),open('audit.json','w'))
print('PASS audit')
