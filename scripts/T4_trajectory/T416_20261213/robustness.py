from context import fit
import pandas as pd,numpy as np
from scipy.stats import t
d=pd.read_pickle('data_PRIVATE.pkl')
h=d[d.set=='CRC'].copy()
r=[]
for s in sorted(h.source.unique()):
 f,_=fit(h[h.source!=s])
 q=f[(f['mode']=='CRC')&f.feature.isin(['MHCII','CXCR3L','B_GC_RGS13'])]
 r.append(q.assign(omitted=s))
pd.concat(r).to_csv('drop.tsv',sep='\t',index=False)
from pathlib import Path
a=pd.read_table('fov_PRIVATE.tsv')
z=a[(a.scale=='near')&(a.target=='expression')]
rows=[]
for typ,b in z.groupby('typ'):
 for num in [1,3,5,10]:
    g=b[(b.nH>=num)&(b.nR>=num)].groupby('p').delta.agg(['mean','size'])
    rows.append([typ,num,len(g),int((g['size']>=3).sum()),int(g['size'].sum()),g['mean'].median()])
pd.DataFrame(rows,columns='type minCellsPerArm donors donors3fields fields median'.split()).to_csv('yield.tsv',sep='\t',index=False)
