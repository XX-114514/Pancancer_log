from pathlib import Path
import sys
import numpy as np,pandas as pd
from scipy.stats import binomtest
import matplotlib.pyplot as plt
p=Path(sys.argv[1])
def read(k):return pd.read_csv(p/(k+'.tsv'),sep='\t')
for path in p.glob('*.tsv'):
 rows=path.read_text().splitlines()
 assert len(rows)>=2 and len({r.count('\t') for r in rows})==1,path
x=read('tissues')
assert (x.iloc[:,2:].sum(1)==x['all']).all()
w=read('flow')
assert w.n20.sum()==88
d=read('bridge')
d=d[d.metric=='rare20']
b=d[d.cohort.str.startswith('GSE')]
assert b.n.sum()==71 and len(b)==5
z=read('primary')
assert np.allclose(z.r,d[d.cohort=='pooled'][['Tph','Mye']].values[0])
assert np.allclose(z.holm,np.maximum(z.p,z.p.min()*2))
t=read('crc_spatial')
a=t[t['mode']=='primary']
for v in a.itertuples():assert np.isclose(v.p,binomtest(v.positive,v.donors).pvalue)
assert (a.holm>=.05).all()
assert len(read('spatial_sign'))==9
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'pdf.fonttype':42})
f,(ax,ay)=plt.subplots(1,2,figsize=(11,5))
f.subplots_adjust(left=.17,right=.96,wspace=.5,top=.74,bottom=.22)
f.text(.04,.89,'CD8 clonal concentration and regional immune organization',weight='bold',fontsize=17)
f.text(.04,.81,'Independent datasets   /   Paired tumor changes and cross-sectional spatial correlations are distinct estimates.')
colors=['#244A77','#BD4F33','#007467']
ax.axvline(0,color='0.7',ls=':')
for j,k in enumerate(['Tph','Mye']):
 y=np.arange(len(b))+.18*j
 ax.scatter(b[k],y,color=colors[j],label=['Tph','CXCL9 myeloid'][j])
 ax.plot([z.lo[j],z.hi[j]],[5+.18*j]*2,c=colors[j])
 ax.scatter(z.r[j],5+.18*j,c=colors[j],marker='D')
ax.set_yticks(np.arange(6)+.09,[s+'   '+str(n) for s,n in zip(b.cohort,b.n)]+['Pooled   71'])
ax.invert_yaxis()
ax.set_xlabel('Correlation with change in CD8 clonal concentration')
ax.legend(loc='upper center',bbox_to_anchor=(.5,-.20),ncol=2,frameon=False)
ax.set_title('TCR   /   pooled 95% bootstrap intervals',fontsize=11)
for j,e in enumerate(['E1','E2','E3']):
 g=t[t.edge.eq(e)].set_index('mode').loc[['100','primary','300','500']]
 ay.plot([100,200,300,500],g.median_rho_or_diff,'o-',color=colors[j],label=e)
ay.axhline(0,c='0.7',ls=':')
ay.set_ylabel('Median partial Spearman correlation')
ay.set_xlabel('Grid side (µm)')
ay.set_xticks([100,200,300,500])
ay.set_title('CRC CosMx   /   200 µm primary scale',fontsize=11)
ay.legend(loc='upper center',bbox_to_anchor=(.5,-.20),ncol=3,frameon=False)
for ext in ['png','pdf']:f.savefig(p/('bridge.'+ext),dpi=300,bbox_inches='tight')
print('PASS')
