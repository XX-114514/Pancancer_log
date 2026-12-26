"""Plot published aggregates only. Argument is the inventory directory."""
from pathlib import Path
import sys
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
p=Path(sys.argv[1])
def read(k):return pd.read_csv(p/(k+'.tsv'),sep='\t')
teal,red,ink='#007B76','#C34D2E','#1B304B'
colors=[teal,red,ink]
labels=['ESCC  ·  PD-1 + chemotherapy','HNSCC  ·  dual ICI']
edges=['Tex / Tph','Tex / Mye','Tph / Mye']
plt.rcParams.update({'font.size':10,'text.color':ink,'axes.labelcolor':ink,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
def start(num,title,sub,n=1):
    global f,ax,k
    k=num
    f,ax=plt.subplots(1,n,figsize=(10,5.4),squeeze=False)
    ax=ax[0]
    f.subplots_adjust(left=.2,right=.96,top=.76,bottom=.16,wspace=.5)
    f.text(.05,.9,f'{num:02}    {title}',fontsize=17,weight='bold')
    f.text(.05,.83,sub,fontsize=10)
    return ax[0]
def finish():
    for ext in ['pdf','png']:f.savefig(p/f'Fig{k}.{ext}',dpi=360)
    if k==1:f.savefig(p/'cohort_flowchart.pdf')
    plt.close(f)
a=start(1,'42 patient pairs met the three-lineage threshold','Both cohorts had prior Tex analyses (provisional I-B). All target genes were measurable after alias resolution.')
a.axis('off')
for j,(title,counts) in enumerate(zip(labels,[[52,29,27],[18,18,15]])):
    y=.88-.38*j
    a.text(-.15,y,title,color=colors[j],weight='bold')
    for i,(v,txt) in enumerate(zip(counts,['patients','paired','eligible'])):
        x=-.02+.36*i
        a.text(x,y-.16,f'{v}  {txt}',ha='center',bbox=dict(boxstyle='round,pad=.65',fc=colors[j],ec='none'),color='white')
        if i<2:a.annotate('',(x+.24,y-.14),(x+.12,y-.14),arrowprops=dict(arrowstyle='->',color=ink))
a.text(-.15,.06,'GSE301741   /   7 sorting-compatible pairs, including 4 CD3-only pairs. At most 3 could cover myeloid cells.')
finish()
a=start(2,'Mean activity before and after treatment','Version A   /   Mean cellular log1p(CP10K) across genes. Open circles show baseline, filled circles show post.')
for j,(_,d) in enumerate(read('changes').groupby('source',sort=False)):
    y=np.arange(3)+(.1 if j==0 else -.1)
    a.hlines(y,d.pre,d.post,color=colors[j],lw=2)
    a.scatter(d.pre,y,facecolor='white',edgecolor=colors[j],s=65,zorder=3)
    a.scatter(d.post,y,c=colors[j],label=labels[j],s=48,zorder=4)
a.set_yticks(range(3),['CD8 Tex','CD4 Tph','CXCL9 Mye'])
a.set_ylim(-.5,2.65)
a.legend(frameon=False,ncol=2,loc='upper center')
finish()
def forest(a,rows,names):
    a.axvline(0,color='#BBC4CE',ls='--')
    for i,v in enumerate(rows):
        a.plot([v.lo,v.hi],[i,i],color=colors[i%3],lw=2)
        x=getattr(v,'r',getattr(v,'difference',0))
        a.scatter(x,i,c=colors[i%3],zorder=3)
        a.text(1.04,i,f'{x:+.2f}',va='center',fontsize=9)
    a.set_yticks(range(len(names)),names,fontsize=9)
    a.set_xlim(-1,1.20)
    a.invert_yaxis()
a=start(3,'The Tph–myeloid edge differs by cohort','H1   /   Correlation of changes in normal scores with 95% patient bootstrap intervals.')
rows=[];names=[]
d=read('source_specific_effects')
for i,r in enumerate(read('paired_delta_correlations').itertuples()):
    rows+=list(d.query('stage==1 and edge==@i+1').itertuples())+[r]
    names+=['ESCC','HNSCC',edges[i]+'   pooled']
forest(a,rows,names)
finish()
start(4,'The weakest edge approaches zero after adjustment','H1 uses inverse-normal ranks. Exploratory H2 uses raw changes after removing shared STAT1 and adjusting for ISG.',2)
for a,name,key in zip(ax,['H1   /   Full programs','H2   /   ISG-adjusted'],['paired_delta_correlations','isg_adjusted_correlations']):
    a.axis('off')
    a.set_title(name)
    pos=np.array([[0,0],[.5,1],[1,0]])
    for (i,j),r in zip([(0,1),(0,2),(1,2)],read(key).r):
        a.plot(*pos[[i,j]].T,lw=1+9*abs(r),color=teal if r>0 else red)
        a.text(*pos[[i,j]].mean(0),f'{r:+.2f}',ha='center',va='center',bbox=dict(fc='white',ec='none'))
    for pt,label in zip(pos,['Tex','Tph','Mye']):
        a.text(*pt,label,ha='center',va='center',color='white',bbox=dict(boxstyle='round,pad=.6',fc=ink))
    a.margins(.18)
finish()
a=start(5,'Neither edge difference excludes zero','Exploratory H3   /   Conditional correlations and differences with 95% patient bootstrap intervals.')
forest(a,list(read('conditional_correlations').itertuples())+list(read('edge_difference_tests').itertuples()),edges+['E1 minus E2','E3 minus E2'])
finish()
start(6,'Matched controls and competing programs','Mean Fisher z   /   Shading shows the central 95% of 1,000 matched triads. H2 is exploratory.',2)
for j,a in enumerate(ax):
    d=read('matched_gene_null').query('stage==@j+1 and test=="T_triad"').iloc[0]
    a.axvspan(d.lo,d.hi,color='#E5ECEF')
    a.axvline(d['median'],color=ink,ls=':')
    y=read('competing_triads').query('stage==@j+1')
    a.scatter(y.T_triad,range(len(y)),c=[red]+[teal]*(len(y)-1))
    a.set_yticks(range(len(y)),['Target','Treg','SPP1','C1Q','mregDC','cDC1','Pre-Tex','Prolif CD8','ISG'][:len(y)])
    a.invert_yaxis()
    a.set_title(f'H{j+1}    matched p = {d.p:.3f}')
finish()
