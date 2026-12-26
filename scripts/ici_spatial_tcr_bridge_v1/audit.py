from pathlib import Path
import pandas as pd,numpy as np,glob
T={'GSE235863':'post','GSE236581':'II','GSE241934':'post_neoadjuvant_resection','GSE286827':'post'}
cols='source patient_key tp_use unit_id arm phase response total count cd4 mye'.split()
q=pd.read_csv('totals',sep='\t',names=cols)
x=pd.read_csv('check.gz',sep='\t').set_index('cell_id')
assert x.index.is_unique
flow=[]; audits=[]; cells=[]
for s,t in T.items():
 d=pd.read_pickle(s+'.pkl')
 assert d.cell_id.isin(x.index).all()
 d=d.join(x[['unit_id','tissue_use']],on='cell_id')
 y=d[d.tp_use==t]
 audits.append([s,len(y),sum(y.tissue_use=='tumour'),sum(y.tissue_use=='blood'),sum(y.tissue_use=='normal_adjacent'),sum(y.tissue_use=='lymph_node')])
 d=d[d.tissue_use=='tumour']
 z=d.groupby('unit_id').agg(cd8=('ok','size'),joined=('joined','sum'),eligible=('ok','sum'),both=('a',lambda a:sum(a.ne('')&d.ok.loc[a.index]))).reset_index()
 z=q[q.source==s].merge(z,validate='1:1')
 assert (z['count']==z.cd8).all()
 z['fraction']=z.cd8/z.total
 z['rate']=z.joined/z.cd8
 z['capture']=z.eligible/z.cd8
 z['primary']=z.tp_use==t
 print(s,z.rate.median(),z.groupby('tp_use').eligible.apply(lambda v:sum(v>=20)).to_dict())
 for arm,w in z[z.primary].groupby('response'):
    flow.append([s,arm,len(w),sum(w.eligible>=20),sum(w.eligible>=50),w.rate.median(),w.capture.median()])
 cells.append(z)
 d.to_pickle(s+'.tumour')
pd.concat(cells).to_pickle('units')
def save(name,cols,rows):
 pd.DataFrame(rows,columns=cols.split()).to_csv(name+'.tsv',sep='\t',index=False,float_format='%.6g')
save('flow','source response tumour n20 n50 median_join median_TRB',flow)
save('tissues','source all tumour blood adjacent node',audits)
u=pd.read_csv('cache/unit_cache_meta_private.tsv.gz',sep='\t')
res=[]
for s in list(T)+['GSE315928','GSE246613','GSE123813']:
 d=pd.read_pickle(s+('.tumour' if s in T else '.extra'))
 n=d.groupby('unit_id').ok.sum()
 w=u[u.source.eq(s)&u.is_true_ici&u.patient_verified].copy()
 w=w[w.phase_harmonised.isin(['pre','post'])]
 w['TRB']=w.unit_id.map(n)
 def pairs(mask):
    return sum(w[mask].groupby('patient_key').phase_harmonised.nunique()==2)
 a=w.TRB.ge(20)&w.cache_n_CD8_ab.ge(20)
 b=a&w.cache_n_CD4_total.ge(20)
 c=b&w.cache_n_Myeloid.ge(20)
 res.append([s,len(w),sum(a),pairs(a),sum(b),pairs(b),sum(c),pairs(c)])
m=pd.read_csv(glob.glob('../20261214*wave*/downloads/GSE232240/x/*Meta*gz')[0],sep='\t',dtype=str)
m=m[(m.cell_type=='CD8')&~m.pat_clone_ID.str.endswith('_NA')]
print('valid232',len(m))
a=pd.read_csv(glob.glob('../20261226*external*/GSE232240.csv')[0])
n=a.pivot(index=['patient','phase'],columns='lineage',values='n')
n['id']=m.groupby(['patient','timepoint']).size().reindex(n.index).fillna(0)
res.append(['GSE232240_ID_only',len(n)]+[v for k in [['8','id'],['8','4','id'],['8','4','M','id']] for v in [sum(n[k].min(axis=1)>=20),sum(n[k].min(axis=1).groupby(level=0).min()>=20)]])
save('coverage','source units CD8 pairs8 CD8_CD4 pairs84 triad pairs3',res)
