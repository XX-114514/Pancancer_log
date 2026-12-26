"""Post hoc comparison within post samples. No sequence or cell keys exported."""
from bridge import *
scores2=pd.read_csv('scores.gz',sep='\t',index_col=0)
assert scores2.index.is_unique
result=[]
for s in df.source.unique():
 d=pd.read_pickle(s+('.extra' if s in ['GSE246613','GSE123813'] else '.tumour'))
 d=d[d.ok&d.unit_id.isin(w.index)].copy()
 if s=='GSE246613':
    d['a']=d.TRA_cdr3_nt.fillna('')
    d['b']=d.TRB_cdr3_nt
 if s=='GSE123813':
    for label,chain in [('a','TRA'),('b','TRB')]:
        d[label]=d.cdr3s_nt.str.findall(chain+':([^;]+)').str.join(';')
 d=d[d.a.ne('')&d.b.ne('')].copy()
 d=d[d.groupby('unit_id').cell_id.transform('size')>=20]
 d['ab']=d.a+'|'+d.b
 assert d.cell_id.isin(scores2.index).all()
 d=d.join(scores2,on='cell_id').join(w[['patient_key','phase_harmonised']].rename(columns={'patient_key':'pid','phase_harmonised':'ph'}),on='unit_id')
 for _,g in d.groupby('pid'):
    pre=set(g.loc[g.ph=='pre','ab'])
    if not pre:continue
    for _,h in g[g.ph=='post'].groupby('unit_id'):
        a=h.groupby('ab')[scores2.columns].mean()
        seen=a.index.isin(pre)
        if min(sum(seen),sum(~seen))<3:continue
        result.append([s,_,g.pid.iloc[0],*(a[seen].mean()-a[~seen].mean())])
r=pd.DataFrame(result,columns=['source','unit','pid','terminal','pre_ex'])
r=r.groupby(['source','pid'])[['terminal','pre_ex']].mean().dropna().reset_index()
out=r.groupby('source').agg(n=('terminal','size'),term=('terminal','median'),pre_ex=('pre_ex','median'),term_positive=('terminal',lambda x:sum(x>0)))
print(out[out.n>=5])
print('all',len(r),r[['terminal','pre_ex']].median().values,sum(r.terminal>0))
