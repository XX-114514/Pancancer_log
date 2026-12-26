"""Private linkage using the accepted readers. Does not compute clone sizes."""
import accept_43 as A
import pandas as pd
import numpy as np
import re
from pathlib import Path
u=pd.read_csv('cache/unit_cache_meta_private.tsv.gz',sep='\t')
x=pd.read_csv('data/cd8_cells_4sources.tsv.gz',sep='\t',dtype=str)
x['key']=[('|'.join(c.split('::')[-2:]) if s=='GSE286827' else c.split('::')[-1]) for s,c in zip(x.source,x.cell_id)]
def clean(a):
    return '' if str(a).lower() in ('na','nan','none','null','','-') else a
for s in A.SOURCES:
    d=x[x.source==s].copy()
    assert d.key.is_unique
    rows={}
    for r in A.READERS[s]():
        key=r['bkey']
        if key in rows and s=='GSE286827':continue
        assert key not in rows
        rows[key]=[clean(r[k]) for k in ['a_nt','b_nt','author_clone']]
    v=pd.DataFrame.from_dict(rows,orient='index',columns=['a','b','author'])
    d['joined']=d.key.isin(v.index)
    d=d.join(v,on='key').fillna('')
    d['ok']=d.b.ne('')
    d['any_chain']=d.ok|d.a.ne('')
    d=d.rename(columns={'patient_key_clean':'patient_key','response_harmonised':'resp'})
    keys=['source','patient_key','tp_use']
    q=d.groupby(keys+['resp']).agg(cd8=('ok','size'),connected=('joined','sum'),eligible=('ok','sum'),preliminary=('any_chain','sum')).reset_index()
    z=q.merge(u,on=keys,how='left')
    print(s,len(q),len(z),z.total_cells.notna().sum(),(z.response==z.resp).sum(),(d.ok&d.author.ne('')).sum(),d.ok.sum(),d.loc[d.ok,'b'].str.fullmatch('[ACGTNacgtn]+').mean(),flush=True)
    print(z.groupby('tp_use')[['eligible','preliminary']].agg(lambda x:(x>=20).sum()))
    d.to_pickle(s+'.pkl')
    z.to_pickle(s+'.meta')
