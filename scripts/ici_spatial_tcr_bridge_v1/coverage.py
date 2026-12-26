import pandas as pd, numpy as np, glob,zarr
from pathlib import Path
def one(pattern):
    f,=glob.glob('../'+pattern)
    return f
u=pd.read_csv('cache/unit_cache_meta_private.tsv.gz',sep='\t')
other=pd.read_csv('other.gz',sep='\t',usecols=['source','cell_id','patient_key_clean','unit_id','identity','tissue_use'])
other=other.query('identity=="CD8_ab" and tissue_use=="tumour"').copy()
other['key']=other.cell_id.str.split('::').str[-1]
z=zarr.open(Path('zpath').read_text().strip(),'r')['obs']
def val(k):
    x=z[k]
    return x[:] if hasattr(x,'shape') else pd.Categorical.from_codes(x['codes'][:],x['categories'][:])
t=pd.DataFrame({k:val(k) for k in ['_index','patient','IR_VDJ_1_productive','IR_VDJ_1_junction','IR_VJ_1_junction']}).set_index('_index')
print(t.IR_VDJ_1_productive.value_counts())
v=pd.read_csv(one('*clonal*power*/data/GSE246613*gz'),usecols=['index','TRB_cdr3_nt','TRA_cdr3_nt']).set_index('index')
b=pd.concat([pd.read_csv(f,sep='\t',index_col=0) for f in glob.glob('../20261207*/raw/GSE123813/*tcr.txt.gz')])
for s,tab in zip(['GSE315928','GSE246613','GSE123813'],[t,v,b]):
 d=other[other.source==s].copy()
 print(s,len(d),len(tab),d.key.is_unique,tab.index.is_unique,d.key.isin(tab.index).sum())
 if not tab.index.is_unique:continue
 a=d.join(tab,on='key')
 if s=='GSE315928':
    print(a.groupby('patient',observed=True).patient_key_clean.nunique().max(),a.groupby('patient_key_clean').patient.nunique().max())
    a['ok']=a.IR_VDJ_1_junction.notna()
 elif s=='GSE246613':a['ok']=a.TRB_cdr3_nt.notna()
 else:a['ok']=a.cdr3s_nt.str.contains('TRB:',na=False)
 a.to_pickle(s+'.extra')
 print(a.groupby('unit_id').ok.sum().ge(20).sum(),u[u.source==s].cache_n_Myeloid.max())
m=pd.read_csv(one('20261214*wave*/downloads/GSE232240/x/*Meta*gz'),sep='\t',dtype=str)
m=m[m.cell_type=='CD8']
print('232',len(m),m.pat_clone_ID.notna().sum(),m.pat_clone_ID.value_counts().head().values)
print(m.groupby(['patient','timepoint']).pat_clone_ID.count().unstack().fillna(0).min(axis=1).ge(20).sum())
