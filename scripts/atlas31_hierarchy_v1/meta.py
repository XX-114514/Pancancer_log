import pandas as pd, numpy as np, os
from pathlib import Path
L=Path(os.environ['L'])
m=pd.read_csv(L/'tissue_join_private.tsv.gz',sep='\t',usecols='row route l1_label patient_id match_rule v2_cell_id oncotree_code source author_cell_type'.split(),dtype={'patient_id':str})
assert len(m)==4910602 and np.array_equal(m.row,np.arange(len(m)))
dup=m.v2_cell_id.duplicated(False)
m.loc[dup|m.match_rule.eq(0)|m.patient_id.fillna('').str.lower().isin(['','unknown','na','none','unassigned','nan','missing','not available']), 'patient_id']=np.nan
print('coverage',m.patient_id.notna().sum(),'cross source ids',sum(m.groupby('patient_id').source.nunique()>1))
m=m.drop(columns='v2_cell_id')
out=[]
for c in ['TNK','BPlasma','Myeloid','Stroma']:
    t=pd.read_csv(L/c/'l2_private.tsv.gz',sep='\t')
    z=m.iloc[t.row.values].reset_index(drop=True)
    assert (z.route==c).all() and (z.row==t.row).all()
    z=z.join(t.drop(columns='row'))
    print(c,len(z),z.patient_id.notna().sum(),z.patient_id.nunique(),z.author_cell_type.notna().sum(),z.oncotree_code.nunique())
    out.append(z)
df=pd.concat(out).sort_values('row').reset_index(drop=True)
assert df.row.is_unique and len(df)==2776289
for k in ['route','source','patient_id','oncotree_code','author_cell_type','l2_label','l2_confidence']:
    df[k]=df[k].astype('category')
df.to_pickle('meta.pkl')
print('PASS meta')
