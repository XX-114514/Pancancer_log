from pathlib import Path
import os
import numpy as np
import pandas as pd
import zarr
from anndata.io import read_elem

prev=Path('../20261212_CXCL8_endothelial_audit_v1')
meta=pd.read_pickle(prev/'meta_PRIVATE.pkl')
x=pd.DataFrame(np.load(prev/'decontx_PRIVATE.npy',mmap_mode='r'),columns=(prev/'panel.txt').read_text().split()+['depth'])
atlas=zarr.open(str(Path(os.environ['ATLAS'])/'zarr/integration_v2.zarr'),mode='r')
ids=pd.Index(read_elem(atlas['obs']['cell_id']))
assert ids.is_unique and len(ids)==len(meta)==len(x)
m=pd.read_table('../20261207_integration_v2_tumor_covarnet_v1/outputs/gavish2023/malignant_states/malignant_cell_states_PRIVATE.tsv.gz',usecols=['cell_id','state','unit_id'],dtype=str)
idx=ids.get_indexer(m.cell_id)
assert min(idx)>=0 and (meta.class8.iloc[idx]=='malignant').all()
assert np.array_equal(meta.unit_id.iloc[idx].astype(str).values,m.unit_id.values)
label=meta['name'].fillna('unknown').copy()
label.iloc[idx]=m.state.values
group=meta.class8.fillna('unknown')
def count(names):
    return (x[names.split()]>=1).sum(axis=1)
end=count('PECAM1 VWF CLDN5 CDH5 EMCN ESAM')
imm=count('PTPRC LST1 TYROBP FCER1G S100A8 S100A9 FCGR3B CSF3R CD14')
clean=meta.decontX_contamination<=.10
ec=(group=='Endothelial')&(end>=2)&(imm==0)&clean
my=(group=='Myeloid')&(imm>=2)&(end==0)&clean
for key,gene in [('PGF','PGF'),('FLT1','FLT1')]:
    t=pd.DataFrame(dict(group=group,label=label,expr=x[gene],depth=x.depth,pos=x[gene]>=1,source=meta.source))
    by=t.groupby(['group','label'],observed=True)
    a=by.agg(n=('expr','size'),amount=('expr','sum'),depth=('depth','sum'),pos=('pos','sum'))
    a['cpm']=1e6*a.amount/a.depth
    a['share']=a.amount/x[gene].to_numpy(dtype=float).sum()
    a['within_group']=a.amount/a.amount.groupby(level=0).transform('sum')
    src=t.groupby(['group','label','source'],observed=True).expr.sum()
    denom=src.groupby(level=[0,2]).transform('sum')
    frac=(src[denom>=20]/denom[denom>=20]).groupby(level=[0,1])
    a['median_conditional_share']=frac.median()
    a['sources_present']=frac.size()
    a.sort_values('amount',ascending=False).to_csv(key+'_sources.tsv',sep='\t')
    print(gene,a.nlargest(5,'amount').round(3))
gates={'EC':ec,'Myeloid':my,'Mal':group=='malignant','Stroma':group=='Stromal',
       'Pericyte':label=='Str_Pericyte_RGS5','SMC':label=='Str_SMC_MYH11',
       'iCAF':label=='Str_CAF-inflam_CXCL8','mCAF':label=='Str_CAF-matrix_COL11A1',
       'Mural':label.isin(['Str_Pericyte_RGS5','Str_SMC_MYH11']),
       'nonMural':(group=='Stromal')&~label.isin(['Str_Pericyte_RGS5','Str_SMC_MYH11'])}
signals=['PGF','VEGFA','KDR','FLT1','ANGPT2','ESM1','DLL4','APLN','depth']
patients=pd.Series(read_elem(atlas['obs']['patient_id'])).astype(str).values
tables=[]
for key,gate in gates.items():
    tmp=x.loc[gate,signals].astype(float)
    tmp['source']=meta.source[gate].astype(str)
    tmp['unit']=meta.unit_id[gate].astype(str)
    tmp['patient']=patients[gate]
    agg=tmp.groupby(['source','unit'])
    b=agg[signals].sum()
    b['n']=agg.size()
    b['patient']=agg.patient.first()
    b['gate']=key
    b['positive']=tmp.FLT1.ge(1).groupby([tmp.source,tmp.unit]).sum()
    tables.append(b)
pd.concat(tables).to_pickle('bulk_PRIVATE.pkl')
print('DONE')
