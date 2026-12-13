"""Run from the project runs directory with trusted T4.15 inputs."""
from pathlib import Path
import pandas as pd,numpy as np,os
o=Path(__file__).parent
last=Path('20261213_T415_v1')
d=pd.read_pickle(last/'data_PRIVATE.pkl')
k=pd.read_table('20261213_T47_spatial_v1/keys_PRIVATE.tsv',dtype=str).drop_duplicates('unit').set_index('unit')
valid=pd.read_pickle(last/'qualified_PRIVATE.pkl')
k=k.loc[k.index.isin(valid)].copy()
k.loc[k.source.isin(d[d.set=='extension'].source),'patient_id']=k.index[k.source.isin(d[d.set=='extension'].source)]
freq=pd.read_table('20261207_integration_v2_tumor_covarnet_v1/outputs/gavish2023/covarnet/tumor_units/frequency.tsv',index_col=0).iloc[:,1:].T
freq.index=freq.index.str.removeprefix('unit:')
nodes=['B_GC_RGS13','B_mem_GPR183','Plasma_IgG_IGHG1','Mye_cDC1_CLEC9A','Mye_cDC2_CD1C','Mye_mregDC_LAMP3','Mye_Mac_FOLR2','Mye_Mac_LGMN','Mye_Neutrophil_G0S2','Str_Fib_CCL19','Str_CAF-inflam_CXCL8','Endo_venous_ACKR1','Endo_tip_ESM1']
x=freq.loc[k.index,nodes].copy()
for prefix in ['B_','Mye_','Plasma_','Str_','Endo_']:
 s=freq.loc[k.index,freq.columns.str.startswith(prefix)].sum(axis=1)
 x.loc[s<=0,x.columns.str.startswith(prefix)]=np.nan
 print(prefix,s.describe().round(3).tolist())
pb=Path('20261209_T4_ifn_mhc2_tex_adjustment_v1/outputs/pseudobulk')
e=pd.DataFrame(np.load(pb/'malignant_mean_X_PRIVATE.npy',mmap_mode='r'),index=pd.read_table(pb/'units.tsv',dtype=str).unit_id,columns=(pb/'genes.txt').read_text().splitlines())
x['CXCR3L']=e.loc[x.index,['CXCL9','CXCL10','CXCL11']].mean(axis=1)
x=x.join(k[['source','patient_id']]).groupby(['source','patient_id']).mean().reset_index()
for label in ['data','refit']:
 v=pd.read_pickle(last/(label+'_PRIVATE.pkl')).merge(x,on=['source','patient_id'],validate='one_to_one')
 assert len(v)==85
 v.to_pickle(o/(label+'_PRIVATE.pkl'))
print(v[nodes].isna().sum())
