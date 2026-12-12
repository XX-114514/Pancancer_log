"""Run from the project runs directory. Source-blocked exploratory bipartite analysis."""
from pathlib import Path
import re
import numpy as np
import pandas as pd
import networkx as nx
from scipy.stats import spearmanr

out = Path("20261213_T48_v1")
base = Path("20261207_integration_v2_tumor_covarnet_v1")
alt = Path("20261209_integration_v2_tumor_covarnet_robustness_v1/outputs/variants/posfrac24")
orig = base / "outputs/gavish2023/covarnet/tumor_units"
fold = pd.read_table("20261212_T43_covarnet_loso_v1/folds.tsv").set_index("source").fold
genes = pd.read_table(base/"resources/gavish2023/gavish2023_malignant_MPs_long.tsv")
sets = {int(re.match(r"MP(\d+)",name)[1]): set(g.gene) for name,g in genes.groupby("mp")}
meta = pd.read_table(orig/"unit_metadata.tsv",index_col=0)
meta.index = meta.index.astype(str).str.removeprefix("unit:")
assert meta.index.is_unique and len(meta)==901
def read(d):
    frame = pd.read_table(d/"frequency.tsv",index_col=0).iloc[:,1:].T
    frame.index = frame.index.str.removeprefix("unit:")
    return frame.loc[meta.index]

pos, old = read(alt), read(orig)
np.testing.assert_allclose(pos.iloc[:,:44],old.iloc[:,:44])
mps = list(pos.columns[44:68])
ids = [int(p[6:8]) for p in mps]
tme = list(pos.columns[:44])
caf, tip, tex, treg = "Str_CAF-inflam_CXCL8","Endo_tip_ESM1","CD8T_Tex_LAG3","CD4T_Treg_FOXP3"
pairs = np.triu_indices(24,1)
overlap = np.array([len(sets[ids[i]] & sets[ids[j]]) for i,j in zip(*pairs)])
source = meta.source.to_numpy()
folds = meta.source.map(fold).to_numpy()
assert np.isfinite(folds).all()
def groups(s):
    return [np.flatnonzero(s==name) for name in np.unique(s)]
def center(a,s):
    b=a.copy()
    for g in groups(s):
        b[g]-=b[g].mean(0)
    return b
def norm(a):
    return a/np.maximum(np.linalg.norm(a,axis=0),1e-12)
prev=Path('20261213_T47_spatial_v1')

from scipy.stats import false_discovery_control
u=pd.read_pickle(out/'pred_PRIVATE.pkl')
a=u.groupby('unit',observed=True).mean(numeric_only=True)
a[['CD4','CD8']]=u.groupby('unit',observed=True)[['CD4','CD8']].sum()
keys=pd.read_table(prev/'keys_PRIVATE.tsv',dtype=str).drop_duplicates('unit').set_index('unit')
a=a.join(keys[['patient_id','patient_id_rule']]).join(meta[['source','cancer','malignant_cells']]).join(pd.read_table(out/'clean_PRIVATE.tsv',index_col=0))
a['mac']=pd.read_table('20261212_T45_heterogeneity_myeloid_v1/mac_PRIVATE.tsv',index_col=0).mac
pb=Path('20261209_T4_ifn_mhc2_tex_adjustment_v1/outputs/pseudobulk')
e=pd.DataFrame(np.load(pb/'malignant_mean_X_PRIVATE.npy',mmap_mode='r'),index=pd.read_table(pb/'units.tsv',dtype=str).unit_id,columns=(pb/'genes.txt').read_text().splitlines())
a['immune']=e['PTPRC CD3D CD3E LST1 TYROBP CD68 CD79A'.split()].mean(1)
a['epith']=e['EPCAM KRT8 KRT18 KRT19'.split()].mean(1)
a['ifng']=pd.read_table(pb/'tcell_IFNG_by_unit.tsv',index_col=0)[['CD4T_IFNG_mean','CD8T_IFNG_mean']].mean(1)
a['hyp']=pos[mps[ids.index(6)]]
import gzip
O=Path(__file__).parent
d=a[a.cancer=='Colorectal_cancer']
b=d[(d.CD4>=20)&(d.CD8>=20)&(d.mac>=20)&(d.cleanN>=30)&(d.malignant_cells>=50)&(d.patient_id_rule!='assumed_one_unit_per_patient')].dropna().copy()
b['CIITA']=e.CIITA
mm={}
for line in gzip.open(next(Path('20261011_GSE243013_preflight_v1').glob('*/source_unit_review_v1/GSE178341_family.soft.gz')),'rt'):
 if line.startswith('!Sample_title'):sid=line.strip().split('[')[-1].rstrip(']')
 if line.startswith('!Sample_characteristics_ch1 = mmrstatus:'):mm[sid]=line.strip().split()[-1]
b['mmr']=[mm.get(i.split('__')[-1],'NA') for i in b.index]
assert b.groupby(['source','patient_id']).mmr.nunique().max()==1
h=b.groupby(['source','patient_id','mmr']).mean(numeric_only=True).reset_index()
h=h[h.groupby('source').source.transform('size')>=3].copy()
print(h.groupby(['source','mmr']).size(),h.CIITA.isna().sum(),flush=True)
assert len(h)==72
h.to_pickle(O/'analysis_PRIVATE.pkl')
