import pandas as pd, numpy as np, os
O='<PANCANCER_DATA4>/atlas31_l3_v1_1_20261220/'
M=pd.read_pickle(O+'atlas31_v2e1_l3_v1_1_private.pkl'); assert M.shape==(2776289,145) and 'l3_lineage_r1' not in M
S=pd.read_pickle(O+'l3_lineage_r1_private.pkl').set_index('row').l3_lineage_r1
before=M.copy()
M['l3_lineage_r1']=S.reindex(M.row.values).fillna('').values
for c in before.columns: assert before[c].equals(M[c]), c
assert ((M.l3_lineage!='')==(M.l3_lineage_r1!='')).all() and (M.l3_lineage!=M.l3_lineage_r1).sum()==9967
tmp=O+'.tmp_v1_1.pkl'; M.to_pickle(tmp); assert pd.read_pickle(tmp).shape==(2776289,146); os.replace(tmp,O+'atlas31_v2e1_l3_v1_1_private.pkl'); os.chmod(O+'atlas31_v2e1_l3_v1_1_private.pkl',0o600)
print('PASS', M.shape, M.l3_lineage_r1.value_counts().to_dict())
