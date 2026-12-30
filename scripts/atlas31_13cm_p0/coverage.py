from pathlib import Path
import numpy as np, pandas as pd, zarr, sys, json
R=Path(sys.argv[1])
B=R/'atlas31_v14_downstream_20261222'
I=R/'atlas31_identity_20261220/v1'
def read(p):
    return pd.read_table(p,dtype=str,keep_default_na=False)
def save(d,name):
    d.to_csv(name+'.tsv',sep='\t',index=False)
x=pd.read_pickle(B/'master_v14_private.pkl')
assert len(x)==2375295 and x.row.is_unique
offset=np.load(R/'atlas31_raw_v2_20261218/offset.npy')
lib=np.searchsorted(offset,x.row,side='right')-1
assert np.array_equal(lib,x.lib.astype(int))
x=x.loc[x.admit,['unit','cluster_node','lib']].copy()
assert len(x)==2152883
x['node']=x.cluster_node.astype(str)
u=read(B/'units_private.tsv').set_index('unit')
assert u.index.is_unique and set(x.unit)<=set(u.index)
assert np.array_equal(x.lib.astype(int),u.loc[x.unit,'lib'].astype(int))
n=x.groupby(['unit','node'],observed=True).size().unstack(fill_value=0).reindex(u.index,fill_value=0)
pb=read(B/'comm/pb_columns_cluster.tsv')
assert len(pb)==(n>=20).values.sum()
assert all(n.loc[r.unit,r.node]==int(r.cells) for r in pb.itertuples())
save(n.reset_index(),'counts_private')
m=read(B/'cluster/members.tsv')
out=[]
for c,d in m.groupby('cm'):
    for name,f in [('all',d),('core',d[d.weight.astype(float)>=.01])]:
        for k in (1,5,10,20):
            a=u[(n[f.subCluster]>=k).all(axis=1)]
            out.append([c,name,k,len(a),a.patient.nunique(),a.source.nunique()])
s=pd.DataFrame(out,columns='cm view floor units patients sources'.split())
save(s,'coverage')
print(s[s.view=='core'].pivot(index='cm',columns='floor',values='units'),flush=True)
z=zarr.open(str(R/'from_WEHI_20261107/zarr/integration_v2.zarr'),mode='r')['obs']
def col(k):
    return pd.Categorical.from_codes(z[k]['codes'][:],z[k]['categories'][:])
a=pd.DataFrame({k:col(k) for k in ['source','sample_id','material_detail']}).drop_duplicates().astype(str)
a.index=a.source+'|'+a.sample_id
assert a.index.is_unique and u.index.isin(a.index).all()
u['detail']=a.material_detail.reindex(u.index)
adj=u.detail.str.contains(r'adjacent|peri[- ]?tumo|non[- ]?tumo|normal|\bNAT\b',case=False)
tum=u.detail.str.contains('tumou?r|carcinoma',case=False)&~adj
ok=(u.site=='primary_organ_site')&(u.treatment=='untreated_or_pretreatment')&u.patient_id_rule.isin(['recorded','source_rule'])&u.patient.ne('')
def keys(mask):
    return set(map(tuple,u.loc[mask,['source','patient','oncotree']].values))
save(u.assign(adj=adj,tum=tum,ok=ok).reset_index(),'tissue_private')
print('units,patients,repeated,adj,tum,unknown,pairs',len(u),u.patient.nunique(),(u.patient.value_counts()>1).sum(),adj.sum(),tum.sum(),(~(adj|tum)).sum(),len(keys(ok&adj)&keys(ok&tum)),flush=True)
print(u.detail[adj].value_counts().head(15),flush=True)
masks={}
idx=read(I/'units.tsv')
assert len(idx)==1139 and idx.unit.astype(int).tolist()==list(range(1139))
for r in idx.itertuples():
    if r.feature_sha not in masks:
        h=np.load(I/'maps'/(r.feature_sha+'.npz'))['hgnc']
        masks[r.feature_sha]=h[h>0]
        assert len(h)==int(r.columns)
    h=masks[r.feature_sha]
    assert len(h)==len(set(h))==int(r.usable)
used=idx.iloc[u.lib.astype(int).values]
a=[set(masks[k]) for k in used.feature_sha.unique()]
print('maps,used,min,max,common,union',len(masks),len(a),min(map(len,a)),max(map(len,a)),len(set.intersection(*a)),len(set.union(*a)),flush=True)
np.savez_compressed('mask.npz',**masks)
save(used,'library_masks_private')
json.dump(dict(rows=len(s),units=len(u),maps=len(masks)),open('audit.json','w'))
