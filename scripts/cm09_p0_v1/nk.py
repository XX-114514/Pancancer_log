import numpy as np, pandas as pd, h5py, scipy.sparse as sp,sys
from pathlib import Path
R=Path('..')
P=R/'20261223_ici_atlas_v2_p0_p2_recheck_v1'
H=h5py.File(R/'20261225_ici_atlas_v2_L4_niche_v1/cache/unit_compartment_expr_private.h5')
u=pd.Index(H['units'].asstr()[:])
def chunks(path,cols):
    return pd.read_csv(path,sep='\t',dtype=str,keep_default_na=False,usecols=cols.split(),chunksize=150000)
c=pd.concat([x[x.unit_id.isin(u)&x.identity.isin(['NK_CD56dim','NK_CD56bright'])&x.l4_main_analysis.eq('1')&x.evidence_grade.isin(['A','B'])&x.group.eq('TNK')] for x in chunks(P/'ici_atlas_v2_L4_v1/cell_ici_atlas_v2_L4_v1_private.tsv.gz','unit_id cell_id identity group evidence_grade l4_main_analysis')])
print(len(c),flush=True)
m=c.set_index('cell_id').unit_id
assert m.index.is_unique and len(m)
parts=[]
for x in chunks(sys.argv[1],'source shard cell_uid pointer row_in_pointer total_counts scope'):
    x=x[x.scope!='excluded'].copy()
    x['id']=x.source+'::'+x.shard+'::'+x.cell_uid
    parts.append(x[x.id.isin(m.index)])
s=pd.concat(parts)
assert len(s)==len(m)==s.id.nunique()
a=np.zeros(H['unit_meas_strict'].shape)
d=np.zeros_like(a)
n=np.zeros(len(u))
for ptr,x in s.groupby('pointer'):
    p=R/'20261209_ici_atlas_v2_full_integration_prep_claude_v1/v2_candidate/counts_panel'/ptr
    data,ix,ip=[np.load(p/(k+'.npy'),mmap_mode='r') for k in ['data','indices','indptr']]
    X=sp.csr_matrix((data,ix,ip),shape=(len(ip)-1,a.shape[1]))[x.row_in_pointer.astype(int).values].astype(float)
    X=sp.diags(1e4/x.total_counts.astype(float).values)@X
    X.eliminate_zeros()
    X.data=np.log1p(X.data)
    i=u.get_indexer(x.id.map(m))
    np.add.at(n,i,1)
    T=sp.csr_matrix((np.ones(len(i)),(i,np.arange(len(i)))),shape=(len(u),len(i)))
    a+=(T@X).toarray()
    X.data[:]=1
    d+=(T@X).toarray()
assert n.sum()==len(m) and np.isfinite(a).all()
np.savez('nk_private.npz',n=n,a=a/np.maximum(n[:,None],1),d=d/np.maximum(n[:,None],1))
print('NK ready',n.sum())
