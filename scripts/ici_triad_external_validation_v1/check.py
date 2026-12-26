"""Independent sanity checks on public output, plus synthetic gate tests."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
root=Path(sys.argv[1])
for path in root.glob('*.tsv'):
    rows=path.read_text().splitlines()
    assert len(rows)>1 and len(set(row.count('\t') for row in rows))==1,path
def read(name):
    return pd.read_csv(root/(name+'.tsv'),sep='\t')
def eligible(n,genes,measured):
    return np.all(np.asarray(n)>=20) and len(set(genes)&set(measured))>=max(3,.8*len(genes))
assert not eligible([20,20,0],range(4),range(4))
assert not eligible([20]*3,range(9),range(7))
assert eligible([20]*3,range(9),range(8))
assert not eligible([20]*3,range(2),range(2))
x=np.arange(30.).reshape(10,3)
y=x.copy()
y[:,1]=y[::-1,1]
assert np.corrcoef(y.T)[0,1]<-.99
r=read('original_result_reproduction')
assert len(r)==6 and np.allclose(r.reference,r.observed,atol=.000051)
s=read('source_specific_effects')
assert len(s)==18 and (s.df>=2).all()
assert len(read('cm09_edges'))==41
for i,name in enumerate(['paired_delta_correlations','isg_adjusted_correlations','conditional_correlations'],1):
    t=read(name)
    assert len(t)==3 and (t.n==42).all() and (abs(t.r)<=1).all()
    assert (t.lo<t.hi).all() and t.holm.between(0,1).all()
    for e,g in s[s.stage==i].groupby('edge'):
        f=np.tanh(np.average(np.arctanh(g.r),weights=g.df-2))
        assert np.isclose(f,read('pooled_effects').query('stage==@i and edge==@e').fisher.iloc[0])
    if i<3:
        n=read('matched_gene_null').query('stage==@i')
        assert len(n)==5 and (n.draws==1000).all()
        assert np.allclose(n.obs.values[-2:],[np.arctanh(t.r).mean(),min(t.r)])
        assert list(t.edge[(t.holm<.05)&(t.gene_holm<.05)])==([2] if i==1 else [])
assert np.allclose(read('edge_difference_tests').difference,t.r.values[[0,2]]-t.r.values[1])
for j in range(1,7):
    for ext in ['png','pdf']:assert (root/f'Fig{j}.{ext}').stat().st_size>5000
print('PASS')
