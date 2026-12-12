"""Synthetic checks, with no data read from disk."""
from balance import analyze
import pandas as pd
import numpy as np
rng=np.random.default_rng(414)
n=120
h=pd.DataFrame(rng.normal(size=(n,8)),columns='MHCII ISG ifng MHCI immune epith purity hyp'.split())
h['source']=np.repeat(list('ABCD'),30)
h['patient_id']=np.arange(n)
h['mmr']=['NA']*90+['MMRd','MMRp']*15
h['Tex']=rng.uniform(.05,.4,n)
h['Treg']=rng.uniform(.03,.08,n)
h['Tph']=h.Treg*np.exp(.35*h.MHCII+rng.normal(0,.1,n))
a,b=analyze(h)
assert len(a)==45 and len(b)==20
assert a.iloc[2].beta>.8
scale=rng.uniform(.6,1,n)
h.Tph*=scale
h.Treg*=scale
c,d=analyze(h)
np.testing.assert_allclose(a[a.outcome=='balance'].beta,c[c.outcome=='balance'].beta,atol=1e-9)
np.testing.assert_allclose(b.gain,d.gain,atol=1e-9)
print('synthetic balance checks passed')
