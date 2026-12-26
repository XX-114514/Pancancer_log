"""Post hoc unit-level direction audit, not a spatial block null."""
import pandas as pd,numpy as np,sys
from scipy.stats import binomtest
from pathlib import Path
p=Path(sys.argv[1])
d=pd.read_csv('runs/snapshots/20261226_ici_triad_spatial_proximity_v1/grid200_all.tsv',sep='\t')
d=d[d.test.str.startswith('G_E')].copy()
assert len(d)==9
d['positive']=(d.units_partial*d.frac_pos_partial).round().astype(int)
d['two_sided']=[binomtest(k,n).pvalue for k,n in zip(d.positive,d.units_partial)]
d=d.sort_values('two_sided')
d['holm9']=(d.two_sided*np.arange(9,0,-1)).cummax().clip(upper=1)
d['unit']=np.where(d.panel.str.startswith('MEL'),'region','patient')
d[['panel','unit','test','units_partial','positive','median_rho_partial_isg_imm','two_sided','holm9']].to_csv(p/'spatial_sign.tsv',sep='\t',index=False)
