"""Export aggregate-only TSV tables. No patient, row, sample, barcode or unit identifiers."""
import json, re
import numpy as np
import pandas as pd
from pathlib import Path
P=Path('aggregate')
P.mkdir(exist_ok=True)
branches=[k for k in json.load(open('panels.json')) if k!='States']
allchoices=[]
evidence=[]
pairs=[]
hold=[]
for k in branches:
    b=Path(k)
    a=pd.read_csv(b/'candidates.tsv',sep='\t')
    a.insert(0,'branch',k)
    j=json.load(open(b/'choice.json'))
    a['chosen']=(a.embedding==j['embedding']) & (a.k==j['k']) & np.isclose(a.resolution,j['resolution'])
    a['eligible']=(a.J>=.75)&(a.stable_fraction>=.8)&(a.dominance<=.1)
    assert a.chosen.sum()==1
    allchoices.append(a)
    z=pd.read_csv(b/'evidence.tsv',sep='\t')
    z.insert(0,'branch',k)
    evidence.append(z)
    hold.append(pd.read_csv(b/'holdout.tsv',sep='\t').assign(branch=k))
    t=pd.read_csv(b/'paired.tsv',sep='\t')
    if len(t):pairs.append(t)
def save(t,name):
    t.round(5).to_csv(P/(name+'.tsv'),sep='\t',index=False,na_rep='NA')
save(pd.concat(allchoices),'candidates')
save(pd.concat(evidence),'clusters')
save(pd.concat(hold),'holdout')
for n in ['summary','author_overlap','candidate_support']:
    save(pd.read_csv(n+'.tsv',sep='\t'),n)
save(pd.read_csv('pilot/paired.tsv',sep='\t'),'dc_pilot')
if pairs:
    t=pd.concat(pairs)
    t['marker']=((t.FDR<.05)&(t.median_log2fc.abs()>=1)&(t.sources>=3)&((t.positive_sources>=.75)|(t.positive_sources<=.25)))
    gr=t.groupby('branch')
    save(gr.agg(tested=('FDR','size'),markers=('marker','sum')).reset_index(),'paired_summary')
    save(t[t.marker],'paired_markers')
out=pd.read_pickle('candidate_private.pkl')
df=pd.read_pickle('screen/cohort.pkl')
assert out.row.equals(df.row)
covered=np.zeros(len(df),bool)
for k in branches:
    covered|=out[k+'_reason'].eq('candidate').values
d=out.DC_migration_supported
print('DC',d.sum(),df.loc[d,'patient_id'].nunique(),df.loc[d,'source'].nunique())
print('overall',len(out),int(out.qc.sum()),int(out.route_sensitive.sum()),covered.sum())
print('migration holdouts',df.loc[d,'split'].value_counts().to_dict())
save(pd.crosstab(df.loc[d,'split'],out.loc[d,'l2_label']).reset_index(),'migration')
t=pd.DataFrame(dict(route=df.route,covered=covered,qc=out.qc,sensitive=out.route_sensitive))
save(t.groupby('route',observed=True).agg(cells=('qc','size'),qc=('qc','sum'),sensitive=('sensitive','sum'),covered=('covered','sum')).reset_index(),'audit')
for f in P.glob('*.tsv'):
    assert not re.search(r'GSE[0-9]+|/data[0-9]|[ACGT]{12}',f.read_text())
print('PASS report')
