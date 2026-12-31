"""A2 sections 9 and 11: slice tables with panel-matched simulated null. usage: summarize.py RUN OUT [--test]  (--test uses null replicates as if slices)"""
import sys,json
from pathlib import Path
import numpy as np,pandas as pd
O,D=Path(sys.argv[1]),Path(sys.argv[2]);test='--test' in sys.argv;D.mkdir(exist_ok=True,parents=True);sys.path.insert(0,str(O/'scripts'));from score_lib import category
J=[(j['gsm'],j['panel'],j['cancer']) for j in json.loads((O/'inputs/slice_jobs_PRIVATE.json').read_text())];rd=lambda f:pd.read_table(O/'scores'/f)
N=pd.concat([rd(f'P{p}_{t}_null_cm.tsv').assign(panel=f'P{p}') for p in range(1,5) for t in('fine','mid')])
if test: S=pd.concat([N[(N.panel==p)&(N.rep==i%5)&(N.estimate!='truth')].assign(gsm=g,cancer=c) for i,(g,p,c) in enumerate(J)])
else: S=pd.concat([rd(f'{g}_{t}_cm.tsv').assign(gsm=g,panel=p,cancer=c) for g,p,c in J for t in('fine','mid')])
assert len(S)==8*2*2*13 and not S.duplicated(['gsm','tier','estimate','cm']).any()
nm=N[N.estimate=='means'];z=nm.groupby(['panel','tier','cm'])[['coloc_diff','moran_diff']].agg(['median','min','max']);z.columns=[f'null_{a}_{b}' for a,b in z.columns];S=S.merge(z.reset_index(),on=['panel','tier','cm'],how='left')
for s in('coloc','moran'): S[s+'_above_null_max']=np.where(S.eligible&S[s+'_diff'].notna(),S[s+'_diff']>S[f'null_{s}_diff_max'],np.nan)
S.drop(columns=['unit','rep']).to_csv(D/'slice_cm.tsv',sep='\t',index=False);M=S[S.estimate=='means'];rows=[]
for (t,c),d in M.groupby(['tier','cm']):
    e=d[d.eligible&d.coloc_diff.notna()&d.moran_diff.notna()];a,b=e.coloc_diff.median(),e.moran_diff.median();q=S[(S.estimate=='q05')&(S.tier==t)&(S.cm==c)&S.eligible];n=nm[(nm.tier==t)&(nm.cm==c)&nm.eligible]
    rows.append(dict(tier=t,cm=c,slices=len(e),coloc_score=e.coloc.median(),coloc_diff=a,moran_score=e.moran.median(),moran_diff=b,category=category(len(e)>0,a,b),q05_category=category(len(q)>0,q.coloc_diff.median(),q.moran_diff.median()),both_positive_slices=int((e.category=='BOTH_POSITIVE').sum()),null_both_positive=f"{int((n.category=='BOTH_POSITIVE').sum())}/{len(n)}",null_coloc_diff=n.coloc_diff.median(),null_moran_diff=n.moran_diff.median(),both_above_null_max=int(((e.coloc_above_null_max==1)&(e.moran_above_null_max==1)).sum()),covered=d.covered.iloc[0],members=d.members.iloc[0],weight_covered=d.weight_covered.iloc[0]))
C=pd.DataFrame(rows);C.to_csv(D/'cm_summary.tsv',sep='\t',index=False);pd.set_option('display.width',250);pd.set_option('display.max_columns',40)
print(C.round(2).to_string(index=False))
for t in('fine','mid'):
    m=M[(M.tier==t)&M.eligible];n=nm[(nm.tier==t)&nm.eligible];print(t,'slices',m.category.value_counts().to_dict(),'null',n.category.value_counts().to_dict())
    for s in('coloc_diff','moran_diff'): print(t,s);print(m.pivot(index='cm',columns='gsm',values=s)[[j[0] for j in J]].round(2).to_string())
R=pd.concat([rd(f'P{p}_{t}_null_recovery.tsv').assign(tier=t) for p in range(1,5) for t in('fine','mid')]);print(R[~R.label.str.startswith(('Mal','Epi'))].groupby(['unit']).spearman.quantile([.1,.5,.9]).unstack().round(3).to_string())
