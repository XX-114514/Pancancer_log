"""Positive-signal simulations vs the P1 fine null (A2 section 8). usage: positive.py RUN OUT"""
import sys;from pathlib import Path;import pandas as pd
O,D=Path(sys.argv[1]),Path(sys.argv[2]);rd=lambda u:pd.read_table(O/f'scores/{u}_cm.tsv');n=rd('P1_fine_null');rows=[];raw=[]
for i in range(1,14):
    c=f'CM{i:02d}';p=rd(f'P1_fine_{c}');r=dict(cm=c);raw.append(p[p.cm==c].assign(target=c))
    for e in('truth','means'):
        x=p[(p.cm==c)&(p.estimate==e)];y=n[(n.cm==c)&(n.estimate==e)];assert len(x)==len(y)==5
        for s in('coloc_diff','moran_diff'): r[f'{e}_{s}']=x[s].median();r[f'{e}_{s}_null']=y[s].median();r[f'{e}_{s}_above_null_max']=int((x[s]>y[s].max()).sum())
        r[f'{e}_both_positive']=int((x.category=='BOTH_POSITIVE').sum());r[f'{e}_null_both_positive']=int((y.category=='BOTH_POSITIVE').sum())
    o=p[(p.cm!=c)&(p.estimate=='means')];r['offtarget_both_positive']=f"{int((o.category=='BOTH_POSITIVE').sum())}/{len(o)}";q=pd.read_table(O/f'scores/P1_fine_{c}_recovery.tsv');q=q[~q.label.str.startswith(('Mal','Epi'))];r['label_spearman_median']=q.spearman.median();rows.append(r)
pd.DataFrame(rows).to_csv(D/'positive_simulations.tsv',sep='\t',index=False);pd.concat(raw).drop(columns='unit').to_csv(D/'positive_target_replicates.tsv',sep='\t',index=False)
R=pd.concat([pd.read_table(f).assign(sim=f.name[:-13]) for f in sorted((O/'scores').glob('P?_*_null_recovery.tsv'))]);R.drop(columns='unit').to_csv(D/'null_label_recovery.tsv',sep='\t',index=False)
N=pd.concat([rd(f'P{p}_{t}_null').assign(panel=f'P{p}') for p in range(1,5) for t in('fine','mid')]);N.to_csv(D/'null_cm.tsv',sep='\t',index=False)
