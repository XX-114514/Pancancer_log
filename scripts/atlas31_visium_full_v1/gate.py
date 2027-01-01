"""Pre-set checks on the A3 eight-section rerun before the extension starts. usage: gate.py A3_RUN A2_RUN OUT"""
import sys,json;from pathlib import Path;import pandas as pd
a,b,o=map(Path,sys.argv[1:]);J=[json.load(open(f)) for f in sorted(a.glob('sections/*_fine/complete.json'))];R=[json.load(open(f)) for f in a.glob('reference/P?_fine/complete.json')];F=sorted(a.glob('scores/*_fine_author.tsv'));c={}
c['fits']=len(J)==8 and all(j['status']=='FIT_COMPLETE' and j['epochs']==30000 for j in J) and len(R)==4 and all(r['status']=='REFERENCE_COMPLETE' and r['cells']==140362 for r in R)
c['elbo']=all(abs(j['elbo_final']/j['elbo_90pct']-1)<.01 for j in J)
c['author_equals_check']=len(F)==8 and all((a/'logs'/f"score_scores_{f.name.replace('_author.tsv','')}.log").read_text().count('PASS')==1 for f in F)
S=pd.concat(map(pd.read_table,F));c['complete_scores']=len(S)==104 and bool(S[['colocalization','aggregation']].notna().all().all())
O=pd.concat(pd.read_table(b/f'scores/{s}_cm.tsv').query("estimate=='means'").assign(section=s) for s in S.section.unique());r={}
for x,y in(('colocalization','coloc'),('aggregation','moran')): r[x]=float(S.groupby('cm')[x].median().corr(O.groupby('cm')[y].median(),method='spearman'));c['rank_'+x]=r[x]>=.7
json.dump(dict(status='PASS' if all(c.values()) else 'STOP',checks=c,rank_spearman_vs_A2=r),open(o,'w'),indent=1);print(open(o).read());sys.exit(not all(c.values()))
