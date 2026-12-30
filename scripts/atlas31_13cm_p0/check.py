import pandas as pd,numpy as np,sys,csv,gzip,json
from pathlib import Path
R=Path(sys.argv[1])
u=pd.read_table('tissue_private.tsv',dtype=str,keep_default_na=False).set_index('unit')
print(u.groupby('patient').source.nunique().max(),u.patient_id_rule.value_counts(),u.site.value_counts(),u.detail.value_counts().head(8))
print('multiple primary untreated specimens per source/patient/cancer', (u[(u.site=='primary_organ_site')&(u.treatment=='untreated_or_pretreatment')].groupby(['source','patient','oncotree']).size()>1).sum())
s=pd.read_table("coverage.tsv")
print(s[(s.view=="core")&(s.floor==5)].to_string(index=False))
flag=u.detail.str.contains("癌旁|瘤旁|正常|非肿瘤|邻近|相邻|非癌|旁癌|非瘤|uninvolved|nonmalignant|healthy",case=False)
print("additional review",flag.sum(),u.detail[flag].value_counts().head(20))
print("Chinese or English tumour", (u.detail.str.contains("肿瘤|癌|tumou?r|carcinoma",case=False)&~flag).sum())
I=R/'atlas31_identity_20261220/v1'
B=R/'atlas31_v14_downstream_20261222/comm'
ref={r[1]:int(r[0].split(':')[-1]) for r in csv.reader(gzip.open(I/'ref.tsv.gz','rt'),delimiter='\t')}
p=np.load(B/'pb_cluster.npz')
g=np.array([ref.get(s,-1) for s in p['genes']])
old=p['measured']
cols=pd.read_table(B/'pb_columns_cluster.tsv',dtype=str,keep_default_na=False)
idx=pd.read_table(I/'units.tsv',dtype=str).set_index('unit')
sha=idx.loc[u.loc[cols.unit,'lib'],'feature_sha'].values
assert old.shape==(len(sha),len(g))
m=np.load('mask.npz')
out=[]
for k in sorted(set(sha)):
    v=old[sha==k]
    assert (v==v[0]).all()
    new=np.isin(g,m[k])
    out.append([k,len(v),sum((g>0)&new&~v[0]),sum((g>0)&~new&v[0])])
d=pd.DataFrame(out,columns=['hash','columns','identity_only','legacy_only'])
d.to_csv('comparison.tsv',sep='\t',index=False)
print('mapped,genes,patterns,columns,discordant_patterns',sum(g>0),len(g),len(d),len(cols),sum(d.identity_only+d.legacy_only>0))
print(d.iloc[:,2:].agg(['min','max','sum']))
assert len(pd.read_table('coverage.tsv'))==104 and len(u)==1128 and len(m.files)==70
json.dump(dict(json.load(open('audit.json')),pb_columns=len(cols)),open('COMPLETED.json','x'))
