from mixture import *
d=pd.read_table('../T4_cache/t411_lung/stages_PRIVATE.tsv')
assert len(d)==56 and d.features.eq(790).all()
a=d.groupby(['patient','stage']).mean(numeric_only=True)
lu=a.xs('LUAD',level=1)
b=a.loc[a.index.get_level_values(1).isin(['AAH','AIS'])].groupby(level=0).mean()
diff=(lu-b).dropna(how='all')
v=pd.read_table(cache/'deconv_PRIVATE.tsv')
rng=np.random.default_rng(411)
rows=[]
for label,df in [('GSE292299',v),('LUAD',lu),('LUAD−AAH/AIS',diff)]:
 for k in ['SPP1','state','fit']:
    for m in ['near','specific','delta']:
        x=df[k+'_'+m].dropna().values
        lo,hi=np.quantile(np.median(rng.choice(x,(20000,len(x))),axis=1),[.025,.975])
        rows.append([label,k,m,len(x),sum(x>0),np.median(x),lo,hi,wilcoxon(x).pvalue])
t=pd.DataFrame(rows,columns='group key metric n positive median low high p'.split())
t['q27']=false_discovery_control(t.p)
t.to_csv('audit.tsv',sep='\t',index=False)
print(t.tail(9).round(4).to_string(index=False))
print(d.n.sum(),v.n.sum())
