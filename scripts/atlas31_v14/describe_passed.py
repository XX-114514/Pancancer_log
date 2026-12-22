"""Post hoc description of modules that passed the gates: tissue site, source share, lineage pairs, effective members. usage: describe_passed.py BASE"""
import pandas as pd, numpy as np, itertools, sys
from pathlib import Path
B=Path(sys.argv[1]); PASS={'identity':['CM06'],'state':['CM03','CM04','CM07']}
rd=lambda f:pd.read_csv(f,sep='\t',index_col=0)
for d,cms in PASS.items():
    D=B/d; act=rd(D/'assemble/sample_CM_activity.tsv'); meta=rd(D/'unit_meta.tsv').loc[act.index]
    f=rd(D/'frequency_na.tsv'); 
    if len(set(f.index)&set(act.index))<10: f=f.T
    f=f.loc[act.index]; fc=f-f.groupby(meta.source).transform('mean')
    top=pd.read_csv(D/'members.tsv',sep='\t'); obs=rd(D/'null/observed.tsv')
    if d=='identity':
        print(meta.site.value_counts().to_string()); print(meta.capture_scope.value_counts().to_string())
        mix=meta.groupby('source').site.nunique(); print('sources with >1 site',(mix>1).sum(),'of',len(mix))
    for cm in cms:
        a=act[cm]; print('\n##',d,cm)
        print(a.groupby(meta.site).agg(['size','median','mean']).round(3).to_string())
        ac=a-a.groupby(meta.source).transform('mean')
        m=meta.source.map(mix)>1
        print('within mixed-site sources, centred mean:'); print(ac[m].groupby(meta.site[m]).agg(['size','mean']).round(3).to_string())
        s=a.groupby(meta.source).sum().sort_values(ascending=False); print('top source share',(s/s.sum()).head(4).round(3).to_dict())
        t=top[top.cm==cm]; rows=[]; w=t.set_index('subCluster').weight
        for (i,x),(j,y) in itertools.combinations(list(t.iterrows()),2):
            if x.majorCluster==y.majorCluster: continue
            z=fc[[x.subCluster,y.subCluster]].dropna(); r=z.corr().iloc[0,1] if len(z)>2 else np.nan
            rows.append((x.subCluster,y.subCluster,x.majorCluster,y.majorCluster,r,len(z)))
        p=pd.DataFrame(rows,columns='a b la lb r n'.split())
        T={'CD4T','CD8T'}; isT=p.la.isin(T)&p.lb.isin(T); T3=T|{'NKILC'}; is3=p.la.isin(T3)&p.lb.isin(T3)
        print('recomputed',round(p.r.mean(),4),'saved',round(obs.loc[cm,'stat'],4),'| no CD4-CD8',round(p.r[~isT].mean(),4),'| no T/NK-T/NK',round(p.r[~is3].mean(),4),'pairs',len(p),isT.sum(),is3.sum())
        q=p[(p.a.map(w)>=.01)&(p.b.map(w)>=.01)]; q3=q[~(q.la.isin(T3)&q.lb.isin(T3))]
        print('weight>=0.01 members',(w>=.01).sum(),'pairs',len(q),'mean r',round(q.r.mean(),4),'| no T/NK-T/NK',len(q3),round(q3.r.mean(),4),'| zero-weight-involving pairs mean r',round(p.r.drop(q.index).mean(),4))
        print(q.sort_values('r',ascending=False).head(6)[['a','b','r','n']].round(3).to_string(index=False))
