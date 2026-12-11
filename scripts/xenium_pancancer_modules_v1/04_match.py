from common import *; import json
from scipy.cluster.hierarchy import linkage,fcluster
J={c:json.load(open(f'{W}/niche/{c}/summary.json')) for c in COH}; FE=list(json.load(open(f'{W}/niche/label_map.json'))['map']); ec=['e_'+x for x in FE]
pd.DataFrame([dict(cohort=c,view=k,**J[c][k]) for c in COH for k in('main','p50','null')]+[]).assign(ari_main_p50=lambda d:[J[c].get('ari_main_p50') for c in d.cohort]).to_csv(f'{W}/match/stability.tsv',sep='\t',index=False)
cos=lambda a,b:(a/np.linalg.norm(a,axis=1,keepdims=True))@(b/np.linalg.norm(b,axis=1,keepdims=True)).T
def metas(view):
    L=[pd.read_csv(f'{W}/niche/{c}/niches_{view}.tsv',sep='\t') for c in DISC if J[c][view]['k']]
    if not L: return None,None
    N=pd.concat(L,ignore_index=True); N['meta']=fcluster(linkage(N[ec].values,'average',metric='cosine'),.2,'distance') if len(N)>1 else 1
    UC={}
    for c in N.cohort.unique():
        s=pd.read_csv(f'{W}/niche/{c}/unit_frac_{view}.tsv',sep='\t',index_col=0); UC[c]=s
    rows=[]
    for m,g in N.groupby('meta'):
        pres={}
        for c,h in g.groupby('cohort'):
            fr=UC[c][[str(n) for n in h.niche]].sum(1); pres[c]=(int((fr>=.01).sum()),len(fr),float(fr.median()))
            # >=200 cells criterion from the per-niche table (conservative: best single niche)
            pres[c]=(min(pres[c][0],int(h.units_present.max()) if len(h)==1 else pres[c][0]),)+pres[c][1:]
        okc=[c for c in pres if pres[c][0]>=3]; canc=sorted({C[c][0] for c in okc}); e=g[ec].mean(); f=g[['f_'+x for x in FE]].mean()
        top=e[e>.5].sort_values(ascending=False); rows.append(dict(meta=m,n_niches=len(g),n_cohorts=len(okc),n_cancers=len(canc),cancers=','.join(canc),cohorts=';'.join(f'{c}:{v[0]}/{v[1]}' for c,v in pres.items()),cells=int(g.cells.sum()),enriched=','.join(f'{k[2:]}({v:.1f})' for k,v in top.items()),main=','.join(f'{k[2:]} {v:.2f}' for k,v in f.sort_values(ascending=False).head(4).items()),between_unit_var=g.between_unit_var.median(),recurrent=len(okc)>=2,pancancer=len(canc)>=3,**e.to_dict()))
    return N,pd.DataFrame(rows).sort_values(['n_cancers','n_cohorts'],ascending=False)
N,M=metas('main'); n0,m0=metas('null'); Np,Mp=metas('p50')
A=M[ec].values
M['null_cos']=cos(A,m0[ec].values).max(1) if m0 is not None else 0.; M['null_like']=M.null_cos>=.8; M['p50_cos']=cos(A,Mp[ec].values).max(1)
M.insert(0,'module',[f'SM{i+1:02d}' for i in range(len(M))]); N['module']=N.meta.map(dict(zip(M.meta,M.module)))
REP=[c for c in COH if C[c][2]=='rep']; rep=[]
for c in REP:
    f=f'{W}/niche/{c}/niches_main.tsv'; n=pd.read_csv(f,sep='\t'); K=cos(n[ec].values,A)
    for j,m in enumerate(M.module): rep.append(dict(cohort=c,cancer=C[c][0],module=m,best_cos=K[:,j].max(),cells_frac=n.cells[K[:,j]>=.8].sum()/n.cells.sum()))
rep=pd.DataFrame(rep); rep['replicated']=(rep.best_cos>=.8)&(rep.cells_frac>=.01); M['rep_5k']=[int(rep[(rep.module==m)&rep.cohort.isin(['10x_breast','10x_cervical','10x_melanoma','10x_ovarian','10x_prostate','C05','GSE352662'])].replicated.sum()) for m in M.module]; M['rep_small']=[int(rep[(rep.module==m)].replicated.sum()) for m in M.module]-M.rep_5k
# leave-one-cohort-out of the matching: is each pan-cancer module still found (cos>=.8) and still >=3 cancers
lo=[]
for c in N.cohort.unique():
    h=N[N.cohort!=c].copy(); h['mm']=fcluster(linkage(h[ec].values,'average',metric='cosine'),.2,'distance'); z=h.groupby('mm')[ec].mean(); K=cos(A,z.values); lo.append(pd.Series(K.max(1)>=.8,index=M.module,name=c))
M['loco_found']=pd.concat(lo,axis=1).sum(1).reindex(M.module).values; M['loco_total']=N.cohort.nunique()
Z={'modules':M,'niches':N,'replication':rep}
if m0 is not None: Z['null_modules']=m0
Z['p50_modules']=Mp
for k,v in Z.items(): v.to_csv(f'{W}/match/{k}.tsv',sep='\t',index=False)
# pairs
O=pd.concat([pd.read_csv(f'{W}/niche/{c}/pairs.tsv.gz',sep='\t') for c in COH]).dropna(); O['cancer']=O.cohort.map(lambda c:C[c][0]); O['role']=O.cohort.map(lambda c:C[c][2])
U=O.groupby(['role','cancer','cohort','unit','graph','a','b']).log2oe.median().reset_index(); G=U[U.role=='disc'].groupby(['a','b','cancer','graph']).log2oe.agg(med='median',pos=lambda x:(x>0).mean(),n='size').reset_index(); G=G[G.n>=3]
for s,nm in((1,'near'),(-1,'apart')): G[nm]=(s*G.med>.1)&((G.pos if s>0 else 1-G.pos)>=.75)
P_=G.pivot_table(index=['a','b','cancer'],columns='graph',values=['near','apart','med'],aggfunc='first').dropna(); Q=pd.DataFrame(dict(med50=P_[('med','r50')],med_ring=P_[('med','ring15_50')],near=(P_[('near','r50')].astype(bool)&P_[('near','ring15_50')].astype(bool)),apart=(P_[('apart','r50')].astype(bool)&P_[('apart','ring15_50')].astype(bool)))).reset_index()
T=Q.groupby(['a','b']).agg(n_cancer=('cancer','nunique'),near=('near','sum'),apart=('apart','sum'),med50=('med50','median'),med_ring=('med_ring','median'),near_in=('cancer',lambda x:','.join(x[Q.loc[x.index,'near']]))).reset_index().sort_values(['near','med_ring'],ascending=False); T['same_family']=[PAR.get(a)==PAR.get(b) and a in PAR for a,b in zip(T.a,T.b)]
Q.to_csv(f'{W}/match/pairs_by_cancer.tsv',sep='\t',index=False); T.to_csv(f'{W}/match/pairs_summary.tsv',sep='\t',index=False); U.to_csv(f'{W}/match/pairs_by_unit.tsv.gz',sep='\t',index=False)
pd.set_option('display.width',260,'display.max_colwidth',70)
print(pd.read_csv(f'{W}/match/stability.tsv',sep='\t').query('cohort in @DISC').to_string()); print(M.drop(columns=ec+['meta']).to_string()); print('NULL modules',0 if m0 is None else (len(m0),int(m0.recurrent.sum()),int(m0.pancancer.sum()))); print('P50',len(Mp),int(Mp.pancancer.sum()))
if m0 is not None: print(m0.drop(columns=ec).head(8).to_string())
print(T.head(22).to_string()); print(T.sort_values('apart',ascending=False).head(10).to_string())
