from common import *; import json
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.stats import spearmanr
N=pd.read_csv(f'{W}/match/niches.tsv',sep='\t'); M=pd.read_csv(f'{W}/match/modules.tsv',sep='\t'); ec=[c for c in N if c.startswith('e_')]
# exact unit x niche cell counts
CT={}
for c in N.cohort.unique():
    f=np.load(f'{W}/niche/{c}/cell_niche.npz'); st=pd.read_csv(f'{W}/annot/{c}/sections.tsv',sep='\t').assign(section=lambda d:d.section.astype(str)).set_index('section'); u=st.unit.astype(str).reindex(f['secs']).values[f['sec']]; CT[c]=(pd.crosstab(u,f['niche']),st.groupby('unit').med_depth.median().rename(index=str))
def evalm(N,lab):
    r=[]
    for m in np.unique(lab):
        g=N[lab==m]; ok=[];tot={}
        for c,h in g.groupby('cohort'):
            ct=CT[c][0]; n=ct.reindex(columns=h.niche,fill_value=0).sum(1); p=((n>=200)&(n/ct.sum(1)>=.01)).sum(); tot[c]=f'{p}/{len(ct)}'
            if p>=3: ok.append(c)
        ca=sorted({C[c][0] for c in ok}); r.append((m,len(ok),len(ca),','.join(ca),';'.join(f'{k}:{v}' for k,v in tot.items())))
    return pd.DataFrame(r,columns=['id','n_cohorts','n_cancers','cancers','cohorts'])
E=evalm(N,N.module.values).set_index('id'); 
for k in E: M[k]=M.module.map(E[k])
M['recurrent']=M.n_cohorts>=2; M['pancancer']=M.n_cancers>=3
X_=N[ec].values; cl=lambda X_,t:fcluster(linkage(X_,'average',metric='cosine'),t,'distance')
pan=lambda X_,t:int((evalm(N,cl(X_,t)).n_cancers>=3).sum())
print('pan-cancer modules by cosine cutoff',{1-t:pan(X_,t) for t in(.1,.15,.2,.25,.3)})
rng=np.random.default_rng(5); nul=[pan(np.array([rng.permutation(v) for v in X_]),.2) for _ in range(500)]; print('matching null (class identity permuted per niche): mean',np.mean(nul),'max',max(nul),'p',(1+sum(n>=M.pancancer.sum() for n in nul))/501)
# same null but keeping the parenchyma entry fixed (harder)
ip=ec.index('e_Parenchyma'); o=[i for i in range(len(ec)) if i!=ip]
def hp(v): w=v.copy(); w[o]=rng.permutation(v[o]); return w
nul2=[pan(np.array([hp(v) for v in X_]),.2) for _ in range(500)]; print('  parenchyma fixed: mean',np.mean(nul2),'max',max(nul2))
# is each pan-cancer module still >=3 cancers after leaving a whole cancer out, and across cutoffs
A=M.set_index('module')[ec]; cs=lambda a,b:(a/np.linalg.norm(a))@(b/np.linalg.norm(b,axis=1,keepdims=True)).T
T={}
for t in(.15,.25):
    l=cl(X_,t); e=evalm(N,l).set_index('id'); z=N.groupby(l)[ec].mean(); T[t]={}
    for m in A.index:
        k=cs(A.loc[m].values,z.values); T[t][m]=int(e.loc[z.index[k.argmax()],'n_cancers']) if k.max()>=.8 else 0
M['ncancer_cos85']=M.module.map(T[.15]); M['ncancer_cos75']=M.module.map(T[.25])
d=[]
for m in M.module[M.pancancer]:
    for c,h in N[N.module==m].groupby('cohort'):
        ct,dep=CT[c]
        if len(ct)>=8: fr=ct[h.niche].sum(1)/ct.sum(1); d.append((m,c,len(ct),spearmanr(fr,dep.reindex(fr.index))[0]))
d=pd.DataFrame(d,columns=['module','cohort','n','rho_depth']); d.to_csv(f'{W}/match/depth_corr.tsv',sep='\t',index=False); print(d.pivot(index='module',columns='cohort',values='rho_depth').round(2))
M.to_csv(f'{W}/match/modules.tsv',sep='\t',index=False); q=M[M.pancancer]; print(q[['module','n_cohorts','n_cancers','cancers','cohorts','p50_cos','rep_5k','rep_small','ncancer_cos85','ncancer_cos75']].to_string())
K=q[ec].values; K=K/np.linalg.norm(K,axis=1,keepdims=True); print(pd.DataFrame(K@K.T,q.module,q.module).round(2).to_string()); print('recurrent',M.recurrent.sum())
fr=[]
for m in q.module:
    for c in CT:
        n=N[(N.module==m)&(N.cohort==c)].niche; ct=CT[c][0]; fr.append((m,c,C[c][0],float((ct[n].sum(1)/ct.sum(1)).median()) if len(n) else np.nan))
pd.DataFrame(fr,columns=['module','cohort','cancer','median_frac']).to_csv(f'{W}/match/prevalence.tsv',sep='\t',index=False); print(pd.DataFrame(fr,columns=['m','c','x','f']).pivot(index='m',columns='c',values='f').round(3).to_string())
