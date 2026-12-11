from common import *
W2=f'{X}/spatial_xenium/analysis/malignant_programs_x_modules_v1'; CO=[c for c in DISC if c!='GSE311609']; rng=np.random.default_rng(2)
mp=pd.read_csv(f'{W2}/code/gavish2023_cancer_MPs.tsv',sep='\t'); MP={p:set(g.gene) for p,g in mp.groupby('program',sort=False)}
Rm=sp.load_npz(f'{S0}/reference/ref_counts.npz').tocsr(); o=pd.read_csv(f'{S0}/reference/ref_obs.tsv.gz',sep='\t',keep_default_na=False); rg=np.array([x.strip() for x in open(f'{S0}/reference/ref_genes.txt')]); lab=o.label.map(coarse).values; can=o.cancer.str.replace(' ','_').values
def mean(m): Y=Rm[m].astype(float); t=np.asarray(Y.sum(1)).ravel(); return np.asarray((sp.diags(1e4/np.maximum(t,1))@Y).mean(0)).ravel()
CM={c:mean(lab==c) for c in CLS if c!='Parenchyma'}
TC={'Lymphoid':['B','Plasma','CD4T','CD8T','NK_ILC','DC'],'Vascular':['Endothelial','Mural','Fibroblast']}
def bh(p): p=np.asarray(p); i=np.argsort(p); q=p[i]*len(p)/np.arange(1,len(p)+1); r=np.empty(len(p)); r[i]=np.minimum(np.minimum.accumulate(q[::-1])[::-1],1); return r
rows=[]; NE=[]; k6=[p for p in MP if p.startswith('MP6 ')][0]; k40=[p for p in MP if p.startswith('MP40')][0]; MP['MP40 minus MP6 genes']=MP[k40]-MP[k6]; USED=[]
for c in CO:
    d=np.load(f'{W2}/out/{c}.npz'); g=d['genes']; ix=pd.Index(rg).get_indexer(g); mal=(lab=='Malignant')&(np.isin(can,C[c][1]) if C[c][1] else True); ml=mean(mal)
    for t,cs in TC.items():
        el=(d['mean']>=.005)&(ml[ix]>=np.max([CM[k][ix] for k in cs],0)); G=g[el]; dec=pd.qcut(pd.Series(d['mean'][el]).rank(method='first'),10,labels=False).values
        for v in('main',):
            m=(d['var']==v)&(d['target']==t)
            if not m.any(): continue
            L=d['L'][m][:,el]; Z=L.copy()
            for k in range(10): Z[:,dec==k]-=L[:,dec==k].mean(1,keepdims=True)
            med=np.median(Z,0)
            for p,s in MP.items():
                b=np.isin(G,list(s)); n=int(b.sum()); USED.append((c,t,p,n,','.join(G[b])))
                if n<5:
                    NE.append((c,t,p,n)); continue
                u=Z[:,b].mean(1); ob=med[b].mean(); cnt=np.bincount(dec[b],minlength=10); nul=sum(np.array([med[rng.choice(np.where(dec==k)[0],cnt[k],replace=False)].sum() for _ in range(20000)]) if cnt[k] else 0 for k in range(10))/n
                rows.append(dict(cohort=c,cancer=C[c][0],target=t,var=v,program=p,n_genes=n,n_units=len(u),med=np.median(u),same=max((u>0).mean(),(u<0).mean()),pos=(u>0).mean(),p=(1+(abs(nul)>=abs(ob)).sum())/20001,eligible=int(el.sum())))
D=pd.DataFrame(rows); D['q']=D.groupby(['cohort','var']).p.transform(bh); D['dir']=np.sign(D.med); D['sup']=(D.n_units>=3)&(np.where(D.med>0,D.pos,1-D.pos)>=.75)&(D.med.abs()>.1)&(D.q<.05); D.to_csv(f'{W2}/out_posthoc2/program_by_cohort.tsv',sep='\t',index=False)
S=[]
for (v,t,p),x in D.groupby(['var','target','program']):
    w=x[x['sup']]; up=set(w[w.dir>0].cancer); dn=set(w[w.dir<0].cancer); both=up&dn; up-=both; dn-=both; S.append(dict(var=v,target=t,program=p,n_cancers=x[x.n_units>=3].cancer.nunique(),n_up=len(up),n_down=len(dn),up=','.join(sorted(up)),down=','.join(sorted(dn)),median=x[x.n_units>=3].med.median()))
S=pd.DataFrame(S); S['pancancer']=S[['n_up','n_down']].max(axis=1)>=3; S.to_csv(f'{W2}/out_posthoc2/program_summary.tsv',sep='\t',index=False); 
pd.DataFrame(NE,columns=['cohort','target','program','n_genes']).to_csv(f'{W2}/out_posthoc2/not_evaluable.tsv',sep='\t',index=False); pd.DataFrame(USED,columns=['cohort','target','program','n_genes','genes']).to_csv(f'{W2}/out_posthoc2/genes_used.tsv',sep='\t',index=False)
print(D[D.program.str.contains('MP6 |MP40')][['cohort','target','program','n_genes','n_units','med','pos','q','sup']].to_string()); print(S[S.pancancer].to_string())
a=set(D.groupby('program').cohort.nunique()[lambda x:x>=3].index); ok={t:{p for p,n in D[(D.target==t)&(D.n_units>=3)].groupby('program').cancer.nunique().items() if n>=3} for t in TC}
for t in TC: print(t,'evaluable in >=3 cancers',len(ok[t]),'| not:',[p for p in MP if p not in ok[t]])
