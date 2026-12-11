from common import *
W2=f'{X}/spatial_xenium/analysis/malignant_programs_x_modules_v1'; CO=[c for c in DISC if c!='GSE311609']; rng=np.random.default_rng(1)
mp=pd.read_csv(f'{W2}/code/gavish2023_cancer_MPs.tsv',sep='\t'); MP={p:set(g.gene) for p,g in mp.groupby('program',sort=False)}
Rm=sp.load_npz(f'{S0}/reference/ref_counts.npz').tocsr(); o=pd.read_csv(f'{S0}/reference/ref_obs.tsv.gz',sep='\t',keep_default_na=False); rg=np.array([x.strip() for x in open(f'{S0}/reference/ref_genes.txt')]); lab=o.label.map(coarse).values; can=o.cancer.str.replace(' ','_').values
def mean(m): Y=Rm[m].astype(float); t=np.asarray(Y.sum(1)).ravel(); return np.asarray((sp.diags(1e4/np.maximum(t,1))@Y).mean(0)).ravel()
CM={c:mean(lab==c) for c in CLS if c!='Parenchyma'}
TC={'Lymphoid':['B','Plasma','CD4T','CD8T','NK_ILC','DC'],'Vascular':['Endothelial','Mural','Fibroblast']}
def bh(p): p=np.asarray(p); i=np.argsort(p); q=p[i]*len(p)/np.arange(1,len(p)+1); r=np.empty(len(p)); r[i]=np.minimum(np.minimum.accumulate(q[::-1])[::-1],1); return r
rows=[]
for c in CO:
    d=np.load(f'{W2}/out/{c}.npz'); g=d['genes']; ix=pd.Index(rg).get_indexer(g); mal=(lab=='Malignant')&(np.isin(can,C[c][1]) if C[c][1] else True); ml=mean(mal)
    for t,cs in TC.items():
        el=(d['mean']>=.005)&(ml[ix]>=np.max([CM[k][ix] for k in cs],0)); G=g[el]; dec=pd.qcut(pd.Series(d['mean'][el]).rank(method='first'),10,labels=False).values
        for v in('main','shuf','plant','author'):
            m=(d['var']==v)&(d['target']==t)
            if not m.any(): continue
            L=d['L'][m][:,el]; Z=L.copy()
            for k in range(10): Z[:,dec==k]-=L[:,dec==k].mean(1,keepdims=True)
            med=np.median(Z,0)
            for p,s in MP.items():
                b=np.isin(G,list(s)); n=int(b.sum())
                if n<5: continue
                u=Z[:,b].mean(1); ob=med[b].mean(); cnt=np.bincount(dec[b],minlength=10); nul=sum(np.array([med[rng.choice(np.where(dec==k)[0],cnt[k],replace=False)].sum() for _ in range(2000)]) if cnt[k] else 0 for k in range(10))/n
                rows.append(dict(cohort=c,cancer=C[c][0],target=t,var=v,program=p,n_genes=n,n_units=len(u),med=np.median(u),same=max((u>0).mean(),(u<0).mean()),pos=(u>0).mean(),p=(1+(abs(nul)>=abs(ob)).sum())/2001,eligible=int(el.sum())))
D=pd.DataFrame(rows); D['q']=D.groupby(['cohort','var']).p.transform(bh); D['dir']=np.sign(D.med); D['sup']=(D.n_units>=3)&(np.where(D.med>0,D.pos,1-D.pos)>=.75)&(D.med.abs()>.1)&(D.q<.05); D.to_csv(f'{W2}/out/program_by_cohort.tsv',sep='\t',index=False)
S=[]
for (v,t,p),x in D.groupby(['var','target','program']):
    w=x[x['sup']]; up=set(w[w.dir>0].cancer); dn=set(w[w.dir<0].cancer); both=up&dn; up-=both; dn-=both; S.append(dict(var=v,target=t,program=p,n_cancers=x[x.n_units>=3].cancer.nunique(),n_up=len(up),n_down=len(dn),up=','.join(sorted(up)),down=','.join(sorted(dn)),median=x[x.n_units>=3].med.median()))
S=pd.DataFrame(S); S['pancancer']=S[['n_up','n_down']].max(axis=1)>=3; S.to_csv(f'{W2}/out/program_summary.tsv',sep='\t',index=False); pd.set_option('display.width',220)
print(D[D['var']=='main'].groupby(['cohort','target']).agg(units=('n_units','first'),elig=('eligible','first'),progs=('program','size'),sup=('sup','sum'))); print(D.groupby('var')['sup'].agg(['sum','size'])); print(S.groupby('var').pancancer.sum())
print(S[(S['var']=='main')&(S[['n_up','n_down']].max(axis=1)>=2)].sort_values(['target','n_up','n_down'],ascending=False).to_string()); print(S[S.program.str.contains('MP6 |MP17 |MP18 ')].to_string()); print(D[(D['var']=='author')&D['sup']].merge(D[D['var']=='main'],on=['cohort','target','program'],suffixes=('_a','_m'))[['cohort','target','program','med_a','med_m','sup_m']].to_string())
