import sys,json; from nlib import *
coh=COH[int(sys.argv[1])]; role=C[coh][2]; out=f'{W}/niche/{coh}'; os.makedirs(out,exist_ok=True); rng=np.random.default_rng(20261211)
mp=json.load(open(f'{W}/niche/label_map.json'))['map']; FE=list(dict.fromkeys(v for v in mp.values() if v)); F=len(FE); lut=np.array([FE.index(mp[c]) if mp[c] else -1 for c in CLS]+[-1])
st=pd.read_csv(f'{W}/annot/{coh}/sections.tsv',sep='\t'); V={k:dict(X=[],sec=[],cell=[]) for k in('main','p50','null')}; O=[]; unit={}
for s in st.section.astype(str):
    f=np.load(f'{W}/annot/{coh}/{s}.npz'); xy=f['xy'].astype(float); lab=lut[f['lab']]; pb=f['prob']; unit[s]=str(f['unit'])
    if (lab>=0).sum()<500: print('skip',s,flush=True); continue
    p,d=pairs(xy)
    for nm,pp in(('r50',p),('ring15_50',p[d>=15])):
        L=oe(lab,xy,pp,F,rng); i,j=np.triu_indices(F,1); O.append(pd.DataFrame(dict(cohort=coh,section=s,unit=unit[s],graph=nm,a=np.array(FE)[i],b=np.array(FE)[j],log2oe=L[i,j])))
    g=np.where(lab>=0)[0]; nl=lab.copy(); nl[g]=rng.permutation(lab[g])
    for k,l in(('main',lab),('p50',np.where(pb>=.5,lab,-1)),('null',nl)):
        K=comp(l,p,F); t=K.sum(1); m=(l>=0)&(t>=5); V[k]['X'].append(K[m]/t[m,None]); V[k]['sec'].append(np.repeat(s,m.sum())); V[k]['cell'].append(np.where(m)[0].astype(np.int32))
    print(s,len(lab),len(p),flush=True); del p,d
pd.concat(O).to_csv(f'{out}/pairs.tsv.gz',sep='\t',index=False); J={}
for k in V:
    X_=np.vstack(V[k]['X']); sec=np.concatenate(V[k]['sec']); u=pd.Series(sec).map(unit).values; us=np.unique(u)
    n=min(10000,200000//len(us)); fi=np.concatenate([rng.choice(np.where(u==q)[0],min(n,(u==q).sum()),replace=False) for q in us])
    Z,mu,sd=z(X_[fi])
    if role=='disc': T,kk=selk(Z,u[fi],range(5,16)); T.to_csv(f'{out}/k_{k}.tsv',sep='\t',index=False)
    else: T,kk=None,10
    J[k]=dict(k=kk,best_ari=float(T.ari.max()) if T is not None else None,units=len(us),cells=len(X_)); print(k,J[k],flush=True)
    if kk is None: continue
    M=km(Z,kk,20261211,10); a=np.concatenate([M.predict(z(X_[i:i+500000],mu,sd)[0]) for i in range(0,len(X_),500000)])
    bg=np.mean([X_[u==q].mean(0) for q in us],0); ct=pd.crosstab(u,a).reindex(columns=range(kk),fill_value=0); fr=ct.div(ct.sum(1),axis=0); pres=(fr>=.01)&(ct>=200)
    # between-unit share of the niche indicator variance: 1 = a niche is a property of whole sections
    rows=[]
    for c in range(kk):
        m=a==c; mean=X_[m].mean(0); wt=ct.sum(1)/ct.values.sum(); pbar=m.mean(); bt=float((wt*(fr[c]-pbar)**2).sum()/(pbar*(1-pbar)))
        rows.append(dict(cohort=coh,cancer=C[coh][0],niche=c,cells=int(m.sum()),units_present=int(pres[c].sum()),units=len(us),max_unit_share=float(ct[c].max()/ct[c].sum()),between_unit_var=bt,**{'f_'+x:v for x,v in zip(FE,mean)},**{'e_'+x:v for x,v in zip(FE,np.log2((mean+.01)/(bg+.01)))}))
    pd.DataFrame(rows).to_csv(f'{out}/niches_{k}.tsv',sep='\t',index=False); fr.to_csv(f'{out}/unit_frac_{k}.tsv',sep='\t')
    if k=='main':
        cell=np.concatenate(V[k]['cell']); np.savez_compressed(f'{out}/cell_niche.npz',sec=pd.Categorical(sec).codes.astype(np.int16),secs=np.array(pd.Categorical(sec).categories,dtype=str),cell=cell,niche=a.astype(np.int8)); base=pd.Series(a,index=pd.MultiIndex.from_arrays([sec,cell]))
    if k=='p50':
        b=pd.Series(a,index=pd.MultiIndex.from_arrays([sec,np.concatenate(V[k]['cell'])])); c=base.index.intersection(b.index) if J['main']['k'] else []; J['ari_main_p50']=float(adjusted_rand_score(base.loc[c],b.loc[c])) if len(c) else None
json.dump(J,open(f'{out}/summary.json','w'),indent=1); print('DONE',J,flush=True)
