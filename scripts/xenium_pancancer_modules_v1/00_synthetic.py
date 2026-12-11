from nlib import *; import sys
rng=np.random.default_rng(1); F=9; res=[]
for kind in('planted','random'):
    Zs=[];U=[];T=[]
    for u in range(8):
        xy=rng.uniform(0,1500,(8000,2)); reg=np.minimum((xy[:,0]//500).astype(int),2); pr=np.full((3,F),.04)
        for r in range(3): pr[r,[r,r+3,r+6]]=.26
        pr/=pr.sum(1,keepdims=True)
        if kind=='random': pr[:]=rng.dirichlet(np.ones(F)*5)
        lab=np.array([rng.choice(F,p=pr[r]) for r in reg]).astype(np.int8); p,d=pairs(xy); X_=comp(lab,p,F); Zs.append(X_/X_.sum(1,keepdims=True)); U+=[u]*len(lab); T.append(reg)
    Z,_,_=z(np.vstack(Zs)); U=np.array(U); t,k=selk(Z,U,range(2,9)); a=adjusted_rand_score(np.concatenate(T),km(Z,k,0,10).labels_) if k else np.nan; print(kind,'k',k,'ari_region',a,t.round(3).values.tolist(),flush=True); res.append((k,a))
# shuffle preserves block content; OE of a shuffled map is centred on 0
bl=((xy)//200).astype(int); bl=bl[:,0]*1000+bl[:,1]; s=shuffle(lab,bl,rng); assert all((np.bincount(s[bl==b],minlength=F)==np.bincount(lab[bl==b],minlength=F)).all() for b in np.unique(bl)); assert abs(np.nanmean(oe(s,xy,p,F,rng)))<.05
ok=res[0][0] and res[0][1]>=.8 and res[1][0] is None; print('PASS' if ok else 'FAIL'); open(f'{W}/synthetic/result.txt','w').write('PASS' if ok else 'FAIL'); sys.exit(0 if ok else 1)
