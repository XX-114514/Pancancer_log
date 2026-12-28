from audit import U,valid,shared,np,pd
from itertools import combinations
from scipy.linalg import null_space
P={int(i):p for i,p,*_ in map(str.split,open('sets.txt')) if i!='ISG'}
pairs=[(i,j) for i,j in combinations(P,2) if P[i]!=P[j]]
assert len(pairs)==80
def bh(p):
    a=np.argsort(p)
    q=np.minimum.accumulate((p[a]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]
    return np.minimum(q[np.argsort(a)],1)
def blocks(ok,stage):
    b=[]
    for s,g in U[ok].groupby('source'):
        rows=[]
        for patient,t in g.groupby('pat_uid'):
            pre=t.index[t.phase_harmonised=='pre']
            post=t.index[t.phase_harmonised=='post']
            if not len(pre) or (stage and not len(post)): continue
            w=np.zeros(len(U))
            w[pre]=1/len(pre)
            if stage:
                w=-w
                w[post]=1/len(post)
            rows.append(w)
        if len(rows)>=(8 if stage==2 else 5): b.append((s,np.array(rows)))
    return b
def run(prefix,clean):
    rng=np.random.default_rng(20261228)
    F=dict(np.load(prefix+'scores_private.npz'))
    rows=[]
    for stage in range(3):
        cache={}
        for i,j in pairs:
            x,y=P[i],P[j]
            ok=F['ok'+x]&F['ok'+y]
            if clean:ok &= ~U.source.isin(shared).values
            assert not (ok&~valid.values).any()
            if (x,y) not in cache:cache[x,y]=blocks(ok,stage)
            B=cache[x,y]
            n=sum(len(w) for s,w in B)
            d=dict(stage=stage,i=i,j=j,n=n,sources=len(B),status='coverage')
            rows.append(d)
            if str(i) not in F or str(j) not in F:continue
            d.update(status='sample')
            if len(B)<3 or n<30:continue
            R=[]
            perm=np.zeros(9999)
            for s,w in B:
                idx=np.any(w!=0,axis=0)
                W=w[:,idx]
                def agg(k):return W@F[str(k)][idx]
                a,b=agg(i),agg(j)
                m=len(w)
                if stage==2:
                    Q=null_space(np.column_stack([np.ones(m),agg(x),agg(y)]).T)
                    a,b=Q.T@a,Q.T@b
                    perm+=rng.beta((Q.shape[1]-1)/2,(Q.shape[1]-1)/2,size=9999)*2-1
                else:
                    a-=a.mean(0)
                    b-=b.mean(0)
                for t in (a,b):
                    norm=np.linalg.norm(t,axis=0)
                    t/=np.where(norm>1e-12,norm,np.nan)
                R.append((a*b).sum(0))
                if stage!=2:
                    perm+=b[rng.random((9999,m)).argsort(axis=1),0]@a[:,0]
            r=np.mean(R,axis=0)
            if not np.isfinite(r).all():
                d.update(status='zero_norm')
                continue
            pos=sum(t[0]>0 for t in R)
            d.update(status='tested',r=r[0],pos=pos,p_perm=(1+(perm/len(B)>=r[0]-1e-13).sum())/10000,p_gene=(1+(r[1:]>=r[0]-1e-13).sum())/2000)
    D=pd.DataFrame(rows)
    for k in ['perm','gene']:
        D['q_'+k]=D.groupby('stage')['p_'+k].transform(lambda p:bh(p.fillna(1).to_numpy()))
    D['passed']=(D.r>0)&(D.pos*3>=D.sources*2)&(D.q_perm<.05)&(D.q_gene<.05)
    return D
for prefix in ['','A2_']:
    D=run(prefix,False)
    pd.testing.assert_frame_equal(D,run(prefix,True),check_exact=True)
    E=D.groupby(['i','j']).passed.all()
    T=[]
    for tri in combinations(P,3):
        if len({P[i] for i in tri})!=3:continue
        edges=list(combinations(tri,2))
        t=D[[p in edges for p in zip(D.i,D.j)]]
        assert len(t)==9
        T.append([*tri,(t.status=='tested').all(),sum(E[e] for e in edges)])
    Y=pd.DataFrame(T,columns=['i','j','k','complete','persistent_edges'])
    D.to_csv(prefix+'edges.tsv',sep='\t',index=False)
    Y.to_csv(prefix+'triangles.tsv',sep='\t',index=False)
    print(prefix,D.groupby(['stage','status']).passed.agg(['sum','size']),E[E].index.tolist(),Y.complete.sum(),len(Y),Y[Y.persistent_edges==3],flush=True)
