"""Score one finished fit (A2 sections 8, 9, 11). usage: score.py ROOT RUN sections/GSM_tier | sim/KEY"""
import sys,json
from pathlib import Path
import numpy as np,pandas as pd,scipy.sparse as sp
from scipy.stats import rankdata
R,O,rel=Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3];sys.path.insert(0,str(O/'scripts'));from score_lib import *
d=O/rel;name=d.name.replace('_smoke','');sim=rel.startswith('sim');tier=name.split('_')[1];assert json.load(open(d/'complete.json'))['status']=='FIT_COMPLETE'
part=pd.read_table(O/'scripts/mid_partition.tsv',index_col=0);lin=part.group.to_dict();lc=pd.read_table(O/'inputs/label_counts.tsv',index_col=0);low=[x for x in part.index if lc.status[x] in('TRAIN_LOW','NOT_EVALUABLE')]
T=Tier({n:n for n in part.index} if tier=='fine' else part.mid_group.to_dict(),low);mb=pd.read_table(R/'atlas31_v14_downstream_20261222/cluster/assemble/CM_members_after_author_network_filter.tsv')
w=pd.read_table(d/'weights60_PRIVATE.tsv.gz');n=int(w.i.max());G=sp.csr_matrix((w.weight,(w.i-1,w.j-1)),shape=(n,n));assert np.allclose(np.asarray(G.sum(1)).ravel(),1) and (G.getnnz(1)==60).all()
xy=pd.read_table(d/'coordinates_PRIVATE.tsv.gz',index_col=0).values[:n];q=1/((xy[w.i-1]-xy[w.j-1])**2).sum(1);assert np.allclose(q/np.bincount(w.i-1,q)[w.i-1],w.weight)
A={s:pd.read_table(d/f'{s}_abundance_PRIVATE.tsv.gz',index_col=0) for s in('means','q05')}
if sim: A['truth']=pd.read_table(d/'truth_PRIVATE.tsv.gz',index_col=0).reindex(columns=A['means'].columns,fill_value=0)
reps=range(5) if sim else [0];CM=[]
for cm,x in mb.groupby('cm'):
    nodes=x.subCluster.tolist();W=dict(zip(x.subCluster,x.weight));e,p,nc,cw=T.eligible(nodes,W);cs=[];N=0;tried=0
    if e: c0,N=controls(cm,nodes,W,lin);tried=len(c0);cs=[z[1] for z in (T.eligible(c,v) for c,v in c0) if z[0]]
    CM.append((cm,nodes,W,e,p,nc,cw,[[T.ix[g] for g in c] for c in cs],tried,N))
rows,edges,act,rec=[],[],[],[]
for s,ab in A.items():
    assert set(T.names)<=set(ab.columns)
    for r in reps:
        a=ab[T.names].values[r*n:(r+1)*n];assert len(a)==n;C,M=matrices(a,G);U=np.zeros((n,13))
        for k,(cm,nodes,W,e,p,nc,cw,cs,tried,N) in enumerate(CM):
            ix=[T.ix[g] for g in p];z=dict(unit=name,tier=tier,estimate=s,rep=r,cm=cm,eligible=e,members=len(nodes),covered=nc,weight_covered=cw,pure_groups=len(p),mixed_groups=len({T.g[y] for y in nodes})-len(p),controls_tried=tried,controls_eligible=len(cs),control_sets_possible=N)
            for st,m,dr in(('coloc',C,False),('moran',M,True)):
                v=score(m,ix,dr) if e else np.nan;c=np.array([score(m,i,dr) for i in cs]);c=c[np.isfinite(c)];z[st]=v;z[st+'_controls_finite']=len(c);z.update(zip([f'{st}_c025',f'{st}_c50',f'{st}_c975'],np.quantile(c,[.025,.5,.975]) if len(c) else [np.nan]*3));z[st+'_diff']=v-z[st+'_c50']
            z['category']=category(e,z['coloc_diff'],z['moran_diff']);rows.append(z)
            if ix: U[:,k]=a[:,ix]@np.array([np.mean([W[y] for y in T.mem[g]]) for g in p])
            if not sim:
                for i in range(len(ix)):
                    for j in range(i+1,len(ix)): edges.append((name,s,cm,p[i],p[j],C[ix[i],ix[j]],M[ix[i],ix[j]],M[ix[j],ix[i]]))
        h=np.quantile(U,.99)
        if not sim: pd.DataFrame(U/h if h>0 else U*np.nan,columns=[c[0] for c in CM],index=ab.index).to_csv(d/f'{s}_CM_activity_PRIVATE.tsv.gz',sep='\t')
pd.DataFrame(rows).to_csv(O/f'scores/{d.name}_cm.tsv',sep='\t',index=False)
if edges: pd.DataFrame(edges,columns='unit estimate cm label1 label2 spearman moran_12 moran_21'.split()).to_csv(O/f'scores/{d.name}_edges.tsv',sep='\t',index=False)
if sim:
    t=A['truth'];m=A['means'][t.columns];hs=lc.hold_sources10;ft=t.div(t.sum(1),axis=0);fm=m.div(m.sum(1),axis=0)
    with np.errstate(all='ignore'): X=np.corrcoef(np.vstack([rankdata(t.values,axis=0).T,rankdata(m.values,axis=0).T]))[:t.shape[1],t.shape[1]:]
    for i,l in enumerate(t.columns):
        v=X[i];z=t[l]==0;o=[j for j in range(len(v)) if j!=i and np.isfinite(v[j])];b=max(o,key=lambda j:v[j]) if o and np.isfinite(v[i]) else None
        mem=[y for y in part.index if T.g.get(y)==l] or [l]
        rec.append(dict(unit=name,label=l,positives=int((~z).sum()),zeros=int(z.sum()),spearman=v[i],pearson=np.corrcoef(t[l],m[l])[0,1] if t[l].std()>0 and m[l].std()>0 else np.nan,rmse_fraction=float(np.sqrt(((ft[l]-fm[l])**2).mean())),zero_mean=m[l][z].mean(),zero_q50=m[l][z].quantile(.5),zero_q95=m[l][z].quantile(.95),pos_mean=m[l][~z].mean(),best_other=t.columns[b] if b is not None else '',best_other_spearman=v[b] if b is not None else np.nan,hold_sources10=int(hs.reindex(mem).max()),holdout_low=bool((lc.status.reindex(mem)=='HOLDOUT_LOW').any())))
    pd.DataFrame(rec).to_csv(O/f'scores/{d.name}_recovery.tsv',sep='\t',index=False)
print('PASS score',rel,len(rows))
