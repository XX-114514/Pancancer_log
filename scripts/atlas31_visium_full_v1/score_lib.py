"""Author-style colocalisation and bivariate Moran scores, tiers, eligibility, lineage controls (A2 section 9)."""
import itertools,math,zlib
import numpy as np,pandas as pd,scipy.sparse as sp
from scipy.stats import rankdata
def matrices(a,G):
    """a spots x labels, G row-standardised weights. Constant labels -> NaN rows and columns."""
    a=np.asarray(a,float);sd=a.std(0,ddof=1);bad=sd==0
    with np.errstate(all='ignore'):
        C=np.corrcoef(rankdata(a,axis=0).T);Z=(a-a.mean(0))/sd;M=Z.T@(G@Z)/(len(a)-1)
    C=np.atleast_2d(C);C[bad]=np.nan;C[:,bad]=np.nan;M[bad]=np.nan;M[:,bad]=np.nan;np.fill_diagonal(C,np.nan);np.fill_diagonal(M,np.nan);return C,M
def score(mat,k,directed):
    """fraction of pairs with at least one member that are <= the median member pair"""
    k=np.asarray(k);n=len(mat)
    if len(k)<2: return np.nan
    o=np.ones(n,bool);o[k]=False;I=mat[np.ix_(k,k)];X=mat[np.ix_(k,np.flatnonzero(o))]
    if directed: inner=I[~np.eye(len(k),dtype=bool)];bg=np.concatenate([inner,X.ravel(),mat[np.ix_(np.flatnonzero(o),k)].ravel()])
    else: inner=I[np.triu_indices(len(k),1)];bg=np.concatenate([inner,X.ravel()])
    return float(np.mean(np.median(inner)>=bg)) if np.isfinite(bg).all() else np.nan
class Tier:
    def __init__(s,groups,low=()):
        s.g=groups;s.names=sorted(set(groups.values()));s.ix={x:i for i,x in enumerate(s.names)};s.mem={}
        for n,x in groups.items(): s.mem.setdefault(x,[]).append(n)
        s.low=set(low)
    def pure(s,nodes):
        S=set(nodes);return [x for x in sorted({s.g[n] for n in nodes}) if set(s.mem[x])<=S and not set(s.mem[x])&s.low]
    def eligible(s,nodes,w):
        p=s.pure(nodes);c=[n for x in p for n in s.mem[x]];tot=sum(w[n] for n in nodes);cw=sum(w[n] for n in c)/tot if tot>0 else np.nan;return (len(c)>=3 and cw>=.5 and len(p)>=2),p,len(c),cw
def controls(cm,nodes,w,lin,n=10000,seed=2026123002):
    """distinct lineage-matched node sets, original excluded; weights rank-matched within lineage to node-key order"""
    comp=pd.Series([lin[x] for x in nodes]).value_counts().sort_index();pool={l:sorted(x for x in lin if lin[x]==l) for l in comp.index};wt={l:sorted((w[x] for x in nodes if lin[x]==l),reverse=True) for l in comp.index};N=math.prod(math.comb(len(pool[l]),int(k)) for l,k in comp.items());me=tuple(sorted(nodes));out=[]
    if N-1<=n: gen=(tuple(sorted(x for z in t for x in z)) for t in itertools.product(*[itertools.combinations(pool[l],int(k)) for l,k in comp.items()]));out=[x for x in gen if x!=me]
    else:
        rng=np.random.default_rng([seed,zlib.crc32(cm.encode())]);seen={me}
        while len(out)<n:
            d=tuple(sorted(x for l,k in comp.items() for x in (pool[l][i] for i in rng.choice(len(pool[l]),int(k),replace=False))))
            if d not in seen: seen.add(d);out.append(d)
    return [(d,{x:v for l in comp.index for x,v in zip([y for y in d if lin[y]==l],wt[l])}) for d in out],N
def category(e,a,b):
    if not e or not np.isfinite([a,b]).all(): return 'NOT_EVALUABLE'
    return 'BOTH_POSITIVE' if a>0 and b>0 else 'DISCORDANT' if a>0 or b>0 else 'BOTH_NONPOSITIVE'
