from common import *
from scipy.spatial import cKDTree
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score
def pairs(xy,r=50.):
    p=cKDTree(xy).query_pairs(r,output_type='ndarray').astype(np.int32); d=np.sqrt(((xy[p[:,0]]-xy[p[:,1]])**2).sum(1)); return p,d
def comp(lab,p,F):
    n=len(lab); C_=np.zeros(n*F,np.float32)
    for a,b in((0,1),(1,0)):
        m=lab[p[:,b]]>=0; C_+=np.bincount(p[m,a].astype(np.int64)*F+lab[p[m,b]],minlength=n*F)
    C_=C_.reshape(n,F); g=np.where(lab>=0)[0]; C_[g,lab[g]]+=1; return C_
def pm(lab,p,F):
    a,b=lab[p[:,0]],lab[p[:,1]]; m=(a>=0)&(b>=0); M=np.bincount(a[m].astype(np.int64)*F+b[m],minlength=F*F).reshape(F,F).astype(float); return M+M.T
def shuffle(lab,block,rng):
    """permute predicted labels within blocks"""
    g=np.where(lab>=0)[0]; o=np.lexsort((rng.random(len(g)),block[g])); s=g[np.argsort(block[g],kind='stable')]; L=lab.copy(); L[s]=lab[g[o]]; return L
def oe(lab,xy,p,F,rng,n=20):
    bl=((xy-xy.min(0))//200).astype(np.int64); bl=bl[:,0]*100003+bl[:,1]; E=np.mean([pm(shuffle(lab,bl,rng),p,F) for _ in range(n)],0); L=np.log2((pm(lab,p,F)+.5)/(E+.5)); bad=np.bincount(lab[lab>=0],minlength=F)<50; L[bad]=np.nan; L[:,bad]=np.nan; return L
def z(X_,mu=None,sd=None):
    if mu is None: mu=X_.mean(0); sd=X_.std(0); sd=np.where(sd>0,sd,1)
    return np.clip((X_-mu)/sd,-3,3),mu,sd
def km(Z,k,s,n): return KMeans(k,n_init=n,random_state=s).fit(Z)
def selk(Z,u,ks,n_split=10,seed=20261211):
    rng=np.random.default_rng(seed); us=np.unique(u); sp_=[np.isin(u,rng.permutation(us)[:len(us)//2]) for _ in range(n_split)]; r=[]
    for k in ks:
        a=[adjusted_rand_score(km(Z[h],k,seed+i,3).predict(Z),km(Z[~h],k,seed+99+i,3).predict(Z)) for i,h in enumerate(sp_)]; r.append((k,np.mean(a),np.min(a)))
    T=pd.DataFrame(r,columns=['k','ari','ari_min']); b=T.ari.max(); return T,(None if b<.5 else int(T.k[T.ari>=b-.02].max()))
