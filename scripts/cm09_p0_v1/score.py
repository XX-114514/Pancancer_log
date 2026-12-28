import sys
from audit import C,U,valid,shared,np,pd
prefix="A2_" if "--a2" in sys.argv else ""
if prefix: valid=valid&~U.source.isin(["GSE266919","GSE123813"])
import h5py
from scipy.stats import rankdata
h=h5py.File(C/'unit_compartment_expr_private.h5')
assert (h['units'].asstr()[:]==U.unit_id).all()
genes=pd.Index(h['genes'].asstr()[:])
assert genes.is_unique
mask=h['unit_meas_strict'][:].astype(bool)
sets=[x.split() for x in open('sets.txt')]
panel=set(sum([s[2:] for s in sets],[]))
rng=np.random.default_rng(20261228)
scores={}
meta=[]
for p in ['CD4_total','CD8_ab','Myeloid','NK']:
    if p=='NK':
        f=np.load('nk_private.npz')
        n,a,d=f['n'],f['a'],f['d']
    else:
        n,a,d=[h[p][k][:] for k in ('n_cells','mean_log1p_cp10k','det_frac')]
    ok=valid.to_numpy()&(n>=20)
    assert ok.ndim==1 and ok.sum()
    x=a[ok].astype(float)
    ix=np.flatnonzero(mask[ok].all(0)&(x.std(0)>0))
    G=genes[ix]
    x=x[:,ix]
    mu=x.mean(0)
    det=d[ok][:,ix].mean(0)
    rank=np.column_stack([rankdata(mu),rankdata(det)])/len(ix)
    pool=np.flatnonzero(~G.isin(panel))
    z=(x-mu)/x.std(0)
    scores['ok'+p]=ok
    for label,parent,*ls in sets:
        if parent not in [p,'all']:continue
        sel=G.get_indexer(ls)
        sel=sel[sel>=0]
        good=len(sel)>=5 and ls[0] in G
        meta.append([label,p,ok.sum(),','.join(G[sel]),','.join(g for g in ls if g not in G),good])
        if not good:continue
        key=label if label!='ISG' else p
        arr=np.full((len(U),2000 if label!='ISG' else 1),np.nan)
        I=np.zeros((arr.shape[1],len(sel)),int)
        I[0]=sel
        for j,g in enumerate(sel):
            nearest=pool[np.argsort(((rank[pool]-rank[g])**2).sum(1))[:50]]
            for row in I[1:]:
                k=rng.choice(nearest)
                while k in row[:j]:k=rng.choice(nearest)
                row[j]=k
        arr[ok]=sum(z[:,col] for col in I.T)/len(sel)
        scores[key]=arr
        scores['indices'+key]=ix[I]
    print(p,ok.sum(),len(G),flush=True)
pd.DataFrame(meta,columns='rank parent units measured missing evaluable'.split()).to_csv(prefix+'mapping.tsv',sep='\t',index=False)
np.savez(prefix+'scores_private.npz',**scores)
