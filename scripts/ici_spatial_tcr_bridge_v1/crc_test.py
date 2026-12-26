"""CRC A1. Run after cosmx.R, from directory containing public metadata."""
from cosmx_qc import *
from scipy.stats import binomtest, rankdata
rng=np.random.default_rng(20261226)
pan=pd.read_csv('crc.csv.gz',usecols=['Barcode','Mean.PanCK'])
m=m.merge(pan,on='Barcode',validate='1:1')
m['pan']=pd.to_numeric(m['Mean.PanCK'],errors='coerce')
m['unit']=m.groupby(unit).ngroup()
def grids(size,offset=0,clean=False,nominal=False):
 d=m[m.Manual_toplevel_pred.ne('QC_fail')].copy() if clean else m.copy()
 if not nominal:d=d[d.verified].copy()
 for k,c in zip('xy',['CenterX_global_px','CenterY_global_px']):
    d[k]=np.floor(d[c]*d.px/size+offset).astype(int)
 g=d.groupby(['unit','x','y'])
 t=g[['E','H','C','I','L','F','imm','pan']].mean().join(g[['my','t4','t8']].sum())
 t['n']=g.size()
 return t.reset_index().merge(m[['unit','Donor','MMR status']].drop_duplicates(),validate='m:1')
def residual(d,vs,adjust):
    if len(d)<5 or d[vs+['I','imm']].nunique().min()<2:return
    Z=d[['I','imm']].values
    if adjust:
        Z=np.c_[Z,d[['t4','t8','my']].div(d.n,axis=0),d.pan]
    if not np.isfinite(Z).all():return
    c=np.c_[np.ones(len(Z)),rankdata(Z,axis=0)]
    if len(Z)-np.linalg.matrix_rank(c)<3:return
    y=rankdata(d[vs].values,axis=0)
    y-=c@np.linalg.lstsq(c,y,rcond=None)[0]
    sd=np.linalg.norm(y,axis=0)
    if min(sd)<1e-8:return
    return y/sd
def summary(name,edge,vals):
    a=pd.Series(vals,dtype=float).dropna()
    b=a[a!=0]
    return [name,edge,len(a),int((a>0).sum()),a.median() if len(a) else np.nan,binomtest(int((b>0).sum()),len(b)).pvalue if name in ('primary','nominal') and len(b)>=6 else np.nan]
def med(z):
    return {k:np.median(v,axis=0) for k,v in z.items()}
rows=[]
for name,size in [('primary',200),('nominal',200),('shift',200),('parent_pan',200),('noQCfail',200),('100',100),('300',300),('500',500)]:
 t=grids(size,.5 if name=='shift' else 0,name=='noQCfail',name=='nominal')
 for e,l,r,left,right in [('E1','H','E','t4','t8'),('E2','E','C','t8','my'),('E3','H','C','t4','my')]:
    a=t[(t.n>=20)&(t[left]>=5)&(t[right]>=5)&(t.my>=5)]
    values={};blocks={};diff={};mmr={}
    for (donor,typ,j),d in a.groupby(['Donor','MMR status','unit']):
        mmr[donor]=typ
        d=d.dropna(subset=[l,r,'I','imm'])
        y=residual(d,[l,r],name=='parent_pan')
        if y is None:continue
        prod=y[:,0]*y[:,1]
        values.setdefault(donor,[]).append(prod.sum())
        if name!='primary':continue
        _,k=np.unique(d[['x','y']].values//3,axis=0,return_inverse=True)
        if k.max()>=3:
            b=np.bincount(k,weights=prod)
            blocks.setdefault(donor,[]).append(np.r_[b.sum(),rng.choice([-1,1],(9999,len(b)))@b])
        for ctrl in (['F'] if e=='E1' else ['L','F'] if e=='E3' else ['L']):
            v=residual(d.dropna(subset=[ctrl]),[l,r,ctrl],False)
            if v is None:continue
            base=v[:,0]@v[:,1]
            alt=v[:,2]@v[:,1 if ctrl=='F' else 0]
            diff.setdefault(ctrl,{}).setdefault(donor,[]).append(base-alt)
    obs=med(values)
    rows.append(summary(name,e,obs))
    if name=='primary':
        for typ in ['pMMR','dMMR']:
            rows.append(summary(typ,e,{k:v for k,v in obs.items() if mmr[k]==typ}))
        for key,vs in diff.items():rows.append(summary('minus_'+key,e,med(vs)))
        bb=med(blocks)
        rr=summary('blocks600',e,{k:v[0] for k,v in bb.items()})
        if len(bb)>=6:
            h=np.median(list(bb.values()),axis=0)
            rr[-1]=(1+sum(abs(h[1:])>=abs(h[0])-1e-12))/10000
        rows.append(rr)
o=pd.DataFrame(rows,columns='mode edge donors positive median_rho_or_diff p'.split())
for mode in ['primary','blocks600']:
 a=o[o['mode']==mode].sort_values('p')
 o.loc[a.index,'holm']=((a.p.fillna(1)*[3,2,1]).cummax().clip(upper=1)).where(a.p.notna())
o.to_csv(p/'crc_spatial.tsv',index=False,sep='\t',na_rep='NA')
print(o.to_string(index=False))
