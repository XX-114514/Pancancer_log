from stats17 import *
from scipy.spatial import cKDTree
import re
use=set(re.findall(r"'crc_\w_\w': '(run\d_crc_\w_\w)'",open('author.txt').read()))
assert len(use)==37,len(use)
lab=pd.read_csv(root/'ann.csv',index_col=0).group
assert lab.index.is_unique
files=sorted((root/'subset').glob('*.pkl'))
assert len(files)==19
def eligible(f):
 d=pd.read_pickle(f)
 return d.index[d['sample'].isin(use)].values
ids=pd.Index(np.concatenate([eligible(f) for f in files]))
dup=ids[ids.duplicated()]
print(len(ids),len(dup),len(lab),flush=True)
del ids
rec=[];maps=[]
for f in files:
 d=pd.read_pickle(f)
 for sample,z in d.groupby('sample'):
    if sample not in use:continue
    run,_,p,t=sample.split('_')
    z=z[~z.index.isin(dup)]
    k=lab.reindex(z.index);raw=len(z)
    z=z[k.notna()];k=k.dropna()
    print(sample,raw,len(z),flush=True)
    tc=k=='T cell';a8=z.CD8A+z.CD8B>0
    u=tc&(z.CD4>0)&~a8;v=tc&a8&(z.CD4==0)
    x=z.CXCL13>0;y=z.FOXP3>0
    a=u&x&~y;b=u&y&~x
    n=(z[['PDCD1','HAVCR2','LAG3','ENTPD1']]>0).sum(axis=1)
    m=k=='Cancer cell';h=m&(z.CD74>0);l=(z.CXCL9+z.CXCL10)>0
    clean=m&(z.PTPRC+z.CD68+z.CD14==0)
    w=k=='B cell'
    def frac(i,j,minimum=20):return i.sum()/j.sum() if j.sum()>=minimum else np.nan
    row=dict(patient=p,zone=t,run=run,raw=raw,total=len(z),CD4=u.sum(),CD8=v.sum(),A=a.sum(),B=b.sum(),both=(u&x&y).sum(),AX5=(a&(z.CXCR5>0)).sum(),mal=m.sum(),helper=frac(a,u),reg=frac(b,u),balance=np.log((a.sum()+.5)/(b.sum()+.5)) if u.sum()>=20 else np.nan,Tex=frac(v&(n>0),v),strict=frac(v&(n>=2),v),CD74=frac(h,m,100),filtered=frac(h&clean,clean,100),ligand=l.mean(),cancerL=frac(l&m,m,100),Bcell=w.mean(),L=l.sum(),Lm=(l&m).sum(),Lmy=(l&k.isin(['Macrophage','Dendritic cell','Neutrophil'])).sum(),Lf=(l&(k=='Fibroblast')).sum())
    rec.append(row)
    if min(a.sum(),b.sum())<5:continue
    xy=z[['x_centroid','y_centroid']].values
    focus=(a|b).values;cent=xy[focus];ax=a.values[focus]
    tile=np.floor(cent/200).astype(int)
    tile=tile[:,0]*100000+tile[:,1]
    def counts(mask):
        tree=cKDTree(xy[mask])
        return np.array([tree.query_ball_point(cent,r,return_length=True) for r in [30,60,100]])
    my=k.isin(["Macrophage","Dendritic cell","Neutrophil"]);fib=k=="Fibroblast"
    C={key:counts(g) for key,g in dict(all=np.ones(len(z),bool),CD8=v,Tex=v&(n>0),strict=v&(n>=2),Bcell=w,cancer=m,CD74=h,ligand=l,my=my,fib=fib,tumorL=m&l,myL=my&l,fibL=fib&l).items()}
    C['all']-=1
    C['ligand']-=l.values[focus].astype(int)
    for end,den in [('Tex','CD8'),('strict','CD8'),('CD8','all'),('Bcell','all'),('CD74','cancer'),('ligand','all'),('tumorL','cancer'),('myL','my'),('fibL','fib')]:
        num=C[end];base=C[den]
        def delta(i,j):
            if min(j[ax].sum(),j[~ax].sum())<10:return np.nan
            return i[ax].sum()/j[ax].sum()-i[~ax].sum()/j[~ax].sum()
        near=delta(num[0],base[0]);far=delta(num[2]-num[1],base[2]-base[1])
        tab=pd.DataFrame(dict(i=num[0],j=base[0],tile=tile,arm=ax)).groupby(['tile','arm']).sum()
        pairs=(tab.i/tab.j).unstack().dropna()
        matched=(pairs[True]-pairs[False]).mean() if len(pairs)>=3 else np.nan
        maps.append([p,t,end,near,delta(num[1],base[1]),near-far,matched,len(pairs)])
r=pd.DataFrame(rec);assert len(r)==37 and not r.duplicated(['patient','zone']).any()
s=pd.DataFrame(maps,columns='patient zone endpoint near wider ring matched tiles'.split())
for key,g in [('samples',r),('space',s)]:g.to_csv(root/(key+'_PRIVATE.tsv'),sep='\t',index=False)
r.groupby('zone')['raw total CD4 CD8 A B both AX5 mal L Lm Lmy Lf'.split()].sum().to_csv('qc.tsv',sep='\t')
for t,g in r.groupby('zone'):
 for x in ['Tex','strict','CD74','filtered','ligand','cancerL','Bcell']:
    for y in ['helper','reg','balance']:test('association_'+t,t,x+'_'+y,g[x],g[y])
for (t,e),g in s.groupby(['zone','endpoint']):
 for x in ['near','wider','ring','matched']:test(('source_' if e.endswith('L') else '')+x+'_'+t,t,e,g[x])
for key in ['helper','reg','balance','Tex','strict','CD74','ligand','Bcell']:
 z=r.pivot(index='patient',columns='zone',values=key)
 for t in ['m','n']:test('paired',t,key,z.c-z[t])
save('spatial')
