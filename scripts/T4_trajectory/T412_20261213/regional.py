from prep import *
q=ref.loc[target].copy()
q['external']=q.drop(columns=['Candidate','Mac','OtherSPP1']).max(axis=1)
q['ratio']=q.Candidate/q.external
q['retain']=(q.ratio>=2)&(q.Candidate>=1.5*q[['Mac','OtherSPP1']].max(axis=1))
q.to_csv('filter.tsv',sep='\t')
genes['core']=list(q.index[q.retain])
print(genes['core'])
genes['minusPLIN2']=[g for g in genes['core'] if g!='PLIN2']
genes['minusFCGR2B']=[g for g in genes['core'] if g!='FCGR2B']
genes['SLC2A3']=['SLC2A3']
def calc(p):
 a=np.load(tmp/(p.name+'.npz'));n=a['n'];m=pd.DataFrame(a['fit'],columns=ref.columns);x=a['x'];xy=a['xy']
 assert set(genes['core'])<=set(a['g'])
 x=(x-x.mean(0))/np.maximum(.1,x.std(0))
 d=pd.DataFrame({k:x[:,np.isin(a['g'],v)].mean(1) for k,v in genes.items()})
 mac=m[['Mac','OtherSPP1','Candidate']].sum(1).values
 Z=np.column_stack([np.ones(len(n)),np.log(n),m.drop(columns=['Mac','OtherSPP1','Candidate']),mac])
 def res(v,z=Z):return v-np.einsum('ij,j->i',z,np.linalg.lstsq(z,v,rcond=None)[0])
 D=cKDTree(xy).sparse_distance_matrix(cKDTree(xy),4.1,output_type='coo_matrix')
 def ring(lo,hi):
    k=(D.data>lo)&(D.data<=hi)
    return sp.csr_matrix((np.ones(k.sum()),(D.row[k],D.col[k])),shape=D.shape)
 W=ring(.5,1.1);F=ring(2.9,4.1)
 def avg(w,y,v):return w@(y*v)/np.maximum(w@v,1)
 epi=(m.Tumor.values>m.Tumor.median()).astype(float)
 h=res(d.hyp.values);y=avg(W,h,epi)
 keep=(W@epi>0)&(F@epi>0)&(mac>np.median(mac))
 score=avg(ring(-1,2.1),(d.epi-d.alveolar).values,np.ones(len(n)))
 lo,hi=np.quantile(score,[1/3,2/3])
 out={}
 def cor(u,v,k):return np.corrcoef(u[k],v[k])[0,1] if k.sum()>=30 and u[k].std()>1e-9 and v[k].std()>1e-9 else np.nan
 for key in ['SPP1','state','core','minusPLIN2','minusFCGR2B','SLC2A3']:
    z=np.column_stack([Z,d.hyp] if key=='SPP1' else [Z,d.hyp,d.SPP1,d.NR])
    u=res(d[key].values,z)
    for lab,k in [('all',keep),('epi',keep&(score>=hi)),('lung',keep&(score<=lo))]:
        out[key+'_'+lab]=cor(u,y,k)
    out[key+'_contrast']=out[key+'_epi']-out[key+'_lung']
    zz=np.column_stack([z,score,score**2,d.alveolar,d.epi,d.myeloid])
    out[key+'_adj']=cor(res(d[key].values,zz),res(y,zz),keep)
    out[key+'_farDiff']=out[key+'_all']-cor(u,avg(F,h,epi),keep)
 for key in ['ifn','mhc','hyp']:
    z=np.column_stack([Z,d['T'],d.myeloid,d.epi,d.alveolar,score])
    v=res(d.tex.values,z)
    u=res(d[key].values,z)
    out[key+'_tex']=cor(u,avg(W,v,np.ones(len(n))),epi.astype(bool))
 return out
rows=[]
for p in paths:
 patient,stage=p.name.split('_')[1:3] if p.is_dir() else (p.stem,'NSCLC')
 rows.append(dict(patient=patient,stage=stage.split('-')[0],**calc(p)))
a=pd.DataFrame(rows).groupby(['patient','stage']).mean()
a.to_csv(tmp/'donors.tsv',sep='\t')
lu=a.xs('LUAD',level=1);ns=a.xs('NSCLC',level=1)
for v,k in [(lu,'luad'),(ns,'visium')]:
 old=pd.read_table('../T411_20261213/'+k+'.tsv',index_col=0)
 for g in ['SPP1','state']:assert abs(v[g+'_all'].median()-old.loc[g+'_near','median'])<1e-6
b=a.loc[a.index.get_level_values(1).isin(['AAH','AIS'])].groupby(level=0).mean()
r=[];rng=np.random.default_rng(412)
for lab,v in [('NSCLC',ns),('LUAD',lu),('paired',lu-b)]:
 for key in v:
    x=v[key].dropna().values
    if len(x)<4:continue
    ci=np.quantile(np.median(rng.choice(x,(10000,len(x))),axis=1),[.025,.975])
    r.append([lab,key,len(x),sum(x>0),np.median(x),*ci,wilcoxon(x).pvalue if lab=='paired' else binomtest(sum(x>0),len(x)).pvalue])
f=pd.DataFrame(r,columns='group metric n positive median low high p'.split())
f['q']=false_discovery_control(f.p)
f.to_csv('results.tsv',sep='\t',index=False)
