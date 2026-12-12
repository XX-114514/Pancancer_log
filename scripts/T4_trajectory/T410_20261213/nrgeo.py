from pathlib import Path
import numpy as np,pandas as pd,scipy.sparse as sp,h5py,os
out=Path(__file__).resolve().parent
cache=Path(os.environ['GEO_DIR'])
sets={6:set('NDRG1,BNIP3,SLC2A1,P4HA1,VEGFA,ENO2,ADM,HILPDA,PGK1,BNIP3L,FAM162A,PLOD2,EGLN3,LDHA,MT1X,NRN1,DDIT4,DDIT3,ERO1A,ANGPTL4,IGFBP3,PFKP,INSIG2,NDUFA4L2,PDK1,CA9,AKAP12,C4ORF3,IGFBP5,GBE1,LGALS3,TMEM45A,WSB1,GPI,S100A10,SLC16A3,EPB41L4A-AS1,ALDOA,ANKRD37,CAV1,AK4,DNAJB9,ERRFI1,MT2A,SLC3A2,VIM,ENO1,PFKFB3,HK2,CA12'.split(','))}
from scipy.spatial import cKDTree
from scipy.stats import binomtest, wilcoxon, false_discovery_control
target='PLIN2 SLC2A3 SLAMF9 INHBA MXI1 RALA SH3BP5 FCGR2B ZNF395 SERPINE1 C15ORF48 NUPR1'.split()
genes={'state':target,'SPP1':['SPP1'],'lipid':'APOE TREM2 LPL CD9 GPNMB'.split(),'myeloid':'CD68 TYROBP LST1 CSF1R FCER1G C1QA C1QB AIF1'.split(),'epi':'EPCAM KRT8 KRT18 KRT19 KRT7'.split(),'stroma':'COL1A1 COL1A2 DCN FAP ACTA2'.split(),'vessel':'VWF PECAM1 EMCN'.split(),'T':'CD3D CD3E TRAC'.split(),'innate':'SLAMF9 FCGR2B C15ORF48'.split()}
genes['NR']='SPP1 SIGLEC12 RNASE1 PTGS2 OSM MT1H MT1G MT1E IL1R2 CXCL1 CCL8 CCL7'.split()
genes['hyp']=sorted(sets[6]-set(sum(genes.values(),[])))
rows=[];coverage=[]
manifest=pd.read_table(out/'manifest.tsv')
for path in sorted(cache.glob('*NSCLC*.h5')):
 if path.stat().st_size!=manifest.set_index('file').loc[path.name,'bytes']:continue
 gsm=path.name.split('_')[0]
 if not (cache/f'{gsm}.csv').exists():continue
 with h5py.File(path) as file:
    m=file['matrix'];a=sp.csr_matrix((m['data'][:],m['indices'][:],m['indptr'][:]),shape=tuple(m['shape'][:][::-1]))
    names=pd.Index(m['features']['name'].asstr()[:]);bar=m['barcodes'].asstr()[:]
 b=pd.read_csv(cache/f'{gsm}.csv',index_col=0).loc[bar];n=a.sum(1).A1
 keep=(n>=500)&(b.in_tissue.values==1)
 if keep.sum()<100:print('skip',gsm,keep.sum());continue
 a=a[keep].copy();b=b[keep];n=n[keep]
 a=(sp.diags(10000/n)@a).tocsr();a.data=np.log1p(a.data)
 def score(v):
    ix=names.isin(v)
    mat=a[:,ix].toarray().astype(float)
    return ((mat-mat.mean(0))/np.maximum(.1,mat.std(0))).mean(1)
 d=pd.DataFrame({k:score(v) for k,v in genes.items()})
 coverage.append([gsm,a.shape[0],a.shape[1],*[len(set(names)&set(v)) for v in genes.values()]])
 xy=b[['array_row','array_col']].values*[np.sqrt(3)/2,.5]
 dist=cKDTree(xy).sparse_distance_matrix(cKDTree(xy),4.1,output_type='coo_matrix')
 def ring(lo,hi):
    m=(dist.data>lo)&(dist.data<=hi)
    W=sp.csr_matrix((np.ones(m.sum()),(dist.row[m],dist.col[m])),shape=dist.shape)
    return W
 z=np.column_stack([np.ones(len(d)),np.log1p(n),d[['myeloid','epi','stroma','vessel','T']]])
 def resid(y,Z=z):
    r=y-np.einsum('ij,j->i',Z,np.linalg.lstsq(Z,y,rcond=None)[0]);assert np.isfinite(r).all();return r
 hyp=resid(d.hyp.values)
 def get(x,y,mask):
    return np.corrcoef(x[mask],y[mask])[0,1] if mask.sum()>=30 and np.std(x[mask])*np.std(y[mask])>0 else np.nan
 zs=np.column_stack([z,d.SPP1,d.hyp,d.NR])
 for key in ['state','SPP1','lipid','innate']:
    x=resid(d[key].values,np.column_stack([z,d.hyp]) if key=='SPP1' else zs)
    vals={}
    for name,W in [('near',ring(.5,1.1)),('outer',ring(2.9,4.1))]:
        w=W@(d.epi.values>d.epi.median()).astype(float)
        y=(W@(hyp*(d.epi.values>d.epi.median())))/np.maximum(w,1)
        vals[name]=(y,w>=1)
    y,ok=vals['near'];outer,ok2=vals['outer']
    high=d.myeloid.values>d.myeloid.median()
    same=high&ok&ok2
    r=get(x,y,same);far=get(x,outer,same)
    low=get(x,y,~high&ok&ok2)
    rows.append([gsm,key,same.sum(),r,far,r-far,low,r-low,get(x,hyp,high),get(x,y,same&(d.SPP1.values>0))])
 print(gsm,a.shape[0],a.shape[1])
assert len(coverage)==16
f=pd.DataFrame(rows,columns='gsm readout spots near outer delta low specific same positiveSPP1'.split())
f.to_csv(cache/'nr_PRIVATE.tsv',sep='\t',index=False)
pd.DataFrame(coverage,columns=['accession','spots','genes',*genes]).to_csv(out/'nrcoverage.tsv',sep='\t',index=False)
res=[]
for key,g in f.groupby('readout'):
 for k in f.columns[3:]:
    x=g[k].dropna()
    if len(x)>1:res.append([key,k,len(x),(x>0).sum(),x.median(),binomtest((x>0).sum(),len(x)).pvalue,wilcoxon(x).pvalue])
t=pd.DataFrame(res,columns='readout contrast n pos median signP signedRankP'.split())
t['q']=false_discovery_control(t.signP);print(t.round(4).to_string(index=False));t.to_csv(out/'nrgeo.tsv',sep='\t',index=False)
