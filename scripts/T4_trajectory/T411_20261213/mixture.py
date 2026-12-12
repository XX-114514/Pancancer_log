from pathlib import Path
import numpy as np,pandas as pd,scipy.sparse as sp,h5py,os
out=Path(__file__).resolve().parent
cache=Path('../T4_cache/t410_geo_cache')
sets={6:set('NDRG1,BNIP3,SLC2A1,P4HA1,VEGFA,ENO2,ADM,HILPDA,PGK1,BNIP3L,FAM162A,PLOD2,EGLN3,LDHA,MT1X,NRN1,DDIT4,DDIT3,ERO1A,ANGPTL4,IGFBP3,PFKP,INSIG2,NDUFA4L2,PDK1,CA9,AKAP12,C4ORF3,IGFBP5,GBE1,LGALS3,TMEM45A,WSB1,GPI,S100A10,SLC16A3,EPB41L4A-AS1,ALDOA,ANKRD37,CAV1,AK4,DNAJB9,ERRFI1,MT2A,SLC3A2,VIM,ENO1,PFKFB3,HK2,CA12'.split(','))}
from scipy.spatial import cKDTree
from scipy.stats import binomtest, wilcoxon, false_discovery_control
target='PLIN2 SLC2A3 SLAMF9 INHBA MXI1 RALA SH3BP5 FCGR2B ZNF395 SERPINE1 C15ORF48 NUPR1'.split()
genes={'state':target,'SPP1':['SPP1'],'lipid':'APOE TREM2 LPL CD9 GPNMB'.split(),'myeloid':'CD68 TYROBP LST1 CSF1R FCER1G C1QA C1QB AIF1'.split(),'epi':'EPCAM KRT8 KRT18 KRT19 KRT7'.split(),'stroma':'COL1A1 COL1A2 DCN FAP ACTA2'.split(),'vessel':'VWF PECAM1 EMCN'.split(),'T':'CD3D CD3E TRAC'.split(),'innate':'SLAMF9 FCGR2B C15ORF48'.split()}
genes['NR']='SPP1 SIGLEC12 RNASE1 PTGS2 OSM MT1H MT1G MT1E IL1R2 CXCL1 CCL8 CCL7'.split()
genes['hyp']=sorted(sets[6]-set(sum(genes.values(),[])))

from scipy.io import mmread
from scipy.stats import spearmanr
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
import gzip,sys
ref=pd.read_table(out/'reference.tsv',index_col=0)
exclude=set(sum(genes.values(),[]))|sets[6]
cols=[c for c in ref.index if c not in exclude and not c.startswith(('MT-','HLA-','RPL','RPS','IGK','IGH','IGL','KRT'))]
def nnls(R,X):
 # Weighted NNLS, projected iterations on small Gram matrix
 weights=1/np.sqrt(np.maximum(R.mean(1),.25))
 A=R*weights[:,None]
 norm=np.linalg.norm(A,axis=0)
 A/=np.maximum(norm,1e-8)
 B=np.asarray(X@(A*weights[:,None])) if sp.issparse(X) else np.einsum('ij,jk->ik',X,A*weights[:,None]);assert np.isfinite(B).all()
 gram=np.einsum('ij,ik->jk',A,A)
 L=np.linalg.eigvalsh(gram)[-1]
 y=np.zeros_like(B);old=y
 for i in range(120):
    a=np.maximum(0,y+(B-np.einsum('ij,kj->ik',y,gram))/L)
    y=a+(i/(i+3))*(a-old);old=a
 a/=np.maximum(norm,1e-8)
 return a/np.maximum(a.sum(1,keepdims=True),1e-8)
def load(path):
 if path.is_file():
    with h5py.File(path) as f:
        m=f['matrix'];X=sp.csr_matrix((m['data'][:],m['indices'][:],m['indptr'][:]),shape=tuple(m['shape'][:][::-1]))
        names=m['features']['name'].asstr()[:];bc=m['barcodes'].asstr()[:]
    b=pd.read_csv(cache/(path.name.split('_')[0]+'.csv'),index_col=0)
 else:
    names=pd.read_csv(path/'features.tsv.gz',sep='\t',header=None)[1].values
    bc=pd.read_csv(path/'barcodes.tsv.gz',header=None)[0].values
    X=mmread(str(path/'matrix.mtx.gz')).T.tocsr()
    if (path/'tissue_positions.csv').exists():b=pd.read_csv(path/'tissue_positions.csv',index_col=0)
    else:b=pd.read_csv(path/'tissue_positions_list.csv',header=None,index_col=0,names=['bc','in_tissue','array_row','array_col','px','py'])
 b=b.loc[bc];n=X.sum(1).A1
 ok=(n>=500)&(b.in_tissue.values==1)
 names=pd.Index(names)
 idx=(~names.duplicated())&names.isin(set(cols)|exclude)
 return X[ok][:,idx],names[idx],b[ok],n[ok]
def evaluate(path):
 X,names,b,n=load(path)
 assert len(n)>50
 xy=b[['array_row','array_col']].values*[np.sqrt(3)/2,.5]
 gs=names.intersection(cols)
 cp=sp.diags(1e4/n)@X
 fit=nnls(ref.loc[gs].values,cp[:,names.get_indexer(gs)])
 m=pd.DataFrame(fit,columns=ref.columns)
 tissue=m[['Candidate','Mac','OtherSPP1']].sum(1).values
 cp=cp.copy();cp.data=np.log1p(cp.data)
 def mat(g):
    return cp[:,names.isin(g)].toarray()
 def score(g):
    v=mat(g);assert v.shape[1]>0
    return ((v-v.mean(0))/np.maximum(.1,v.std(0))).mean(1)
 d=pd.DataFrame({k:score(g) for k,g in genes.items()})
 D=cKDTree(xy).sparse_distance_matrix(cKDTree(xy),4.1,output_type='coo_matrix')
 def ring(lo,hi):
    mask=(D.data>lo)&(D.data<=hi)
    return sp.csr_matrix((np.ones(mask.sum()),(D.row[mask],D.col[mask])),shape=D.shape)
 Z=np.column_stack([np.ones(len(n)),np.log(n),m.drop(columns=['Mac','Candidate','OtherSPP1']),tissue])
 def residual(y,z):
    return y-np.einsum('ij,j->i',z,np.linalg.lstsq(z,y,rcond=None)[0])
 h=residual(d.hyp.values,Z)
 epi=(m.Tumor.values>m.Tumor.median()).astype(float)
 def near(W):
    w=W@epi
    return W@(h*epi)/np.maximum(w,1),w>0
 y,ok=near(ring(.5,1.1));far,ok2=near(ring(2.9,4.1))
 common=ok&ok2;high=tissue>np.median(tissue)
 z=np.column_stack([Z,d.SPP1,d.NR,d.hyp])
 def cor(x,y,mask):
    return np.corrcoef(x[mask],y[mask])[0,1] if mask.sum()>=20 and x[mask].std()>1e-8 and y[mask].std()>1e-8 else np.nan
 result=dict(n=len(n),features=len(gs),stateGenes=len(names.intersection(target)),mac=tissue.mean(),tumor=m.Tumor.mean(),candidate=m.Candidate.mean(),other=m.OtherSPP1.mean(),fraction=m.Candidate.sum()/max(1e-8,tissue.sum()),epiR=spearmanr(m.Tumor,d.epi).statistic,macR=spearmanr(tissue,d.myeloid).statistic)
 for key in ['state','hyp','SPP1','NR']:result['mean_'+key]=mat(genes[key]).mean()
 for key,v in dict(fit=m.Candidate.values,otherFit=m.OtherSPP1.values,state=d.state.values,lipid=d.lipid.values,innate=d.innate.values,SPP1=d.SPP1.values).items():
    x=residual(v,z if key!='SPP1' else np.column_stack([Z,d.hyp]))
    a=cor(x,y,common&high)
    result[key+'_near']=a
    result[key+'_delta']=a-cor(x,far,common&high)
    result[key+'_specific']=a-cor(x,y,common&~high)
 result['fitVsOther']=result['fit_near']-result['otherFit_near']
 result['stateVsLipid']=result['state_near']-result['lipid_near']
 return result
def summarize(f):
 rows=[]
 for k in f:
    x=f[k].dropna()
    if len(x)<3:continue
    rows.append([k,len(x),(x>0).sum(),x.median(),binomtest((x>0).sum(),len(x)).pvalue if k.endswith(('near','delta','specific','Other','Lipid')) else np.nan])
 r=pd.DataFrame(rows,columns='measure n positive median p'.split());r['q']=np.nan;ok=r.p.notna();r.loc[ok,'q']=false_discovery_control(r.loc[ok,'p'])
 return r
if __name__=='__main__':
 rows=[]
 for p in sorted(cache.glob('*NSCLC*.h5')):
    rows.append(evaluate(p));print(p.name,rows[-1]['n'])
 f=pd.DataFrame(rows);f.to_csv(cache/'deconv_PRIVATE.tsv',sep='\t',index=False)
 t=summarize(f);print(t.round(4));t.to_csv(out/'visium.tsv',sep='\t',index=False)
