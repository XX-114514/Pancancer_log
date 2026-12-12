from mixture import *
import mixture
base=Path('../T4_cache/t411_lung')
paths=sorted(cache.glob('*NSCLC*.h5'))+sorted(p.parent for p in base.glob('*/ok'))
tmp=Path('../T4_cache/t412');tmp.mkdir(exist_ok=True)
genes['alveolar']='SFTPA1 SFTPA2 SFTPB SFTPC AGER AQP5 SCGB1A1'.split()
genes['ifn']='ISG15 IFIT1 IFIT2 IFIT3 MX1 OAS1 STAT1'.split()
genes['mhc']='HLA-DRA HLA-DRB1 HLA-DPA1 HLA-DPB1 CD74'.split()
genes['tex']='PDCD1 HAVCR2 LAG3 TIGIT TOX'.split()
mixture.exclude=exclude|set(sum(genes.values(),[]))
def prep(p):
 f=tmp/(p.name+'.npz')
 if f.exists():return
 X,names,b,n=load(p)
 gs=names.intersection(cols)
 cp=sp.diags(1e4/n)@X
 fit=nnls(ref.loc[gs].values,cp[:,names.get_indexer(gs)])
 sel=names.isin(mixture.exclude)
 np.savez(f,n=n,xy=b[['array_row','array_col']].values*[np.sqrt(3)/2,.5],bc=b.index.to_numpy(str),fit=fit,x=np.log1p(cp[:,sel].toarray()),g=names[sel].to_numpy(str))
 print(p.name,flush=True)
if __name__=='__main__':
 from concurrent.futures import ThreadPoolExecutor
 with ThreadPoolExecutor(3) as pool:list(pool.map(prep,paths))
