"""Extension to all distinct sections (A4). Keeps the A3 reference cells; adds UCEC malignant cells for the one UCEC section and two gene panels. Run from the v3.1 root. usage: prepare_full.py ROOT RUN A2_SCRIPTS A2_RUN A3_RUN"""
import sys,json,zlib,hashlib,glob,os
from pathlib import Path
OLD,A3=Path(sys.argv[4]).resolve(),Path(sys.argv[5]).resolve();sys.argv=sys.argv[:4];sys.path.insert(0,str(OLD/'scripts'))
import prepare as q
import numpy as np,pandas as pd,scipy.sparse as sp,h5py,multiprocessing as mp
from anndata.io import read_elem
O=q.O;I=O/'inputs';S5=q.S5;CAN={'GSE175540':'CCRCC','GSE273952':'CCRCC','GSE301720':'HNSC','GSE326101':'COADREAD','GSE238264':'HCC'};NYU={'BRCA':'BRCA','GIST':'GIST','LIHC':'HCC','OVCA':'HGSOC','PDAC':'PAAD','UCEC':'UCEC'}
if __name__=='__main__':
    T=pd.read_table(A3/'logs/inv76.tsv');T=T[~T.gsm.isin(['GSM6177624','GSM6177625'])].copy();assert len(T)==76 and T.gsm.is_unique and T.integer.all() and T.counts.all()
    d=pd.read_table(A3/'logs/dup76.tsv');d=d[d.identical==1];assert len(d)==11;done={x['gsm'] for x in json.loads((A3/'inputs/slice_jobs_PRIVATE.json').read_text())};twin={}
    for r in d.itertuples(): k,x=(r.b,r.a) if r.b in done else (r.a,r.b);twin[x]=k
    assert len(twin)==11 and not set(twin)&done
    T['cancer']=[NYU[f.split('_')[2][:4]] if g=='GSE203612' else CAN[g] for g,f in zip(T.gse,T.file)];T['duplicate_of']=T.gsm.map(twin).fillna('')
    T['stage']=np.where(T.gsm.isin(done),'A3',np.where(T.gsm.isin(list(twin)),'DUPLICATE','A4'));assert T.stage.value_counts().to_dict()=={'A4':57,'DUPLICATE':11,'A3':8}
    PAN={'0d1e07600d':'P1','b2c5588204':'P2','fc7c2b5e1a':'P3','d24a247040':'P4','3a56f55fa2':'P5','fa605a023d':'P6'};T['pan']=T.panel.map(PAN);assert T.pan.notna().all();T.loc[T.cancer=='UCEC','pan']='P7'
    T['flag']=[';'.join(x for x,y in(('LOW_GENES',g<500),('FEW_SPOTS',s<500),('NO_MALIGNANT_REFERENCE',c=='GIST')) if y) for g,s,c in zip(T.genes,T.spots,T.cancer)];T.drop(columns=['file','in_tissue','zero','integer','counts','spatial']).to_csv(I/'sections76.tsv',sep='\t',index=False)
    ALL={os.path.basename(f).split('_')[0].split('.')[0]:f for z in ['spatial_expansion_20260903/processed','data_expansion_20260909/processed','gpu_transfer_20260903/spatial'] for f in glob.glob(f'{S5}/{z}/GSE*/*.h5ad')}
    COMMON=(A3/'inputs/common_genes.txt').read_text().split();res=q.b.atlas.ref.resolve;nm=q.b.atlas.ref.names;G={};jobs=[];cache={}
    new=T[T.stage=='A4'].copy();new['o']=(new.cancer=='CCRCC').astype(int);new=new.sort_values('o',kind='stable')
    for r in new.itertuples():
        f=ALL.get(r.gsm,str(q.QC))
        with h5py.File(f) as h: v=[str(x) for x in read_elem(h['var']).index]
        key=hashlib.sha256('\n'.join(v).encode()).hexdigest()
        if key not in cache:
            hit={}
            for k,g in enumerate(v):
                i=res(g)[0]
                if i: hit.setdefault(nm[i],[]).append((k,g))
            m={g:(x[0][0] if len(x)==1 else next((k for k,z in x if z==g),None)) for g,x in hit.items()};gl=[g for g in COMMON if m.get(g) is not None];cache[key]=(gl,[m[g] for g in gl])
        gl,col=cache[key];assert G.setdefault(r.pan,gl)==gl;jobs.append(dict(gsm=r.gsm,panel=r.pan,cancer=r.cancer,path=f,n_spots=int(r.spots),columns=col))
    for p in('P1','P2','P3','P4'): assert p not in G or G[p]==(A3/f'inputs/genes_{p}.txt').read_text().split(),p
    assert G['P7']==(A3/'inputs/genes_P1.txt').read_text().split()
    for p,g in G.items(): (I/f'genes_{p}.txt').write_text('\n'.join(g)+'\n')
    (I/'common_genes.txt').write_text('\n'.join(COMMON)+'\n');(I/'slice_jobs_PRIVATE.json').write_text(json.dumps(jobs));(I/'queue.txt').write_text(''.join(f"section {j['gsm']} {'fineU' if j['panel']=='P7' else 'fine'}\n" for j in jobs))
    ref=pd.read_table(A3/'inputs/ref_fine_PRIVATE.tsv');q.CAN=['UCEC'];A=q.labels();u=A[A.label=='Malignant_UCEC'];assert len(u)>=1000
    ru=pd.DataFrame({'row':q.rr(u,np.random.default_rng([q.SEED,0,zlib.crc32(b'Malignant_UCEC')])),'label':'Malignant_UCEC'}).merge(u[['row','source']],on='row');assert len(ru)==1000 and not ru.row.isin(ref.row).any()
    ref.to_csv(I/'ref_fine_PRIVATE.tsv',sep='\t',index=False);pd.concat([ref,ru],ignore_index=True).to_csv(I/'ref_fineU_PRIVATE.tsv',sep='\t',index=False)
    q.COMMON=COMMON;q.NEED=np.sort(ru.row.values)
    with mp.get_context('fork').Pool(8) as w: X=[x for x in w.imap_unordered(q.pull,sorted(u.unit[u.row.isin(ru.row)].unique())) if x is not None]
    rows=np.concatenate([np.load(A3/'inputs/cells_rows_PRIVATE.npy')]+[x[0] for x in X]);M=sp.vstack([sp.load_npz(A3/'inputs/cells_PRIVATE.npz')]+[x[1] for x in X]).tocsr();o=np.argsort(rows);assert np.array_equal(rows[o],np.sort(np.r_[ref.row.values,ru.row.values]));sp.save_npz(I/'cells_PRIVATE.npz',M[o],compressed=False);np.save(I/'cells_rows_PRIVATE.npy',rows[o])
    json.dump(dict(status='PASS',new_sections=len(jobs),distinct_sections=65,duplicates=11,genes={p:len(g) for p,g in sorted(G.items())},ucec_sources=int(ru.source.nunique())),open(I/'complete.json','w'),indent=1);print(open(I/'complete.json').read())
