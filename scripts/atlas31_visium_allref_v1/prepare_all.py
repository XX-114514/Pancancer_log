"""All-source fine reference (A3). Reuses label and count readers of the A2 prepare.py; no holdout, no simulation. usage: prepare_all.py ROOT RUN PREREG_DIR OLD_RUN"""
import sys,json,zlib,shutil,hashlib
from pathlib import Path
OLD=Path(sys.argv[4]).resolve();sys.argv=sys.argv[:4];sys.path.insert(0,str(OLD/'scripts'))
import prepare as q
import numpy as np,pandas as pd,scipy.sparse as sp,multiprocessing as mp
O=q.O;I=O/'inputs';sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
if __name__=='__main__':
    A=q.labels();assert A.source.nunique()==65
    for f in ['common_genes.txt','slice_jobs_PRIVATE.json']+[f'genes_P{p}.txt' for p in range(1,5)]: shutil.copy2(OLD/'inputs'/f,I/f);assert sha(I/f)==sha(OLD/'inputs'/f)
    q.COMMON=(I/'common_genes.txt').read_text().split()
    z=[pd.DataFrame({'row':q.rr(d,np.random.default_rng([q.SEED,0,zlib.crc32(l.encode())])),'label':l}) for l,d in A.groupby('label')]
    ref=pd.concat(z,ignore_index=True).merge(A[['row','source']],on='row');assert ref.row.is_unique and ref.label.nunique()==141 and set(q.NODES)<=set(ref.label)
    c=A.groupby('label').size().to_frame('available');c['available_sources']=A.groupby('label').source.nunique();c['used']=ref.groupby('label').size();c['used_sources']=ref.groupby('label').source.nunique();assert (c.used==c.available.clip(upper=1000)).all();c.to_csv(I/'reference_counts.tsv',sep='\t')
    q.NEED=np.sort(ref.row.values);units=sorted(A.unit[A.row.isin(ref.row)].unique())
    with mp.get_context('fork').Pool(12) as w: X=[x for x in w.imap_unordered(q.pull,units,chunksize=4) if x is not None]
    rows=np.concatenate([x[0] for x in X]);M=sp.vstack([x[1] for x in X]).tocsr();o=np.argsort(rows);rows=rows[o];M=M[o];assert np.array_equal(rows,q.NEED)
    a=np.load(OLD/'inputs/cells_rows_PRIVATE.npy');k=np.intersect1d(rows,a)[::50];B=sp.load_npz(OLD/'inputs/cells_PRIVATE.npz');assert len(k)>100 and (M[np.searchsorted(rows,k)]!=B[np.searchsorted(a,k)]).nnz==0
    sp.save_npz(I/'cells_PRIVATE.npz',M,compressed=False);np.save(I/'cells_rows_PRIVATE.npy',rows);ref.to_csv(I/'ref_fine_PRIVATE.tsv',sep='\t',index=False)
    json.dump(dict(status='PASS',cells=len(ref),labels=int(ref.label.nunique()),sources=int(ref.source.nunique()),below_1000=int((c.used<1000).sum()),counts_checked_vs_A2=len(k),genes_sha={p:sha(I/f'genes_{p}.txt') for p in('P1','P2','P3','P4')}),open(I/'complete.json','w'),indent=1);print(open(I/'complete.json').read())
