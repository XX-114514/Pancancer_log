"""Matrix, segmentation and author polygon alignment. No cross-sample neighbours."""
import os,time,json,sys
from pathlib import Path
import pandas as pd,numpy as np,h5py,scipy.sparse as sp
from shapely import Polygon,contains_xy,make_valid
root=Path(os.getenv('T417_CACHE','cache'))
out=root/'subset';out.mkdir(exist_ok=True)
samples=pd.read_csv('samples.csv')
genes='CD3D CD3E CD4 CD8A CD8B CD2 CD247 CD40LG CXCL13 FOXP3 CXCR5 TCF7 LAG3 PDCD1 HAVCR2 ENTPD1 ITGAE TOX IL2RA CTLA4 EPCAM CD74 CD68 PTPRC CXCL9 CXCL10 MS4A1 CD79A CD19 CD163 CD14 CD1C CD83 CCR7 CD38'.split()
def extract(r):
 p=root/'xenium'/r.slide/r.region
 f=p/'cell_feature_matrix.h5';g=p/'cells.csv.gz'
 alt=p/'cell_feature_matrix'
 if not g.exists() or not (f.exists() or (alt/'matrix.mtx.gz').exists()):return False
 c=pd.read_csv(g,usecols=['cell_id','x_centroid','y_centroid','transcript_counts','control_codeword_counts']).set_index('cell_id')
 assert c.index.is_unique
 if not f.exists():
    from scipy.io import mmread
    X=mmread(str(alt/'matrix.mtx.gz')).T.tocsr()
    idx=pd.Index(pd.read_csv(alt/'barcodes.tsv.gz',header=None)[0])
    names=pd.read_csv(alt/'features.tsv.gz',sep='\t',header=None)
    assert idx.is_unique and len(c)==len(idx) and idx.isin(c.index).all()
    c=c.loc[idx]
    assert np.array_equal(X[:,names[2].values=='Gene Expression'].sum(1).A1,c.transcript_counts.values)
    ix=pd.Index(names[1]).get_indexer(genes);assert min(ix)>=0
    c[genes]=X[:,ix].toarray().astype('int16')
 else:
  with h5py.File(f) as h:
    m=h['matrix'];idx=pd.Index(m['barcodes'].asstr()[:])
    assert idx.is_unique and len(c)==len(idx) and idx.isin(c.index).all()
    c=c.loc[idx]; names=pd.Index(m['features/name'].asstr()[:]);ix=names.get_indexer(genes);assert min(ix)>=0,names
    X=sp.csr_matrix((m['data'][:],m['indices'][:],m['indptr'][:]),shape=tuple(m['shape'][:][::-1]))
    totals=X[:,m['features/feature_type'][:]==b'Gene Expression'].sum(1).A1
    assert np.array_equal(totals,c.transcript_counts.values)
    c[genes]=X[:,ix].toarray().astype('int16')
 c['sample']=''
 if r.sample_areas=='none':c['sample']=r.region
 else:
    polygons=pd.read_csv(p.parent/r.sample_areas,skiprows=2)
    for lab,b in polygons.groupby('Selection'):
        k=contains_xy(make_valid(Polygon(b[['X','Y']].values)),c.x_centroid.values,c.y_centroid.values)
        assert not (k&(c['sample']!='')).any()
        c.loc[k,'sample']=lab
 valid=(c.transcript_counts>=15)&(c.control_codeword_counts<2)&(c['sample']!='')
 print(r.region,len(c),int((c['sample']=='').sum()),valid.sum(),flush=True)
 c.loc[valid].to_pickle(out/(r.region+'.pkl'))
 return True
if __name__=='__main__':
 for i in range(120):
    for r in samples.itertuples():
        if not (out/(r.region+'.pkl')).exists():extract(r)
    if len(list(out.glob('*.pkl')))==19 or 'once' in sys.argv:break
    time.sleep(10)
