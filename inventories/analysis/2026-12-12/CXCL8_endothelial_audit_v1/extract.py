"""From a run directory, set ATLAS to the private atlas root."""
import os
from pathlib import Path
from multiprocessing import Pool
import numpy as np
import pandas as pd
import zarr
from anndata.io import read_elem
from scipy.sparse import csr_matrix

root=Path(os.environ['ATLAS'])
path=root/'zarr/integration_v2.zarr'
g=zarr.open(str(path),mode='r')
genes=pd.Index(read_elem(g['var']['_index']))
panel='CXCL8 CXCR2 VEGFA KDR PGF FLT1 PECAM1 VWF CLDN5 CDH5 EMCN ESAM PTPRC LST1 TYROBP FCER1G S100A8 S100A9 FCGR3B CSF3R CD14 EPCAM COL1A1 DCN PDGFRA IL6 CXCL1 IL11 ANGPT2 ESM1 DLL4 APLN PLVAP KLF2 ICAM1 VCAM1 SELE SELP EGR1 FOS JUN DUSP1 DUSP5 SPRY2 NFKBIA TNFAIP3 CXCL2 CXCL3 SOCS3'.split()
cols=genes.get_indexer(panel)
assert min(cols)>=0, np.array(panel)[cols<0]
def chunk(job):
    layer,start=job
    group=zarr.open(str(path),mode='r')['layers'][layer]
    ptr=group['indptr'][start:start+25001].astype('int64')
    span=slice(ptr[0],ptr[-1])
    mat=csr_matrix((group['data'][span],group['indices'][span],ptr-ptr[0]),shape=(len(ptr)-1,len(genes)))
    which=cols if layer=='decontx' else cols[:6]
    return np.column_stack([mat[:,which].toarray(),np.asarray(mat.sum(1)).ravel()]).astype('float32')

if __name__=='__main__':
    n=g['obs']['cell_id'].shape[0]
    print('start',n)
    for layer in ['decontx','counts']:
        dest=Path(layer+'_PRIVATE.npy')
        if dest.exists(): continue
        with Pool(6) as pool:
            blocks=[]
            for i,block in enumerate(pool.imap(chunk,[(layer,k) for k in range(0,n,25000)])):
                blocks.append(block)
                if i%40==0: print(layer,i)
        np.save(dest,np.vstack(blocks))
    obs=g['obs']
    df=pd.DataFrame({key:read_elem(obs[key]) for key in ['cell_id','source','unit_id','decontX_contamination']})
    labels=pd.read_table(root/'w2o_annotation_r4_covarnet_k15_20261115_v1/annotation/cell_labels_r4.tsv.gz',usecols=['cell_id','class8','name'],index_col='cell_id')
    assert labels.index.is_unique and df.cell_id.is_unique
    df=df.join(labels,on='cell_id')
    mal=pd.read_table('../20261209_integration_v2_tumor_covarnet_robustness_v1/outputs/scores/cells_PRIVATE.tsv.gz',usecols=['cell_id'])
    df.loc[df.cell_id.isin(mal.cell_id),['class8','name']]='malignant'
    print(df.class8.value_counts(dropna=False))
    print(df.name.value_counts().head(65).index.tolist())
    df.drop(columns='cell_id').to_pickle('meta_PRIVATE.pkl')
    Path('panel.txt').write_text(' '.join(panel))
    print('DONE')
