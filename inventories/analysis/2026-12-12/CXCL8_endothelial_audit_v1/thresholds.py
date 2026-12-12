from pathlib import Path
import numpy as np
import pandas as pd
meta=pd.read_pickle('meta_PRIVATE.pkl')
panel=Path('panel.txt').read_text().split()
X=pd.DataFrame(np.load('decontx_PRIVATE.npy',mmap_mode='r'),columns=panel+['depth'])
R=np.load('counts_PRIVATE.npy',mmap_mode='r')
def hits(names):
    return (X[names.split()]>=1).sum(axis=1).values
ec=(meta.class8=='Endothelial').values
immune=hits('PTPRC LST1 TYROBP FCER1G S100A8 S100A9 FCGR3B CSF3R CD14')
st=(meta.class8=='Stromal').values&(immune==0)&(hits('DCN COL1A1 PDGFRA')>0)
a=st&(hits('IL6 IL11 CXCL1')>0)
v=ec&(hits('VWF PECAM1 EMCN CLDN5 ESAM CDH5')>=2)&(immune==0)
rows=[]
for gate,mask in [('EC',ec),('immune',ec&(immune>0)),('clean',v),('strict',v&(meta.decontX_contamination.values<=.1))]:
    for gene in ['CXCR2','KDR','FLT1']:
        before=R[mask,panel.index(gene)]
        after=X[gene].values[mask]
        rows.append([gate,gene,mask.sum(),sum(before>0),sum(after>0),sum(after>=.5),sum(after>=1),sum(after>=1.5),sum(after>=2)])
pd.DataFrame(rows,columns='gate gene n raw any half one one_half two'.split()).to_csv('thresholds.tsv',sep='\t',index=False)
print('DONE')
