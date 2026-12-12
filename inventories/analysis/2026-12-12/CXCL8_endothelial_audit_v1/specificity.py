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
for name,mask in [('inflammation_proxy',a),('remaining_stroma',st&~a),('strict_ec',v&(meta.decontX_contamination.values<=.1)),('clean_ec',v),('myeloid',meta.class8.eq('Myeloid').values)]:
    for gene in panel[:6]:
        idx=panel.index(gene)
        pos=mask&(X[gene].values>=1)
        multi=mask&(X[gene].values>=2)
        rows.append([name,gene,int(mask.sum()),int(pos.sum()),int(multi.sum()),meta.source[multi].nunique(),
                     X[gene][mask].sum()/X[gene].sum(),1e6*X[gene][mask].sum()/X.depth[mask].sum(),
                     int((pos&(immune>0)).sum()),int((pos&(R[:,idx]>=1)).sum())])
pd.DataFrame(rows,columns='gate gene n pos multi multi_sources share cpm immune_pos raw_supported'.split()).to_csv('specificity.tsv',sep='\t',index=False)
print('DONE')
