from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests

import time
for attempt in range(180):
    if Path('panel.txt').exists(): break
    time.sleep(5)
meta=pd.read_pickle('meta_PRIVATE.pkl')
panel=Path('panel.txt').read_text().split()
d=pd.DataFrame(np.load('decontx_PRIVATE.npy',mmap_mode='r'),columns=panel+['depth'])
raw=pd.DataFrame(np.load('counts_PRIVATE.npy',mmap_mode='r'),columns=panel[:6]+['depth'])
assert len(meta)==len(d)==len(raw) and meta.index.equals(d.index)
label=meta['name'].fillna('unknown')
group=meta.class8.fillna('unknown')
icaf=label.str.contains('CAF.*inflam',case=False).values
ec=group.eq('Endothelial').values
assert ec.sum()>10000 and icaf.sum()>1000
print('EC and iCAF',sum(ec),sum(icaf))
def detected(keys):
    return (d[keys.split()].values>=1).sum(1)
identity=detected('PECAM1 VWF CLDN5 CDH5 EMCN ESAM')
immune=detected('PTPRC LST1 TYROBP FCER1G S100A8 S100A9 FCGR3B CSF3R CD14')
cont=meta.decontX_contamination.to_numpy(float)
clean=ec&(identity>=2)&(immune==0)
strict=clean&(cont<=.1)
source=meta.source.astype(str)
source_values=source.to_numpy()
masks={'EC_clean':clean,'EC_strict':strict}
source=meta.source.astype(str)
signals={'sprout':'ANGPT2 ESM1 DLL4 APLN','MAPK':'EGR1 FOS JUN DUSP1 DUSP5 SPRY2','inflammation':'NFKBIA TNFAIP3 ICAM1 VCAM1 SELE SELP'}
def bulk(mask,minimum):
    t=d.loc[mask].copy()
    t['unit']=meta.unit_id[mask].astype(str)
    t['source']=source[mask]
    grouped=t.groupby(['source','unit'],observed=True)
    sums=grouped.sum()
    sums=sums[grouped.size()>=minimum]
    return np.log1p(sums.div(sums.depth,axis=0)*1e6)
rng=np.random.default_rng(20261212)
records=[]
for gate in ['EC_clean','EC_strict']:
    target=bulk(masks[gate],20)
    for lig,rec,send in [('CXCL8','CXCR2',icaf),('VEGFA','KDR',group.eq('malignant').values),('PGF','FLT1',clean),('PGF_mal','FLT1',group.eq('malignant').values),('PGF_str','FLT1',group.eq('Stromal').values)]:
        x=bulk(send,10)[lig.split('_')[0]].rename('ligand')
        frame=target.join(x,how='inner')
        frame=frame[frame.groupby(level=0).ligand.transform('size')>=5]
        for name,keys in dict(signals,receptor=rec).items():
            y=frame[keys.split()].mean(1)
            ab=pd.DataFrame({'x':frame.ligand,'y':y})
            ab-=ab.groupby(level=0).transform('mean')
            a,b=ab.values.T
            groups=list(ab.groupby(level=0).indices.values())
            scale=np.linalg.norm(a)*np.linalg.norm(b)
            if scale==0: continue
            observed=a@b/scale
            null=np.zeros(1999)
            for ix in groups:
                perm=rng.random((len(null),len(ix))).argsort(1)
                null+=b[ix][perm]@a[ix]
            p=(1+sum(abs(null/scale)>=abs(observed)-1e-10))/2000
            records.append([gate,lig,rec,name,len(ab),len(groups),sum(frame[rec]>0),observed,p])
res=pd.DataFrame(records,columns='gate ligand receptor endpoint units sources receptor_detected r p'.split())
res['q']=multipletests(res.p,method='fdr_bh')[1]
res.to_csv('expanded_pathways.tsv',sep='\t',index=False)
print('DONE')
