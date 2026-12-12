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
masks={'EC':ec,'EC_immune':ec&(immune>0),'EC_clean':clean,'EC_strict':strict,
       'EC_clean_highambient':clean&(cont>.1),'iCAF':icaf,'iCAF_clean':icaf&(immune==0)&(detected('COL1A1 DCN PDGFRA')>0)}
for key in group.unique():
    masks[str(key)]=group.eq(key).values
for key in label.unique():
    if str(key).startswith(('Str_','Endo_','Mye_')):
        masks['node_'+str(key)]=label.eq(key).values
totals=d[panel[:6]].sum()
rows=[]
for key,mask in masks.items():
    if not mask.any(): continue
    for gene in panel[:6]:
        a=raw[gene].values[mask]
        b=d[gene].values[mask]
        rows.append([key,gene,int(mask.sum()),np.sum(a>=1),np.sum(b>=1),np.sum(b>=2),a.sum(),b.sum(),
                     b.sum()/max(1,totals[gene]),np.unique(source_values[mask][b>=1]).size,
                     np.unique(source_values[mask][b>=2]).size])
tab=pd.DataFrame(rows,columns='group gene cells raw_pos corrected_pos multi raw_sum corrected_sum fraction sources multi_sources'.split())
tab.to_csv('verified_detection.tsv',sep='\t',index=False)
print(tab.query("group in ['EC','EC_clean','EC_strict','iCAF']").to_string(index=False))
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
    for lig,rec,send in [('CXCL8','CXCR2',icaf),('VEGFA','KDR',group.eq('malignant').values),('PGF','FLT1',clean)]:
        x=bulk(send,10)[lig].rename('ligand')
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
res.to_csv('verified_pathways.tsv',sep='\t',index=False)
print(res.round(4).to_string(index=False))
# Source-balanced ligand shares and background sensitivity.
scope=[]
for key in ['iCAF','iCAF_clean','malignant','EC_clean']:
    mask=masks[key]
    for gene in ['CXCL8','VEGFA','PGF']:
        counts=d[gene].groupby(source).sum()
        n=source[mask].value_counts()
        shared=n[n>=50].index.intersection(counts[counts>=20].index)
        fractions=d.loc[mask,gene].groupby(source[mask]).sum().loc[shared]/counts.loc[shared]
        scope.append([key,gene,len(shared),fractions.median(),sum(fractions>.5)])
pd.DataFrame(scope,columns='sender gene sources median_share majority'.split()).to_csv('verified_shares.tsv',sep='\t',index=False)
# Ambient proxy: compare observed counts to expected contamination from the
# full unit pool, estimated from the same cells, not measured empty droplets.
rows=[]
for gene in ['CXCR2','KDR','FLT1']:
    umi=raw[gene]
    unit=meta.unit_id
    pool=umi.groupby(unit,observed=True).transform('sum')/raw.depth.groupby(unit,observed=True).transform('sum').clip(lower=1)
    expected=raw.depth*pool*cont
    for key in ['EC','EC_clean','EC_strict']:
        ok=masks[key]&np.isfinite(expected.values)
        rows.append([key,gene,ok.sum(),umi[ok].sum(),d[gene][ok].sum(),expected[ok].sum(),
                     np.sum(ok&(d[gene].values>=1)&(raw[gene].values>=2))])
pd.DataFrame(rows,columns='gate receptor n raw corrected ambient_proxy retained_raw_multi'.split()).to_csv('verified_ambient.tsv',sep='\t',index=False)

print('DONE')
