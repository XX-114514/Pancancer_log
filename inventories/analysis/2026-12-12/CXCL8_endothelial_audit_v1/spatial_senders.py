from pathlib import Path
import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.spatial import cKDTree
from scipy.stats import wilcoxon
from statsmodels.stats.multitest import multipletests

f=h5py.File('../../data_expansion_20260909/processed/GSE348499/GSE348499_TNBC_Xenium5K.raw_spatial.h5ad','r')
def col(k):
    obj=f['obs'][k]
    if isinstance(obj,h5py.Group):
        return obj['categories'][:].astype(str)[obj['codes'][:]]
    return obj[:]
genes=list(f['var'][f['var'].attrs['_index']][:].astype(str))
patient=col('patient_key').astype(str)
xy=np.column_stack([col('x_centroid'),col('y_centroid')]).astype(float)
pred=pd.read_pickle('../20261209_spatial_tierB_TNBC_pilot_v1/annot/cells_pred_PRIVATE.pkl').set_index('cell')
assert np.array_equal(pred.index.values,col(f['obs'].attrs['_index']).astype(str))
labels=pred.pred.astype(str).values
print(pd.Series(labels).value_counts().to_dict(),flush=True)
panel='CXCL8 CXCR2 VEGFA KDR PGF FLT1 PECAM1 VWF CDH5 CLDN5 ESAM PTPRC TYROBP LST1 FCER1G S100A8 S100A9 CD14 CSF3R FCGR3B ANGPT2 ESM1 DLL4 APLN'.split()
measured=[x for x in panel if x in genes]
Path('coverage2.txt').write_text('Measured: '+' '.join(measured)+'\nAbsent: '+' '.join(sorted(set(panel)-set(measured)))+'\n')
print(Path('coverage.txt').read_text())
X=csr_matrix(tuple(f['X'][key][:] for key in ['data','indices','indptr']),shape=(len(patient),len(genes)))
total=np.asarray(X.sum(1)).ravel().astype(float)
values=X[:,[genes.index(key) for key in measured]].toarray()
del X
rows=[]
for pid in np.unique(patient):
    ids=np.flatnonzero(patient==pid)
    a=pd.DataFrame(values[ids],columns=measured)
    lab=pd.Series(labels[ids])
    depth=total[ids]
    coords=xy[ids]
    def hits(keys):
        return (a[[k for k in keys.split() if k in a]].values>0).sum(1)
    ec=lab.str.startswith(('EC_','Endothelial')).values
    my=lab.str.startswith(('Mye_','Myeloid')).values
    clean=ec&(hits('PECAM1 VWF CDH5 CLDN5 ESAM')>=2)&(hits('PTPRC TYROBP LST1 FCER1G S100A8 S100A9 CD14 CSF3R FCGR3B')==0)
    for group,mask in [('EC',ec),('clean',clean),('myeloid',my),('malignant',(lab=='Malignant').values),('iCAF',(lab=='Str_CAF_inflam').values)]:
        for gene in panel[:6]:
            if gene in a:
                counts=a[gene].values[mask]
                rows.append([pid,group,gene,len(counts),sum(counts>0),sum(counts>=2),counts.sum()])
    for tag,(lig,rec,sender) in zip(['mal','ec','mal','str','icaf'],[('VEGFA','KDR',(lab=='Malignant').values),('PGF','FLT1',ec),('PGF','FLT1',(lab=='Malignant').values),('PGF','FLT1',lab.str.startswith('Str_').values),('CXCL8','CXCR2',(lab=='Str_CAF_inflam').values)]):
        if not {lig,rec}<=set(a.columns): continue
        left=np.flatnonzero(clean&(a[rec].values>0))
        right=np.flatnonzero(clean&(a[rec].values==0))
        if min(len(left),len(right))<10: continue
        edges=cKDTree(coords[left]).sparse_distance_matrix(cKDTree(coords[right]),200,output_type='coo_matrix')
        i,j=left[edges.row],right[edges.col]
        gap=np.abs(np.log1p(depth[i])-np.log1p(depth[j]))
        ok=(gap<.405)&(lab.values[i]==lab.values[j])
        seen=set()
        pairs=[]
        for k in np.argsort(edges.data+gap*100):
            if ok[k] and i[k] not in seen and j[k] not in seen:
                pairs.append((i[k],j[k]))
                seen.update(pairs[-1])
        if len(pairs)<10: continue
        idx=np.array(pairs).T
        tree=cKDTree(coords[sender])
        for radius in [50,100]:
            nearby=tree.query_ball_point(coords[idx.ravel()],radius)
            points=np.flatnonzero(sender)
            sums=[]
            for center,neighbors in zip(idx.ravel(),nearby):
                v=points[neighbors]
                v=v[v!=center]
                sums.append([a[lig].values[v].sum(),depth[v].sum()])
            ag=np.array(sums).reshape(2,-1,2).sum(1)
            if ag[:,1].min()<300: continue
            rates=(ag[:,0]+.5)/(ag[:,1]+1)
            delta=np.log2(rates[0]/rates[1]) if ag[:,0].sum() else 0
            rows.append([pid,'near'+str(radius),tag+'_'+lig+'_'+rec,len(pairs),delta,0,0])
df=pd.DataFrame(rows,columns='patient group gene n positive multi tx'.split())
df.to_csv('expanded_PRIVATE.tsv',sep='\t',index=False)
m=df.group.str.startswith('near')
t=df[~m].copy()
t['detected']=t.positive>0
t.groupby(['group','gene'])[['n','positive','multi','tx','detected']].sum().to_csv('xenium2.tsv',sep='\t')
results=[]
for key,part in df[m].groupby(['group','gene']):
    v=part.positive
    if len(v)>=6:
        results.append([*key,len(v),sum(v>0),2**v.median(),wilcoxon(v).pvalue if (v!=0).any() else 1])
out=pd.DataFrame(results,columns='radius pair n positive fold p'.split())
if len(out): out['q']=multipletests(out.p,method='fdr_bh')[1]
out.to_csv('expanded_neighborhood.tsv',sep='\t',index=False)
print(out,'DONE')
