from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
root = Path('../20261208_integration_v2_MOFAcell_malignant_view_v1')
sys.path.insert(0, str(root/'scripts'))
import mofacell_lib as ml
pb = root/'pseudobulk'
groups = pd.read_table(pb/'groups.tsv', dtype={'unit_id':str,'patient_id':str})
genes = np.loadtxt(pb/'genes.txt', dtype=str)
sums = np.load(pb/'sums_decontx.npy').astype(float)
prep = ml.prepare_views(sums,groups,genes,sample_key='unit_id',min_cells=20,center=True)
w = pd.read_table(root/'results/main/weights_malignant.tsv.gz',index_col=0).F9
assert list(w.index)==list(prep['features']['malignant'])
score = prep['Y']['malignant'] @ w.values / (w @ w)
tme = pd.read_table('../20261207_tme_v1_MOFAcell_pilot_claude_v1/results/main/samples.tsv',dtype={'sample':str})
meta = prep['samples'].copy()
meta['projection'] = score
mal = groups[groups.view=='malignant'].set_index('unit_id')
meta['patient'] = meta['sample'].map(mal.patient_id)
data = meta.merge(tme[['sample','source','F6','F10']],on=['sample','source'],validate='1:1')
rng = np.random.default_rng(20261212)
def test(d,x,y):
    d=d.dropna(subset=[x,y,'source'])
    d=d[d.groupby('source').source.transform('size')>=5]
    a=d[[x,y]]-d.groupby('source')[[x,y]].transform('mean')
    i,j=a.values.T
    parts=np.array([[i[g]@j[g],i[g]@i[g],j[g]@j[g]] for g in d.groupby('source').indices.values()])
    def corr(v):
        return v[...,0]/np.sqrt(v[...,1]*v[...,2])
    boot=rng.multinomial(len(parts),np.ones(len(parts))/len(parts),5000)@parts
    loo=corr(parts.sum(0)-parts)
    return [len(d),len(parts),sum(parts[:,0]>0),corr(parts.sum(0)),*np.quantile(corr(boot),[.025,.975]),loo.min(),loo.max()]
rows=[]
for n in [20,50,200]:
    d=data[data.n_cells_malignant>=n].dropna(subset=['projection','F10','F6']).copy()
    for level in ['unit','patient']:
        if level=='patient':
            d=d.dropna(subset=['patient']).groupby(['source','patient'],as_index=False)[['projection','F10','F6']].mean()
        d=d[d.groupby('source').source.transform('size')>=5].copy()
        rows.append([n,level,'raw',*test(d,'projection','F10')])
        for col in ['projection','F10','F6']:
            d[col]-=d.groupby('source')[col].transform('mean')
        for col in ['projection','F10']:
            d[col]-=d.F6*(d[col]@d.F6)/(d.F6@d.F6)
        rows.append([n,level,'F6adjusted',*test(d,'projection','F10')])
def save(rows,fields,name):
    table=pd.DataFrame(rows,columns=(fields+' n sources positive r lo hi loo_min loo_max').split())
    table.round(5).to_csv(name+'.tsv',sep='\t',index=False)
    print(table.round(3).to_string(index=False))
save(rows,'threshold level adjustment','bridge')
pairs = [('malignant','IL1A','stromal','IL1R1'),('malignant','VEGFA','endothelial','KDR'),('stromal','VEGFA','endothelial','KDR'),('stromal','CXCL8','endothelial','CXCR2'),('stromal','WNT5A','endothelial','ROR2'),('stromal','IL11','malignant','IL11RA'),('endothelial','ANGPT2','endothelial','TEK'),('endothelial','SELP','T_NK','SELPLG'),('endothelial','PGF','endothelial','FLT1'),('myeloid','SPP1','stromal','CD44')]
rows=[]
for sender,lig,receiver,rec in pairs:
    d=data[['sample','source','F10']].set_index('sample').copy()
    for view,gene in [(sender,lig),(receiver,rec)]:
        mask=(groups.view==view)&(groups.n_cells>=20)
        k=np.flatnonzero(genes==gene)
        if len(k)!=1:
            print('unavailable',gene)
            break
        values=np.log1p(1e6*sums[mask,k[0]]/sums[mask].sum(1))
        d[gene]=pd.Series(values,index=groups.unit_id[mask])
    else:
        d=d.dropna()
        if min((d[lig]>0).mean(),(d[rec]>0).mean())<.1:
            print('low coverage',lig,rec)
            continue
        for x,y in [(lig,rec),(lig,'F10'),(rec,'F10')]:
            rows.append([sender,lig,receiver,rec,x,y,*test(d,x,y)])
save(rows,'sender ligand receiver receptor x y','axis')
print('DONE')
