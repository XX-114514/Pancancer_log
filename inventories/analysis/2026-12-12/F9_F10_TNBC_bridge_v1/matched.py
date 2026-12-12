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
hyp='SLC2A1 ADM HK2 NDRG1 ENO2 PGK1 CA9 BNIP3 VEGFA P4HA1 LDHA PDK1 EGLN3 PFKFB3 ALDOA KDM3A'.split()
markers='ESM1 ACKR1 ANGPT2 SELP SELE ICAM1 VCAM1 IL1A IL1R1 CXCL8 CXCL1 IL6 IL11 WNT5A FAP COL11A1 CTHRC1 KDR TEK SELPLG CD8A CD8B'.split()
use=[g for g in hyp+markers if g in genes]
assert set(hyp)<=set(use)
print('absent',set(markers)-set(use))
X=csr_matrix(tuple(f['X'][key][:] for key in ['data','indices','indptr']),shape=(len(patient),len(genes)))
total=np.asarray(X.sum(1)).ravel().astype(float)
values=X[:,[genes.index(g) for g in use]].toarray().astype(float)
del X
results=[]
for pid in np.unique(patient):
    rows=np.where(patient==pid)[0]
    g=pd.DataFrame(values[rows],columns=use)
    depth=total[rows]
    loc=xy[rows]
    lab=pd.Series(labels[rows])
    ec=lab.str.startswith(('EC_','Endothelial')).values
    st=lab.isin(['Str_CAF_inflam','Str_CAF_matrix','Str_Fib_PI16']).values
    mal=(lab=='Malignant').values
    cd8=lab.str.startswith('CD8T_').values
    valid=lab.str.startswith(('EC_','Endothelial','Str_','Stromal','CD8T_','CD4T_','ILC_','T_NK','Mye_','Myeloid','Malignant','B_','Plasma')).values
    ec &= ~lab.isin(['EC_lymphatic','EC_arterial']).values
    tip=ec&(g.ESM1.values>=3)&(g.ACKR1.values==0)
    vein=ec&(g.ACKR1.values>0)&(g.ESM1.values==0)
    other=ec&(g.ACKR1.values==0)&(g.ESM1.values==0)
    def count_score(names):
        return g[[n for n in names if n in use]].sum(axis=1).values
    def local(mask,num,den,centers,radius):
        tree=cKDTree(loc[mask])
        lists=tree.query_ball_point(centers,radius)
        idx=np.flatnonzero(mask)
        return np.array([[num[idx[k]].sum(),den[idx[k]].sum()] for k in lists])
    one=np.ones(len(lab))
    channels={'hypoxia':(mal,count_score(hyp),depth),'hyp_noVEGFA':(mal,count_score([h for h in hyp if h!='VEGFA']),depth),
              'iCAF':(st,count_score(['CXCL1','CXCL8','IL6','IL11']),depth),
              'matrixCAF':(st,count_score(['COL11A1','CTHRC1','FAP']),depth),
              'CD8':(valid,cd8.astype(float),one),'fib':(valid,st.astype(float),one),
              'CD8A_T':(valid,(lab.str.startswith(('CD8T_','CD4T_','T_NK','ILC_')).values&(g.CD8A.values>0)).astype(float),one)}
    channels.update({'inflam_fraction':(st,(lab=='Str_CAF_inflam').values,one),
                     'matrix_fraction':(st,(lab=='Str_CAF_matrix').values,one),
                     'mal_VEGFA':(mal,g.VEGFA.values,depth),
                     'fib_WNT5A':(st,g.WNT5A.values,depth)})
    ec_idx=np.flatnonzero(ec)
    def density(mask):
        out=np.zeros(len(loc))
        out[ec_idx]=cKDTree(loc[mask]).query_ball_point(loc[ec_idx],100,return_length=True)
        return out
    vessel=density(ec)
    fraction=density(mal)/np.maximum(density(np.ones(len(loc),bool)),1)
    for name,a,b in [('tip',tip,other),('vein',vein,other),('tip_vs_vein',tip,vein),('ANGPT2_in_tip',tip&(g.ANGPT2.values>0),tip&(g.ANGPT2.values==0)),('ANGPT2_in_other',other&(g.ANGPT2.values>0),other&(g.ANGPT2.values==0))]:
        if min(a.sum(),b.sum())<15: continue
        ia,ib=np.flatnonzero(a),np.flatnonzero(b)
        pairs=cKDTree(loc[ia]).sparse_distance_matrix(cKDTree(loc[ib]),200,output_type='coo_matrix')
        left,right=ia[pairs.row],ib[pairs.col]
        diff=np.abs(np.log1p(depth[left])-np.log1p(depth[right]))
        diff += np.abs(fraction[left]-fraction[right])
        diff += .3*np.abs(np.log1p(vessel[left])-np.log1p(vessel[right]))
        chosen=[]
        used=set()
        for k in np.argsort(pairs.data+100*diff):
            i,j=left[k],right[k]
            if diff[k]>.65 or abs(fraction[i]-fraction[j])>.15 or abs(np.log1p(vessel[i])-np.log1p(vessel[j]))>.69 or abs(np.log1p(depth[i])-np.log1p(depth[j]))>.405 or i in used or j in used: continue
            used.update([i,j])
            chosen.append((i,j))
        if len(chosen)<15: continue
        ij=np.array(chosen).T
        def record(metric,rad,counts,threshold):
            if counts[:,1].min()<threshold or counts[:,0].sum()==0: return
            rates=(counts[:,0]+.5)/(counts[:,1]+1)
            results.append([pid,name,metric,rad,len(chosen),np.log2(rates[0]/rates[1])])
        for marker in ['SELP','SELE','ANGPT2','ICAM1','VCAM1','TEK','KDR']:
            if marker in use and not(name.startswith('ANG') and marker=='ANGPT2'):
                record(marker,0,np.column_stack([g[marker].values[ij].sum(1),depth[ij].sum(1)]),100)
        if name.startswith('ANG'): continue
        for radius in [50,100]:
            for metric,(mask,num,den) in channels.items():
                counts=local(mask,num,den,loc[ij.ravel()],radius).reshape(2,-1,2).sum(1)
                record(metric,radius,counts,50 if den is one else 300)
    print('processed',len(results),flush=True)
table=pd.DataFrame(results,columns=['patient','contrast','metric','radius','pairs','log2ratio'])
table.to_csv('matched_PRIVATE.tsv',sep='\t',index=False)
summary=[]
for key,t in table.groupby(['contrast','metric','radius']):
    if len(t)<6: continue
    v=t.log2ratio
    summary.append([*key,len(v),sum(v>0),2**v.median(),wilcoxon(v).pvalue])
res=pd.DataFrame(summary,columns=['contrast','metric','radius','n','higher','median_fold','p'])
res['q']=multipletests(res.p,method='fdr_bh')[1]
res.round(6).to_csv('matched.tsv',sep='\t',index=False)
print('DONE',len(res))
