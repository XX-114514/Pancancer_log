"""Private QC and expression cache. No cross-time expression comparisons."""
import sys,gzip,h5py,json
import numpy as np
import pandas as pd
from scipy import sparse as sp

a,m,c=sys.argv[1:4]
h=h5py.File(a)
def cat(k):
    x=h['obs/'+k]
    if isinstance(x,h5py.Dataset): return x.asstr()[:]
    if k in ('treatment_group','treatment'): return np.where(x['codes'][:]<0,'unknown',x['categories'].asstr()[:][x['codes'][:]])
    assert x['codes'][:].min()>=0
    return x['categories'].asstr()[:][x['codes'][:]]

def build(name,d,genes,blocks):
    assert not d.isna().any().any()
    assert d.groupby(['patient','phase']).sample_id.nunique().max()==1
    assert d.groupby('patient').arm.nunique().max()==1
    groups,keys=pd.factorize(pd.MultiIndex.from_frame(d),sort=True)
    u=pd.DataFrame(keys.tolist(),columns=d.columns)
    n=np.bincount(groups)
    u['n']=n
    tab=u.pivot(index='patient',columns=['phase','lineage'],values='n').reindex(
        columns=pd.MultiIndex.from_product([['pre','post'],['8','4','M']])).fillna(0)
    low=tab.values.reshape(-1,2,3).min(1)
    good=low.min(1)>=20
    print(name,len(d),len(genes),len(tab),sum(low.min(1)>0),sum(good),
          (low>=20).sum(0),sum(low[:,:2].min(1)>=20),sum((low[:,:2].min(1)>=100)&good),
          sum(low.min(1)>=50),sum(low.min(1)>=100),flush=True)
    print(u[u.patient.isin(tab.index[good])].groupby('patient').batch.nunique().value_counts().to_dict(),flush=True)
    valid=~pd.Index(genes).duplicated(keep=False)
    programs=json.load(open('feature_contract.json'))['legacy_candidates_contract']['programs']
    print({k:sorted(set(v['genes'])-set(np.array(genes)[valid])) for k,v in programs.items() if k.startswith(('H1_CD8_terminal','H1_CD4','H2_Mye_CX','H5_shared_ISG'))},flush=True)
    E=np.zeros((len(n),len(genes)))
    D=np.zeros_like(E)
    depth=np.zeros(len(n))
    start=0
    for x in blocks:
        x=x.tocsr().astype(float)
        x.sum_duplicates()
        x.eliminate_zeros()
        assert (x.data>0).all() and (x.data==np.floor(x.data)).all()
        t=x.sum(1).A1
        stop=start+len(t)
        z=sp.csr_matrix((np.ones(len(t)),(groups[start:stop],np.arange(len(t)))),shape=(len(n),len(t)))
        depth+=z@t
        x.data=np.log1p(x.data*np.repeat(10000/np.maximum(t,1),np.diff(x.indptr)))
        E+=(z@x).toarray()
        x.data[:]=1
        D+=(z@x).toarray()
        start=stop
    assert start==len(d)
    u['depth']=depth/n
    u['det']=D.sum(1)/n
    u.to_csv(name+'.csv',index=False)
    np.savez(name,genes=np.array(genes,dtype=str)[valid],E=E[:,valid]/n[:,None],D=D[:,valid]/n[:,None])
    print(name,'done',flush=True)

def read232():
    d=pd.read_csv(m,sep='\t',dtype=str).set_index('cell_id')
    assert d.index.is_unique
    with gzip.open(c,'rt') as f:
        ids=f.readline().strip().split('\t')
        assert set(ids)==set(d.index) and len(ids)==len(d)
        d=d.loc[ids]
        print(d.groupby(['patient','timepoint'])[['seq_run','new_hash_ID']].nunique().max())
        genes=[]
        def rows():
            for line in f:
                g,v=line.split('\t',1)
                genes.append(g)
                r=np.fromstring(v,sep='\t')
                assert len(r)==len(d)
                yield sp.csr_matrix(r)
        x=sp.vstack(list(rows())).T
    frame=pd.DataFrame(dict(patient=d.patient,phase=d.timepoint,sample_id=d.new_hash_ID,
        lineage=d.cell_type.replace({'CD8':'8','CD4':'4'}),batch=d.seq_run,
        arm=np.where(d.patient.eq('Pat04'),'mono','dual')))
    build('GSE232240',frame,genes,[x])

def read314():
    ct=cat('cell_type_correct')
    st=pd.Series(cat('subtype'))
    lin=np.select([(ct=='T')&st.str.startswith('CD8_'),(ct=='T')&st.str.startswith(('CD4_','Treg'))],['8','4'],default=ct)
    d=pd.DataFrame(dict(patient=cat('patient'),sample_id=cat('sample'),phase=np.where(cat('sample_type')=='Baseline','pre','post'),
        lineage=lin,batch='unknown',arm=pd.Series(cat('treatment_group'))+'_'+cat('treatment')))
    d.loc[d.lineage=='Myeloid','lineage']='M'
    print(d.groupby(['patient','phase']).lineage.apply(lambda x:x.isin(['Epithelial','Endothelial','Fibroblast']).any()).value_counts())
    x=h['raw/X']
    def chunks():
        ptr=x['indptr'][:]
        for j in range(0,len(d),5000):
            p=ptr[j:j+5001]
            sl=slice(p[0],p[-1])
            yield sp.csr_matrix((x['data'][sl],x['indices'][sl],p-p[0]),shape=(len(p)-1,x.attrs['shape'][1]))
    build('GSE314906',d,h['raw/var/_index'].asstr()[:],chunks())
if '314only' not in sys.argv[4:]: read232()
read314()
