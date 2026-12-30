"""A2 sections 4,5,7,8: labels, sampling, simulated mixtures, raw counts. Run from the v3.1 root. usage: prepare.py ROOT RUN PREREG_DIR"""
import sys,json,gzip,hashlib,time,zlib
from pathlib import Path
import multiprocessing as mp
import numpy as np,pandas as pd,scipy.sparse as sp,h5py
from anndata.io import read_elem
R,O,P=[Path(x).resolve() for x in sys.argv[1:4]];t0=time.time()
def log(*a):print(f'[{time.time()-t0:.0f}s]',*a,flush=True)
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
D=R/'atlas31_v14_downstream_20261222';MEM=D/'cluster/assemble/CM_members_after_author_network_filter.tsv';WF=D/'cluster/assemble/W.tsv'
H={MEM:'8d6b2cda44c2045658d3765451d35a9fe8e6c4141790f2e2b000c2d19a12cdd7',WF:'706246b84906ccedb081383a38a21d38bd2d7a950d1510c7fffd3fafef3a9a05',P/'source_split.tsv':'f3ea053a2553e24b2bd64d00fc126ecd3f1f2b2863e1cd9740abe8738c917238',P/'mid_partition.tsv':'cd71b0e96d5eceed5f83a1f32c42f482c42e97fe5b343b4ed6e93b3252210bec'}
for f,h in H.items(): assert sha(f)==h,f
split=pd.read_table(P/'source_split.tsv',header=None,index_col=0)[1];part=pd.read_table(P/'mid_partition.tsv',index_col=0);NODES=sorted(part.index)
CAN=['BRCA','HGSOC','PAAD','HCC','HNSC','COADREAD','CCRCC'];BG=['Malignant_'+c for c in CAN]+['Epithelial_nonmalignant'];SEED=2026123001
S5=R/'Pan-cancer/python/PanCancer/Project_v5';QC=R/'Pan-cancer/python/PanCancer/Project_v2/Downstream/0716_Data/raw_geo_supplements/QC_adata/GSE273952_QC_adata.h5ad';e=S5/'spatial_expansion_20260903/processed'
SL=[('GSM6177599','P1','BRCA',e/'GSE203612/GSM6177599_NYU_BRCA0.raw_spatial.h5ad',2384),('GSM6177614','P1','HGSOC',e/'GSE203612/GSM6177614_NYU_OVCA1.raw_spatial.h5ad',1762),('GSM6177618','P1','PAAD',e/'GSE203612/GSM6177618_NYU_PDAC1.raw_spatial.h5ad',1789),('GSM6177612','P1','HCC',e/'GSE203612/GSM6177612_NYU_LIHC1.raw_spatial.h5ad',1661),('GSM5924030','P2','CCRCC',e/'GSE175540/GSM5924030_ffpe_c_2.raw_spatial.h5ad',4510),('GSM9622953','P2','COADREAD',S5/'data_expansion_20260909/processed/GSE326101/GSM9622953_0010_pre.raw_spatial.h5ad',3150),('GSM9087747','P3','HNSC',S5/'gpu_transfer_20260903/spatial/GSE301720/GSM9087747_CK17-5.raw_spatial.h5ad',2261),('GSM8440295','P4','CCRCC',QC,4754)]
PH={'P1':'0d1e07600d83e7966a3bb6dd7249fea13816b4baac9f0ed18fad37dffebfaa48','P2':'b2c5588204e15aed05cecb352914592bb3b3d711cec439e4dd4e3b3c6d7ad782','P3':'fc7c2b5e1a6dd90218b49f99c8282ff7103f76aff688567d586dc61f4158c6cc','P4':'d24a24704044b421c2106ca9445de2d0da7ae5dd6ad564ff88059831b635e842'}
sys.path[:0]=[str(R/'atlas31_l3_identity_v12')]
import base3 as b
norm=lambda s:s.astype(str).str.replace('GSE215120_CM','GSE215120',regex=False)
offset=np.load(b.O/'offset.npy');umi=pd.read_pickle(b.O/'meta.pkl').umi.values
def labels():
    m=pd.read_pickle(D/'master_v14_private.pkl');m=m[m.admit];T=pd.DataFrame({'row':m.row.astype('int64'),'label':m.cluster_node.astype(str),'source':norm(m.source)});assert len(T)==2152883 and T.row.is_unique
    j=pd.read_table(R/'atlas31_l2_fine_20261219/tissue_join_private.tsv.gz',usecols=['row','v2_cell_id','oncotree_code','label_major'],dtype=str);assert len(j)==len(umi);j=j[j.v2_cell_id.notna()];assert j.v2_cell_id.is_unique and len(j)==4196355
    v=pd.read_table(R/'cnv_recall_20261220/malignancy_v2_cells_private.tsv.gz',usecols=['cell_id','malignancy_call_v2'],dtype=str);j=j.merge(v,left_on='v2_cell_id',right_on='cell_id',validate='1:1');assert len(j)==4196355
    j['row']=j.row.astype('int64');j['source']=norm(j.v2_cell_id.str.split('|').str[0]);j=j[~j.row.isin(T.row)]
    q=j.malignancy_call_v2.eq('malignant')&j.oncotree_code.isin(CAN);w=j.malignancy_call_v2.eq('non_malignant')&j.label_major.eq('Epithelial')
    B=pd.concat([j[q].assign(label='Malignant_'+j.oncotree_code[q]),j[w].assign(label='Epithelial_nonmalignant')])[['row','label','source']]
    A=pd.concat([T,B],ignore_index=True);assert A.row.is_unique and set(A.source)==set(split.index);A['split']=A.source.map(split)
    u=np.searchsorted(offset,A.row.values,'right')-1;assert (norm(pd.Series(b.a.source.values[u])).values==A.source.values).all(),'unit/source conflict';A['unit']=u;return A
def rr(d,rng,k=1000):
    g=[rng.permutation(np.sort(x.values)) for _,x in d.groupby('source').row]
    order=[g[i][n] for n in range(max(map(len,g))) for i in rng.permutation(len(g)) if n<len(g[i])];return np.array(order[:k])
def sims(A):
    h=A[A.split=='holdout'];cell={l:[x.values for _,x in d.sort_values('row').groupby('source').row] for l,d in h.groupby('label')};nl={l:sum(map(len,v)) for l,v in cell.items()}
    xy=np.array([(i,j) for i in range(25) for j in range(40)],float);d=np.sqrt(((xy[:,None]-xy[None])**2).sum(-1));L=np.linalg.cholesky(np.exp(-d/3)+1e-10*np.eye(1000));mem=pd.read_table(MEM).groupby('cm').subCluster.apply(list);out={}
    def one(pi,ti,cond,r):
        rng=np.random.default_rng(2026123100+100000*pi+10000*ti+100*cond+r);lab=NODES+['Malignant_'+c for c in CAN if any(s[1]==f'P{pi+1}' and s[2]==c for s in SL)]+['Epithelial_nonmalignant'];lab=[l for l in lab if l in cell]
        F=L@rng.standard_normal((1000,len(lab)))
        if cond:
            s=L@rng.standard_normal(1000);k=[lab.index(x) for x in mem[f'CM{cond:02d}']];F[:,k]+=.8*s[:,None]
        W=np.exp(.8*F);W/=W.sum(1,keepdims=True);n=rng.integers(4,13,1000);sp_,ce,la=[],[],[]
        for i in range(1000):
            used=set();todo=list(rng.choice(len(lab),n[i],p=W[i]))
            while todo:
                k=todo.pop();S=cell[lab[k]];c=None
                if sum(x in used for y in S for x in y)<nl[lab[k]] if nl[lab[k]]<=12 else True:
                    while c is None or c in used: s_=S[rng.integers(len(S))];c=int(s_[rng.integers(len(s_))])
                else: todo.append(rng.choice(len(lab),p=W[i]));continue
                used.add(c);sp_.append(i);ce.append(c);la.append(lab[k])
        depth=np.round(rng.lognormal(np.log(3000),.4,1000)).astype(int);return dict(spot=sp_,row=ce,label=la,depth=depth,down_seed=int(rng.integers(2**31)))
    for pi in range(4):
        for ti,t in enumerate(('fine','mid')): out[f'P{pi+1}_{t}_null']=[one(pi,ti,0,r) for r in range(5)]
    for c in range(1,14): out[f'P1_fine_CM{c:02d}']=[one(0,0,c,r) for r in range(5)]
    return out
def pull(i):
    lo,hi=offset[i:i+2];rows=NEED[(NEED>=lo)&(NEED<hi)]
    if not len(rows): return None
    s=b.symbols(i);keep=pd.read_table(b.path(i)/'qc.tsv.gz',usecols=['base']).base.astype(str).eq('True')
    with gzip.open(Path(b.a.corrected_rds[i]).parent/'csr.bin.gz') as f: raw=np.frombuffer(f.read(),'<i4')
    ptr=raw[:len(keep)+1];idx,data=np.split(raw[len(ptr):],[ptr[-1]]);x=sp.csr_matrix((data,idx,ptr),shape=(len(keep),len(s)))[keep.values][rows-lo];assert np.array_equal(np.asarray(x.sum(1)).ravel(),umi[rows])
    t=pd.Index(COMMON).get_indexer(s);k=np.flatnonzero(t>=0);assert len(k)==len(COMMON);q=sp.csr_matrix((np.ones(len(k),np.int32),(k,t[k])),shape=(len(s),len(COMMON)));return rows,(x@q).tocsr().astype(np.int32)
if __name__=='__main__':
    A=labels();log('labels',A.groupby('split').size().to_dict());c=A.groupby(['label','split']).size().unstack(fill_value=0);hs=A[A.split=='holdout'].groupby(['label','source']).size();c['hold_sources10']=hs[hs>=10].groupby('label').size();c=c.fillna(0).astype(int);c['status']=np.where(c.train==0,'NOT_EVALUABLE',np.where(c.train<300,'TRAIN_LOW',np.where((c.holdout<200)|(c.hold_sources10<3),'HOLDOUT_LOW','OK')));c.to_csv(O/'inputs/label_counts.tsv',sep='\t');log(c.status.value_counts().to_dict(),c[c.status!='OK'].to_string())
    units=sorted(A.unit.unique());COMMON=None
    for u in units:
        s=set(b.symbols(u))-{''};COMMON=s if COMMON is None else COMMON&s
    COMMON=sorted(g for g in COMMON if not g.startswith('MT-'));log('units',len(units),'HGNC genes measured in all units',len(COMMON))
    res=b.atlas.ref.resolve;names=b.atlas.ref.names;G={};jobs=[]
    for gsm,p,can,f,n in SL:
        with h5py.File(f) as h: v=[str(x) for x in read_elem(h['var']).index]
        assert hashlib.sha256('\n'.join(sorted(set(v))).encode()).hexdigest()==PH[p],gsm
        hit={}
        for k,g in enumerate(v):
            i=res(g)[0]
            if i: hit.setdefault(names[i],[]).append((k,g))
        mp_={g:(x[0][0] if len(x)==1 else next((k for k,z in x if z==g),None)) for g,x in hit.items()};gl=[g for g in COMMON if mp_.get(g) is not None];assert p not in G or G[p]==gl;G[p]=gl;jobs.append(dict(gsm=gsm,panel=p,cancer=can,path=str(f),n_spots=n,columns=[mp_[g] for g in gl]))
    for p,g in G.items(): (O/f'inputs/genes_{p}.txt').write_text('\n'.join(g)+'\n');log(p,len(g),sha(O/f'inputs/genes_{p}.txt'))
    (O/'inputs/slice_jobs_PRIVATE.json').write_text(json.dumps(jobs))
    tr=A[A.split=='train'].copy();tr['mid']=tr.label.map(part.mid_group).fillna(tr.label);ref={}
    for ti,(t,col) in enumerate((('fine','label'),('mid','mid'))):
        z=[pd.DataFrame({'row':rr(d,np.random.default_rng([SEED,ti,zlib.crc32(l.encode())])),'label':l}) for l,d in tr.groupby(col)];ref[t]=pd.concat(z,ignore_index=True).merge(tr[['row','source']],on='row');assert ref[t].row.is_unique;log(t,len(ref[t]),ref[t].label.nunique())
    S=sims(A);log('simulated plans',len(S));simrows=np.unique(np.concatenate([r['row'] for v in S.values() for r in v]));trrows=np.unique(np.concatenate([ref[t].row for t in ref]))
    assert not np.intersect1d(simrows,trrows).size;sp_of=A.set_index('row').split;assert sp_of.loc[simrows].eq('holdout').all() and sp_of.loc[trrows].eq('train').all();NEED=np.union1d(simrows,trrows);log('cells to read',len(NEED))
    with mp.get_context('fork').Pool(12) as w: X=[x for x in w.imap_unordered(pull,units,chunksize=4) if x is not None]
    rows=np.concatenate([x[0] for x in X]);M=sp.vstack([x[1] for x in X]).tocsr();o=np.argsort(rows);rows=rows[o];M=M[o];assert np.array_equal(rows,NEED);log('matrix',M.shape,M.nnz)
    sp.save_npz(O/'inputs/cells_PRIVATE.npz',M,compressed=False);np.save(O/'inputs/cells_rows_PRIVATE.npy',rows);(O/'inputs/common_genes.txt').write_text('\n'.join(COMMON)+'\n')
    for t in ref: ref[t].to_csv(O/f'inputs/ref_{t}_PRIVATE.tsv',sep='\t',index=False)
    pd.to_pickle(S,O/'inputs/sim_plans_PRIVATE.pkl');use=np.unique(np.concatenate([np.concatenate([r['row'] for r in v]) for v in S.values()]),return_counts=True)[1]
    json.dump(dict(status='PASS',genes={p:len(g) for p,g in G.items()},gene_sha={p:sha(O/f'inputs/genes_{p}.txt') for p in G},common=len(COMMON),units=len(units),train_cells={t:len(ref[t]) for t in ref},sim_unique_cells=int(len(simrows)),sim_cell_reuse_max=int(use.max()),leak=0),open(O/'inputs/complete.json','w'),indent=1);log('PASS')
