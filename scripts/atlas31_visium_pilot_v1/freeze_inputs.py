import pandas as pd,numpy as np,sys,re,hashlib,math,h5py
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.spatial.distance import squareform
R=sys.argv[1];D=R+'/atlas31_v14_downstream_20261222'
norm=lambda s:s.astype(str).str.replace('GSE215120_CM','GSE215120',regex=False)
m=pd.read_pickle(D+'/master_v14_private.pkl');m=m[m.admit];m=m.assign(source=norm(m.source))
b=pd.read_table(R+'/atlas31_l2_fine_20261219/tissue_join_private.tsv.gz',usecols=['row','v2_cell_id','oncotree_code','label_major'],dtype=str);b=b[b.v2_cell_id.notna()]
v=pd.read_table(R+'/cnv_recall_20261220/malignancy_v2_cells_private.tsv.gz',usecols=['cell_id','malignancy_call_v2'],dtype=str)
b=b.merge(v,left_on='v2_cell_id',right_on='cell_id');b['source']=norm(b.v2_cell_id.str.split('|').str[0]);b['row']=b.row.astype('int64')
b=b[~b.row.isin(m.row)]
C=['BRCA','HGSOC','PAAD','HCC','HNSC','COADREAD','CCRCC']
mal=b[b.malignancy_call_v2.eq('malignant')&b.oncotree_code.isin(C)];epi=b[b.malignancy_call_v2.eq('non_malignant')&b.label_major.eq('Epithelial')]
S=sorted(set(m.source)|set(mal.source)|set(epi.source));print('TME',m.source.nunique(),'union',len(S),'bg-only',sorted(set(S)-set(m.source)))
key=lambda x:hashlib.sha256(f'2026123001|{x}'.encode()).hexdigest();o=sorted(S,key=key);n=math.floor(.3*len(S)+.5)
ct=mal.groupby(['oncotree_code','source']).size();E={k:sorted(ct[k].index[ct[k]>=500],key=key) for k in sorted(C)};print('eligible malignant sources',{k:len(x) for k,x in E.items()})
H=set()
def ok(x): return all(set(a)-(H|{x}) for a in E.values())
for k in sorted(C):
    if not H&set(E[k]):
        a=[x for x in E[k] if ok(x)]
        assert a,k
        H.add(a[0])
print('forced',sorted(H))
for x in o:
    if len(H)>=n: break
    if x not in H and ok(x): H.add(x)
assert len(H)==n
print('n hold',len(H),'pb-missing source',sorted(set(S)-set(norm(pd.read_table(D+'/comm/pb_columns_cluster.tsv',dtype=str).unit.str.split('|').str[0]))));print('HOLD',' '.join(sorted(H)));print('TRAIN',' '.join(sorted(set(S)-H)))
txt=''.join(f"{s}\t{'holdout' if s in H else 'train'}\n" for s in S);print('split sha',hashlib.sha256(txt.encode()).hexdigest())
for nm,d in (('mal',mal),('epi',epi)):
    d=d.assign(h=d.source.isin(H));k=d.oncotree_code if nm=='mal' else pd.Series('pooled',index=d.index)
    print(nm,d.groupby([k,'h']).agg(c=('row','size'),s=('source','nunique')).unstack(fill_value=0).to_string())
q=m.assign(h=m.source.isin(H)).groupby(['cluster_node','source','h'],observed=True).size().reset_index(name='c');q=q[q.c>0]
t=q[~q.h].groupby('cluster_node',observed=True).c.sum();hc=q[q.h].groupby('cluster_node',observed=True).c.sum();hs=q[q.h&(q.c>=10)].groupby('cluster_node',observed=True).size()
N=sorted(m.cluster_node.astype(str).unique());z=pd.DataFrame({'train':t,'hold':hc,'hs':hs});z.index=z.index.astype(str);z=z.reindex(N).fillna(0).astype(int);print('fail');print(z[(z.train<300)|(z.hold<200)|(z.hs<3)].to_string());print('train<1000',int((z.train<1000).sum()),'min',z.train.min())
# partition, training sources only
c=pd.read_table(D+'/comm/pb_columns_cluster.tsv',dtype=str);zz=np.load(D+'/comm/pb_cluster.npz');X=zz['counts'];M=zz['measured'];g=zz['genes'].astype(str)
src=norm(c.unit.str.split('|').str[0]);tr=~src.isin(H).values;print('pb sources',src.nunique(),'pb sources outside split',sorted(set(src)-set(S)))
allm=M.all(0);print('genes measured in all pb units',allm.sum(),'train',M[tr].all(0).sum())
low=pd.Series(1-M.mean(1)).groupby(src.values).mean().sort_values(ascending=False);print('most missing sources',low.head(6).round(3).to_dict())
P5=R+'/Pan-cancer/python/PanCancer/'
def pan(f):
    with h5py.File(f) as h:
        w=h['var'];a=w[w.attrs['_index']]
        if isinstance(a,h5py.Group): cc=a['categories'][:];a=[cc[i] for i in a['codes'][:]]
        return {x.decode() if isinstance(x,bytes) else str(x) for x in a[:]}
for k,f in {'P1':'Project_v5/spatial_expansion_20260903/processed/GSE203612/GSM6177599_NYU_BRCA0.raw_spatial.h5ad','P2':'Project_v5/spatial_expansion_20260903/processed/GSE175540/GSM5924030_ffpe_c_2.raw_spatial.h5ad','P3':'Project_v5/gpu_transfer_20260903/spatial/GSE301720/GSM9087747_CK17-5.raw_spatial.h5ad','P4':'Project_v2/Downstream/0716_Data/raw_geo_supplements/QC_adata/GSE273952_QC_adata.h5ad'}.items():
    s=pan(P5+f);print(k,len(s),'shared with all-measured',int(np.isin(g[allm],list(s)).sum()),hashlib.sha256('\n'.join(sorted(s)).encode()).hexdigest())
G=M[tr].all(0)&np.array([not x.startswith('MT-') for x in g]);tot=X.sum(1).astype(float)
grp=m[['cluster_node','group']].astype(str).drop_duplicates().set_index('cluster_node').group
part={};
for l in sorted(grp.unique()):
    ns=sorted(grp.index[grp==l]);pr={}
    for x in ns:
        r=np.flatnonzero(tr&(c.node.values==x))
        if len(r): pr[x]=np.log1p((X[r][:,G]/tot[r,None]*1e6).mean(0))
        else: print('no train profile',x)
    ok=[x for x in ns if x in pr and pr[x].std()>0]
    for x in ns: part[x]=x
    d=1-np.corrcoef(np.array([pr[x] for x in ok]));d=(d+d.T)/2;np.fill_diagonal(d,0)
    k=fcluster(linkage(squareform(d,checks=False),'average'),max(1,math.ceil(len(ns)/2)),'maxclust')
    fam={}
    for x,i in zip(ok,k): fam.setdefault(i,[]).append(x)
    for a in fam.values():
        for x in a: part[x]=f'{l}|{min(a)}'
pt='cluster_node\tgroup\tmid_group\n'+''.join(f'{x}\t{grp[x]}\t{part[x]}\n' for x in N);print('partition groups',len(set(part.values())),'genes',G.sum(),'sha',hashlib.sha256(pt.encode()).hexdigest())
mb=pd.read_table(D+'/cluster/assemble/CM_members_after_author_network_filter.tsv')
for cm,d in mb.groupby('cm'):
    s=set(d.subCluster);w=d.set_index('subCluster').weight;gg={}
    for x in N: gg.setdefault(part[x],[]).append(x)
    p=[a for a in gg.values() if set(a)<=s];cv=[x for a in p for x in a];print(cm,len(s),len(cv),round(w[cv].sum()/w.sum(),4),len(p),'OK' if len(cv)>=3 and w[cv].sum()/w.sum()>=.5 and len(p)>=2 else 'no')
print('<<<P');print(pt,end='');print('>>>P');print('<<<S');print(txt,end='');print('>>>S')
