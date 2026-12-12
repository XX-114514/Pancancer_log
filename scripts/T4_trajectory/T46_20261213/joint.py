"""Run from the project runs directory. Source-blocked exploratory bipartite analysis."""
from pathlib import Path
import re
import numpy as np
import pandas as pd
import networkx as nx
from scipy.stats import spearmanr

out = Path(__file__).resolve().parent
base = Path("20261207_integration_v2_tumor_covarnet_v1")
alt = Path("20261209_integration_v2_tumor_covarnet_robustness_v1/outputs/variants/posfrac24")
orig = base / "outputs/gavish2023/covarnet/tumor_units"
fold = pd.read_table("20261212_T43_covarnet_loso_v1/folds.tsv").set_index("source").fold
genes = pd.read_table(base/"resources/gavish2023/gavish2023_malignant_MPs_long.tsv")
sets = {int(re.match(r"MP(\d+)",name)[1]): set(g.gene) for name,g in genes.groupby("mp")}
meta = pd.read_table(orig/"unit_metadata.tsv",index_col=0)
meta.index = meta.index.astype(str).str.removeprefix("unit:")
assert meta.index.is_unique and len(meta)==901
def read(d):
    frame = pd.read_table(d/"frequency.tsv",index_col=0).iloc[:,1:].T
    frame.index = frame.index.str.removeprefix("unit:")
    return frame.loc[meta.index]

pos, old = read(alt), read(orig)
np.testing.assert_allclose(pos.iloc[:,:44],old.iloc[:,:44])
mps = list(pos.columns[44:68])
ids = [int(p[6:8]) for p in mps]
tme = list(pos.columns[:44])
caf, tip, tex, treg = "Str_CAF-inflam_CXCL8","Endo_tip_ESM1","CD8T_Tex_LAG3","CD4T_Treg_FOXP3"
pairs = np.triu_indices(24,1)
overlap = np.array([len(sets[ids[i]] & sets[ids[j]]) for i,j in zip(*pairs)])
source = meta.source.to_numpy()
folds = meta.source.map(fold).to_numpy()
assert np.isfinite(folds).all()
def groups(s):
    return [np.flatnonzero(s==name) for name in np.unique(s)]
def center(a,s):
    b=a.copy()
    for g in groups(s):
        b[g]-=b[g].mean(0)
    return b
def norm(a):
    return a/np.maximum(np.linalg.norm(a,axis=0),1e-12)
def project(x,mode,train):
    z=x/np.maximum(x[train].std(0),1e-12)
    if mode=="pc":
        v=np.linalg.svd(z[train],full_matrices=False)[2][0]
        z=z-np.outer(z@v,v)
    return z

from sklearn.cluster import KMeans
from scipy.stats import false_discovery_control
cells=pd.read_pickle(out/'expr_PRIVATE.pkl')
keys=pd.read_table(out/'keys_PRIVATE.tsv',dtype=str).drop_duplicates('unit').set_index('unit')
mye=pd.read_table(out/'mye_PRIVATE.tsv',index_col=0).iloc[:,0]
markers={'SPP1':'SPP1 GPNMB MMP9 LGALS3 FABP5','lipid':'TREM2 APOE APOC1 LPL CD9','resident':'FOLR2 LYVE1 SELENOP CD163 MRC1','alveolar':'MARCO PPARG FABP4','C1Q':'C1QA C1QB C1QC','inflammatory':'CXCL1 CXCL2 CXCL3 CXCL8 IL1B','IFN':'CXCL9 CXCL10 CXCL11 STAT1 ISG15','mono':'VCAN FCN1 S100A8 S100A9','APC':'HLA-DRA HLA-DPA1 CD74','cycling':'MKI67 TOP2A'}
genes=sum([v.split() for v in markers.values()],[])
x=cells[genes]
by=x.groupby(cells.source)
z=((x-by.transform('mean'))/by.transform('std').replace(0,np.nan)).fillna(0).clip(-4,4)
scores=pd.DataFrame({k:z[v.split()].mean(1) for k,v in markers.items()})
labels=scores.idxmax(axis=1).where(scores.max(axis=1)>.25,'uncertain')
cells['state']=labels
cells['cluster']=KMeans(n_clusters=16,n_init=15,random_state=4612).fit_predict(z)
centers=scores.groupby(cells.cluster).mean()
assign=centers.idxmax(axis=1).where(centers.max(axis=1)>.15,'uncertain')
centers['state']=assign
centers['n']=cells.cluster.value_counts()
centers['SPP1_detection']=cells.SPP1.gt(0).groupby(cells.cluster).mean()
centers.to_csv(out/'clusters.tsv',sep='\t')
print(centers[['state','n','SPP1_detection']].round(2))
cells['fine']=labels.eq('SPP1')&cells.SPP1.gt(0)
cells['clustered']=cells.cluster.map(assign).eq('SPP1')
cells['broad']=cells.SPP1.gt(0)
cells['support']=cells.broad&cells[['GPNMB','MMP9','LGALS3','FABP5']].gt(0).sum(1).ge(2)
cells.to_pickle(out/'annotated_PRIVATE.pkl')
pd.crosstab(cells.source,cells.state).to_csv(out/'state_counts.tsv',sep='\t')
a=cells.groupby('unit')[['fine','clustered','broad','support']].sum()
a['mac']=cells.groupby('unit').size()
a['mye']=mye
a=a.join(keys[['patient_id','patient_id_rule']]).join(meta[['source','cancer','malignant_cells']])
a['hyp']=pos[mps[ids.index(6)]]
a['caf']=pos[caf]
a['tip']=pos[tip]
assert a.patient_id.notna().all()
rng=np.random.default_rng(4613)
results=[]
source_results=[]
for ca,d in a.groupby('cancer'):
    for scope in ['patient','recorded','assumed','unit']:
        for minimum,depth in [(50,20),(200,20),(50,50)]:
            u=d[(d.mac>=depth)&(d.malignant_cells>=minimum)].copy()
            if scope=='patient':u=u[u.patient_id_rule!='assumed_one_unit_per_patient']
            if scope=='recorded':u=u[u.patient_id_rule=='recorded']
            if scope=='unit':u['patient_id']=u.index
            for node in ['fine','clustered','broad','support','fine_mac']:
                u['spp']=u[node.split('_')[0]]/u['mac' if node.endswith('_mac') else 'mye']
                h=u.groupby(['source','patient_id'])[['hyp','caf','spp','tip']].mean().reset_index()
                h=h[h.groupby('source').source.transform('size')>=3]
                s=h.source.to_numpy()
                gs=groups(s)
                v=center(h[['hyp','caf','spp','tip']].values,s)
                if len(gs)<1 or min(v.std(0))<1e-10: continue
                v=norm(v)
                r=v[:,0]@v[:,1:]
                null=np.zeros((9999,3))
                drops=[]
                for g in gs:
                    perm=rng.random((9999,len(g))).argsort(axis=1)
                    null+=v[g,0][perm]@v[g,1:]
                    rest=np.delete(v,g,axis=0)
                    if len(rest):drops.append(norm(rest[:,0])@norm(rest[:,1:]))
                    if scope=='patient' and minimum==50 and depth==20 and node=='fine':
                        source_results.append([ca,s[g[0]],len(g),*(norm(v[g,0])@norm(v[g,1:]))])
                p=(1+(null>=r-1e-12).sum(0))/10000
                joint=(1+(null.min(1)>=r.min()-1e-12).sum())/10000
                results.append([ca,scope,minimum,depth,node,len(h),len(gs),*r,*p,joint,max(p),np.min(drops) if drops else np.nan])
res=pd.DataFrame(results,columns='cancer scope minimum depth node n sources CAF SPP1 ESM1 pCAF pSPP1 pESM1 global_minP conjunction worst_drop'.split())
primary=(res.scope=='patient')&(res.minimum==50)&(res.depth==20)&(res.node=='fine')
res.loc[primary,'q']=false_discovery_control(res.loc[primary,'conjunction'].values)
res.to_csv(out/'joint.tsv',sep='\t',index=False)
pd.DataFrame(source_results,columns='cancer source n CAF SPP1 ESM1'.split()).to_csv(out/'by_source.tsv',sep='\t',index=False)
print(res[(res.depth==20)&(((res.scope=='patient')&(res.minimum==50))|(res.node=='fine'))].round(4).to_string(index=False))
