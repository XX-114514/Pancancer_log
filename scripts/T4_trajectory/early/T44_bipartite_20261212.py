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
def correlation(a,b):
    return norm(a).T@norm(b)
diag=[]
edges=[]
components=[]
for minimum in [50,200]:
    mask=meta.malignant_cells.to_numpy()>=minimum
    s=source[mask]
    f=folds[mask]
    gs=groups(s)
    y=center(pos.loc[mask,tme].to_numpy(),s)
    for mode in ["original","positive","pc"]:
        x=center((old if mode=="original" else pos).loc[mask,mps].to_numpy(),s)
        z=project(x,mode,np.ones(len(x),bool))
        r=correlation(z,z)
        eig=np.linalg.eigvalsh(r)
        internal=r[pairs]
        print(minimum,mode,len(s),len(gs),"PC1%,effective dimension,median r,>=.2,overlap rho,disjoint median",np.round([100*eig[-1]/24,24**2/(eig@eig),np.median(internal),sum(internal>=.2),spearmanr(overlap,internal).statistic,np.median(internal[overlap==0])],3),flush=True)
        for i,j,n,val in zip(*pairs,overlap,internal):
            diag.append([minimum,mode,ids[i],ids[j],n,val])
        train_r,test_r=[],[]
        for k in range(5):
            test=f==k
            u=project(x,mode,~test)
            train_r.append(correlation(u[~test],y[~test]))
            test_r.append(correlation(u[test],y[test]))
        train_r,test_r=map(np.array,[train_r,test_r])
        a,b=norm(z),norm(y)
        obs=a.T@b
        # Exact variance of a dot product under independent within-source permutations.
        var=sum(np.outer((a[g]**2).sum(0),(b[g]**2).sum(0))/(len(g)-1) for g in gs if len(g)>1)
        sd=np.sqrt(np.maximum(var,1e-30))
        rng=np.random.default_rng(20261212)
        anchors=np.argsort(s,kind="stable")
        codes=pd.factorize(s,sort=True)[0]
        index=np.arange(len(s))
        maxima=[]
        for _ in range(4999):
            index[anchors]=np.lexsort((rng.random(len(s)),codes))
            maxima.append(np.max(np.abs(a[index].T@b)/sd))
        p=(1+len(maxima)-np.searchsorted(np.sort(maxima),np.abs(obs)/sd))/5000
        train_hits=(train_r>=.10).sum(0)
        test_hits=(test_r>0).sum(0)
        keep=(obs>=.10)&(p<=.05)&(train_hits>=4)&(test_hits==5)
        graph=nx.Graph()
        for i,j in np.ndindex(obs.shape):
            edges.append([minimum,mode,ids[i],tme[j],obs[i,j],p[i,j],train_hits[i,j],test_hits[i,j],keep[i,j],*test_r[:,i,j]])
            if keep[i,j]:
                graph.add_edge(ids[i],tme[j])
        print("edges",graph.number_of_edges(),"components",nx.number_connected_components(graph))
        for nodes in nx.connected_components(graph):
            components.append([minimum,mode,graph.subgraph(nodes).number_of_edges(),",".join(sorted(map(str,nodes)))])
        for target in [caf,tip,tex,treg]:
            print(target, sorted(graph[target]) if target in graph else [])
        print("myeloid",[(n,sorted(graph[n])) for n in tme if n.startswith("Mye_") and n in graph])
for name,data,columns in [
    ("internal",diag,"min mode mp1 mp2 shared_genes r"),
    ("edges",edges,"min mode mp node r maxT_p train_ge10 test_positive keep fold0 fold1 fold2 fold3 fold4"),
    ("components",components,"min mode edges members")]:
    pd.DataFrame(data,columns=columns.split()).to_csv(out/(name+".tsv"),sep="\t",index=False)
print("disjoint",sum(overlap==0),"total",len(overlap))
edge_table=pd.read_table(out/"edges.tsv")
for minimum in (50,200):
    mask=meta.malignant_cells.to_numpy()>=minimum
    s=source[mask]
    x=center(pos.loc[mask,mps].to_numpy(),s)
    v=np.linalg.svd(norm(x),full_matrices=False)[2][0]
    v*=np.sign(v.sum())
    print("PC1",minimum,sum(v>0),[(ids[i],round(v[i],2)) for i in np.argsort(-np.abs(v))[:8]])
    for mode in ("positive","pc"):
        sub=edge_table[(edge_table["min"]==minimum)&(edge_table["mode"]==mode)]
        for k,node in [(6,caf),(13,caf),(6,tip),(17,tex),(17,treg),(17,"Mye_cDC1_CLEC9A")]:
            row=sub[(sub.mp==k)&(sub.node==node)].iloc[0]
            print(mode,k,node,round(row.r,3),row.maxT_p,row.train_ge10,row.test_positive)
        print("myeloid best",sub[sub.mp.isin([6,12,13,14,15])&sub.node.str.startswith("Mye_")].nlargest(1,"r")[["mp","node","r","maxT_p"]].values)
print(pd.read_table(out/"components.tsv").query("mode=='positive'").to_string(index=False))
