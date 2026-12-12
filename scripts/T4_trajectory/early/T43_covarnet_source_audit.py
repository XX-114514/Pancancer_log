from pathlib import Path
import pandas as pd
import numpy as np
import networkx as nx
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist

out = Path(__file__).resolve().parent
base = Path("20261207_integration_v2_tumor_covarnet_v1/outputs/gavish2023/covarnet/tumor_units")
variant = Path("20261209_integration_v2_tumor_covarnet_robustness_v1/outputs/variants/posfrac24")
folds = pd.read_table(out / "folds.tsv").set_index("source").fold
meta = pd.read_table(base / "unit_metadata.tsv", index_col=0)
meta.index = meta.index.astype(str).str.removeprefix("unit:")
caf = "Str_CAF-inflam_CXCL8"
tip = "Endo_tip_ESM1"
tex = "CD8T_Tex_LAG3"
treg = "CD4T_Treg_FOXP3"
pairs = []
modules = []
checks = []
for rep, folder in [("original", base), ("posfrac24", variant)]:
    f = pd.read_table(folder / "frequency.tsv", index_col=0).iloc[:,1:].T
    f.index = f.index.str.removeprefix("unit:")
    source = meta.loc[f.index,"source"]
    assert f.shape == (901,69) and source.map(folds).notna().all()
    if rep == "original":
        reference = f
    else:
        np.testing.assert_allclose(f.loc[reference.index,reference.columns[:44]],reference.iloc[:,:44])
    def mp(i):
        return next(c for c in f if c.startswith(f"Mal_MP{i:02}_"))
    targets = [(mp(6),caf),(mp(13),caf),(mp(6),tip),(mp(17),tex),(mp(17),treg),(tex,treg)]
    targets += [(a,b) for a in (mp(6),mp(13),caf,tip) for b in f if b.startswith("Mye_")]
    centered = f - f.groupby(source).transform("mean")
    for a,b in targets:
        correlations = []
        for i in range(5):
            test = centered[source.map(folds)==i]
            correlations.append(test[a].corr(test[b]))
        by_source = [g[a].corr(g[b]) for _,g in f.groupby(source) if len(g)>=5 and g[a].nunique()>1 and g[b].nunique()>1]
        pairs.append([rep,a,b,f[a].corr(f[b]),centered[a].corr(centered[b]),sum(r>0 for r in by_source),len(by_source),*correlations])
    for suffix in ("","_matched"):
        tag = rep+suffix
        for i in range(-1,5):
            directory = out / (tag if i==-1 else f"{tag}_{i}")
            stats = pd.read_table(directory/"stats.tsv").iloc[0]
            assert stats.network_ok and stats.starts == (30 if i==-1 else 5)
            assert stats.units == (901 if i==-1 else (source.map(folds)!=i).sum())
            w = pd.read_table(directory/"W.tsv",index_col=0)
            assert np.isfinite(w.values).all()
            if i==-1:
                ref = w
            similarity = 1-cdist(ref.T,w.loc[ref.index].T,metric="cosine")
            rows,cols = linear_sum_assignment(-similarity)
            edges = pd.read_table(directory/"module_edges.tsv")
            global_edges = pd.read_table(directory/"global_edges.tsv")
            cross = global_edges[global_edges.majorCluster1.eq("Malignant") ^ global_edges.majorCluster2.eq("Malignant")]
            global_graph = nx.from_pandas_edgelist(global_edges,"subCluster1","subCluster2")
            checks.append([tag,i,stats["rank"],stats.cophenetic,len(global_edges),len(cross),*[int(global_graph.has_edge(a,b)) for a,b in targets[:6]]])
            for j,k in zip(rows,cols):
                name = w.columns[k]
                graph = nx.from_pandas_edgelist(edges[edges.cm==name],"subCluster1","subCluster2")
                for component in nx.connected_components(graph):
                    h = bool(component.intersection({mp(6),mp(12),mp(13),mp(14),mp(15)}))
                    myeloid = any(n.startswith("Mye_") for n in component)
                    interferon = bool(component.intersection({mp(17),mp(18)}))
                    modules.append([tag,i,ref.columns[j],name,similarity[j,k],h and caf in component,h and caf in component and myeloid,h and caf in component and tip in component,h and caf in component and myeloid and tip in component,interferon and tex in component,interferon and {tex,treg}<=component,{tex,treg}<=component,";".join(sorted(component))])
p = pd.DataFrame(pairs,columns="rep a b raw within positive evaluable f0 f1 f2 f3 f4".split())
m = pd.DataFrame(modules,columns="tag fold reference module cosine HC HCM HCE HCME IT ITR TR members".split())
c = pd.DataFrame(checks,columns="tag fold K ccc edges cross hypCAF emtCAF hypTip ifnTex ifnTreg texTreg".split())
for name,table in [("pair_check",p),("components",m),("fits",c)]:
    table.to_csv(out/(name+".tsv"),sep="\t",index=False)
print(c[c.fold==-1].round(3).to_string(index=False))
print(c[c.fold>=0].groupby("tag").sum().iloc[:,5:])
hits=m.groupby(["tag","fold"])[list(m.columns[5:-1])].max().reindex(pd.MultiIndex.from_frame(c[["tag","fold"]]),fill_value=False)
print(hits.xs(-1,level=1).astype(int))
print(hits.drop(index=-1,level=1).groupby(level=0).sum())
print(p[p.rep.eq("posfrac24")].head(6).round(3).to_string(index=False))
print(p[p.rep.eq("posfrac24")].iloc[6:].nlargest(4,"within").round(3).to_string(index=False))
print(m[(m.fold==-1)&(m.HC|m.IT)][["tag","module","members"]].to_string(index=False))
