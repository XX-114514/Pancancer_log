"""Positive-control pilot: recompute per-cell infercnvpy profiles for a few units and test hallmark arm-level CNVs
against the v1 calls. Reference = v1 reference+control cells (immune/stromal of the unit), split 75/25: the 25% is
scored as held-out control to set per-arm thresholds (1st/99th percentile)."""
import sys, zarr, numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad, scanpy as sc, infercnvpy as cnv
Z="${PANCANCER_DATA4}/from_WEHI_20261107/zarr/integration_v2.zarr"
GP="${PANCANCER_DATA4}/Pan-cancer/python/PanCancer/Project_v1/Data/scripts/hg38_gencode_v27.txt"
CEN={"chr1":123.4,"chr3":90.9,"chr7":60.1,"chr8":45.2,"chr10":39.8,"chr16":36.8}
HALL={"GB":[("chr7",None,+1),("chr10",None,-1)],"CCRCC":[("chr3","p",-1)],"UM":[("chr3",None,-1),("chr8","q",+1)],"BRCA":[("chr1","q",+1),("chr16","q",-1)]}
units=[l.split("\t") for l in open("pilot_units.tsv").read().split("\n") if l]
d=pd.read_pickle("joined2.pkl"); d["row"]=np.arange(len(d)); d["cepos"]=d.cell_cnv.isin(["True","1.0"])
g=zarr.open(Z,"r"); ip=g["layers/counts/indptr"][:]; var=g["var/_index"][:]
gp=pd.read_csv(GP,sep="\t",header=None,usecols=[0,1,2,3],names=["g","chromosome","start","end"]).drop_duplicates("g").set_index("g")
rng=np.random.default_rng(0); out=[]
for oc,u in units:
    x=d[d.unit_id.astype(str)==u].copy(); r=x.row.values
    rows=[]; 
    for i in r:
        a,b=ip[i],ip[i+1]; rows.append((g["layers/counts/indices"][a:b],g["layers/counts/data"][a:b]))
    ind=np.concatenate([q[0] for q in rows]); dat=np.concatenate([q[1] for q in rows]); ptr=np.r_[0,np.cumsum([len(q[0]) for q in rows])]
    X=sp.csr_matrix((dat,ind,ptr),shape=(len(r),len(var))).astype(np.float32)
    A=ad.AnnData(X,obs=x.set_index("cell_id")[["malignancy_call","cnv_call","cepos","infercnv_group","author","lineage"]].astype(str))
    A.var_names=var; A=A[:,A.var_names.isin(gp.index)].copy(); A.var=gp.loc[A.var_names,["chromosome","start","end"]]
    sc.pp.filter_genes(A,min_cells=10); sc.pp.normalize_total(A,1e4); sc.pp.log1p(A)
    ref=A.obs.infercnv_group.isin(["reference","control"]).values
    ctl=ref & (rng.random(len(A))<.25); A.obs["grp"]=np.where(ctl,"control",np.where(ref,"reference","obs"))
    if (A.obs.grp=="reference").sum()<100 or (A.obs.grp=="control").sum()<30:
        print("skip_insufficient_own_reference",oc,u,int(ref.sum()),flush=True); continue
    cnv.tl.infercnv(A,reference_key="grp",reference_cat=["reference"],window_size=100,n_jobs=2)
    M=A.obsm["X_cnv"]; M=M.toarray() if sp.issparse(M) else M
    ch=A.uns["cnv"]["chr_pos"]; vg=A.var.dropna(subset=["chromosome"]).sort_values(["chromosome","start"])
    # window positions: infercnvpy uses windows along each chromosome in order; approximate window midpoint by gene order
    chrom_of=np.empty(M.shape[1],object); pos_of=np.zeros(M.shape[1])
    keys=sorted(ch,key=lambda k:ch[k]); bounds=[ch[k] for k in keys]+[M.shape[1]]
    for k,(s,e) in zip(keys,zip(bounds[:-1],bounds[1:])):
        gg=A.var[A.var.chromosome==k].sort_values("start").start.values/1e6
        chrom_of[s:e]=k; pos_of[s:e]=np.interp(np.linspace(0,1,e-s),np.linspace(0,1,len(gg)),gg) if len(gg) else 0
    res=A.obs[["malignancy_call","cnv_call","cepos","author","grp"]].copy()
    flags=[]
    for c,arm,sgn in HALL[oc]:
        m=chrom_of==c
        if arm=="p": m&=pos_of<CEN[c]
        if arm=="q": m&=pos_of>CEN[c]
        v=M[:,m].mean(1); nm=c+(arm or "")
        cv=v[res.grp=="control"]; thr=np.quantile(cv,.99) if sgn>0 else np.quantile(cv,.01)
        f=v>thr if sgn>0 else v<thr; res[nm]=v; res[nm+"_hit"]=f; flags.append(f)
    res["all_hallmarks"]=np.all(flags,0); res["any_hallmark"]=np.any(flags,0)
    cnv.tl.pca(A); cnv.pp.neighbors(A); cnv.tl.leiden(A,resolution=.5); res["cnv_leiden"]=A.obs.cnv_leiden.values
    res["unit"]=u; res["cancer"]=oc; out.append(res); print(oc,u,len(res),flush=True)
R=pd.concat(out); R.to_pickle("pilot_cells_private.pkl")
