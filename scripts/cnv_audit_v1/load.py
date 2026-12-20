import zarr, pandas as pd, numpy as np, glob
R="${PANCANCER_DATA4}/from_WEHI_20261107"
g=zarr.open(R+"/zarr/integration_v2.zarr/obs","r")
def col(k):
    a=g[k]
    if isinstance(a,zarr.hierarchy.Group): return pd.Categorical.from_codes(a["codes"][:],a["categories"][:])
    return a[:]
obs=pd.DataFrame({k:col(k) for k in ["cell_id","source","unit_id","patient_id","oncotree_code","author_cell_type","analysis_main"]})
m=pd.concat([pd.read_csv(f,sep="\t",dtype={"unit_id":str}) for f in sorted(glob.glob(R+"/w2o_records_tree/malignancy_v1/*.tsv.gz"))])
d=obs.merge(m.drop(columns=["unit_id"]),on="cell_id",how="left")
print(len(obs),len(m),d.malignancy_call.notna().sum())
d.to_pickle("joined.pkl")
