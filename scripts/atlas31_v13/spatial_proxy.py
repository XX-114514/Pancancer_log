"""Exploratory patient-paired centroid proximity. No vessel boundaries inferred."""
from pathlib import Path
import sys
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.spatial import cKDTree

q = Path(sys.argv[1])
p = pd.read_pickle(q/"runs/20261209_spatial_tierB_TNBC_pilot_v1/annot/cells_pred_PRIVATE.pkl").set_index("cell")
with h5py.File(q/"data_expansion_20260909/processed/GSE348499/GSE348499_TNBC_Xenium5K.raw_spatial.h5ad") as f:
    def column(name):
        x = f["obs"][name]
        if isinstance(x, h5py.Group):
            assert x["codes"][:].min() >= 0
            return x["categories"][:].astype(str)[x["codes"][:]]
        return x[:].astype(str) if x.dtype.kind in "SO" else x[:]

    assert (column(f["obs"].attrs.get("_index","_index")) == p.index).all()
    patient = column("patient_key")
    coords = np.column_stack([column(k) for k in ("x_centroid","y_centroid")])
    genes = pd.Index(f["var"][f["var"].attrs.get("_index","_index")][:].astype(str))
    names = "PECAM1 CDH5 FOLH1 PGF RGS5 PDGFRB ACTA2 CA9 SLC2A1 BNIP3".split()
    cols = genes.get_indexer(names)
    assert cols.min() >= 0
    x = sp.csr_matrix(tuple(f["X"][k][:] for k in ("data","indices","indptr")),shape=(len(p),len(genes)))
    z = x[:,cols].toarray()
    depth = x.sum(axis=1).A1
    del x

ec = p.pred.str.startswith("EC_").values | p.pred.eq("Endothelial_other").values
ec &= z[:,:2].sum(1) > 0
stromal = p.pred.str.startswith("Str_").values | p.pred.eq("Stromal_other").values
mal = p.pred.eq("Malignant").values
mural = stromal & (z[:,4]>0) & (z[:,5]>0)
f = ec & (z[:,2]>0) & (z[:,3]==0)
g = ec & (z[:,3]>0) & (z[:,2]==0)
print("patients, EC, F only, P only, double, mural",len(set(patient)),ec.sum(),f.sum(),g.sum(),
      (ec & (z[:,2]>0) & (z[:,3]>0)).sum(),mural.sum(),flush=True)
rows = []
for key in np.unique(patient):
    same = patient == key
    groups = [np.flatnonzero(same & mask) for mask in (f,g)]
    if min(map(len,groups)) < 10 or not (same & mural).any():
        continue
    def proximity(mask, radius):
        tree = cKDTree(coords[same & mask])
        return [(tree.query(coords[ids])[0] <= radius).mean() for ids in groups]

    for r in (10,20,30):
        rows.append((f"mural_{r}",*proximity(mural,r)))
    rows.append(("mural_ACTA2neg_20", *proximity(mural & (z[:,6]==0),20)))
    # Compare nearby malignant cells assigned to the closest eligible EC of either type.
    ids = np.flatnonzero(same & (f | g))
    tumor = np.flatnonzero(same & mal)
    dist, nearest = cKDTree(coords[ids]).query(coords[tumor])
    for low,high in ((0,30),(30,60)):
        targets = [tumor[(dist>low) & (dist<=high) & marker[ids[nearest]]] for marker in (f,g)]
        if min(map(len,targets)) >= 20 and all(depth[t].sum()>0 for t in targets):
            rows.append((f"hypoxia_per_1k_{low}_{high}", *[1000*z[t,7:].sum()/depth[t].sum() for t in targets]))
rng = np.random.default_rng(20261222)
out = []
for metric, frame in pd.DataFrame(rows, columns=["metric","F","P"]).groupby("metric"):
    delta = (frame.F-frame.P).values
    ci = np.quantile(rng.choice(delta,(5000,len(delta))).mean(1),[.025,.975])
    out.append([metric,len(delta),frame.F.mean(),frame.P.mean(),delta.mean(),*ci,(delta>0).sum()])
pd.DataFrame(out,columns="metric patients FOLH1 PGF difference lo hi positive".split()).to_csv(
    Path(__file__).with_name("spatial.tsv"), sep="\t", index=False)
