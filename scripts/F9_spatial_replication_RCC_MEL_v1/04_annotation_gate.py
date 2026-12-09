"""Annotation gate (PLAN.md): per lineage, fraction of predicted cells with >=1 count of any main marker, vs other predicted cells.
Pass: rate >= 0.30 and >= 2x the rate in other predicted cells.
  python 04_annotation_gate.py H5AD PRED_PKL DATASET(RCC|MEL) OUT_JSON"""
import sys, json, numpy as np, pandas as pd, h5py, scipy.sparse as sp
H, PK, DS, OUT = sys.argv[1:5]
MK = {"malignant": ["PAX8"] if DS == "RCC" else ["MLANA", "SOX10"], "stromal": ["PDGFRB"], "myeloid": ["CD68", "CD163"], "T_NK": ["CD3E", "CD2"], "endothelial": ["PECAM1", "CDH5"]}
def lineage(p):
    if p == "Malignant": return "malignant"
    if p.startswith("Str_") or p == "Stromal_other": return "stromal"
    if p.startswith("Mye_") or p == "Myeloid_other": return "myeloid"
    if p.startswith(("CD4T_", "CD8T_", "ILC_NK_")) or p == "T_NK_other": return "T_NK"
    if p.startswith("EC_") or p == "Endothelial_other": return "endothelial"
    return "other_predicted" if p != "low_depth" else None
f = h5py.File(H, "r"); g = f["var"][f["var"].attrs["_index"]][:].astype(str); Xg = f["layers"]["counts"] if "layers" in f else f["X"]
X = sp.csr_matrix((Xg["data"][:], Xg["indices"][:], Xg["indptr"][:]), shape=(Xg["indptr"].shape[0] - 1, len(g)))
P = pd.read_pickle(PK); lin = np.array([lineage(p) for p in P.pred.values], dtype=object); pred = pd.notna(lin)
res = {"cells": int(len(P)), "predicted": int(pred.sum()), "by_lineage": pd.Series(lin[pred]).value_counts().to_dict(), "gate": {}}
for v, mk in MK.items():
    j = [int(np.nonzero(g == m)[0][0]) for m in mk]; det = np.asarray((X[:, j] > 0).sum(1)).ravel() > 0
    a_ = det[pred & (lin == v)].mean(); b_ = det[pred & (lin != v)].mean()
    res["gate"][v] = {"markers": mk, "rate_in_lineage": round(float(a_), 3), "rate_in_other": round(float(b_), 3), "passes": bool(a_ >= 0.30 and a_ >= 2 * b_)}
print(json.dumps(res, indent=1)); json.dump(res, open(OUT, "w"), indent=1)
