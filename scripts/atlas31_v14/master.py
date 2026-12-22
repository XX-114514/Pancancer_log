"""P0: one row per cell with L4 v1.4 labels and unit metadata. usage: master.py ROOT OUT"""
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import zarr

R, OUT = map(Path, sys.argv[1:])
G = ["B", "CD4T", "CD8T", "DC", "EC", "FibMural", "Gran", "MonoMac", "NKILC", "Plasma"]
rel = pd.read_csv(R/"atlas31_L4_v1.4/atlas31_L4_v1.4.tsv", sep="\t", keep_default_na=False)
rel["cluster"] = rel.cluster.astype(int)
parts = []
for g in G:
    d = R/"atlas31_l3_identity_v12"/g
    x = pd.read_pickle(d/"v12_named_private.pkl")[["row", "group", "l3_cluster"]]
    np.testing.assert_array_equal(x.row, np.load(d/"rows.npy"))
    x["lib"] = pd.read_pickle(d/"obs.pkl")["unit"].values
    parts.append(x)
x = pd.concat(parts, ignore_index=True).rename(columns={"l3_cluster": "cluster"})
x["cluster"] = x.cluster.astype(int)
cols = ["cluster_key", "l4_name", "l4_main_analysis", "identity_node", "state_node", "cluster_node"]
x = x.merge(rel[["group", "cluster", *cols]], on=["group", "cluster"], how="left", validate="m:1")
assert len(x) == 2375295 and x.row.is_unique and x.l4_name.notna().all()
n = x.cluster_key.value_counts()
assert (n.loc[rel.cluster_key].values == rel.cells.values).all()
x["l4_main_analysis"] = x.l4_main_analysis.astype(int).eq(1)
assert x.l4_main_analysis.sum() == 2333627

j = pd.read_csv(R/"atlas31_l2_fine_20261219/tissue_join_private.tsv.gz", sep="\t", dtype=str,
                usecols=["row", "source", "sample_id", "patient_id", "oncotree_code", "sampling_site", "treatment_status"])
j["row"] = j.row.astype(int)
x = x.merge(j, on="row", how="left", validate="1:1")
x["matched"] = x.sample_id.notna()
x["unit"] = (x.source + "|" + x.sample_id).where(x.matched)
assert x.matched.sum() == 2188044 and x.patient_id.notna().eq(x.matched).all()
# library <-> unit is one to one, so unmatched barcodes can inherit the unit in a sensitivity design only
pairs = x.loc[x.matched, ["lib", "unit"]].drop_duplicates()
assert pairs.lib.is_unique and pairs.unit.is_unique and len(pairs) == 1128
x["unit_lib"] = x.lib.map(pairs.set_index("lib").unit)
assert x.unit_lib[x.matched].eq(x.unit[x.matched]).all()
r1 = pd.read_pickle(R/"atlas31_l3_v1_1_20261220/l3_lineage_r1_private.pkl")
x = x.merge(r1, on="row", how="left", validate="1:1")

z = zarr.open(str(R/"from_WEHI_20261107/zarr/integration_v2.zarr"), mode="r")["obs"]
def col(k):
    c = np.asarray(z[k]["categories"][:], dtype=object)
    return pd.Categorical.from_codes(z[k]["codes"][:], c)
s = pd.DataFrame({k: col(k) for k in ["source", "sample_id", "capture_scope", "patient_id_rule"]}).astype(str).drop_duplicates()
s.index = s.source + "|" + s.sample_id
assert s.index.is_unique
x["admit"] = x.l4_main_analysis & x.matched
assert x.admit.sum() == 2152883

m = x[x.matched]
key = ["source", "patient_id", "oncotree_code", "sampling_site", "treatment_status"]
assert m.groupby("unit")[key].nunique(dropna=False).max().max() == 1
u = m.drop_duplicates("unit").set_index("unit")[key + ["lib"]].sort_index()
u = u.rename(columns=dict(patient_id="patient", oncotree_code="oncotree", sampling_site="site", treatment_status="treatment"))
u["capture_scope"], u["patient_id_rule"] = s.capture_scope.loc[u.index], s.patient_id_rule.loc[u.index]
ok = {"whole_tissue", "whole_tissue_viable_cells", "whole_tissue_viable_cell_FACS", "source_gate_v7_qualified"}
u["composition_valid"] = u.capture_scope.isin(ok)
assert u.composition_valid.all()
assert u.groupby("patient").source.nunique().max() == 1

x = x.drop(columns=["patient_id", "oncotree_code", "sampling_site", "treatment_status"])
for c in ["group", "cluster_key", "l4_name", "identity_node", "state_node", "cluster_node", "source", "unit", "unit_lib", "sample_id", "l3_lineage_r1"]:
    x[c] = x[c].astype("category")
x.to_pickle(OUT/"master_v14_private.pkl")
u.to_csv(OUT/"units_private.tsv", sep="\t")
# match loss by lineage and by v1.4 cluster: is the unmatched set random with respect to labels?
loss = x.groupby("group", observed=True).agg(cells=("row", "size"), main=("l4_main_analysis", "sum"), matched=("matched", "sum"), admit=("admit", "sum"))
loss["unmatched_known_library"] = (x.unit_lib.notna() & ~x.matched).groupby(x.group, observed=True).sum()
loss.to_csv(OUT/"p0_groups.tsv", sep="\t")
c = x[x.unit_lib.notna()].groupby(["group", "cluster_key"], observed=True).matched.agg(["size", "mean"])
c.to_csv(OUT/"p0_cluster_match.tsv", sep="\t")
t = x[x.admit & x.group.isin(["CD4T", "CD8T", "NKILC"])]
pd.crosstab(t.group.astype(str), t.l3_lineage_r1.astype(str)).to_csv(OUT/"p0_cd4_cd8.tsv", sep="\t")
rep = dict(cells=len(x), main=int(x.l4_main_analysis.sum()), matched=int(x.matched.sum()), admit=int(x.admit.sum()),
           unmatched_known_library=int((x.unit_lib.notna() & ~x.matched).sum()), no_library_match=int(x.unit_lib.isna().sum()),
           units=len(u), patients=int(u.patient.nunique()), sources=int(u.source.nunique()), oncotree=int(u.oncotree.nunique()),
           capture=u.capture_scope.value_counts().to_dict(), patient_rule=u.patient_id_rule.value_counts().to_dict(),
           treatment=u.treatment.value_counts().to_dict())
(OUT/"p0.json").write_text(json.dumps(rep, indent=1))
print(json.dumps(rep, indent=1)); print(loss.to_string()); print("PASS master")
