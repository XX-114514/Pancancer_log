"""CoVarNet pilot input: within-parent node frequencies for whole-tissue (backbone) tumour samples of ICI atlas v2.
Sample = source | patient | timepoint (all libraries / regions / sort fractions of that sample pooled; GSE246613 CD45+/- fractions
pooled per sample, which is harmless because frequencies are within the parent class only).
usage: 12_pilot_frequency.py CELL_SCOPE NODE_CALLS NODE_MAPPING OUT_DIR [--min-parent 50] [--min-sample-cells 200]
NODE_CALLS: obs_name, node (cells without a confident node have node = Unassigned); parent class comes from NODE_MAPPING
Outputs (author format of the project's CoVarNet scripts): frequency_author_zero.tsv (node x unit, majorCluster first column),
frequency_masked.tsv (NA where the parent has < min-parent cells), parent_counts.tsv, unit_metadata.tsv"""
import argparse, json
from pathlib import Path
import numpy as np, pandas as pd
p = argparse.ArgumentParser(); p.add_argument("scope"); p.add_argument("calls"); p.add_argument("mapping"); p.add_argument("out")
p.add_argument("--min-parent", type=int, default=50); p.add_argument("--min-sample-cells", type=int, default=200); a = p.parse_args()
out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
S = pd.read_csv(a.scope, sep="\t", dtype=str, keep_default_na=False, usecols=["source", "shard", "cell_uid", "patient_key", "timepoint", "response", "scope", "capture_scope"])
S = S[S.scope.eq("backbone")]; S.index = (S.source + "::" + S.shard + "::" + S.cell_uid).to_numpy()
N = pd.read_csv(a.calls, sep="\t", dtype=str, keep_default_na=False).set_index("obs_name")
S = S.join(N[["node"]], how="inner"); print("backbone cells with calls", len(S), flush=True)
S["unit"] = S.source + "|" + S.patient_key + "|" + S.timepoint.replace("", "single")
size = S.groupby("unit").size(); keep = size.index[size >= a.min_sample_cells]; S = S[S.unit.isin(keep)]
M = pd.read_csv(a.mapping, sep="\t", dtype=str).set_index("node").majorCluster
A = S[S.node.isin(M.index)].copy(); A["class8"] = M.reindex(A.node).to_numpy()   # parent class = majorCluster of the R4 node mapping
cnt = pd.crosstab(A.node, A.unit).reindex(M.index, fill_value=0)
par = A.groupby(["class8", "unit"]).size().unstack(fill_value=0)            # parent = cells assigned to any node of the class
pc = par.reindex(M.reindex(cnt.index).to_numpy()).to_numpy()
F = cnt / np.where(pc > 0, pc, np.nan)
masked = F.where(pc >= a.min_parent)
zero = F.fillna(0.0).where(pc >= a.min_parent, 0.0)                         # author rule: undefined parent -> 0
# CLR within parent class (pseudo-count 0.5), per node shifted to a minimum of 0; units whose parent is below min-parent get the node minimum
L = np.log(cnt.astype(float) + 0.5); cls_of = M.reindex(cnt.index)
clr = L - L.groupby(cls_of.to_numpy()).transform("mean")
clr = clr.where(pc >= a.min_parent); clr = clr.sub(clr.min(1), axis=0).fillna(0.0)
const = zero.index[zero.max(1) <= zero.min(1)]                              # nodes with no variation (e.g. untrained plasma subtypes) cannot be min-max scaled
zero, masked, clr = zero.drop(index=const), masked.drop(index=const), clr.drop(index=const)
for name, X in (("frequency_author_zero.tsv", zero), ("frequency_masked.tsv", masked), ("frequency_clr_shift.tsv", clr)):
    o = X.copy(); o.columns = "unit:" + o.columns; o.insert(0, "majorCluster", M.reindex(o.index).to_numpy()); o.to_csv(out/name, sep="\t")
par.to_csv(out/"parent_counts.tsv", sep="\t")
meta = S.groupby("unit").agg(source=("source", "first"), patient=("patient_key", "first"), timepoint=("timepoint", "first"),
                             response=("response", lambda s: "|".join(sorted(set(s) - {""}))), cells=("source", "size"),
                             unassigned=("node", lambda s: int((~s.isin(M.index)).sum())))
meta.to_csv(out/"unit_metadata.tsv", sep="\t")
info = dict(units=int(len(meta)), nodes_in_mapping=int(len(M)), sources=meta.source.value_counts().to_dict(), min_parent=a.min_parent,
            parent_lt_min_fraction=round(float((pc < a.min_parent).mean()), 4), unassigned_fraction=round(float(meta.unassigned.sum() / meta.cells.sum()), 4),
            constant_nodes_dropped=list(const), nodes_kept=int(len(zero)))
json.dump(info, open(out/"frequency_summary.json", "w"), indent=1); print(json.dumps(info, indent=1))
