"""Pilot deviation (2026-12-10): re-derive node calls with lineage agreement checked at the R4 pool level instead of the class level.
Reason: 170k backbone cells that scANVI calls NK were called T by the R4 model; the T/NK boundary of the author-derived broad labels is
not reliable, so strict class matching discards T-cell calls. Plasma nodes are dropped (R4 refined plasma subtypes were not trained).
usage: 11_recall_nodes_pool.py NODE_CALLS_IN NODE_CALLS_OUT [--min-prob 0.5]"""
import sys, json, argparse, numpy as np, pandas as pd
p = argparse.ArgumentParser(); p.add_argument("inp"); p.add_argument("out"); p.add_argument("--min-prob", type=float, default=0.5); a = p.parse_args()
POOL = {"CD4T": {"T", "NK"}, "CD8T": {"T", "NK"}, "ILC": {"T", "NK"}, "B": {"B"}, "Myeloid": {"Myeloid", "Mast"},
        "Endothelial": {"Endothelial"}, "Stromal": {"Fibroblast", "Pericyte_SMC"}}
R = pd.read_csv(a.inp, sep="\t", dtype={"obs_name": str})
ok = np.array([s in POOL.get(c, set()) for c, s in zip(R.class8.astype(str), R.scanvi_lineage.astype(str))])
R["consistent_pool"] = ok; R["node"] = np.where(ok & (R.prob >= a.min_prob), R.pred_node, "Unassigned")
R.to_csv(a.out, sep="\t", index=False)
tme = ~R.scanvi_lineage.isin(["Epithelial_malignant", "Unlabelled", "Plasma"])
print(json.dumps(dict(cells=int(len(R)), assigned=round(float(R.node.ne("Unassigned").mean()), 4), assigned_among_tme_lineages=round(float(R.node[tme].ne("Unassigned").mean()), 4),
                      pool_consistent_among_tme=round(float(R.consistent_pool[tme].mean()), 4))))
