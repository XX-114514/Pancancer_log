"""Relabel rerun (2026-12-12): node calls re-gated with the consensus broad labels (label-free scVI latent + Leiden + markers,
cross-checked with CellTypist) instead of scANVI pred_lineage. R4 node predictions themselves are unchanged.
mode strict: CD4T/CD8T -> T, ILC -> NK, B -> B, Myeloid -> Myeloid|Mast, Endothelial -> Endothelial, Stromal -> Fibroblast.
mode pool:   as 11_recall_nodes_pool.py (T and NK pooled for CD4T/CD8T/ILC).
Plasma nodes dropped (R4 plasma subtypes were not trained); cells labelled ambiguous / Plasma / Epithelial_malignant are never assigned.
usage: 17_recall_nodes_consensus.py NODE_CALLS_IN CONSENSUS OUT [--mode strict|pool] [--min-prob 0.5] [--old OLD_POOL_CALLS]"""
import json, argparse, numpy as np, pandas as pd
p = argparse.ArgumentParser(); p.add_argument("inp"); p.add_argument("consensus"); p.add_argument("out")
p.add_argument("--mode", default="strict", choices=["strict", "pool"]); p.add_argument("--min-prob", type=float, default=0.5); p.add_argument("--old"); a = p.parse_args()
TN = {"T"} if a.mode == "strict" else {"T", "NK"}
MAP = {"CD4T": TN, "CD8T": TN, "ILC": {"NK"} if a.mode == "strict" else {"T", "NK"}, "B": {"B"}, "Myeloid": {"Myeloid", "Mast"},
       "Endothelial": {"Endothelial"}, "Stromal": {"Fibroblast"}}
R = pd.read_csv(a.inp, sep="\t", dtype={"obs_name": str}, usecols=["obs_name", "pred_node", "prob", "class8", "scanvi_lineage"])
C = pd.read_csv(a.consensus, sep="\t", index_col=0, dtype=str); C = C.final_broad
R["final_broad"] = C.reindex(R.obs_name).to_numpy()
miss = int(R.final_broad.isna().sum()); R["final_broad"] = R.final_broad.fillna("missing")
ok = np.array([s in MAP.get(c, set()) for c, s in zip(R.class8.astype(str), R.final_broad.astype(str))])
R["consistent"] = ok; R["node"] = np.where(ok & (R.prob >= a.min_prob), R.pred_node, "Unassigned")
R.to_csv(a.out, sep="\t", index=False)
tme = ~R.final_broad.isin(["Epithelial_malignant", "ambiguous", "Plasma", "missing"])
rec = dict(mode=a.mode, cells=int(len(R)), missing_consensus=miss, assigned=round(float(R.node.ne("Unassigned").mean()), 4),
           assigned_among_tme=round(float(R.node[tme].ne("Unassigned").mean()), 4), consistent_among_tme=round(float(R.consistent[tme].mean()), 4),
           assigned_by_class=R[R.node.ne("Unassigned")].class8.value_counts().to_dict())
if a.old:
    O = pd.read_csv(a.old, sep="\t", dtype=str, usecols=["obs_name", "node", "class8"])
    rec["old_assigned_by_class"] = O[O.node.ne("Unassigned")].class8.value_counts().to_dict()
    j = O.set_index("obs_name").node.reindex(R.obs_name).to_numpy()
    rec["same_node_call_fraction"] = round(float((j == R.node.to_numpy()).mean()), 4)
    rec["old_B_nodes_now_plasma"] = int(((R.class8 == "B") & (j != "Unassigned") & (R.final_broad == "Plasma")).sum())
print(json.dumps(rec, indent=1))
