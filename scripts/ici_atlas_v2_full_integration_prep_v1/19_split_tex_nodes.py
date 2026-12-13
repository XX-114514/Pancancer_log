"""Tex split (pre-registered 2026-12-13): split the R4 node CD8T_Tex_LAG3 into two nodes using the fine T/NK labels,
CD8T_Tex_term (fine_label CD8_Tex) and CD8T_Tex_GZMK (fine_label CD8_Tex_GZMK). Cells under that node with any other fine
label become Unassigned. Every other node is untouched. Writes new node calls and an extended node mapping.
usage: 19_split_tex_nodes.py NODE_CALLS_IN TNK_FINE NODE_MAPPING_IN OUT_CALLS OUT_MAPPING [--node CD8T_Tex_LAG3]"""
import json, argparse, numpy as np, pandas as pd
p = argparse.ArgumentParser(); [p.add_argument(x) for x in ("calls", "fine", "mapping", "out_calls", "out_mapping")]
p.add_argument("--node", default="CD8T_Tex_LAG3"); a = p.parse_args()
SPLIT = {"CD8_Tex": "CD8T_Tex_term", "CD8_Tex_GZMK": "CD8T_Tex_GZMK"}
R = pd.read_csv(a.calls, sep="\t", dtype=str, keep_default_na=False)
F = pd.read_csv(a.fine, sep="\t", index_col=0, dtype=str, keep_default_na=False)
tgt = R.node.eq(a.node).to_numpy()
fl = F.fine_label.reindex(R.obs_name[tgt]).fillna("missing").to_numpy()
cf = F.confidence.reindex(R.obs_name[tgt]).fillna("missing").to_numpy()
new = np.array([SPLIT.get(x, "Unassigned") for x in fl])
R.loc[tgt, "node"] = new; R.loc[tgt, "tnk_fine_label"] = fl; R.loc[tgt, "tnk_confidence"] = cf
R.to_csv(a.out_calls, sep="\t", index=False)
M = pd.read_csv(a.mapping, sep="\t", dtype=str)
cls = M.set_index("node").majorCluster.get(a.node, "CD8T")
M = M[M.node.ne(a.node)]
M = pd.concat([M, pd.DataFrame(dict(node=list(SPLIT.values()), majorCluster=cls))], ignore_index=True).sort_values("node")
M.to_csv(a.out_mapping, sep="\t", index=False)
print(json.dumps(dict(node=a.node, cells_under_node=int(tgt.sum()), kept=int((new != "Unassigned").sum()),
                      by_new_node=pd.Series(new).value_counts().to_dict(),
                      by_fine_label=pd.Series(fl).value_counts().head(12).to_dict(),
                      confidence_of_kept=pd.Series(cf[new != "Unassigned"]).value_counts().to_dict(),
                      nodes_in_mapping=int(len(M))), indent=1))
