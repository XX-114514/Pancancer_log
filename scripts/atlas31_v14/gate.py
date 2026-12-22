"""Four module gates of the v1.4 prereg, section 3. usage: gate.py DESIGN_DIR"""
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd

d = Path(sys.argv[1])
rd = lambda f, **k: pd.read_csv(d/f, sep="\t", **k)
act = rd("assemble/sample_CM_activity.tsv", index_col=0)
meas = rd("measured.tsv", index_col=0).loc[act.index]
meta = rd("unit_meta.tsv", index_col=0).loc[act.index]
c = meas - meas.mean()
U, S, _ = np.linalg.svd(c.values, full_matrices=False)
pcs = pd.DataFrame((U*S)[:, :5], index=act.index, columns=[f"covPC{i}" for i in range(1, 6)])
rho = act.apply(lambda a: pcs.corrwith(a, method="spearman")).T
def eta(v, g):
    return float(((v.groupby(g).transform("mean")-v.mean())**2).sum()/((v-v.mean())**2).sum())
t = pd.DataFrame(dict(max_abs_cov_rho=rho.abs().max(axis=1), eta2_source=act.apply(eta, g=meta.source), eta2_oncotree=act.apply(eta, g=meta.oncotree)))
s = rd("assemble/seed_refit_matches.tsv").groupby("cm")[["best_cosine", "top15_overlap"]].min()
t["seed_cosine_min"], t["seed_overlap_min"] = s.best_cosine, s.top15_overlap
files = sorted((d/"loso").glob("loso_*.tsv"))
assert len(files) == meta.source.nunique()
lo = pd.concat([pd.read_csv(f, sep="\t") for f in files])
seen = lo.groupby(["cm", "subCluster"]).held_source.nunique()
top = rd("assemble/factor_top15_candidates.tsv")
top["loso"] = [seen.get((a, b), 0)/len(files) for a, b in zip(top.cm, top.subCluster)]
t["loso_median"] = top.groupby("cm").loso.median()
null = np.array([pd.read_csv(f, sep="\t").max_stat.iat[0] for f in sorted((d/"null").glob("perm_*.tsv"))])
assert len(null) == 200 and np.isfinite(null).all()
t["cross_lineage_r"] = rd("null/observed.tsv", index_col=0).stat
t["null_max_median"], t["null_max_q95"] = np.median(null), np.quantile(null, .95)
t["maxT_p"] = [(1+(null >= v).sum())/201 if np.isfinite(v) else np.nan for v in t.cross_lineage_r]
t["g1_seed"] = (t.seed_cosine_min >= .9) & (t.seed_overlap_min >= 12)
t["g2_coverage"] = t.max_abs_cov_rho < .4
t["g3_loso"] = t.loso_median >= .8
t["g4_perm"] = t.maxT_p < .05
t["pass_all"] = t.filter(regex=r"^g\d").all(axis=1)
net = rd("assemble/CM_network_topology_and_permutation.tsv", index_col=0)
t["net_nodes"], t["net_edges"] = net.n_network_nodes, net.n_network_edges
n5 = rd("assemble_corr05/CM_network_topology_and_permutation.tsv", index_col=0)
t["net_nodes_r05"], t["net_edges_r05"] = n5.n_network_nodes, n5.n_network_edges
t.round(4).to_csv(d/"gate.tsv", sep="\t", index_label="cm")
top.round(4).to_csv(d/"members.tsv", sep="\t", index=False)
print(t.round(3).T.to_string()); print("PASSED", list(t.index[t.pass_all]))
