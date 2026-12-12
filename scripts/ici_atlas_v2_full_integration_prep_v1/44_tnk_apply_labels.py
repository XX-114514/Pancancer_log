"""Apply the hand-set T/NK fine labels (r3 cluster table + level-2 sub-cluster table) to every T/NK cell and write the
summary / acceptance tables of the plan (counts, scope and source spread, agreement with CellTypist-Low and R4 nodes).
usage: 44_tnk_apply_labels.py CLUSTER_DIR SUBCLUSTER_DIR LABEL_DIR OUT_DIR [--key leiden_r3]"""
import sys, json, argparse, time
from pathlib import Path
import numpy as np, pandas as pd
p = argparse.ArgumentParser(); p.add_argument("cl"); p.add_argument("subc"); p.add_argument("lab"); p.add_argument("out"); p.add_argument("--key", default="leiden_r3")
a = p.parse_args(); out = Path(a.out); out.mkdir(parents=True, exist_ok=True); t0 = time.time()
C = pd.read_csv(Path(a.cl) / "cell_tnk_clusters_private.tsv.gz", sep="\t", index_col=0, usecols=lambda c: c in ("", "Unnamed: 0", "source", "scope", "final_broad", a.key, "r4_node"))
S = pd.read_csv(Path(a.subc) / "cell_subclusters_private.tsv.gz", sep="\t", index_col=0)
L1 = pd.read_csv(Path(a.lab) / "r3_cluster_labels.tsv", sep="\t").set_index("cluster"); L2 = pd.read_csv(Path(a.lab) / "sub_labels.tsv", sep="\t", dtype={"sub": str})
assert set(C[a.key].unique()) <= set(L1.index), sorted(set(C[a.key].unique()) - set(L1.index))
C["fine_label"] = C[a.key].map(L1.label); C["confidence"] = C[a.key].map(L1.confidence); C["sub"] = S["sub"].reindex(C.index)
for par, d in L2.groupby("parent"):
    m = C[a.key].eq(par).to_numpy(); assert (L1.loc[par, "label"] == "SUB")
    sub = C.loc[m, "sub"].astype("Int64").astype(str); dflt = d[d["sub"] == "*"].iloc[0]; spec = d[d["sub"] != "*"].set_index("sub")
    C.loc[m, "fine_label"] = sub.map(spec.label).fillna(dflt.label).to_numpy(); C.loc[m, "confidence"] = sub.map(spec.confidence).fillna(dflt.confidence).to_numpy()
assert not C.fine_label.eq("SUB").any() and C.fine_label.notna().all()
grp = lambda l: ("CD8" if l.startswith("CD8_") else "CD4" if l.startswith("CD4_") else "NK_ILC" if l.startswith(("NK_", "ILC")) else "unconventional_T" if l in ("MAIT", "gdT")
                 else "contamination" if l.startswith("Contam") else "unresolved")
C["compartment"] = C.fine_label.map(grp)
# agreement with reference annotations (labels without a counterpart in a reference are left out of that reference's agreement)
R4 = {"CD8_Tn": ["CD8T_naive_CCR7"], "CD4_Tn": ["CD4T_naive_CCR7"], "CD4_Tcm/Tm": ["CD4T_Tm_IL7R", "CD4T_naive_CCR7"], "CD8_Tcm/Tm": ["CD8T_naive_CCR7", "CD8T_Tem_GZMK"],
      "CD8_Tem_GZMK": ["CD8T_Tem_GZMK"], "CD8_Trm": ["CD8T_Tem_GZMK"], "CD8_Temra": ["CD8T_Temra_GZMH"], "CD8_Tex": ["CD8T_Tex_LAG3"], "CD8_Tex_GZMK": ["CD8T_Tex_LAG3", "CD8T_Tem_GZMK"],
      "CD4_Treg": ["CD4T_Treg_FOXP3"], "CD4_Tfh": ["CD4T_Tfh-like_CXCL13"], "CD4_Tph/Th1-CXCL13": ["CD4T_Tfh-like_CXCL13"], "CD4_prolif": ["CD4T_prolif_MKI67"],
      "CD8_prolif": ["CD8T_prolif_MKI67"], "NK_CD56bright": ["ILC_NK-CD56bright_XCL1"], "NK_CD56dim": ["ILC_NK-CD56dim_FCGR3A"], "ILC": ["ILC_NK-CD56bright_XCL1"]}
CT = {"CD8_Tn": ["Tcm/Naive cytotoxic T cells"], "CD4_Tn": ["Tcm/Naive helper T cells"], "CD4_Tcm/Tm": ["Tcm/Naive helper T cells", "Tem/Effector helper T cells"],
      "CD8_Tcm/Tm": ["Tcm/Naive cytotoxic T cells", "Tem/Trm cytotoxic T cells"], "CD8_Tem_GZMK": ["Tem/Trm cytotoxic T cells"], "CD8_Trm": ["Tem/Trm cytotoxic T cells", "Trm cytotoxic T cells"],
      "CD8_Tex": ["Tem/Trm cytotoxic T cells", "Trm cytotoxic T cells"], "CD8_Tex_GZMK": ["Tem/Trm cytotoxic T cells"], "CD8_Temra": ["Tem/Temra cytotoxic T cells"],
      "CD4_Treg": ["Regulatory T cells"], "CD4_Tfh": ["Follicular helper T cells", "Tem/Effector helper T cells"], "CD4_Th17": ["Type 17 helper T cells", "Tem/Effector helper T cells"],
      "CD4_CTL": ["Memory CD4+ cytotoxic T cells", "Tem/Temra cytotoxic T cells"], "MAIT": ["MAIT cells"], "gdT": ["gamma-delta T cells", "CRTAM+ gamma-delta T cells"],
      "NK_CD56bright": ["CD16- NK cells", "NK cells"], "NK_CD56dim": ["CD16+ NK cells", "NK cells"], "ILC": ["ILC", "ILC1", "ILC2", "ILC3"]}
import anndata as ad
ctl = ad.read_h5ad(Path(a.cl).parent / "assemble" / "counts_tnk.h5ad", backed="r").obs["Immune_All_Low"].astype(str)
C["ct_low"] = ctl.reindex(C.index).to_numpy()
def agree(ref, M):
    ok = C.fine_label.isin(M.keys()); hit = pd.Series([r in M.get(l, []) for l, r in zip(C.fine_label, C[ref])], index=C.index)
    return ok, hit
o4, h4 = agree("r4_node", R4); oc, hc = agree("ct_low", CT)
C["agree_r4"] = np.where(o4, h4, np.nan); C["agree_ct_low"] = np.where(oc, hc, np.nan)
C[["source", "scope", "final_broad", a.key, "sub", "fine_label", "compartment", "confidence"]].to_csv(out / "cell_tnk_fine_private.tsv.gz", sep="\t")
g = C.groupby("fine_label")
T = pd.DataFrame({"compartment": g.compartment.first(), "cells": g.size(), "frac_of_TNK": (g.size() / len(C)).round(4),
                  "conf_high": g.confidence.apply(lambda x: round(float((x == "high").mean()), 3)), "conf_low": g.confidence.apply(lambda x: round(float((x == "low").mean()), 3)),
                  "agree_celltypist_low": g.agree_ct_low.mean().round(3), "agree_r4": g.agree_r4.mean().round(3),
                  "n_sources_ge_50_cells": C.groupby(["fine_label", "source"]).size().ge(50).groupby(level=0).sum()})
T = T.join(pd.crosstab(C.fine_label, C.scope, normalize="index").round(3)).sort_values(["compartment", "cells"], ascending=[True, False])
T.to_csv(out / "fine_label_summary.tsv", sep="\t"); print(T.to_string(), flush=True)
pd.crosstab(C.fine_label, C.source).to_csv(out / "fine_label_by_source.tsv", sep="\t")
pd.crosstab(C.fine_label, C.scope).to_csv(out / "fine_label_by_scope.tsv", sep="\t")
pd.crosstab(C.fine_label, C.ct_low).to_csv(out / "fine_label_vs_celltypist_low.tsv", sep="\t"); pd.crosstab(C.fine_label, C.r4_node).to_csv(out / "fine_label_vs_r4.tsv", sep="\t")
rc = dict(cells=int(len(C)), labels=int(C.fine_label.nunique()), by_compartment=C.compartment.value_counts().to_dict(), by_confidence=C.confidence.value_counts().to_dict(),
          agree_celltypist_low=round(float(C.agree_ct_low.mean()), 4), agree_r4=round(float(C.agree_r4.mean()), 4),
          covered_celltypist_low=round(float(oc.mean()), 4), covered_r4=round(float(o4.mean()), 4), seconds=int(time.time() - t0))
json.dump(rc, open(out / "receipt.json", "w"), indent=1); print(json.dumps(rc, indent=1))
