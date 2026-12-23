"""Collect the 13 modules: module-level verdicts and the four individual criteria.
usage: combine13.py NEW_BASE OLD_BASE"""
import json, sys
from pathlib import Path
import numpy as np
import pandas as pd

N = Path(sys.argv[1]); B = Path(sys.argv[2])
rd = lambda f, **k: pd.read_csv(f, sep="\t", **k)
ov = rd(N/"module_overview.tsv").set_index("cm")
rows, cand = [], []
for m in ov.index:
    C = N/f"comm_{m}"
    if not (C/"complete.json").exists():
        rows.append(dict(cm=m, label=ov.label[m], status="not run")); continue
    rep = json.loads((C/"complete.json").read_text())
    if rep.get("testable_pairs", 0) == 0:
        rows.append(dict(cm=m, label=ov.label[m], status="no testable node pair", **rep)); continue
    t = rd(C/"association.tsv")
    gn = rd(C/"gene_null.tsv"); gj = json.loads((C/"gene_null.json").read_text())
    t = t.merge(gn[["sender", "receiver", "random_abs_q95"]], on=["sender", "receiver"], how="left")
    t["criterion_3_gene_null"] = t.rho.abs() > t.random_abs_q95
    t["criterion_4_not_marker"] = ~t.marker
    t["passes_all_four"] = (t.criterion_1_maxT & t.criterion_2_sources
                            & t.criterion_3_gene_null & t.criterion_4_not_marker)
    t.round(5).to_csv(C/"association_scored.tsv", sep="\t", index=False)
    k = t[t.passes_all_four].copy(); k.insert(0, "cm", m); k.insert(1, "label", ov.label[m])
    cand.append(k)
    rows.append(dict(cm=m, label=ov.label[m], status="run", members=rep["members"],
                     ordered_pairs=rep["ordered_cross_lineage_pairs"], testable_pairs=rep["testable_pairs"],
                     tests=rep["tests"], covariate=rep["covariate"], maxT_hits=rep["maxT_hits"],
                     pairs_with_maxT_hit=rep["pairs_with_maxT_hit"], marker_flagged=rep["marker_flagged"],
                     random_median_rho=gj["random_median_rho"], lr_median_rho=gj["lr_median_rho"],
                     median_difference=gj["median_difference"],
                     random_abs_q95=gj["random_abs_q95"], lr_abs_q95=gj["lr_abs_q95"],
                     module_verdict=gj["module_verdict"], candidates=int(t.passes_all_four.sum())))
s = pd.DataFrame(rows)
s.to_csv(N/"summary13.tsv", sep="\t", index=False)
print(s.to_string(index=False), flush=True)
if cand:
    c = pd.concat(cand, ignore_index=True).sort_values(["cm", "maxT_pair_p"])
    c.round(5).to_csv(N/"candidates13.tsv", sep="\t", index=False)
    print("\n=== entries passing all four criteria ===")
    print(c[["cm", "label", "sender", "receiver", "interaction", "rho", "maxT_pair_p",
             "units", "sources_same_sign", "sources_ge10", "random_abs_q95", "ambient"]].round(4).to_string(index=False))
else:
    print("\nno entry passes all four criteria")
