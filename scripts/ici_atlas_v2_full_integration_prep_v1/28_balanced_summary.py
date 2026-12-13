#!/usr/bin/env python
"""Source-balanced refit, step 4 (pre-registered 2026-12-14): aggregate the draws.

Reports, per module (named by the full-fit module it matched): the matching cosine, the distribution of per-source and
joint permutation p across draws, and the fraction of draws in which the pre-registered direction rule is met
(>= 2 sources same sign with per-source p < 0.05).
usage: 28_balanced_summary.py DRAW_ROOT K OUT_PREFIX"""
import sys
from pathlib import Path
import numpy as np, pandas as pd

root, K, pref = Path(sys.argv[1]), sys.argv[2], sys.argv[3]
paired, match, rule = [], [], []
for d in sorted(root.glob(f"K{K}/draw*")):
    f = d / "paired" / "paired_module_change.tsv"
    if not f.is_file():
        continue
    P = pd.read_csv(f, sep="\t"); P["draw"] = d.name
    paired.append(P)
    M = pd.read_csv(d / "match.tsv", sep="\t"); M["draw"] = d.name
    match.append(M)
    r = pd.read_csv(d / "paired" / "direction_consistency_main.tsv", sep="\t"); r["draw"] = d.name
    rule.append(r)
assert paired, f"no draws under {root}/K{K}"
P = pd.concat(paired, ignore_index=True); M = pd.concat(match, ignore_index=True); R = pd.concat(rule, ignore_index=True)
n = P.draw.nunique()

q = lambda s: pd.Series({"median": s.median(), "q25": s.quantile(.25), "q75": s.quantile(.75),
                         "min": s.min(), "max": s.max()})
main = P[P.contrast.eq("main")]
per_source = (main[main.source.ne("ALL_equal_weight")].groupby(["module", "source"])
              .perm_p.apply(q).unstack().reset_index())
per_source["frac_p_lt_05"] = (main[main.source.ne("ALL_equal_weight")]
                              .groupby(["module", "source"]).perm_p.apply(lambda s: (s < .05).mean()).to_numpy())
joint = main[main.source.eq("ALL_equal_weight")]
summary = joint.groupby("module").perm_p.apply(q).unstack()
summary["joint_frac_p_lt_05"] = joint.groupby("module").perm_p.apply(lambda s: (s < .05).mean())
summary["joint_median_delta"] = joint.groupby("module").mean_delta.median()
summary["rule_up_frac"] = R.groupby("module").treatment_effect_rule.apply(lambda s: s.eq("up").mean())
summary["rule_down_frac"] = R.groupby("module").treatment_effect_rule.apply(lambda s: s.eq("down").mean())
summary["match_cosine_median"] = M.groupby("full").cosine.median()
summary["match_cosine_min"] = M.groupby("full").cosine.min()
summary["draws"] = n
summary.reset_index().to_csv(f"{pref}_summary.tsv", sep="\t", index=False)
per_source.to_csv(f"{pref}_per_source.tsv", sep="\t", index=False)
pd.set_option("display.width", 200)
print(f"K={K}  draws={n}")
print(summary[["median", "q25", "q75", "joint_frac_p_lt_05", "rule_up_frac", "rule_down_frac",
               "match_cosine_median", "match_cosine_min"]].round(3).to_string())
print()
print(per_source.round(3).to_string(index=False))
