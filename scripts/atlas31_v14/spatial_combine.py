"""Combine the three panels' proximity results: maxT across every test of this round, then the pre-registered
per-panel and candidate-level verdicts. usage: spatial_combine.py BASE PANEL [PANEL ...]"""
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd

B = Path(sys.argv[1]); PANELS = sys.argv[2:]
OUT = B/"combined"; OUT.mkdir(exist_ok=True)

obs, null, lab, tabs = [], [], [], []
for p in PANELS:
    f = B/p/"prox"/"pooled_null.npz"
    s = B/p/"prox"/"summary.tsv"
    if s.exists():
        t = pd.read_csv(s, sep="\t"); t.insert(0, "panel", p); tabs.append(t)
    if not f.exists():
        print("no pooled null for", p, flush=True); continue
    z = np.load(f)
    obs.append(z["obs"]); null.append(z["null"]); lab += [f"{p}|{k}" for k in z["keys"]]
obs = np.concatenate(obs); null = np.vstack(null)
# maxT over the whole family, permutation indices aligned across tests
maxt = null.max(0)
p_maxt = (1 + (maxt[None, :] >= obs[:, None]).sum(1))/(null.shape[1] + 1)
mt = pd.DataFrame(dict(test=lab, pooled_obs=obs, maxT_p=p_maxt,
                       family_null_q95=float(np.quantile(maxt, .95))))
mt[["panel", "pair", "radius"]] = mt.test.str.split("|", expand=True)
mt.radius = mt.radius.astype(float)
mt.round(5).to_csv(OUT/"maxT.tsv", sep="\t", index=False)
print(mt[["panel", "pair", "radius", "pooled_obs", "maxT_p", "family_null_q95"]].round(4).to_string(index=False))

# the pre-registered control statistic: repeat the main test with each control gene, so one value per gene
# (median across units of its per-unit median), then the 95th percentile over the 20 genes. The per-panel
# summary.tsv took the 95th percentile over (gene, unit) pairs, which mixes aggregation levels: both reported.
ctrl = {}
for p_ in PANELS:
    f = B/p_/"prox"/"marker_controls.tsv"
    if not f.exists():
        continue
    c = pd.read_csv(f, sep="\t")
    for pair, g in c.groupby("pair"):
        per_gene = g.groupby(["gene", "unit"]).log2_enrich.median().dropna().groupby("gene").median()
        per_gene_unit = g.groupby(["gene", "unit"]).log2_enrich.median().dropna()
        ctrl[(p_, pair)] = (float(np.quantile(per_gene, .95)) if len(per_gene) else np.nan,
                            float(np.quantile(per_gene_unit, .95)) if len(per_gene_unit) else np.nan,
                            int(len(per_gene)))

T = pd.concat(tabs, ignore_index=True)
cand = T[(T.kind == "candidate") & (T.radius == 30.0)].merge(
    mt[["panel", "pair", "radius", "maxT_p"]], on=["panel", "pair", "radius"], how="left")
cand["control_q95_gene"] = [ctrl.get((r.panel, r.pair), (np.nan,)*3)[0] for r in cand.itertuples()]
cand["control_q95_gene_unit"] = [ctrl.get((r.panel, r.pair), (np.nan,)*3)[1] for r in cand.itertuples()]
cand["control_genes"] = [ctrl.get((r.panel, r.pair), (np.nan,)*3)[2] for r in cand.itertuples()]
cand["c1_positive"] = cand.median_log2_enrich > 0
cand["c2_maxT"] = cand.maxT_p < .05
cand["c3_beats_control"] = cand.median_log2_enrich > cand.control_q95_gene
cand["c3_strict_gene_unit"] = cand.median_log2_enrich > cand.control_q95_gene_unit
cand["c4_units"] = (cand.frac_units_positive >= .6) & (cand.units_positive >= 3)
cand["criteria_passed"] = cand[["c1_positive", "c2_maxT", "c3_beats_control", "c4_units"]].sum(axis=1)
cand["panel_pass"] = cand.criteria_passed == 4
cand.round(4).to_csv(OUT/"panel_verdicts.tsv", sep="\t", index=False)
print(cand[["panel", "pair", "median_log2_enrich", "control_q95_gene", "control_q95_gene_unit",
            "frac_units_positive", "units", "maxT_p", "criteria_passed", "panel_pass",
            "c3_strict_gene_unit"]].round(3).to_string(index=False))

verdict = {}
for pair, g in cand.groupby("pair"):
    n = int(g.panel_pass.sum())
    verdict[pair] = dict(panels_tested=int(len(g)), panels_pass=n,
                         verdict="spatially supported" if n >= 2 else ("partial" if n == 1 else "not supported"),
                         per_panel={r.panel: dict(log2_enrich=round(float(r.median_log2_enrich), 4),
                                                  control_q95_gene=round(float(r.control_q95_gene), 4),
                                                  control_q95_gene_unit=round(float(r.control_q95_gene_unit), 4),
                                                  frac_units_positive=round(float(r.frac_units_positive), 3),
                                                  units=int(r.units), maxT_p=round(float(r.maxT_p), 4),
                                                  criteria=int(r.criteria_passed)) for r in g.itertuples()})
(OUT/"complete.json").write_text(json.dumps(verdict, indent=1))
print(json.dumps(verdict, indent=1))
print("PASS spatial_combine")
