"""Partial MOFA checks only. No permutation, stability or release claims."""
from pathlib import Path
import pandas as pd

d = Path(__file__).parent
cd = pd.read_table(d/"coldata.tsv")
z = pd.read_table(d/"fit/factors.tsv", index_col=0)
assert z.shape == (1085,10) and z.index.is_unique and z.notna().all().all()
tech = cd.groupby("donor_id").agg(cells=("cell_counts","sum"), umi=("umi_per_cell","median"),
                                  genes=("genes_detected","median"), views=("n_views","max")).loc[z.index]
stats = pd.read_table(d/"fit/factor_stat.tsv", index_col=0).loc[z.columns]
for name in tech:
    stats["rho_"+name] = z.corrwith(tech[name], method="spearman")
stats["max_abs_rho"] = stats.filter(like="rho_").abs().max(axis=1)
stats["multiview"] = stats.n_views_pass >= 2
stats["technical_ok"] = stats.max_abs_rho < .4
stats.to_csv(d/"factor_checks.tsv", sep="\t", index_label="factor",float_format="%.6f")
