"""Read-only: which ICI sources/patients have tumour samples at more than one treatment timepoint after v2 admission.
usage: 09_paired_timepoint_audit.py CELL_SCOPE_TSV OUT_DIR [--min-cells 200]"""
import sys, argparse, pandas as pd
from pathlib import Path
p = argparse.ArgumentParser(); p.add_argument("scope"); p.add_argument("out"); p.add_argument("--min-cells", type=int, default=200); a = p.parse_args()
out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
C = pd.read_csv(a.scope, sep="\t", dtype=str, keep_default_na=False, usecols=["source", "library_key", "patient_key", "timepoint", "tissue_class", "response", "capture_scope", "scope", "broad_lineage"])
print("timepoint values by source:"); print(C[C.scope.ne("excluded")].groupby("source").timepoint.apply(lambda s: s.value_counts().head(6).to_dict()).to_string())
T = C[C.scope.isin(["backbone", "query_tumour"])]
smp = T.groupby(["source", "patient_key", "timepoint", "scope"], observed=True).agg(cells=("library_key", "size"), libraries=("library_key", "nunique"), response=("response", lambda s: "|".join(sorted(set(s) - {""}))[:40])).reset_index()
smp = smp[smp.cells >= a.min_cells]
pt = smp.groupby(["source", "patient_key"]).agg(n_tp=("timepoint", lambda s: len(set(s) - {""})), tps=("timepoint", lambda s: "|".join(sorted(set(s)))), resp=("response", "first"), scope=("scope", "first")).reset_index()
S = pt.groupby("source").agg(scope=("scope", "first"), patients=("patient_key", "size"), patients_ge2_timepoints=("n_tp", lambda s: int((s >= 2).sum())),
                             with_response=("resp", lambda s: int((s != "").sum())), timepoint_sets=("tps", lambda s: str(s.value_counts().head(4).to_dict())[:120]))
S["tumour_samples"] = smp.groupby("source").size()
print(S.to_string()); S.to_csv(out / "paired_timepoints_by_source.tsv", sep="\t")
print("TOTAL patients", int(S.patients.sum()), "| >=2 timepoints", int(S.patients_ge2_timepoints.sum()), "| tumour samples", int(S.tumour_samples.sum()))
pd.crosstab(T.source, T.broad_lineage).to_csv(out / "tumour_scope_lineage_by_source.tsv", sep="\t")
