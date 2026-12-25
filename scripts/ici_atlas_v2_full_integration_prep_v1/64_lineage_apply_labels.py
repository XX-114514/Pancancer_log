"""Apply hand-curated fine labels (cluster table + optional level-2 subcluster table) to every cell in a lineage
and generate acceptance/summary tables (counts, scope/source spread, CellTypist-Low & R4 agreement).

usage: 64_lineage_apply_labels.py --lineage NAME ASSEMBLE_H5AD CLUSTER_DIR LABEL_DIR OUT_DIR
       [--spec lineage_specs.json] [--subclusters SUBCLUSTER_DIR] [--key leiden_r2.5]"""
import json, argparse, time
from pathlib import Path
import numpy as np, pandas as pd, anndata as ad

p = argparse.ArgumentParser()
p.add_argument("--lineage", required=True)
p.add_argument("h5ad"); p.add_argument("cl"); p.add_argument("lab"); p.add_argument("out")
p.add_argument("--spec", default=str(Path(__file__).with_name("lineage_specs.json")))
p.add_argument("--subclusters", default="", help="Optional step-63 subcluster directory (required only if cluster_labels has SUB)")
p.add_argument("--key", default="leiden_r2.5")
p.add_argument("--annotation-version", default="ici_v2_remediated_20261217")
a = p.parse_args()

specs = json.loads(Path(a.spec).read_text())
assert a.lineage in specs, f"Unknown lineage {a.lineage}"
spec = specs[a.lineage]
out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
t0 = time.time()

cl_path = Path(a.cl) / f"cell_{a.lineage}_clusters_private.tsv.gz"
idx0 = pd.read_csv(cl_path, sep="\t", nrows=0).columns[0]
C = pd.read_csv(
    cl_path, sep="\t", index_col=0,
    usecols=lambda c: c in (idx0, "source", "scope", "final_broad", a.key, "r4_node")
)
L1 = pd.read_csv(Path(a.lab) / "cluster_labels.tsv", sep="\t").set_index("cluster")
assert set(C[a.key].unique()) <= set(L1.index), sorted(set(C[a.key].unique()) - set(L1.index))
C["fine_label"] = C[a.key].map(L1.label)
C["confidence"] = C[a.key].map(L1.confidence)
C["evidence"] = C[a.key].map(L1.evidence) if "evidence" in L1.columns else ""
C["sub"] = pd.Series(pd.NA, index=C.index, dtype="Int64")

if (L1.label == "SUB").any():
    assert a.subclusters, "cluster_labels.tsv contains SUB parents; pass --subclusters"
    assert C.index.is_unique, "Duplicate cell index in cluster table"
    S = pd.read_csv(Path(a.subclusters) / "cell_subclusters_private.tsv.gz", sep="\t", index_col=0)
    assert S.index.is_unique, "Duplicate cell index in subcluster table"
    L2 = pd.read_csv(Path(a.lab) / "sub_labels.tsv", sep="\t", dtype={"sub": str})
    C["sub"] = S["sub"].reindex(C.index).astype("Int64")
    sub_parents_expected = set(L1.index[L1.label == "SUB"].astype(int))
    sub_parents_in_l2 = set(L2["parent"].astype(int))
    assert sub_parents_expected == sub_parents_in_l2, f"SUB parents mismatch: expected {sorted(sub_parents_expected)}, in L2 {sorted(sub_parents_in_l2)}"
    for par, d in L2.groupby("parent"):
        m = C[a.key].eq(par).to_numpy()
        assert L1.loc[par, "label"] == "SUB", f"Parent {par} in sub_labels.tsv is not SUB in cluster_labels.tsv"
        # Codex P0-3 completeness assertions: 100% subcluster coverage and parent consistency
        sub_raw = C.loc[m, "sub"]
        assert sub_raw.notna().all(), f"Parent {par}: {int(sub_raw.isna().sum())} cells missing from subcluster table!"
        if "parent" in S.columns:
            par_in_s = S["parent"].reindex(C.index[m]).astype(int)
            assert (par_in_s == int(par)).all(), f"Parent {par}: mismatched parent column in subcluster table!"
        sub = sub_raw.astype(int).astype(str)
        spec_d = d[d["sub"] != "*"].set_index("sub")
        dflt_rows = d[d["sub"] == "*"]
        mapped_lab = sub.map(spec_d.label)
        mapped_conf = sub.map(spec_d.confidence)
        mapped_ev = sub.map(spec_d.evidence) if "evidence" in spec_d.columns else pd.Series("", index=sub.index)
        if len(dflt_rows):
            dflt = dflt_rows.iloc[0]
            mapped_lab = mapped_lab.fillna(dflt.label)
            mapped_conf = mapped_conf.fillna(dflt.confidence)
            if "evidence" in dflt_rows.columns:
                mapped_ev = mapped_ev.fillna(dflt.evidence)
        else:
            assert mapped_lab.notna().all(), f"Parent {par}: unmapped subclusters {sorted(set(sub[mapped_lab.isna()]))} with no '*' default"
        C.loc[m, "fine_label"] = mapped_lab.to_numpy()
        C.loc[m, "confidence"] = mapped_conf.to_numpy()
        C.loc[m, "evidence"] = mapped_ev.fillna("").to_numpy()

assert not C.fine_label.eq("SUB").any() and C.fine_label.notna().all(), "Unresolved SUB or NA labels remain"

comp_map = spec.get("compartment_map", {})
def map_comp(label):
    if label in comp_map:
        return comp_map[label]
    if str(label).startswith("Contam"):
        return "contamination"
    if str(label).startswith("Unresolved"):
        return "unresolved"
    return a.lineage

C["compartment"] = C.fine_label.map(map_comp)
ctl = ad.read_h5ad(a.h5ad, backed="r").obs["Immune_All_Low"].astype(str)
C["ct_low"] = ctl.reindex(C.index).to_numpy()
if "r4_node" not in C.columns:
    C["r4_node"] = "NA"

def agree(ref, mapping):
    if not mapping:
        return pd.Series(False, index=C.index), pd.Series(False, index=C.index)
    ok = C.fine_label.isin(mapping.keys()) & C[ref].ne("NA")
    hit = pd.Series([r in mapping.get(l, []) for l, r in zip(C.fine_label, C[ref])], index=C.index)
    return ok, hit

o4, h4 = agree("r4_node", spec.get("r4_map", {}))
oc, hc = agree("ct_low", spec.get("ct_low_map", {}))
C["agree_r4"] = np.where(o4, h4, np.nan)
C["agree_ct_low"] = np.where(oc, hc, np.nan)

C["L1_broad"] = C["final_broad"].astype(str)
C["L2_compartment"] = C["compartment"].astype(str)
C["L3_state"] = C["fine_label"].astype(str)
C["annotation_version"] = a.annotation_version
C[["source", "scope", "final_broad", "L1_broad", "L2_compartment", "L3_state", a.key, "sub", "fine_label", "compartment", "confidence", "evidence", "annotation_version"]].to_csv(
    out / f"cell_{a.lineage}_fine_private.tsv.gz", sep="\t"
)
g = C.groupby("fine_label")
T = pd.DataFrame({
    "compartment": g.compartment.first(),
    "cells": g.size(),
    "frac_of_lineage": (g.size() / len(C)).round(4),
    "conf_high": g.confidence.apply(lambda x: round(float((x == "high").mean()), 3)),
    "conf_low": g.confidence.apply(lambda x: round(float((x == "low").mean()), 3)),
    "agree_celltypist_low": g.agree_ct_low.mean().round(3),
    "agree_r4": g.agree_r4.mean().round(3),
    "n_sources_ge_50_cells": C.groupby(["fine_label", "source"]).size().ge(50).groupby(level=0).sum(),
})
T = T.join(pd.crosstab(C.fine_label, C.scope, normalize="index").round(3)).sort_values(["compartment", "cells"], ascending=[True, False])
T.to_csv(out / "fine_label_summary.tsv", sep="\t")
print(T.to_string(), flush=True)

pd.crosstab(C.fine_label, C.source).to_csv(out / "fine_label_by_source.tsv", sep="\t")
pd.crosstab(C.fine_label, C.scope).to_csv(out / "fine_label_by_scope.tsv", sep="\t")
pd.crosstab(C.fine_label, C.ct_low).to_csv(out / "fine_label_vs_celltypist_low.tsv", sep="\t")
pd.crosstab(C.fine_label, C.r4_node).to_csv(out / "fine_label_vs_r4.tsv", sep="\t")

rc = dict(
    lineage=a.lineage, key=a.key, cells=int(len(C)), labels=int(C.fine_label.nunique()),
    by_compartment=C.compartment.value_counts().to_dict(),
    by_confidence=C.confidence.value_counts().to_dict(),
    agree_celltypist_low=round(float(C.agree_ct_low.mean()), 4) if oc.any() else None,
    agree_r4=round(float(C.agree_r4.mean()), 4) if o4.any() else None,
    covered_celltypist_low=round(float(oc.mean()), 4),
    covered_r4=round(float(o4.mean()), 4),
    seconds=int(time.time() - t0)
)
json.dump(rc, open(out / "receipt.json", "w"), indent=1)
print(json.dumps(rc, indent=1), flush=True)
