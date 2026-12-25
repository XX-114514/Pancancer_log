"""Merge per-lineage fine annotations back onto the full v3 consensus atlas (4,933,574 admitted cells)
with zero dropped or duplicated cells, retaining provenance, confidence, and stability_tier.

Supports partial merges (e.g., T/NK + Myeloid ready while B/Plasma/Stromal/Endothelial are pending):
- Mast (v3 final_broad == Mast) -> Mast_TPSAB1 (compartment=Mast, confidence=high, stability_tier=broad_consensus)
- ambiguous -> Unresolved_broad_ambiguous (compartment=unresolved, confidence=low, stability_tier=qc_flag)
- Any lineage not yet supplied -> Broad_<final_broad>_pending (explicitly flagged so downstream never mistakes it for fine).

usage: 67_merge_atlas_labels.py CONSENSUS OUT_DIR
       --lineage tnk=v4_tnk/labels_v1/cell_tnk_fine_private.tsv.gz
       --lineage myeloid=v4_myeloid/labels_v1/cell_myeloid_fine_private.tsv.gz ...
       [--stability myeloid=v4_myeloid/stability_v1/label_stability_tier.tsv ...]"""
import json, argparse, time
from pathlib import Path
import numpy as np, pandas as pd

p = argparse.ArgumentParser()
p.add_argument("cons"); p.add_argument("out")
p.add_argument("--lineage", action="append", default=[], help="name=path_to_cell_fine_private.tsv.gz (repeatable)")
p.add_argument("--stability", action="append", default=[], help="name=path_to_label_stability_tier.tsv (repeatable)")
p.add_argument("--annotation-version", default="ici_v2_remediated_20261217")
a = p.parse_args()

out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
t0 = time.time()

b_idx0 = pd.read_csv(a.cons, sep="\t", nrows=0).columns[0]
B = pd.read_csv(
    a.cons, sep="\t", index_col=0,
    usecols=lambda c: c in (b_idx0, "source", "scope", "final_broad")
)
assert B.index.is_unique, "Duplicate cell IDs in consensus file"

# Initialize defaults from v3 broad consensus (4-tier Codex schema: L1_broad / L2_compartment / L3_state)
B["L1_broad"] = B.final_broad.astype(str)
B["fine_label"] = "Broad_" + B.final_broad.astype(str) + "_pending"
B["compartment"] = B.final_broad.astype(str)
B["confidence"] = "pending"
B["evidence"] = ""
B["label_source"] = "v3_broad_pending"
B["stability_tier"] = "pending"
B["loso_passed"] = pd.Series(pd.NA, index=B.index, dtype="object")
B["annotation_version"] = a.annotation_version

is_mast = B.final_broad.eq("Mast")
B.loc[is_mast, ["fine_label", "compartment", "confidence", "evidence", "label_source", "stability_tier"]] = [
    "Mast_TPSAB1", "Mast", "high", "Broad consensus Mast cluster (TPSAB1/CPA3/KIT/CellTypist Mast)", "v3_broad_mast", "broad_consensus"
]
is_amb = B.final_broad.eq("ambiguous")
B.loc[is_amb, ["fine_label", "compartment", "confidence", "evidence", "label_source", "stability_tier"]] = [
    "Unresolved_broad_ambiguous", "unresolved", "low", "Broad ambiguous or multi-lineage mixed doublet cluster", "v3_broad_ambiguous", "qc_flag"
]

stab_maps = {}
loso_maps = {}
for item in a.stability:
    name, path = item.split("=", 1)
    df = pd.read_csv(path, sep="\t")
    stab_maps[name] = dict(zip(df.fine_label.astype(str), df.stability_tier.astype(str)))
    if "loso_passed" in df.columns:
        loso_maps[name] = dict(zip(df.fine_label.astype(str), df.loso_passed.tolist()))

assigned = pd.Series(False, index=B.index)
provenance = {}
for item in a.lineage:
    name, path = item.split("=", 1)
    f_hdr = pd.read_csv(path, sep="\t", nrows=0).columns.tolist()
    f_idx0 = f_hdr[0]
    F = pd.read_csv(path, sep="\t", index_col=0, usecols=lambda c: c in (f_idx0, "fine_label", "compartment", "confidence", "evidence"))
    assert F.index.is_unique, f"Duplicate cell IDs in {name}: {path}"
    missing = F.index.difference(B.index)
    assert len(missing) == 0, f"{name} has {len(missing)} cells absent from v3 consensus"
    overlap = assigned.loc[F.index]
    assert not overlap.any(), f"{name} overlaps {int(overlap.sum())} cells already assigned by another lineage"
    B.loc[F.index, "fine_label"] = F.fine_label.astype(str).to_numpy()
    B.loc[F.index, "compartment"] = F.compartment.astype(str).to_numpy()
    B.loc[F.index, "confidence"] = F.confidence.astype(str).to_numpy()
    if "evidence" in F.columns:
        B.loc[F.index, "evidence"] = F.evidence.fillna("").astype(str).to_numpy()
    B.loc[F.index, "label_source"] = f"fine_{name}"
    if name in stab_maps:
        B.loc[F.index, "stability_tier"] = F.fine_label.astype(str).map(stab_maps[name]).fillna("ungraded").to_numpy()
    else:
        B.loc[F.index, "stability_tier"] = np.where(
            F.fine_label.astype(str).str.startswith(("Contam", "Unresolved")), "qc_flag", "ungraded"
        )
    if name in loso_maps:
        B.loc[F.index, "loso_passed"] = F.fine_label.astype(str).map(loso_maps[name]).to_numpy()
    assigned.loc[F.index] = True
    provenance[name] = dict(path=str(path), cells=int(len(F)), labels=int(F.fine_label.nunique()), has_stability=name in stab_maps)

B["L2_compartment"] = B["compartment"].astype(str)
B["L3_state"] = B["fine_label"].astype(str)
B.to_csv(out / "cell_atlas_fine_private.tsv.gz", sep="\t")

g = B.groupby(["label_source", "final_broad", "compartment", "fine_label"])
S = pd.DataFrame({
    "cells": g.size(),
    "frac_of_atlas": (g.size() / len(B)).round(5),
    "stability_tier": g.stability_tier.first(),
    "conf_high": g.confidence.apply(lambda x: round(float((x == "high").mean()), 3)),
    "n_sources_ge_50": B.groupby(["label_source", "final_broad", "compartment", "fine_label", "source"]).size().ge(50).groupby(level=[0, 1, 2, 3]).sum(),
}).reset_index().sort_values(["label_source", "cells"], ascending=[True, False])
S.to_csv(out / "atlas_fine_summary.tsv", sep="\t", index=False)
pd.crosstab(B.fine_label, B.source).to_csv(out / "atlas_fine_by_source.tsv", sep="\t")
pd.crosstab(B.fine_label, B.scope).to_csv(out / "atlas_fine_by_scope.tsv", sep="\t")

rc = dict(
    total_cells=int(len(B)),
    fine_assigned_cells=int(assigned.sum()),
    fine_assigned_frac=round(float(assigned.mean()), 4),
    by_label_source=B.label_source.value_counts().to_dict(),
    by_stability_tier=B.stability_tier.value_counts().to_dict(),
    lineages=provenance,
    seconds=int(time.time() - t0)
)
json.dump(rc, open(out / "receipt.json", "w"), indent=1)
print(json.dumps(rc, indent=1), flush=True)
