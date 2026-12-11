"""Consensus broad lineage from three independent sources: (1) Leiden cluster + marker rules (step 31, with optional manual
cluster overrides), (2) CellTypist published immune reference (step 32), (3) author labels (registry mapping). Author labels
are only compared, never used to decide.
usage: 33_consensus_broad.py CLUSTER_DIR CELLTYPIST_DIR OUT_DIR [--overrides cluster_overrides.tsv] [--key leiden_r2]"""
import sys, json, argparse, re, glob
from pathlib import Path
import numpy as np, pandas as pd
p = argparse.ArgumentParser(); p.add_argument("cl"); p.add_argument("ct"); p.add_argument("out"); p.add_argument("--overrides", default=""); p.add_argument("--key", default="leiden_r2")
a = p.parse_args(); out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
HIGH = [("T", r"^(T cells|Double-positive thymocytes|Double-negative thymocytes|gamma-delta T|MAIT)"), ("NK", r"^ILC"), ("Plasma", r"^Plasma"), ("B", r"^B"),
        ("Mast", r"^Mast"), ("Myeloid", r"^(Monocytes|Macrophages|DC|pDC|Granulocytes|Mono-mac|MNP|Myelocytes|Promyelocytes)"),
        ("Epithelial_malignant", r"^Epithelial"), ("Fibroblast", r"^Fibroblast"), ("Endothelial", r"^Endothelial")]
# case-sensitive on purpose ("Mast" must not hit "...-mast cell progenitor"); lower-case myeloid names listed explicitly
LOW = [("Mast", r"Mast"), ("Plasma", r"Plasma"), ("NK", r"NK cells|^ILC|^Transitional NK"), ("T", r"T cells|Tcm|Tem|Treg|MAIT|Trm|thymocyte|T\(|Tfh|T helper|CRTAM|^CD8a/"),
       ("B", r"B cells|B cell|Germinal|Pre-B|Pro-B"),
       ("Myeloid", r"Mono|mono|Macro|macro|MNP|Hofbauer|DC|Kupffer|Neutro|Granulo|yelocyte|Erythrophagocytic|Alveolar"),
       ("Epithelial_malignant", r"Epithelial"), ("Fibroblast", r"Fibroblast"), ("Endothelial", r"Endothelial")]
def mapper(rules):
    def f(x):
        for k, r in rules:
            if re.search(r, x): return k
        return "other"
    return f
C = pd.read_csv(Path(a.cl) / "cell_clusters_private.tsv.gz", sep="\t", index_col=0)
parts = []
for f in sorted(glob.glob(str(Path(a.ct) / "calls_private" / "*_celltypist_private.tsv.gz"))):
    ptr = Path(f).name.replace("_celltypist_private.tsv.gz", ""); d = pd.read_csv(f, sep="\t", index_col=0, dtype={"cell_uid": str})
    d.index = ptr.replace("__", "::") + "::" + d.index.astype(str); parts.append(d)
T = pd.concat(parts); C = C.join(T, how="left"); print("cells", len(C), "with CellTypist", int(C.Immune_All_High.notna().sum()), flush=True)
vh = pd.Series(C.Immune_All_High.dropna().unique()); vl = pd.Series(C.Immune_All_Low.dropna().unique())
pd.DataFrame({"label": vh, "broad": vh.map(mapper(HIGH))}).to_csv(out / "celltypist_high_vocab_map.tsv", sep="\t", index=False)
pd.DataFrame({"label": vl, "broad": vl.map(mapper(LOW))}).to_csv(out / "celltypist_low_vocab_map.tsv", sep="\t", index=False)
C["ct_high_broad"] = C.Immune_All_High.fillna("").map(mapper(HIGH)); C["ct_low_broad"] = C.Immune_All_Low.fillna("").map(mapper(LOW))
k = a.key; cl = C[k]
# cluster-level CellTypist majority (stands in for CellTypist majority voting, using our clusters)
ctm = pd.crosstab(cl, C.ct_low_broad, normalize="index"); cl_ct = ctm.idxmax(1); cl_ct_frac = ctm.max(1)
calls = C.groupby(k).marker_call.first()
if a.overrides:
    ov = pd.read_csv(a.overrides, sep="\t", dtype={"cluster": int}).set_index("cluster"); calls.loc[ov.index] = ov.lineage; print("overrides", len(ov), flush=True)
IMMUNE = {"T", "NK", "B", "Plasma", "Myeloid", "Mast"}
rev = pd.DataFrame({"marker_call": calls, "celltypist_low_majority": cl_ct, "celltypist_low_majority_frac": cl_ct_frac.round(3),
                    "nk_frac_low": ctm.get("NK", 0).round(3), "t_frac_low": ctm.get("T", 0).round(3), "cells": cl.value_counts().sort_index()})
rev["agree"] = (rev.marker_call == rev.celltypist_low_majority) | (~rev.marker_call.isin(IMMUNE) & ~rev.celltypist_low_majority.isin(IMMUNE))
rev["final"] = np.where(rev.marker_call.eq("ambiguous"), "ambiguous", rev.marker_call)
rev["review"] = ~rev.agree | rev.marker_call.eq("ambiguous")
rev.to_csv(out / f"cluster_consensus_{k}.tsv", sep="\t")
C["final_broad"] = cl.map(rev.final).to_numpy(); C["cluster_needs_review"] = cl.map(rev.review).to_numpy()
C["cell_ct_agrees"] = np.where(C.final_broad.isin(IMMUNE), C.ct_low_broad == C.final_broad, np.nan)
C[["source", "scope", k, "marker_call", "final_broad", "cluster_needs_review", "Immune_All_High", "Immune_All_High_prob", "Immune_All_Low", "Immune_All_Low_prob",
   "ct_high_broad", "ct_low_broad", "broad_lineage"]].rename(columns={"broad_lineage": "author_broad"}).to_csv(out / "cell_broad_consensus_private.tsv.gz", sep="\t")
# agreement summaries
A = C[C.broad_lineage.astype(str) != "Unlabelled"]
rows = []
for (sc_, s), d in A.groupby(["scope", "source"]):
    rows.append(dict(scope=sc_, source=s, cells=len(d), final_vs_author=round(float((d.final_broad == d.broad_lineage).mean()), 4),
                     author_T_final_NK=round(float(((d.broad_lineage == "T") & (d.final_broad == "NK")).sum() / max(1, (d.broad_lineage == "T").sum())), 4),
                     author_B_final_Plasma=round(float(((d.broad_lineage == "B") & (d.final_broad == "Plasma")).sum() / max(1, (d.broad_lineage == "B").sum())), 4),
                     immune_final_vs_celltypist=round(float(d.cell_ct_agrees.dropna().mean()), 4) if d.cell_ct_agrees.notna().any() else np.nan))
pd.DataFrame(rows).to_csv(out / "agreement_by_scope_source.tsv", sep="\t", index=False)
pd.crosstab(A.broad_lineage, A.final_broad).to_csv(out / "author_vs_final.tsv", sep="\t")
pd.crosstab(C.final_broad, C.ct_low_broad).to_csv(out / "final_vs_celltypist_low.tsv", sep="\t")
pd.crosstab(C.final_broad, C.scope).to_csv(out / "final_by_scope.tsv", sep="\t")
json.dump(dict(cells=int(len(C)), clusters=int(len(rev)), clusters_review=int(rev.review.sum()), cells_in_review_clusters=int(C.cluster_needs_review.sum()),
               final_counts=C.final_broad.value_counts().to_dict(), immune_cell_agreement_with_celltypist=round(float(C.cell_ct_agrees.dropna().mean()), 4)),
          open(out / "receipt.json", "w"), indent=1)
print(rev.to_string()); print(open(out / "receipt.json").read())
