"""Stage A5b: Bug-fixed broad-lineage consensus combining Leiden+marker calls and CellTypist reference.

Fixes P0-4:
  - Eliminates the silent non-immune false-pass bug:
      old (buggy): agree = (marker == ct) | (~marker.isin(IMMUNE) & ~ct.isin(IMMUNE))
      new (fixed): agree = (marker == ct) & (ct_frac >= min_ct_frac)
    No ambiguous cluster or mismatched non-immune cluster can ever evaluate to agree=True.
  - Explicitly flags review=True for:
      * ~agree
      * marker_call == 'ambiguous'
      * two_lineages_ge_0p4 == True
      * marker_call == 'Pericyte_SMC' (vascular pericyte vs myCAF check)
      * non-immune clusters with celltypist_low_majority_frac < 0.50
  - Strict completeness assertions (unique index, 100% CellTypist coverage, 0 NaN final calls).
"""
import argparse
import glob
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

IMMUNE = {"T", "NK", "B", "Plasma", "Myeloid", "Mast"}

HIGH_RULES = [
    ("T", r"^(T cells|Double-positive thymocytes|Double-negative thymocytes|gamma-delta T|MAIT)"),
    ("NK", r"^ILC"),
    ("Plasma", r"^Plasma"),
    ("B", r"^B"),
    ("Mast", r"^Mast"),
    ("Myeloid", r"^(Monocytes|Macrophages|DC|pDC|Granulocytes|Mono-mac|MNP|Myelocytes|Promyelocytes)"),
    ("Epithelial_malignant", r"^Epithelial"),
    ("Fibroblast", r"^Fibroblast"),
    ("Endothelial", r"^Endothelial"),
]
LOW_RULES = [
    ("Mast", r"Mast"),
    ("Plasma", r"Plasma"),
    ("NK", r"NK cells|^ILC|^Transitional NK"),
    ("T", r"T cells|Tcm|Tem|Treg|MAIT|Trm|thymocyte|T\(|Tfh|T helper|CRTAM|^CD8a/"),
    ("B", r"B cells|B cell|Germinal|Pre-B|Pro-B"),
    ("Myeloid", r"Mono|mono|Macro|macro|MNP|Hofbauer|DC|Kupffer|Neutro|Granulo|yelocyte|Erythrophagocytic|Alveolar"),
    ("Epithelial_malignant", r"Epithelial"),
    ("Fibroblast", r"Fibroblast"),
    ("Endothelial", r"Endothelial"),
]


def make_mapper(rules: list[tuple[str, str]]):
    def _fn(x: str) -> str:
        for k, pat in rules:
            if re.search(pat, str(x)):
                return k
        return "other"
    return _fn


def evaluate_cluster_consensus(rev: pd.DataFrame, min_ct_frac: float = 0.50) -> pd.DataFrame:
    """Strictly evaluate cluster-level agreement without non-immune silent false-pass (fixes P0-4)."""
    out = rev.copy()
    mc = out["marker_call"].astype(str)
    ct = out["celltypist_low_majority"].astype(str)
    frac = out["celltypist_low_majority_frac"].astype(float)
    two_lin = out["two_lineages_ge_0p4"].astype(bool) if "two_lineages_ge_0p4" in out.columns else pd.Series(False, index=out.index)

    # Exact match + majority support >= min_ct_frac; ambiguous or 'other' NEVER agrees
    out["agree"] = (
        mc.ne("ambiguous")
        & ct.ne("other")
        & (mc == ct)
        & (frac >= min_ct_frac)
    )
    out["final"] = np.where(mc.eq("ambiguous"), "ambiguous", mc)
    out["review_reason"] = ""
    reasons = []
    for idx in out.index:
        rs = []
        if mc.loc[idx] == "ambiguous":
            rs.append("marker_ambiguous")
        if not bool(out.loc[idx, "agree"]):
            if mc.loc[idx] != ct.loc[idx]:
                rs.append(f"mismatch:{mc.loc[idx]}_vs_{ct.loc[idx]}")
            if float(frac.loc[idx]) < min_ct_frac:
                rs.append(f"low_ct_frac:{float(frac.loc[idx]):.3f}")
        if bool(two_lin.loc[idx]):
            rs.append("two_lineages_ge_0p4")
        if mc.loc[idx] == "Pericyte_SMC":
            rs.append("pericyte_smc_verify")
        reasons.append(";".join(rs))
    out["review_reason"] = reasons
    out["review"] = out["review_reason"].ne("")
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("cluster_dir")
    ap.add_argument("celltypist_dir")
    ap.add_argument("out_dir")
    ap.add_argument("--overrides", default="")
    ap.add_argument("--extra-celltypist", default="", help="Optional second CellTypist dir for newly admitted cells")
    ap.add_argument("--key", default="leiden_r2")
    ap.add_argument("--min-ct-frac", type=float, default=0.50)
    args = ap.parse_args()

    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    cl_dir = Path(args.cluster_dir)
    ct_dir = Path(args.celltypist_dir)

    C = pd.read_csv(cl_dir / "cell_clusters_private.tsv.gz", sep="\t", index_col=0)
    assert C.index.is_unique, "Duplicate cell index in cell_clusters_private"

    parts = []
    ct_dirs = [ct_dir] + ([Path(args.extra_celltypist)] if args.extra_celltypist else [])
    for ctd in ct_dirs:
        for f in sorted(glob.glob(str(ctd / "calls_private" / "*_celltypist_private.tsv.gz"))):
            ptr = Path(f).name.replace("_celltypist_private.tsv.gz", "")
            d = pd.read_csv(f, sep="\t", index_col=0, dtype={"cell_uid": str})
            d.index = ptr.replace("__", "::") + "::" + d.index.astype(str)
            parts.append(d)
    T = pd.concat(parts)
    T = T[~T.index.duplicated(keep="last")]
    assert T.index.is_unique, "Duplicate cell index in CellTypist calls"

    C = C.join(T, how="left")
    n_missing_ct = int(C["Immune_All_Low"].isna().sum())
    print(f"[A5b] cells={len(C)}, with_CellTypist={int(C['Immune_All_Low'].notna().sum())}, missing={n_missing_ct}", flush=True)
    assert n_missing_ct == 0, f"Incomplete CellTypist coverage: {n_missing_ct} cells missing! Run 32_celltypist_reference.py on missing IDs first."

    vh = pd.Series(C["Immune_All_High"].unique())
    vl = pd.Series(C["Immune_All_Low"].unique())
    map_h, map_l = make_mapper(HIGH_RULES), make_mapper(LOW_RULES)
    pd.DataFrame({"label": vh, "broad": vh.map(map_h)}).to_csv(out / "celltypist_high_vocab_map.tsv", sep="\t", index=False)
    pd.DataFrame({"label": vl, "broad": vl.map(map_l)}).to_csv(out / "celltypist_low_vocab_map.tsv", sep="\t", index=False)

    C["ct_high_broad"] = C["Immune_All_High"].map(map_h)
    C["ct_low_broad"] = C["Immune_All_Low"].map(map_l)

    k = args.key
    cl = C[k].astype(int)
    cl_calls_df = pd.read_csv(cl_dir / f"cluster_calls_{k}.tsv", sep="\t").set_index("cluster")
    ctm = pd.crosstab(cl, C["ct_low_broad"], normalize="index")
    cl_ct = ctm.idxmax(axis=1)
    cl_ct_frac = ctm.max(axis=1)

    calls = C.groupby(k)["marker_call"].first()
    if args.overrides:
        ov = pd.read_csv(args.overrides, sep="\t", dtype={"cluster": int}).set_index("cluster")
        assert ov.index.isin(calls.index).all(), "Override cluster IDs not present in clustering!"
        calls.loc[ov.index] = ov["lineage"]
        print(f"[A5b] applied {len(ov)} manual overrides", flush=True)

    rev = pd.DataFrame(
        {
            "marker_call": calls,
            "celltypist_low_majority": cl_ct.reindex(calls.index),
            "celltypist_low_majority_frac": cl_ct_frac.reindex(calls.index).round(3),
            "nk_frac_low": ctm.get("NK", pd.Series(0.0, index=ctm.index)).reindex(calls.index, fill_value=0.0).round(3),
            "t_frac_low": ctm.get("T", pd.Series(0.0, index=ctm.index)).reindex(calls.index, fill_value=0.0).round(3),
            "two_lineages_ge_0p4": cl_calls_df["two_lineages_ge_0p4"].reindex(calls.index).fillna(False).astype(bool),
            "top_source": cl_calls_df["top_source"].reindex(calls.index).fillna(""),
            "top_source_frac": cl_calls_df["top_source_frac"].reindex(calls.index).fillna(0.0),
            "cells": cl.value_counts().reindex(calls.index).astype(int),
        }
    )
    rev.index.name = k
    rev = evaluate_cluster_consensus(rev, min_ct_frac=args.min_ct_frac)
    rev.to_csv(out / f"cluster_consensus_{k}.tsv", sep="\t")

    final_map = rev["final"]
    review_map = rev["review"]
    assert not cl.map(final_map).isna().any(), "Unmapped clusters in final_broad!"
    C["final_broad"] = cl.map(final_map).to_numpy()
    C["cluster_needs_review"] = cl.map(review_map).to_numpy()
    C["cell_ct_agrees"] = np.where(C["final_broad"].isin(IMMUNE), C["ct_low_broad"] == C["final_broad"], np.nan)

    C[
        [
            "source", "scope", k, "marker_call", "final_broad", "cluster_needs_review",
            "Immune_All_High", "Immune_All_High_prob", "Immune_All_Low", "Immune_All_Low_prob",
            "ct_high_broad", "ct_low_broad", "broad_lineage",
        ]
    ].rename(columns={"broad_lineage": "author_broad"}).to_csv(out / "cell_broad_consensus_private.tsv.gz", sep="\t")

    A = C[C["broad_lineage"].astype(str) != "Unlabelled"]
    rows = []
    for (sc_, s), d in A.groupby(["scope", "source"]):
        rows.append(
            dict(
                scope=sc_,
                source=s,
                cells=int(len(d)),
                final_vs_author=round(float((d["final_broad"] == d["broad_lineage"]).mean()), 4),
                author_T_final_NK=round(float(((d["broad_lineage"] == "T") & (d["final_broad"] == "NK")).sum() / max(1, (d["broad_lineage"] == "T").sum())), 4),
                author_B_final_Plasma=round(float(((d["broad_lineage"] == "B") & (d["final_broad"] == "Plasma")).sum() / max(1, (d["broad_lineage"] == "B").sum())), 4),
                immune_final_vs_celltypist=round(float(d["cell_ct_agrees"].dropna().mean()), 4) if d["cell_ct_agrees"].notna().any() else np.nan,
            )
        )
    pd.DataFrame(rows).to_csv(out / "agreement_by_scope_source.tsv", sep="\t", index=False)
    pd.crosstab(A["broad_lineage"], A["final_broad"]).to_csv(out / "author_vs_final.tsv", sep="\t")
    pd.crosstab(C["final_broad"], C["ct_low_broad"]).to_csv(out / "final_vs_celltypist_low.tsv", sep="\t")
    pd.crosstab(C["final_broad"], C["scope"]).to_csv(out / "final_by_scope.tsv", sep="\t")

    receipt = dict(
        cells=int(len(C)),
        clusters=int(len(rev)),
        clusters_agree=int(rev["agree"].sum()),
        clusters_review=int(rev["review"].sum()),
        cells_in_review_clusters=int(C["cluster_needs_review"].sum()),
        min_ct_frac=float(args.min_ct_frac),
        final_counts={str(k_): int(v_) for k_, v_ in C["final_broad"].value_counts().items()},
        immune_cell_agreement_with_celltypist=round(float(C["cell_ct_agrees"].dropna().mean()), 4),
    )
    (out / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(rev.to_string(), flush=True)
    print("[A5b] DONE:", json.dumps(receipt), flush=True)


if __name__ == "__main__":
    main()
