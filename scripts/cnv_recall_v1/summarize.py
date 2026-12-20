"""Aggregate recall v1 unit outputs into a per-cell table and compare with malignancy v1.
New call for candidate cells: cnv_high -> malignant (cnv_high_immune_conflict if scATOMIC predicts an immune type);
cnv_negative -> non_malignant only if scATOMIC calls the cell normal (absence of detectable CNV does
not exclude low-CNV tumours), otherwise uncertain_low_cnv; cnv_low / indeterminate -> uncertain; not_evaluable kept. Non-candidates keep v1."""
import pandas as pd, numpy as np, glob, json, re
d = pd.read_pickle("../cnv_audit_20261220/joined2.pkl")
R = pd.concat([pd.read_csv(f, sep="\t") for f in glob.glob("units/*.tsv.gz")], ignore_index=True)
info = pd.DataFrame([json.loads(l) for f in glob.glob("logs/full-29044_*.log") for l in open(f) if l.startswith("{")])
info.to_csv("units_summary_private.tsv", sep="\t", index=False)
print("units", len(info), info.status.value_counts().to_dict(), info.ref_source.value_counts().to_dict())
print("control positive rate median", info.control_pos.median(), "q90", info.control_pos.quantile(.9))
x = d.merge(R, on="cell_id", how="left")
x = x.merge(info[["unit", "ref_source"]].rename(columns={"unit": "unit_id"}), on="unit_id", how="left")
cand = x.lineage.astype(str).str.startswith("candidate")
p = x.scATOMIC_pred.astype(str)
imm = p.str.contains("T cell|B Cell|Macrophage|Monocyte|NK|Plasma|Dendritic|Mast|Neutrophil|Blood|CD4|CD8|Treg|cDC|pDC|B cell|T or NK", case=False, regex=True)
new = np.select([~cand, x.call.eq("cnv_high") & imm, x.call.eq("cnv_high"), x.call.eq("cnv_negative") & x.scATOMIC_tumour.astype(str).eq("normal"), x.call.eq("cnv_negative"), x.call.isin(["cnv_low", "indeterminate"]), x.call.eq("not_evaluable")],
                [x.malignancy_call.astype(str), "review_cnv_high_immune", "malignant", "non_malignant", "uncertain_low_cnv", "uncertain", "not_evaluable"], "missing")
x["malignancy_call_v2"] = new
t = pd.crosstab(x.malignancy_call, x.malignancy_call_v2, margins=True); print(t.to_string()); t.to_csv("v1_to_v2.tsv", sep="\t")
c = x[cand]
t = pd.crosstab([c.ref_source.fillna("none")], c.malignancy_call_v2, margins=True); print(t.to_string()); t.to_csv("v2_by_ref_source.tsv", sep="\t")
t = pd.crosstab(c.oncotree_code, c.malignancy_call_v2); t["n"] = t.sum(1); t = t.sort_values("n", ascending=False); print(t.head(40).to_string()); t.to_csv("v2_by_cancer.tsv", sep="\t")
a = x[x.author != "no_author"]
t = pd.crosstab(a.author, a.malignancy_call_v2); print(t.to_string()); t.to_csv("author_vs_v2.tsv", sep="\t")
t = pd.crosstab(c.cluster_signature.fillna("").str.count(",") + c.cluster_signature.fillna("").ne("").astype(int), c.malignancy_call_v2); t.index.name = "n_signature_arms"; t.to_csv("v2_by_signature_size.tsv", sep="\t")
x[["cell_id", "unit_id", "malignancy_call", "malignancy_call_v2", "call", "n_arms", "cnv_cluster", "cluster_n_sig", "carried_sig", "cluster_signature", "ref_source"]].to_csv("malignancy_v2_cells_private.tsv.gz", sep="\t", index=False)
