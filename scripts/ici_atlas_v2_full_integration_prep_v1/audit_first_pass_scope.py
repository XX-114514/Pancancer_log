import sys, glob, pandas as pd, numpy as np, zarr
from anndata.io import read_elem
run, dedup, legacy = sys.argv[1:4]
g = pd.read_csv(dedup + "/manifests/shared_measured_stable_genes.tsv", sep="\t"); sym = set(g.gene_symbol.astype(str))
mk = "CD3D CD3E CD4 CD8A CD8B FOXP3 IL2RA CTLA4 PDCD1 HAVCR2 LAG3 TIGIT TOX ENTPD1 CXCL13 TCF7 IL7R CCR7 SELL GZMK GZMB PRF1 NKG7 KLRD1 NCAM1 MKI67 TOP2A CD19 MS4A1 CD79A JCHAIN MZB1 CD68 CD14 FCGR3A LYZ CD163 SPP1 CXCL9 CXCL10 LAMP3 CLEC9A CD1C LILRA4 TPSAB1 KIT EPCAM KRT8 KRT18 COL1A1 DCN ACTA2 RGS5 PECAM1 VWF ESM1 ACKR1 IFNG TNFRSF9 TNFRSF4 ICOS BCL6 CXCR5 MAF ZNF683 ITGAE CXCR6 HLA-DRA".split()
print("panel genes", len(sym), "| markers missing from shared panel:", [m for m in mk if m not in sym])
fs = sorted(glob.glob(run + "/obs_private/*_registry_private.tsv.gz"))
R = pd.concat([pd.read_csv(f, sep="\t", dtype=str, keep_default_na=False, usecols=["source","shard","tissue","timepoint","capture_scope","broad_lineage","preliminary_screen_pass","qc_ready"]) for f in fs])
R = R[R.preliminary_screen_pass.str.lower() == "true"]; print("first_pass cells", len(R))
t = R.tissue.str.lower()
cls = np.select([t.str.contains("blood|pbmc"), t.str.contains(r"normal|^n$|^tn$"), t.str.contains(r"ln|lymph"), t.eq("") ],["blood","normal_or_adjacent","lymph_node","tissue_not_recorded"], "tumour_or_other_tissue")
x = pd.crosstab(R.source, cls); x["total"] = x.sum(1); print(x.to_string()); print(x.sum().to_string())
print("GSE235863 tissue codes:", R[R.source == "GSE235863"].tissue.value_counts().to_dict())
L = R[R.shard == "legacy_authority"]; print("legacy first_pass", len(L), "qc_ready", int((L.qc_ready.str.lower() == "true").sum()))
z = zarr.open_group(legacy, mode="r")["obs"]; col = lambda c: pd.Series(np.asarray(read_elem(z[c]))).astype(str)
ds = col("dataset"); keep = ds.isin(set(L.source))
for f in ("residual_doublet_flag","ambient_high_loss_review","annotation_exclude_from_primary","ex_vivo_stimulation"):
    v = col(f).str.strip().str.lower().isin(["true","1","yes"]); print("legacy flag", f, int((v & keep).sum()), (v & keep).groupby(ds).sum()[lambda s: s > 0].to_dict())
print(pd.crosstab(R.source, R.capture_scope).sum().sort_values(ascending=False).to_string())
