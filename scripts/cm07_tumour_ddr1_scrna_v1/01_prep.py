#!/usr/bin/env python3
"""样本级伪批量。只计算细胞计数和恶性细胞的基因均值, 不拟合任何结局模型。"""
import sys, json, time
from pathlib import Path
import numpy as np, pandas as pd, zarr, anndata as ad, scipy.sparse as sp
RUN = Path(sys.argv[1]); OUT = RUN / "inputs"; OUT.mkdir(parents=True, exist_ok=True)
B = Path("${PROJECT_V3_ROOT}/runs/20260818_pancancer_5M_merge_prep")
Z = B / "02_merge_new_cohort/objects/5M_merge_concat.zarr"
o = ad.read_h5ad(B / "11_v7_cnv_freeze/20260905_v7_cnv_rerun_freeze_v1/objects/final_annotation_v7_obs_only.h5ad", backed="r").obs.copy()
g = zarr.open(str(Z), "r"); oi = g["obs"].attrs.get("_index", "_index"); zobs = np.asarray(g["obs"][oi][:]).astype(str)
assert len(zobs) == len(o) and (zobs == o.index.astype(str)).all(), "row axis mismatch between counts and V7"
genes = np.asarray(g["var"][g["var"].attrs.get("_index", "_index")][:]).astype(str)
maj = o.major_celltype_v7.astype(str); fin = o.final_annotation_v7.astype(str)
# V7 恶性标记为可空布尔: NaN = not_candidate / uncertain / sensitive_union_only / not_evaluable,
# 均未被判为恶性, 因此按 False 处理(只计入明确判为恶性的细胞)。逐层计数写入日志供审计。
for _c in ("is_malignant_primary_v7", "is_malignant_high_confidence_v7"):
    print(_c, "NaN by malignancy_tier_v7:", o.loc[o[_c].isna(), "malignancy_tier_v7"].astype(str).value_counts().to_dict(), flush=True)
# primary 标记对 30,080 个 high_confidence_malignant 层细胞为 NA(其余 208,338 个同层细胞为 True), 视为冻结缺失值。
# 因此直接按层定义: high_confidence_malignant + cluster_supported_malignant (与 primary=True 的 515,031 个细胞一致, 再补回这 30,080 个)。
tier = o.malignancy_tier_v7.astype(str)
mal = tier.isin(["high_confidence_malignant", "cluster_supported_malignant"]).values
assert (o.is_malignant_primary_v7.fillna(False).astype(bool).values <= mal).all()
print("malignant cells (tier-defined):", int(mal.sum()), flush=True)
malhc = o.is_malignant_high_confidence_v7.fillna(False).astype(bool).values
IMM = {"Tcell","Bcell","NK","Plasma","Macrophage","Monocyte","Myeloid_boundary","T_NK_ILC_boundary","Dendritic","Mast","ILC","Neutrophil","Granulocyte","pDC"}
imm = maj.isin(IMM).values & ~mal
cd8 = (fin == "Tcell_CD8_cytotoxic_CCL5").values & ~mal
tcell = (maj == "Tcell").values & ~mal
fib = (maj == "Fibroblast").values & ~mal
mycaf = (fin == "Fibroblast_myCAF_ACTA2").values & ~mal
s = o.sampleID.astype(str).values
cnt = pd.DataFrame(dict(sample=s, mal=mal, malhc=malhc, imm=imm, cd8=cd8, tcell=tcell, fib=fib, mycaf=mycaf, all=True)).groupby("sample").sum()
meta = o.groupby("sampleID", observed=True)[["gse_id", "cancer_type"]].first(); meta.index = meta.index.astype(str)
cnt = cnt.join(meta)
print("immune major types seen:", sorted(set(maj[imm]))); print(cnt.describe().T.round(1).to_string(), flush=True)
# 恶性细胞、成纤维细胞、CD8 细胞的逐样本基因均值(log1p CP10K, 分母为 10,432 基因总数)
need = mal | fib | cd8
samp = pd.Index(sorted(cnt.index)); sidx = samp.get_indexer(s)
groups = {"mal": mal, "malhc": malhc, "fib": fib, "cd8": cd8}
acc = {k: np.zeros((len(samp), len(genes)), np.float64) for k in groups}
det = np.zeros((len(samp), len(genes)), np.float64)  # 恶性细胞检出比例
ip = g["X"]["indptr"][:]; D = g["X"]["data"]; I = g["X"]["indices"]
rows = np.where(need)[0]; t0 = time.time(); step = 200_000
for a in range(0, len(o), step):
    b = min(a + step, len(o)); sel = need[a:b]
    if not sel.any(): continue
    lo, hi = ip[a], ip[b]
    M = sp.csr_matrix((D[lo:hi], I[lo:hi], ip[a:b+1] - lo), shape=(b - a, len(genes)))
    lib = np.asarray(M.sum(1)).ravel(); lib[lib == 0] = 1
    L = sp.diags(1e4 / lib) @ M; L.data = np.log1p(L.data); L = L.tocsr()
    for k, msk in groups.items():
        r = np.where(msk[a:b])[0]
        if len(r) == 0: continue
        Agg = sp.csr_matrix((np.ones(len(r)), (sidx[a:b][r], np.arange(len(r)))), shape=(len(samp), len(r)))
        acc[k] += np.asarray((Agg @ L[r]).todense())
        if k == "mal":
            Bn = L[r].copy(); Bn.data[:] = 1; det += np.asarray((Agg @ Bn).todense())
    print(f"{b}/{len(o)} {time.time()-t0:.0f}s", flush=True)
cn = cnt.reindex(samp)
for k in groups:
    n = cn[k].values.astype(float); n[n == 0] = np.nan
    np.save(OUT / f"mean_{k}.npy", (acc[k] / n[:, None]).astype(np.float32))
n = cn["mal"].values.astype(float); n[n == 0] = np.nan; np.save(OUT / "det_mal.npy", (det / n[:, None]).astype(np.float32))
(OUT / "genes.txt").write_text("\n".join(genes)); (OUT / "samples.txt").write_text("\n".join(samp))
md = pd.read_csv(B / "10_final_v5_malignancy_covarnet_liana/20260825_v5_final_v1/metadata_audit_20260829/manifests/final_sample_metadata.tsv", sep="\t", low_memory=False)
md["key"] = md.sample_uid.astype(str)
hit = cn.index.isin(md.key); print("metadata match by sample_uid:", hit.mean().round(3), flush=True); assert hit.all(), "sample metadata join incomplete"
keep = ["key","sample_class","immunotherapy_at_sampling","patient_id","cancer_type_curated","tissue_source"]
cn = cn.join(md[keep].drop_duplicates("key").set_index("key"))
cn.index.name = "sample"; cn.to_csv(OUT / "sample_table.tsv", sep="\t")
print(cn.sample_class.value_counts(dropna=False).to_dict()); print(cn.cancer_type.value_counts().to_dict())
