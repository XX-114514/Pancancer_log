"""Resolution + cross-embedding stability gate for lineage fine labels
(plan: docs/ICI_ATLAS_V2_FULL_LINEAGE_FINE_ANNOTATION_PLAN_20261216.md).

Evaluates:
(1) Coarser-resolution label survival via majority-label pushback across all leiden_r* columns in CLUSTER_DIR.
(2) Cross-embedding per-label recall against --alt-clusters (e.g., Harmony or independent converged scVI seed).
Assigns each label a stability_tier:
  - qc_flag: Contam_* or Unresolved_*
  - stable_discrete: survives middle resolution (recall >= --res-thresh) AND cross-embedding recall >= --alt-thresh (when alt given)
  - gradient_or_embedding_sensitive: otherwise (downstream must confirm via continuous gene program scoring).

Descriptive only; no p values.
usage: 65_lineage_stability.py --lineage NAME CLUSTER_DIR LABEL_DIR OUT_DIR
       [--alt-clusters DIR] [--key leiden_r2.5] [--alt-thresh 0.70] [--res-thresh 0.65]"""
import json, argparse, time
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.metrics import adjusted_rand_score as ARI, adjusted_mutual_info_score as AMI

p = argparse.ArgumentParser()
p.add_argument("--lineage", required=True)
p.add_argument("clusters"); p.add_argument("labels"); p.add_argument("out")
p.add_argument("--alt-clusters", default="")
p.add_argument("--h5ad", default="", help="Optional assembled counts_<lineage>.h5ad for leave-largest-source-out (LOSO) marker retention")
p.add_argument("--key", default="leiden_r2.5")
p.add_argument("--alt-thresh", type=float, default=0.70)
p.add_argument("--res-thresh", type=float, default=0.65)
a = p.parse_args()

out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
t0 = time.time()
say = lambda *m: print(f"[{a.lineage}]", *m, round(time.time() - t0), "s", flush=True)

C = pd.read_csv(Path(a.clusters) / f"cell_{a.lineage}_clusters_private.tsv.gz", sep="\t", index_col=0, low_memory=False)
F = pd.read_csv(Path(a.labels) / f"cell_{a.lineage}_fine_private.tsv.gz", sep="\t", index_col=0, low_memory=False)
F = F.reindex(C.index)
assert F.fine_label.notna().all(), "Fine label file does not cover cluster file"
lab = F.fine_label.astype(str).to_numpy()
conf = F.confidence.astype(str).to_numpy()
keys = sorted(
    [c for c in C.columns if c.startswith("leiden_r") and not c.endswith("_vote")],
    key=lambda x: float(x.replace("leiden_r", ""))
)
ref_key = a.key if a.key in keys else keys[-1]
say("cells", len(C), "keys", keys, "ref_key", ref_key)

def transfer(cl, name):
    d = pd.DataFrame({"cl": np.asarray(cl), "lab": lab})
    maj = d.groupby("cl").lab.agg(lambda s: s.value_counts().idxmax())
    got = maj.reindex(d.cl).to_numpy()
    rows = []
    for L in pd.unique(lab):
        m = lab == L
        mh = m & (conf == "high")
        rows.append(dict(
            fine_label=L, cells=int(m.sum()),
            recall=round(float((got[m] == L).mean()), 4),
            survives_as_majority=bool((maj == L).any()),
            n_clusters_majority=int((maj == L).sum()),
            recall_high_conf=round(float((got[mh] == L).mean()), 4) if mh.any() else np.nan
        ))
    per = pd.DataFrame(rows).sort_values("cells", ascending=False)
    hc = conf == "high"
    return dict(
        comparison=name, clusters=int(pd.Series(cl).nunique()),
        labels_recovered=int(maj.nunique()), labels_lost=int(len(pd.unique(lab)) - maj.nunique()),
        cell_agreement=round(float((got == lab).mean()), 4),
        cell_agreement_high_conf=round(float((got[hc] == lab[hc]).mean()), 4) if hc.any() else np.nan,
        ari_vs_reference_partition=round(float(ARI(C[ref_key].to_numpy(), np.asarray(cl))), 4),
        ami_vs_reference_partition=round(float(AMI(C[ref_key].to_numpy(), np.asarray(cl))), 4)
    ), per

summ, pers = [], []
res_tables = {}
for k in keys:
    s, per = transfer(C[k].to_numpy(), k)
    s["source"] = "same_latent"
    summ.append(s); pers.append(per.assign(comparison=k)); res_tables[k] = per.set_index("fine_label")
    say(k, "agree", s["cell_agreement"])

alt_per = None
alt_key_used = None
if a.alt_clusters:
    A = pd.read_csv(Path(a.alt_clusters) / f"cell_{a.lineage}_clusters_private.tsv.gz", sep="\t", index_col=0, low_memory=False)
    A = A.reindex(C.index)
    akeys = sorted(
        [c for c in A.columns if c.startswith("leiden_r") and not c.endswith("_vote")],
        key=lambda x: float(x.replace("leiden_r", ""))
    )
    for k in akeys:
        if A[k].isna().any():
            say("skip", k, "alt latent does not cover all cells")
            continue
        s, per = transfer(A[k].to_numpy(), "alt_" + k)
        s["source"] = "alt_latent"
        summ.append(s); pers.append(per.assign(comparison="alt_" + k))
        say("alt", k, "agree", s["cell_agreement"])
        if k == ref_key or alt_per is None:
            alt_per = per.set_index("fine_label")
            alt_key_used = "alt_" + k

# Leave-largest-source-out (LOSO) dominance & marker-profile retention (Codex Rec #3)
src_arr = F["source"].astype(str).to_numpy() if "source" in F.columns else C["source"].astype(str).to_numpy()
loso_stats = {}
M_log = None
if a.h5ad:
    import anndata as ad, scipy.sparse as sp
    B = ad.read_h5ad(a.h5ad, backed="r")
    pos = B.obs_names.get_indexer(C.index)
    assert (pos >= 0).all(), "h5ad does not cover cluster cell index"
    mk = B.var.index[B.var["marker"].to_numpy()]
    mcol = B.var_names.get_indexer(mk)
    M = sp.vstack([sp.csr_matrix(B.X[s : min(B.n_obs, s + 500000)])[:, mcol] for s in range(0, B.n_obs, 500000)], format="csr")[pos]
    tot = B.obs["total_counts"].iloc[pos].astype(float).to_numpy()
    M_log = M.multiply(1e4 / np.maximum(tot, 1.0)[:, None]).tocsr()
    M_log.data = np.log1p(M_log.data)
    say("loaded marker matrix for LOSO", M_log.shape)

for L in pd.unique(lab):
    m = lab == L
    s_vc = pd.Series(src_arr[m]).value_counts()
    top_src = str(s_vc.index[0])
    top_frac = float(s_vc.iloc[0] / m.sum())
    n_ge50 = int((s_vc >= 50).sum())
    m_loso = m & (src_arr != top_src)
    loso_corr = np.nan
    if M_log is not None and m_loso.sum() >= 20:
        v_all = np.asarray(M_log[m].mean(axis=0)).ravel()
        v_no = np.asarray(M_log[m_loso].mean(axis=0)).ravel()
        if np.std(v_all) > 0 and np.std(v_no) > 0:
            loso_corr = float(np.corrcoef(v_all, v_no)[0, 1])
    loso_ok = bool(
        (top_frac < 0.80)
        and (n_ge50 >= 2)
        and (np.isnan(loso_corr) or loso_corr >= 0.85)
    )
    loso_stats[L] = dict(
        top_source=top_src,
        top_source_frac=round(top_frac, 4),
        n_sources_ge_50=n_ge50,
        loso_cells=int(m_loso.sum()),
        loso_marker_corr=round(loso_corr, 4) if not np.isnan(loso_corr) else np.nan,
        loso_passed=loso_ok,
    )

# Assign per-label stability_tier
mid_key = keys[len(keys) // 2] if len(keys) >= 2 else ref_key
mid_df = res_tables[mid_key]
tiers = []
for L in pd.unique(lab):
    n_c = int((lab == L).sum())
    mid_rec = float(mid_df.loc[L, "recall"])
    mid_surv = bool(mid_df.loc[L, "survives_as_majority"])
    alt_rec = float(alt_per.loc[L, "recall"]) if alt_per is not None and L in alt_per.index else np.nan
    alt_surv = bool(alt_per.loc[L, "survives_as_majority"]) if alt_per is not None and L in alt_per.index else None
    ls = loso_stats[L]
    if str(L).startswith(("Contam", "Unresolved")):
        tier, reason = "qc_flag", "contamination_or_unresolved"
    else:
        reasons = []
        if not mid_surv or mid_rec < a.res_thresh:
            reasons.append(f"{mid_key}_recall={mid_rec:.3f}<{a.res_thresh}")
        if alt_per is not None and (not alt_surv or alt_rec < a.alt_thresh):
            reasons.append(f"{alt_key_used}_recall={alt_rec:.3f}<{a.alt_thresh}")
        if not ls["loso_passed"]:
            reasons.append(f"loso_fail(top={ls['top_source']}:{ls['top_source_frac']},n50={ls['n_sources_ge_50']},r={ls['loso_marker_corr']})")
        if reasons:
            tier, reason = "gradient_or_embedding_sensitive", ";".join(reasons)
        else:
            tier, reason = "stable_discrete", "passed_res_alt_and_loso" if alt_per is not None else "passed_res_and_loso"
    tiers.append(dict(
        fine_label=L, cells=n_c, mid_key=mid_key, mid_recall=round(mid_rec, 4), mid_survives=mid_surv,
        alt_key=alt_key_used or "", alt_recall=round(alt_rec, 4) if not np.isnan(alt_rec) else np.nan,
        alt_survives=alt_surv,
        top_source=ls["top_source"], top_source_frac=ls["top_source_frac"],
        n_sources_ge_50=ls["n_sources_ge_50"], loso_marker_corr=ls["loso_marker_corr"],
        loso_passed=ls["loso_passed"],
        stability_tier=tier, tier_reason=reason
    ))

S = pd.DataFrame(summ)[["comparison", "source", "clusters", "labels_recovered", "labels_lost", "cell_agreement",
                        "cell_agreement_high_conf", "ari_vs_reference_partition", "ami_vs_reference_partition"]]
T = pd.DataFrame(tiers).sort_values("cells", ascending=False)
S.to_csv(out / "label_stability_summary.tsv", sep="\t", index=False)
pd.concat(pers).to_csv(out / "label_stability_by_label.tsv", sep="\t", index=False)
T.to_csv(out / "label_stability_tier.tsv", sep="\t", index=False)
print(S.to_string(index=False), flush=True)
print(T[["fine_label", "cells", "mid_recall", "alt_recall", "stability_tier", "tier_reason"]].to_string(index=False), flush=True)

json.dump(dict(
    lineage=a.lineage, cells=int(len(C)), reference_key=ref_key, mid_key=mid_key,
    alt_key=alt_key_used, keys=keys, alt_clusters=bool(a.alt_clusters),
    alt_thresh=a.alt_thresh, res_thresh=a.res_thresh,
    tier_counts=T.stability_tier.value_counts().to_dict(),
    seconds=int(time.time() - t0)
), open(out / "receipt.json", "w"), indent=1)
say("DONE")
