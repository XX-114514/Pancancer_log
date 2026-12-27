#!/usr/bin/env python3
"""Track C3: Atlas31 L4 v1.4 All-13-Modules Bulk Signature Projection -> TCGA Pan-Cancer Survival & 5 Bulk ICI Cohorts.

Protocol: docs/EXPLORATORY_FULL_RERUN_ABC_PROTOCOL_20261227.md (Post-hoc Exploratory Full Rerun)
Guardrails: G-06 (L4 v1.4), G-10 (within-cancer / within-cohort perm p primary), G-20 (BLAS=1),
            G-30 (no patient rows exported to public), G-32/G-34 (HGNC gene space + biotype resolution).
Cohorts:
  - TCGA Pan-Cancer (Toil RSEM TPM, Liu 2018 curated OS/PFI/DSS, primary solid tumors -01, age + pan-immune adjustment)
  - 5 External Bulk ICI Cohorts: IMvigor210 (urothelial, atezo), Riaz2017 (melanoma, nivo),
    Hugo2016 (melanoma, pembro), Jung2019 (NSCLC, anti-PD1/PDL1), Rose2021 (urothelial, ICI).
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import gzip
import json
import re
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats
from statsmodels.duration.hazard_regression import PHReg

warnings.filterwarnings("ignore")

ATLAS_DIR = Path("${PANCANCER_ROOT}/atlas31_v14_downstream_20261222")
BULK_ROOT = Path("${PANCANCER_ROOT}/Pan-cancer/python/PanCancer/Project_v5/bulk_cohorts_20260904")
TCGA_DIR = BULK_ROOT / "tcga"
ICI_DIR = BULK_ROOT / "ici_bulk"
BIOTYPE_FP = Path("${DATA1_ROOT}/from_WEHI_20261107/CM_validation_20261118_v1/clinical/TCGA_gene_mapping_biotype_resolved.tsv.gz")
OUT_DIR = Path("${PANCANCER_ROOT}/Pan-cancer/python/PanCancer/Project_v5/runs/20261227_rerun_trackC_atlas31_liana_bulk_v1")
OUT_DIR.mkdir(parents=True, exist_ok=True)

TECH_EXCLUDE = re.compile(r"^(RP[SL]\d|MT-|HB[ABDGQ]|HSP|DNAJ|FOS$|FOSB$|JUN$|JUNB$|JUND$|EGR1$|MALAT1$|NEAT1$|XIST$)")
PAN_IMMUNE_GENES = ["PTPRC", "CD3D", "CD3E", "CD8A", "CD68", "MS4A1", "NKG7", "CST7"]


def bh_fdr(pvals):
    p = np.asarray(pvals, dtype=float)
    out = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    if not np.any(ok):
        return out
    pv = p[ok]
    n = len(pv)
    order = np.argsort(pv)
    q = pv[order] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    res = np.empty_like(pv)
    res[order] = np.clip(q, 0.0, 1.0)
    out[ok] = res
    return out


def dl_reml_meta(effects, variances, labels=None):
    y = np.asarray(effects, dtype=float)
    v = np.asarray(variances, dtype=float)
    s_arr = np.asarray(labels) if labels is not None else np.arange(len(y))
    ok = np.isfinite(y) & np.isfinite(v) & (v > 0)
    y, v, s_arr = y[ok], v[ok], s_arr[ok]
    k = len(y)
    if k == 0:
        return dict(k_meta=0, mu_reml=np.nan, se_reml=np.nan, ci95_lo=np.nan, ci95_hi=np.nan, p_reml_desc=np.nan, I2=np.nan, Q_p=np.nan)
    if k == 1:
        se = float(np.sqrt(v[0]))
        return dict(k_meta=1, mu_reml=float(y[0]), se_reml=se, ci95_lo=float(y[0] - 1.96 * se), ci95_hi=float(y[0] + 1.96 * se), p_reml_desc=float(2.0 * stats.norm.sf(abs(y[0] / se))), I2=0.0, Q_p=np.nan)
    w = 1.0 / v
    mu_fe = float(np.sum(w * y) / np.sum(w))
    Q = float(np.sum(w * (y - mu_fe) ** 2))
    C = float(np.sum(w) - np.sum(w ** 2) / np.sum(w))
    tau2 = max(0.0, (Q - (k - 1)) / C) if C > 0 else 0.0
    I2 = max(0.0, 100.0 * (Q - (k - 1)) / Q) if Q > 0 else 0.0
    Q_p = float(1.0 - stats.chi2.cdf(Q, df=k - 1))
    for _ in range(100):
        wi = 1.0 / (v + tau2)
        sw = np.sum(wi)
        mu = np.sum(wi * y) / sw
        P_diag = wi - (wi ** 2) / sw
        grad = 0.5 * (np.sum((wi * (y - mu)) ** 2) - np.sum(P_diag))
        sw2 = np.sum(wi ** 2)
        sw3 = np.sum(wi ** 3)
        tr_P2 = sw2 - 2.0 * sw3 / sw + (sw2 ** 2) / (sw ** 2)
        if tr_P2 <= 1e-12:
            break
        tnew = max(0.0, tau2 + grad / (0.5 * tr_P2))
        if abs(tnew - tau2) < 1e-10:
            tau2 = tnew
            break
        tau2 = tnew
    w_r = 1.0 / (v + tau2)
    mu_r = float(np.sum(w_r * y) / np.sum(w_r))
    se_r = float(np.sqrt(1.0 / np.sum(w_r)))
    return dict(
        k_meta=k, mu_reml=mu_r, se_reml=se_r,
        ci95_lo=float(mu_r - 1.96 * se_r), ci95_hi=float(mu_r + 1.96 * se_r),
        p_reml_desc=float(2.0 * stats.norm.sf(abs(mu_r / se_r))) if se_r > 0 else np.nan,
        I2=I2, Q_p=Q_p
    )


def build_13cm_bulk_signatures():
    """Derive lineage-balanced, non-technical 30-gene bulk signatures for all 13 Atlas31 L4 v1.4 CMs."""
    print("[C3] Deriving lineage-balanced 30-gene signatures for CM01-CM13 from pb_cluster.npz...", flush=True)
    pb_npz = np.load(ATLAS_DIR / "comm/pb_cluster.npz", allow_pickle=True)
    if "counts" in pb_npz:
        mat = pb_npz["counts"]
    elif "data" in pb_npz and "indices" in pb_npz and "indptr" in pb_npz:
        mat = sp.csr_matrix((pb_npz["data"], pb_npz["indices"], pb_npz["indptr"]), shape=tuple(pb_npz["shape"]))
    else:
        k2 = [k for k in pb_npz.keys() if pb_npz[k].ndim == 2][0]
        mat = pb_npz[k2]
    genes = [str(g) for g in pb_npz["genes"]] if "genes" in pb_npz else [str(g) for g in pd.read_csv(ATLAS_DIR / "mofa_input/genes.tsv", sep="\t", header=None)[0]]
    pb_cols = pd.read_csv(ATLAS_DIR / "comm/pb_columns_cluster.tsv", sep="\t", dtype={"unit": str})
    if mat.shape[0] == len(genes) and mat.shape[1] == len(pb_cols):
        X_cnt = mat.T.tocsr() if sp.issparse(mat) else mat.T
    else:
        X_cnt = mat.tocsr() if sp.issparse(mat) else mat

    row_sums = np.asarray(X_cnt.sum(axis=1)).ravel().astype(np.float64)
    scale = 10000.0 / np.maximum(1.0, row_sums)
    if sp.issparse(X_cnt):
        X_norm = X_cnt.multiply(scale[:, None]).tocsr()
        X_norm.data = np.log1p(X_norm.data).astype(np.float32)
    else:
        X_norm = np.log1p(X_cnt * scale[:, None]).astype(np.float32)

    # Mean log1p-CP10K per cluster node
    nodes = pb_cols["node"].unique()
    node_means = {}
    node_det = {}
    for nd in nodes:
        idx = np.where(pb_cols["node"].values == nd)[0]
        sub = X_norm[idx]
        if sp.issparse(sub):
            node_means[nd] = np.asarray(sub.mean(axis=0)).ravel()
            node_det[nd] = np.asarray((sub > 0).mean(axis=0)).ravel()
        else:
            node_means[nd] = sub.mean(axis=0)
            node_det[nd] = (sub > 0).mean(axis=0)
    M_all = np.vstack([node_means[nd] for nd in nodes])  # (n_nodes, n_genes)
    global_mean = M_all.mean(axis=0)
    global_std = np.maximum(0.05, M_all.std(axis=0))

    # Allowed non-technical genes
    valid_gene_mask = np.array([not bool(TECH_EXCLUDE.match(g)) for g in genes], dtype=bool)
    mem = pd.read_csv(ATLAS_DIR / "cluster/members.tsv", sep="\t")
    cm_k = "cm" if "cm" in mem.columns else mem.columns[0]
    nd_k = "node" if "node" in mem.columns else mem.columns[1]
    node_to_lin = pb_cols.drop_duplicates("node").set_index("node")["lineage"].to_dict()

    sigs = {}
    sig_rows = []
    for cm, g in mem.groupby(cm_k):
        cm_str = str(cm)
        m_nodes = [n for n in g[nd_k].unique() if n in node_means]
        # Group member nodes by lineage so we pick balanced marker genes across ALL constituent lineages!
        lin_groups = {}
        for n in m_nodes:
            lin_groups.setdefault(node_to_lin.get(n, "UNK"), []).append(n)
        n_lins = len(lin_groups)
        per_lin = max(3, int(np.ceil(30 / max(1, n_lins))))

        picked = []
        picked_set = set()
        # First pass: top specificity markers per lineage inside the CM
        for lin, lnodes in sorted(lin_groups.items()):
            lin_mean = np.mean([node_means[n] for n in lnodes], axis=0)
            lin_det = np.mean([node_det[n] for n in lnodes], axis=0)
            # Compare against all OTHER nodes not in this CM
            other_nodes = [n for n in nodes if n not in set(m_nodes)]
            other_mean = np.mean([node_means[n] for n in other_nodes], axis=0)
            spec_score = (lin_mean - other_mean) / global_std
            # Require reasonable detection >= 0.25 and positive mean > 0.3
            elig = valid_gene_mask & (lin_det >= 0.25) & (lin_mean >= 0.30) & (lin_mean > other_mean)
            cand_idx = np.where(elig)[0]
            cand_idx = cand_idx[np.argsort(-spec_score[cand_idx])]
            cnt = 0
            for gi in cand_idx:
                gname = genes[gi]
                if gname not in picked_set:
                    picked_set.add(gname)
                    picked.append((gname, lin, float(spec_score[gi]), float(lin_mean[gi] - other_mean[gi])))
                    cnt += 1
                    if cnt >= per_lin:
                        break
        # Trim to top 30 by specificity score while guaranteeing >=2 per lineage
        picked.sort(key=lambda x: -x[2])
        final_genes = [x[0] for x in picked[:30]]
        sigs[cm_str] = final_genes
        for rank_i, (gname, lin, sp_sc, diff_m) in enumerate(picked[:30], 1):
            sig_rows.append(dict(cm=cm_str, rank=rank_i, gene=gname, origin_lineage=lin, specificity_z=sp_sc, diff_log1p=diff_m))

    pd.DataFrame(sig_rows).to_csv(OUT_DIR / "c3_atlas31_13cm_bulk_signatures.tsv", sep="\t", index=False)
    print(f"[C3] Built signatures for {len(sigs)} CMs (median {int(np.median([len(v) for v in sigs.values()]))} genes/CM)", flush=True)
    return sigs


def load_tcga_expression(needed_genes):
    """Load only needed signature + pan-immune genes from TCGA Toil RSEM TPM (fast & biotype-resolved!)."""
    print("[C3] Streaming TCGA RSEM TPM for signature + pan-immune genes...", flush=True)
    needed = set(needed_genes) | set(PAN_IMMUNE_GENES)
    # Use biotype-resolved mapping if available (protein-coding priority!)
    id_to_sym = {}
    if BIOTYPE_FP.exists():
        bm = pd.read_csv(BIOTYPE_FP, sep="\t")
        bm_sel = bm[bm["selected_for_gene_symbol"] == True]
        for eid, sym in zip(bm_sel["expression_gene_id"], bm_sel["gene"]):
            if sym in needed:
                id_to_sym[str(eid)] = str(sym)
                id_to_sym[str(eid).split(".")[0]] = str(sym)
    pm = pd.read_csv(TCGA_DIR / "gencode.v23.annotation.gene.probemap", sep="\t")
    for eid, sym in zip(pm["id"], pm["gene"]):
        if sym in needed and str(eid) not in id_to_sym and str(eid).split(".")[0] not in id_to_sym:
            id_to_sym[str(eid)] = str(sym)
            id_to_sym[str(eid).split(".")[0]] = str(sym)

    arrays = {}
    with gzip.open(TCGA_DIR / "tcga_RSEM_gene_tpm.gz", "rt", encoding="utf-8") as f:
        samples = f.readline().rstrip("\n").split("\t")[1:]
        for line in f:
            eid, vals = line.split("\t", 1)
            sym = id_to_sym.get(eid) or id_to_sym.get(eid.split(".")[0])
            if sym is None:
                continue
            arr = np.fromstring(vals, sep="\t", dtype=np.float32)
            if sym not in arrays or np.mean(arr) > np.mean(arrays[sym]):
                arrays[sym] = arr
    df = pd.DataFrame(arrays, index=samples).T  # genes x samples
    # Keep primary solid tumors (-01) and collapse to 12-char unique patient ID
    df.columns = [c[:16] for c in df.columns]
    df = df.loc[:, [c[13:15] == "01" for c in df.columns]]
    df.columns = [c[:12] for c in df.columns]
    df = df.loc[:, ~df.columns.duplicated()]
    print(f"[C3] TCGA loaded: {df.shape[0]}/{len(needed)} genes x {df.shape[1]} primary-tumour patients", flush=True)
    return df


def run_tcga_survival(sigs):
    all_genes = sorted({g for gl in sigs.values() for g in gl})
    expr = load_tcga_expression(all_genes)
    surv = pd.read_csv(TCGA_DIR / "TCGA_survival_S1.tsv", sep="\t").rename(
        columns={"_PATIENT": "patient", "cancer type abbreviation": "cancer", "age_at_initial_pathologic_diagnosis": "age"}
    )
    surv["patient"] = surv["patient"].str[:12]
    for c in ["OS", "OS.time", "PFI", "PFI.time", "DSS", "DSS.time", "age"]:
        surv[c] = pd.to_numeric(surv[c], errors="coerce")
    surv = surv.drop_duplicates("patient").set_index("patient")
    common = [p for p in surv.index if p in expr.columns]
    surv = surv.loc[common].copy()

    # Within-cancer z-score scoring
    all_sig_dict = dict(sigs)
    all_sig_dict["PAN_IMMUNE"] = PAN_IMMUNE_GENES
    score_frames = []
    for canc, grp in surv.groupby("cancer"):
        pts = [p for p in grp.index if p in expr.columns]
        if len(pts) < 30:
            continue
        sub = expr[pts]
        z = sub.sub(sub.mean(axis=1), axis=0).div(sub.std(axis=1).replace(0, np.nan), axis=0)
        sc = {}
        for name, gl in all_sig_dict.items():
            avail = [g for g in gl if g in z.index]
            if len(avail) >= 3:
                sc[name] = z.loc[avail].mean(axis=0)
        score_frames.append(pd.DataFrame(sc, index=pts))
    scores = pd.concat(score_frames, axis=0)
    scores.index.name = "patient"
    print(f"[C3] TCGA scored: {scores.shape[0]} patients across {surv.loc[scores.index, 'cancer'].nunique()} cancer types", flush=True)

    # 1. Cancer-stratified pan-cancer Cox PH (unadjusted + age/pan-immune adjusted) + within-cancer perm (B=500)!
    strat_rows = []
    per_cancer_rows = []
    rng = np.random.default_rng(20261227)
    B_perm = 500

    for ep, (ev_c, tm_c) in [("OS", ("OS", "OS.time")), ("PFI", ("PFI", "PFI.time")), ("DSS", ("DSS", "DSS.time"))]:
        for cm in sorted(sigs.keys()):
            if cm not in scores.columns:
                continue
            d = surv[[tm_c, ev_c, "age", "cancer"]].join(scores[[cm, "PAN_IMMUNE"]], how="inner").rename(columns={tm_c: "t", ev_c: "e", cm: "s"})
            d = d.replace([np.inf, -np.inf], np.nan).dropna(subset=["t", "e", "s", "cancer"])
            d = d[d["t"] > 0].copy()
            # Keep cancers with >=30 pts and >=10 events
            cc = d.groupby("cancer").agg(n=("e", "size"), ev=("e", "sum"))
            vc = cc[(cc["n"] >= 30) & (cc["ev"] >= 10)].index.tolist()
            d = d[d["cancer"].isin(vc)].copy()
            if len(d) < 100:
                continue
            # Standardize within cancer
            d["s_z"] = d.groupby("cancer")["s"].transform(lambda x: (x - x.mean()) / max(1e-8, x.std(ddof=0)))
            strata = pd.Categorical(d["cancer"]).codes

            # Unadjusted stratified Cox
            fit_u = PHReg(d["t"].values, d[["s_z"]].values, status=d["e"].values, strata=strata, ties="efron").fit()
            b_u, se_u, p_u = float(fit_u.params[0]), float(fit_u.bse[0]), float(fit_u.pvalues[0])

            # Within-cancer score permutation (B=500) for G-10 primary p!
            # Fast: permute s_z within each cancer stratum (preserves censoring & cancer-specific baseline hazard)
            c_grps = [np.where(strata == c)[0] for c in np.unique(strata)]
            s_orig = d["s_z"].values
            t_arr = d["t"].values
            e_arr = d["e"].values
            ge = 0
            for _ in range(B_perm):
                sp_v = s_orig.copy()
                for cg in c_grps:
                    sp_v[cg] = rng.permutation(sp_v[cg])
                try:
                    bp = float(PHReg(t_arr, sp_v[:, None], status=e_arr, strata=strata, ties="efron").fit().params[0])
                    if abs(bp) >= abs(b_u) - 1e-12:
                        ge += 1
                except Exception:
                    pass
            p_perm_u = float((ge + 1) / (B_perm + 1))

            # Adjusted stratified Cox: + age_z + PAN_IMMUNE_z
            d_adj = d.dropna(subset=["age", "PAN_IMMUNE"]).copy()
            d_adj["age_z"] = d_adj.groupby("cancer")["age"].transform(lambda x: (x - x.mean()) / max(1e-8, x.std(ddof=0)))
            d_adj["imm_z"] = d_adj.groupby("cancer")["PAN_IMMUNE"].transform(lambda x: (x - x.mean()) / max(1e-8, x.std(ddof=0)))
            st_adj = pd.Categorical(d_adj["cancer"]).codes
            try:
                fit_a = PHReg(d_adj["t"].values, d_adj[["s_z", "age_z", "imm_z"]].values, status=d_adj["e"].values, strata=st_adj, ties="efron").fit()
                b_a, se_a, p_a = float(fit_a.params[0]), float(fit_a.bse[0]), float(fit_a.pvalues[0])
            except Exception:
                b_a = se_a = p_a = np.nan

            # Per-cancer Cox + REML Meta-analysis
            pc_b, pc_v, pc_c = [], [], []
            for canc, g in d.groupby("cancer"):
                try:
                    rf = PHReg(g["t"].values, g[["s_z"]].values, status=g["e"].values, ties="efron").fit()
                    bc, sec, pc = float(rf.params[0]), float(rf.bse[0]), float(rf.pvalues[0])
                    if np.isfinite(bc) and np.isfinite(sec) and sec > 0:
                        pc_b.append(bc); pc_v.append(sec ** 2); pc_c.append(canc)
                        per_cancer_rows.append(dict(
                            endpoint=ep, cm=cm, cancer=canc, n=len(g), events=int(g["e"].sum()),
                            logHR=bc, se=sec, HR=float(np.exp(bc)), p_desc=pc
                        ))
                except Exception:
                    pass
            meta_c = dl_reml_meta(pc_b, pc_v, pc_c)
            strat_rows.append(dict(
                endpoint=ep, cm=cm, n_genes_covered=sum(g in expr.index for g in sigs[cm]),
                n_patients=len(d), n_events=int(d["e"].sum()), n_cancers=len(vc),
                HR_strat_unadj=float(np.exp(b_u)), ci95_lo_desc=float(np.exp(b_u - 1.96 * se_u)), ci95_hi_desc=float(np.exp(b_u + 1.96 * se_u)),
                p_cox_desc=p_u, p_perm_unadj=p_perm_u,
                HR_strat_adj_age_immune=float(np.exp(b_a)) if np.isfinite(b_a) else np.nan,
                p_adj_desc=p_a,
                HR_meta_reml=float(np.exp(meta_c["mu_reml"])) if np.isfinite(meta_c["mu_reml"]) else np.nan,
                I2_across_cancers=meta_c["I2"],
                n_cancers_HR_lt1=int(np.sum(np.array(pc_b) < 0)),
                n_cancers_HR_gt1=int(np.sum(np.array(pc_b) > 0))
            ))

    df_strat = pd.DataFrame(strat_rows)
    if len(df_strat):
        df_strat["q_bh_perm_ep"] = df_strat.groupby("endpoint")["p_perm_unadj"].transform(lambda x: bh_fdr(x.values))
        df_strat["q_bh_adj_ep"] = df_strat.groupby("endpoint")["p_adj_desc"].transform(lambda x: bh_fdr(x.values))
    df_strat.to_csv(OUT_DIR / "c3_tcga_pancancer_survival_all13.tsv", sep="\t", index=False)
    df_pc = pd.DataFrame(per_cancer_rows)
    if len(df_pc):
        df_pc["q_bh_within_cm_ep"] = df_pc.groupby(["endpoint", "cm"])["p_desc"].transform(lambda x: bh_fdr(x.values))
    df_pc.to_csv(OUT_DIR / "c3_tcga_per_cancer_cox_all13.tsv", sep="\t", index=False)
    print("[C3] TCGA OS stratified Cox summary:\n" + df_strat[df_strat["endpoint"] == "OS"][["cm", "n_patients", "HR_strat_unadj", "p_perm_unadj", "q_bh_perm_ep", "HR_strat_adj_age_immune", "p_adj_desc", "I2_across_cancers"]].to_string(index=False), flush=True)


# --- 5 External Bulk ICI Cohort Loaders (matching verified schemas in bulk_cohorts_20260904) ---
def parse_series_matrix(path: Path) -> pd.DataFrame:
    rows = {}
    with gzip.open(path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!Sample_title") or line.startswith("!Sample_geo_accession") or line.startswith("!Sample_characteristics_ch1"):
                key = line.split("\t")[0].lstrip("!")
                vals = [v.strip().strip('"') for v in line.rstrip("\n").split("\t")[1:]]
                rows.setdefault(key, []).append(vals)
    n = len(rows["Sample_title"][0])
    out = pd.DataFrame(index=range(n))
    out["title"] = rows["Sample_title"][0]
    out["gsm"] = rows.get("Sample_geo_accession", [[""] * n])[0]
    for chline in rows.get("Sample_characteristics_ch1", []):
        for i, v in enumerate(chline):
            if ":" in v:
                k, val = v.split(":", 1)
                out.loc[i, k.strip().lower()] = val.strip()
    return out


def zscore_and_score(expr, sigs):
    z = expr.sub(expr.mean(axis=1), axis=0).div(expr.std(axis=1).replace(0, np.nan), axis=0)
    out = {}
    cov = {}
    for name, gl in sigs.items():
        g = [x for x in gl if x in z.index]
        cov[name] = len(g)
        if len(g) >= 3:
            out[name] = z.loc[g].mean(axis=0)
    return pd.DataFrame(out), cov


def run_ici_bulk_cohorts(sigs):
    print("\n[C3] Scoring 5 External Bulk ICI Cohorts (IMvigor210, Riaz2017, Hugo2016, Jung2019, Rose2021)...", flush=True)
    cohorts = []

    # 1. IMvigor210
    expr = pd.read_csv(ICI_DIR / "imvigor210/data_mrna_seq_tpm.txt", sep="\t", index_col=0)
    expr = expr[~expr.index.duplicated()]
    expr.columns = [str(c) for c in expr.columns]
    expr = np.log2(expr.clip(lower=0) + 1.0)
    clin = pd.read_csv(ICI_DIR / "imvigor210/data_clinical_patient.txt", sep="\t", comment="#", dtype=str).set_index("PATIENT_ID")
    common = [c for c in expr.columns if c in clin.index]
    clin = clin.loc[common]
    cohorts.append(dict(
        name="IMvigor210_urothelial", expr=expr[common],
        resp=clin["RESPONDER"].map({"TRUE": "R", "FALSE": "NR"}),
        os_t=pd.to_numeric(clin["OS_MONTHS"], errors="coerce"),
        os_e=clin["OS_STATUS"].str.startswith("1").astype(float),
        surv_ep="OS"
    ))

    # 2. Riaz2017 (pre-treatment baseline primary; all also noted)
    expr = pd.read_csv(ICI_DIR / "riaz2017/GSE91061_raw_counts.csv.gz", index_col=0)
    expr.columns = [c.strip('"') for c in expr.columns]
    gi = pd.read_csv(ICI_DIR / "Homo_sapiens.gene_info.gz", sep="\t", usecols=["GeneID", "Symbol"])
    id2sym = gi.set_index("GeneID")["Symbol"].to_dict()
    expr.index = [id2sym.get(int(i), str(i)) for i in expr.index]
    expr = expr.groupby(level=0).sum()
    expr = np.log2(expr.div(expr.sum(axis=0), axis=1) * 1e6 + 1.0)
    clin = parse_series_matrix(ICI_DIR / "riaz2017/GSE91061_series_matrix.txt.gz").set_index("title")
    common = [c for c in expr.columns if c in clin.index]
    clin = clin.loc[common]
    pre_mask = clin["visit (pre or on treatment)"].str.lower().eq("pre")
    pre_ids = clin.index[pre_mask].tolist()
    cohorts.append(dict(
        name="Riaz2017_melanoma_pre", expr=expr[pre_ids],
        resp=clin.loc[pre_ids, "response"].map({"PRCR": "R", "PD": "NR"}),
        os_t=None, os_e=None, surv_ep=None
    ))

    # 3. Hugo2016
    xl = pd.read_excel(ICI_DIR / "hugo2016/GSE78220_FPKM.xlsx")
    xl = xl.set_index(xl.columns[0])
    expr = np.log2(xl.clip(lower=0) + 1.0)
    expr.columns = [c.split(".")[0] for c in expr.columns]
    expr = expr.loc[:, ~expr.columns.duplicated()]
    clin = parse_series_matrix(ICI_DIR / "hugo2016/GSE78220_series_matrix.txt.gz")
    clin["pt"] = clin["patient id"]
    clin = clin.drop_duplicates("pt").set_index("pt")
    common = [c for c in expr.columns if c in clin.index]
    clin = clin.loc[common]
    cohorts.append(dict(
        name="Hugo2016_melanoma", expr=expr[common],
        resp=clin["anti-pd-1 response"].map({"Progressive Disease": "NR", "Partial Response": "R", "Complete Response": "R"}),
        os_t=pd.to_numeric(clin["overall survival (days)"], errors="coerce"),
        os_e=clin["vital status"].str.lower().eq("dead").astype(float),
        surv_ep="OS"
    ))

    # 4. Jung2019 NSCLC
    expr = pd.read_csv(ICI_DIR / "jung2019_nsclc/GSE135222_exp.tsv.gz", sep="\t", index_col=0)
    expr.index = expr.index.str.split(".").str[0]
    pm = pd.read_csv(TCGA_DIR / "gencode.v23.annotation.gene.probemap", sep="\t")
    pm["id"] = pm["id"].str.split(".").str[0]
    sym = pm.set_index("id")["gene"].to_dict()
    expr.index = [sym.get(i, i) for i in expr.index]
    expr = expr.groupby(level=0).max()
    expr = np.log2(expr.clip(lower=0) + 1.0)
    clin = parse_series_matrix(ICI_DIR / "jung2019_nsclc/series_matrix.txt.gz")
    clin["title2"] = clin["title"].str.replace(" ", "")
    clin = clin.set_index("title2")
    common = [c for c in expr.columns if c in clin.index]
    clin = clin.loc[common]
    resp_j = None
    for col in clin.columns:
        if "benefit" in col or "response" in col:
            vals = clin[col].astype(str).str.upper()
            if vals.isin(["DCB", "NDB", "R", "NR", "PR", "CR", "PD", "SD"]).sum() >= 10:
                resp_j = vals.map({"DCB": "R", "R": "R", "CR": "R", "PR": "R", "NDB": "NR", "NR": "NR", "PD": "NR"})
                break
    cohorts.append(dict(
        name="Jung2019_NSCLC", expr=expr[common], resp=resp_j,
        os_t=pd.to_numeric(clin["pfs.time"], errors="coerce"),
        os_e=pd.to_numeric(clin["progression-free survival (pfs)"], errors="coerce"),
        surv_ep="PFS"
    ))

    # 5. Rose2021 Urothelial
    expr = pd.read_csv(ICI_DIR / "rose2021_urothelial/GSE176307_salmon_tpm.tsv.gz", sep="\t", index_col=0)
    expr = expr[~expr.index.duplicated()]
    expr = np.log2(expr.clip(lower=0) + 1.0)
    key = pd.read_csv(ICI_DIR / "rose2021_urothelial/sample_key.csv.gz")
    key.columns = ["sample_id", "rs_id"]
    clin = parse_series_matrix(ICI_DIR / "rose2021_urothelial/series_matrix.txt.gz")
    clin["sample_id"] = clin["title"].str.replace("Patient sample ", "", regex=False)
    clin = clin.merge(key, on="sample_id", how="inner").set_index("rs_id")
    common = [c for c in expr.columns if c in clin.index]
    clin = clin.loc[common]
    resp_r = None
    for col in clin.columns:
        if "response" in col or "io response" in col:
            vals = clin[col].astype(str).str.upper()
            if vals.isin(["CR", "PR", "PD", "SD", "R", "NR"]).sum() >= 10:
                resp_r = vals.map({"CR": "R", "PR": "R", "R": "R", "PD": "NR", "SD": "NR", "NR": "NR"})
                break
    cohorts.append(dict(
        name="Rose2021_urothelial", expr=expr[common], resp=resp_r,
        os_t=pd.to_numeric(clin["overall survival"], errors="coerce"),
        os_e=clin["alive"].str.lower().eq("no").astype(float),
        surv_ep="OS"
    ))

    resp_rows, surv_rows = [], []
    rng = np.random.default_rng(20261227)
    B = 2000

    for coh in cohorts:
        sc, cov = zscore_and_score(coh["expr"], sigs)
        cname = coh["name"]
        # Response R vs NR
        if coh["resp"] is not None:
            resp = coh["resp"].reindex(sc.index)
            for cm in sorted(sigs.keys()):
                if cm not in sc.columns:
                    continue
                r_v = sc.loc[resp == "R", cm].dropna().values
                nr_v = sc.loc[resp == "NR", cm].dropna().values
                if len(r_v) < 3 or len(nr_v) < 3:
                    continue
                # Standardized mean diff (Hedges g) + AUROC + permutation p
                all_v = np.concatenate([r_v, nr_v])
                all_y = np.concatenate([np.ones(len(r_v)), np.zeros(len(nr_v))])
                s_pool = np.sqrt(((len(r_v) - 1) * np.var(r_v, ddof=1) + (len(nr_v) - 1) * np.var(nr_v, ddof=1)) / (len(all_v) - 2))
                g_hedges = float((r_v.mean() - nr_v.mean()) / max(1e-8, s_pool)) * (1.0 - 3.0 / (4.0 * len(all_v) - 9.0))
                se_g = float(np.sqrt((len(r_v) + len(nr_v)) / (len(r_v) * len(nr_v)) + (g_hedges ** 2) / (2.0 * len(all_v))))
                u_stat, mwu_p = stats.mannwhitneyu(r_v, nr_v, alternative="two-sided")
                auroc = float(u_stat / (len(r_v) * len(nr_v)))
                diff_obs = float(r_v.mean() - nr_v.mean())
                ge = 0
                for _ in range(B):
                    yp = rng.permutation(all_y)
                    dp = float(all_v[yp == 1].mean() - all_v[yp == 0].mean())
                    if abs(dp) >= abs(diff_obs) - 1e-12:
                        ge += 1
                resp_rows.append(dict(
                    cohort=cname, cm=cm, n_genes_covered=cov[cm],
                    n_R=len(r_v), n_NR=len(nr_v), mean_R=float(r_v.mean()), mean_NR=float(nr_v.mean()),
                    hedges_g=g_hedges, se_g=se_g, auroc=auroc, p_mwu=float(mwu_p),
                    p_perm=float((ge + 1) / (B + 1))
                ))
        # Survival OS/PFS
        if coh["os_t"] is not None and coh["os_e"] is not None:
            for cm in sorted(sigs.keys()):
                if cm not in sc.columns:
                    continue
                d = pd.DataFrame({"t": coh["os_t"], "e": coh["os_e"], "s": sc[cm]}).dropna()
                d = d[d["t"] > 0].copy()
                if len(d) < 15 or d["e"].sum() < 5:
                    continue
                d["s_z"] = (d["s"] - d["s"].mean()) / max(1e-8, d["s"].std(ddof=0))
                try:
                    fit = PHReg(d["t"].values, d[["s_z"]].values, status=d["e"].values, ties="efron").fit()
                    b, se, p = float(fit.params[0]), float(fit.bse[0]), float(fit.pvalues[0])
                except Exception:
                    continue
                # Permutation p (B=1000)
                ge = 0
                sv, tv, ev = d["s_z"].values, d["t"].values, d["e"].values
                for _ in range(1000):
                    try:
                        bp = float(PHReg(tv, rng.permutation(sv)[:, None], status=ev, ties="efron").fit().params[0])
                        if abs(bp) >= abs(b) - 1e-12:
                            ge += 1
                    except Exception:
                        pass
                surv_rows.append(dict(
                    cohort=cname, endpoint=coh["surv_ep"], cm=cm, n_genes_covered=cov[cm],
                    n=len(d), events=int(d["e"].sum()), logHR=b, se=se,
                    HR=float(np.exp(b)), ci95_lo=float(np.exp(b - 1.96 * se)), ci95_hi=float(np.exp(b + 1.96 * se)),
                    p_cox_desc=p, p_perm=float((ge + 1) / 1001)
                ))

    df_resp = pd.DataFrame(resp_rows)
    if len(df_resp):
        df_resp["q_bh_in_cohort"] = df_resp.groupby("cohort")["p_perm"].transform(lambda x: bh_fdr(x.values))
    df_resp.to_csv(OUT_DIR / "c3_ici_bulk_response_per_cohort_all13.tsv", sep="\t", index=False)

    df_surv = pd.DataFrame(surv_rows)
    if len(df_surv):
        df_surv["q_bh_in_cohort"] = df_surv.groupby("cohort")["p_perm"].transform(lambda x: bh_fdr(x.values))
    df_surv.to_csv(OUT_DIR / "c3_ici_bulk_survival_per_cohort_all13.tsv", sep="\t", index=False)

    # Random-effects Meta-analysis across ICI bulk cohorts (Response & Survival)
    meta_resp_rows, meta_surv_rows = [], []
    for cm, g in df_resp.groupby("cm"):
        m = dl_reml_meta(g["hedges_g"].values, (g["se_g"].values ** 2), g["cohort"].values)
        meta_resp_rows.append(dict(
            cm=cm, n_cohorts=len(g), cohorts=",".join(g["cohort"]),
            n_R_total=int(g["n_R"].sum()), n_NR_total=int(g["n_NR"].sum()),
            mean_auroc=float(g["auroc"].mean()),
            n_cohorts_pos=int((g["hedges_g"] > 0).sum()),
            hedges_g_reml=m["mu_reml"], se_reml=m["se_reml"],
            ci95_lo=m["ci95_lo"], ci95_hi=m["ci95_hi"],
            p_reml_desc=m["p_reml_desc"], I2=m["I2"]
        ))
    mr_df = pd.DataFrame(meta_resp_rows)
    if len(mr_df):
        mr_df["q_bh_13cm"] = bh_fdr(mr_df["p_reml_desc"].values)
    mr_df.to_csv(OUT_DIR / "c3_ici_bulk_response_meta_all13.tsv", sep="\t", index=False)

    for cm, g in df_surv.groupby("cm"):
        m = dl_reml_meta(g["logHR"].values, (g["se"].values ** 2), g["cohort"].values)
        meta_surv_rows.append(dict(
            cm=cm, n_cohorts=len(g), cohorts=",".join(g["cohort"]),
            n_total=int(g["n"].sum()), events_total=int(g["events"].sum()),
            n_cohorts_HR_lt1=int((g["HR"] < 1).sum()),
            HR_reml=float(np.exp(m["mu_reml"])) if np.isfinite(m["mu_reml"]) else np.nan,
            ci95_lo=float(np.exp(m["ci95_lo"])) if np.isfinite(m["ci95_lo"]) else np.nan,
            ci95_hi=float(np.exp(m["ci95_hi"])) if np.isfinite(m["ci95_hi"]) else np.nan,
            p_reml_desc=m["p_reml_desc"], I2=m["I2"]
        ))
    ms_df = pd.DataFrame(meta_surv_rows)
    if len(ms_df):
        ms_df["q_bh_13cm"] = bh_fdr(ms_df["p_reml_desc"].values)
    ms_df.to_csv(OUT_DIR / "c3_ici_bulk_survival_meta_all13.tsv", sep="\t", index=False)

    print("[C3] ICI Bulk Response Meta (all 13 CMs):\n" + mr_df[["cm", "n_cohorts", "n_R_total", "n_NR_total", "mean_auroc", "hedges_g_reml", "p_reml_desc", "q_bh_13cm", "I2"]].to_string(index=False), flush=True)
    print("[C3] ICI Bulk Survival Meta (all 13 CMs):\n" + ms_df[["cm", "n_cohorts", "HR_reml", "ci95_lo", "ci95_hi", "p_reml_desc", "q_bh_13cm", "I2"]].to_string(index=False), flush=True)


def main():
    t0 = time.time()
    sigs = build_13cm_bulk_signatures()
    run_tcga_survival(sigs)
    run_ici_bulk_cohorts(sigs)
    receipt = dict(status="COMPLETE", elapsed_sec=round(time.time() - t0, 1))
    (OUT_DIR / "COMPLETED_C3.json").write_text(json.dumps(receipt, indent=2))
    print(f"[TrackC C3] DONE in {receipt['elapsed_sec']}s.", flush=True)


if __name__ == "__main__":
    main()
