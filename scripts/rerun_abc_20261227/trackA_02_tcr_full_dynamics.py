#!/usr/bin/env python3
"""Track A2: Full TCR Clonal Dynamics (Expansion, Persistence, Replacement) & CD8 State Coupling.

Protocol: docs/EXPLORATORY_FULL_RERUN_ABC_PROTOCOL_20261227.md (Post-hoc Exploratory Full Rerun)
Guardrails: G-10 (within-source perm primary), G-38 (true_ici verified), G-50 (neoadjuvant specimen),
            G-52 (lock tissue_use==tumour, unit_id, valid TRB before counting),
            G-53 (report TRB-only fraction + BOTH Rule1_separate and Rule2_trb_unified).
Provenance Tiers:
  - Tier1_All_Exploratory: All eligible tumour TCR sources (incl. Shorer-overlap & positive controls)
  - Tier2_NonShorer: Excl. Shorer 2025 overlapping sources (GSE246613, GSE123813, GSE200996, GSE176021)
  - Tier3_Strictly_Independent: Excl. Shorer + hypothesis-origin positive controls (GSE315928, GSE286827)
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import gzip
import json
import re
import tarfile
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

warnings.filterwarnings("ignore")

ROOT = Path("${PANCANCER_ROOT}/Pan-cancer/python/PanCancer/Project_v5/runs")
NICHE_DIR = ROOT / "20261225_ici_atlas_v2_L4_niche_v1"
BRIDGE_DIR = ROOT / "20261226_ici_spatial_tcr_bridge_v1"
OUT_DIR = ROOT / "20261227_rerun_trackA_ici_clinical_tcr_v1" / "a2_tcr"
OUT_DIR.mkdir(parents=True, exist_ok=True)

SHORER_SOURCES = {"GSE246613", "GSE123813", "GSE200996", "GSE176021"}
POSCTRL_SOURCES = {"GSE315928", "GSE286827"}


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


def dl_reml_meta(effects, variances, sources=None):
    y = np.asarray(effects, dtype=float)
    v = np.asarray(variances, dtype=float)
    s_arr = np.asarray(sources) if sources is not None else np.arange(len(y))
    ok = np.isfinite(y) & np.isfinite(v) & (v > 0)
    y, v, s_arr = y[ok], v[ok], s_arr[ok]
    k = len(y)
    if k == 0:
        return dict(k_meta=0, mu_reml=np.nan, se_reml=np.nan, ci95_lo=np.nan, ci95_hi=np.nan, I2=np.nan, meta_sources="")
    if k == 1:
        se = float(np.sqrt(v[0]))
        return dict(k_meta=1, mu_reml=float(y[0]), se_reml=se, ci95_lo=float(y[0] - 1.96 * se), ci95_hi=float(y[0] + 1.96 * se), I2=0.0, meta_sources=str(s_arr[0]))
    w = 1.0 / v
    mu_fe = float(np.sum(w * y) / np.sum(w))
    Q = float(np.sum(w * (y - mu_fe) ** 2))
    C = float(np.sum(w) - np.sum(w ** 2) / np.sum(w))
    tau2 = max(0.0, (Q - (k - 1)) / C) if C > 0 else 0.0
    I2 = max(0.0, 100.0 * (Q - (k - 1)) / Q) if Q > 0 else 0.0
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
    return dict(k_meta=k, mu_reml=mu_r, se_reml=se_r, ci95_lo=float(mu_r - 1.96 * se_r), ci95_hi=float(mu_r + 1.96 * se_r), I2=I2, meta_sources=",".join(str(x) for x in s_arr))


def clean_seq(s):
    if pd.isna(s):
        return ""
    x = str(s).strip()
    if x.lower() in ("na", "nan", "none", "null", "", "-", "no_ir"):
        return ""
    return x


def load_tcr_sources(u_elig):
    """Load all 7 verified tumour TCR extracts + audit GSE200996 tumour TCR contigs."""
    valid_units = set(u_elig["unit_id"])
    frames = []
    qc_rows = []

    def norm_phase(x):
        s = str(x).lower()
        if s == "pre":
            return "pre"
        if s in ("post", "on", "on_or_post"):
            return "post"
        return "other"

    u_map = u_elig.set_index("unit_id")[["source", "pat_uid", "endpoint_family", "phase_harmonised", "response", "is_true_ici", "ici_arm_admissible", "is_tumour"]].copy()
    u_map["phase_clean"] = u_map["phase_harmonised"].map(norm_phase)

    # 1. Four non-Shorer .tumour pickles
    for src in ["GSE235863", "GSE236581", "GSE241934", "GSE286827"]:
        fp = BRIDGE_DIR / f"{src}.tumour"
        d = pd.read_pickle(fp)
        d = d[(d["tissue_use"] == "tumour") & d["unit_id"].isin(valid_units)].copy()
        d["a_seq"] = d["a"].map(clean_seq)
        d["b_seq"] = d["b"].map(clean_seq)
        d["author_id"] = d["author"].map(clean_seq)
        d = d[d["b_seq"] != ""].copy()
        d = d[["cell_id", "unit_id", "a_seq", "b_seq", "author_id"]].join(u_map, on="unit_id", how="inner")
        trb_only = float((d["a_seq"] == "").mean())
        qc_rows.append(dict(
            source=src, shorer_overlap=src in SHORER_SOURCES, posctrl=src in POSCTRL_SOURCES,
            n_tumour_cd8_valid_trb=len(d), trb_only_frac=trb_only,
            author_id_frac=float((d["author_id"] != "").mean()),
            n_units=d["unit_id"].nunique(), n_patients=d["pat_uid"].nunique()
        ))
        frames.append(d)

    # 2. GSE315928.extra (scirpy paired αβ TCR, positive control)
    d31 = pd.read_pickle(BRIDGE_DIR / "GSE315928.extra")
    d31 = d31[(d31["tissue_use"] == "tumour") & (d31["ok"] == True) & d31["unit_id"].isin(valid_units)].copy()
    d31["a_seq"] = d31["IR_VJ_1_junction"].map(clean_seq)
    d31["b_seq"] = d31["IR_VDJ_1_junction"].map(clean_seq)
    d31["author_id"] = ""
    d31 = d31[d31["b_seq"] != ""].copy()
    d31 = d31[["cell_id", "unit_id", "a_seq", "b_seq", "author_id"]].join(u_map, on="unit_id", how="inner")
    qc_rows.append(dict(
        source="GSE315928", shorer_overlap=False, posctrl=True,
        n_tumour_cd8_valid_trb=len(d31), trb_only_frac=float((d31["a_seq"] == "").mean()),
        author_id_frac=0.0, n_units=d31["unit_id"].nunique(), n_patients=d31["pat_uid"].nunique()
    ))
    frames.append(d31)

    # 3. GSE246613.extra (Shorer overlap)
    d24 = pd.read_pickle(BRIDGE_DIR / "GSE246613.extra")
    d24 = d24[(d24["tissue_use"] == "tumour") & (d24["ok"] == True) & d24["unit_id"].isin(valid_units)].copy()
    d24["a_seq"] = d24["TRA_cdr3_nt"].map(clean_seq)
    d24["b_seq"] = d24["TRB_cdr3_nt"].map(clean_seq)
    d24["author_id"] = ""
    d24 = d24[d24["b_seq"] != ""].copy()
    d24 = d24[["cell_id", "unit_id", "a_seq", "b_seq", "author_id"]].join(u_map, on="unit_id", how="inner")
    qc_rows.append(dict(
        source="GSE246613", shorer_overlap=True, posctrl=False,
        n_tumour_cd8_valid_trb=len(d24), trb_only_frac=float((d24["a_seq"] == "").mean()),
        author_id_frac=0.0, n_units=d24["unit_id"].nunique(), n_patients=d24["pat_uid"].nunique()
    ))
    frames.append(d24)

    # 4. GSE123813.extra (Shorer overlap)
    d12 = pd.read_pickle(BRIDGE_DIR / "GSE123813.extra")
    d12 = d12[(d12["tissue_use"] == "tumour") & (d12["ok"] == True) & d12["unit_id"].isin(valid_units)].copy()
    d12["a_seq"] = d12["cdr3s_nt"].astype(str).str.findall(r"TRA:([^;]+)").str.join(";").map(clean_seq)
    d12["b_seq"] = d12["cdr3s_nt"].astype(str).str.findall(r"TRB:([^;]+)").str.join(";").map(clean_seq)
    d12["author_id"] = ""
    d12 = d12[d12["b_seq"] != ""].copy()
    d12 = d12[["cell_id", "unit_id", "a_seq", "b_seq", "author_id"]].join(u_map, on="unit_id", how="inner")
    qc_rows.append(dict(
        source="GSE123813", shorer_overlap=True, posctrl=False,
        n_tumour_cd8_valid_trb=len(d12), trb_only_frac=float((d12["a_seq"] == "").mean()),
        author_id_frac=0.0, n_units=d12["unit_id"].nunique(), n_patients=d12["pat_uid"].nunique()
    ))
    frames.append(d12)

    # 5. Audit & extract GSE200996 tumour TCR contigs from GSE200996_RAW.tar and link to L4 CD8 cells!
    g20_tar = ROOT / "20261207_ici_atlas_v2_P2_download/raw/GSE200996/GSE200996_RAW.tar"
    l4_cell_fp = ROOT / "20261223_ici_atlas_v2_p0_p2_recheck_L4_v1/release/cell_ici_atlas_v2_L4_v1_private.tsv.gz"
    if not l4_cell_fp.exists():
        # Check alternate location
        cands = list(ROOT.glob("20261223_ici_atlas_v2*/**/cell_ici_atlas_v2_L4_v1_private.tsv.gz"))
        l4_cell_fp = cands[0] if cands else None
    if g20_tar.exists() and l4_cell_fp is not None and l4_cell_fp.exists():
        try:
            # Extract GSE200996 tumour CD8 barcodes from L4 cell table
            g20_cells = []
            with gzip.open(l4_cell_fp, "rt") as f:
                hdr = f.readline().rstrip("\n").split("\t")
                ix_s = hdr.index("source")
                ix_id = hdr.index("cell_id")
                ix_u = hdr.index("unit_id")
                ix_t = hdr.index("tissue_use") if "tissue_use" in hdr else -1
                ix_in = hdr.index("identity_node") if "identity_node" in hdr else -1
                for line in f:
                    if not line.startswith("GSE200996\t") and "\tGSE200996\t" not in line[:120]:
                        continue
                    p = line.rstrip("\n").split("\t")
                    if p[ix_s] != "GSE200996":
                        continue
                    if ix_t >= 0 and p[ix_t] != "tumour":
                        continue
                    if ix_in >= 0 and p[ix_in] != "CD8_ab":
                        continue
                    g20_cells.append((p[ix_id], p[ix_u]))
            if g20_cells:
                g20_df = pd.DataFrame(g20_cells, columns=["cell_id", "unit_id"])
                g20_df = g20_df[g20_df["unit_id"].isin(valid_units)].copy()
                # Extract patient & pre/post & barcode from cell_id
                # inspect pattern
                g20_df["bc"] = g20_df["cell_id"].str.extract(r"([ACGT]+-\d+|[ACGT]{14,18})$")[0].fillna("")
                g20_df["pt_tag"] = g20_df["unit_id"].str.extract(r"::(P\d+)\|")[0].fillna("")
                g20_df["tp_tag"] = np.where(g20_df["unit_id"].str.contains(r"\|pre\|", case=False), "pre-Tx", "post-Tx")
                g20_df["join_key"] = g20_df["pt_tag"] + "|" + g20_df["tp_tag"] + "|" + g20_df["bc"].str.replace(r"-\d+$", "", regex=True)

                # Read tumour TCR contigs from tar
                tcr_map = {}
                with tarfile.open(g20_tar, "r") as tf:
                    for mem in tf.getmembers():
                        if "TCR_sc_tumor.csv.gz" not in mem.name:
                            continue
                        m = re.search(r"_(P\d+)_(pre-Tx|post-Tx)_TCR_sc_tumor", mem.name)
                        if not m:
                            continue
                        pt_t, tp_t = m.group(1), m.group(2)
                        fobj = tf.extractfile(mem)
                        tdf = pd.read_csv(fobj, compression="gzip")
                        if "productive" in tdf.columns:
                            tdf = tdf[tdf["productive"].astype(str).str.lower().isin(["true", "1"])]
                        if "is_cell" in tdf.columns:
                            tdf = tdf[tdf["is_cell"].astype(str).str.lower().isin(["true", "1"])]
                        tdf["bc_clean"] = tdf["barcode"].astype(str).str.replace(r"-\d+$", "", regex=True)
                        for bc, grp in tdf.groupby("bc_clean"):
                            tra = ";".join(sorted(set(grp.loc[grp["chain"] == "TRA", "cdr3_nt"].dropna().astype(str))))
                            trb = ";".join(sorted(set(grp.loc[grp["chain"] == "TRB", "cdr3_nt"].dropna().astype(str))))
                            if trb:
                                cid_a = grp["raw_clonotype_id"].dropna().iloc[0] if "raw_clonotype_id" in grp.columns and grp["raw_clonotype_id"].notna().any() else ""
                                tcr_map[f"{pt_t}|{tp_t}|{bc}"] = (clean_seq(tra), clean_seq(trb), clean_seq(cid_a))
                mapped = g20_df["join_key"].map(tcr_map)
                g20_df["a_seq"] = [x[0] if isinstance(x, tuple) else "" for x in mapped]
                g20_df["b_seq"] = [x[1] if isinstance(x, tuple) else "" for x in mapped]
                g20_df["author_id"] = [x[2] if isinstance(x, tuple) else "" for x in mapped]
                link_rate = float((g20_df["b_seq"] != "").mean())
                print(f"[A2] GSE200996 tumour CD8 linkage: {(g20_df['b_seq'] != '').sum()}/{len(g20_df)} ({link_rate:.3f})", flush=True)
                d20 = g20_df[g20_df["b_seq"] != ""][["cell_id", "unit_id", "a_seq", "b_seq", "author_id"]].join(u_map, on="unit_id", how="inner")
                if len(d20) > 0 and link_rate >= 0.25:
                    qc_rows.append(dict(
                        source="GSE200996", shorer_overlap=True, posctrl=False,
                        n_tumour_cd8_valid_trb=len(d20), trb_only_frac=float((d20["a_seq"] == "").mean()),
                        author_id_frac=float((d20["author_id"] != "").mean()),
                        n_units=d20["unit_id"].nunique(), n_patients=d20["pat_uid"].nunique()
                    ))
                    frames.append(d20)
        except Exception as e:
            print(f"[A2] GSE200996 extraction skipped/warning: {e}", flush=True)

    full = pd.concat(frames, ignore_index=True)
    # Keep true ICI admissible only
    full = full[(full["is_true_ici"] == True) & (full["ici_arm_admissible"] == True) & (full["is_tumour"] == True) & full["response"].isin(["R", "NR"]) & full["phase_clean"].isin(["pre", "post"])].copy()
    qc_df = pd.DataFrame(qc_rows)
    qc_df.to_csv(OUT_DIR / "a2_tcr_source_qc_g52_g53.tsv", sep="\t", index=False)
    print("[A2] TCR Source QC:\n" + qc_df.to_string(index=False), flush=True)
    return full


def build_clone_keys(df, rule="Rule2_trb_unified"):
    """Build clone keys strictly within each patient (no cross-patient collisions)."""
    out = pd.Series(index=df.index, dtype=object)
    for pid, g in df.groupby("pat_uid"):
        if rule == "Rule1_separate":
            out.loc[g.index] = g["a_seq"] + "|" + g["b_seq"]
        elif rule == "Rule2_trb_unified":
            paired = g[g["a_seq"] != ""]
            trb_n_a = paired.groupby("b_seq")["a_seq"].nunique()
            trb_map = paired.drop_duplicates(["b_seq", "a_seq"]).set_index("b_seq")["a_seq"].to_dict()
            keys = []
            for a, b in zip(g["a_seq"], g["b_seq"]):
                if a != "":
                    keys.append(f"{a}|{b}")
                elif trb_n_a.get(b, 0) == 1:
                    keys.append(f"{trb_map[b]}|{b}")
                else:
                    keys.append(f"|{b}")
            out.loc[g.index] = keys
    return out


def compute_clonality_metrics(clone_series):
    counts = clone_series.value_counts().values.astype(float)
    n = counts.sum()
    k = len(counts)
    exp2 = float(counts[counts >= 2].sum() / n)
    exp3 = float(counts[counts >= 3].sum() / n)
    p = counts / n
    H = -float(np.sum(p * np.log(p + 1e-15)))
    clonality = float(1.0 - H / np.log(k)) if k > 1 else 1.0
    # Gini
    sc = np.sort(counts)
    idx = np.arange(1, k + 1)
    gini = float((2.0 * np.sum(idx * sc) / (k * n)) - (k + 1.0) / k) if k > 1 else 0.0
    return dict(n_cells=int(n), n_clones=k, exp_ge2=exp2, exp_ge3=exp3, clonality=clonality, gini=gini)


def within_source_perm_diff(df, y_col, B_perm=2000, seed=20261227):
    d = df.dropna(subset=[y_col]).copy()
    sc = d.groupby("source")["resp_bin"].agg(nR=lambda s: int((s == 1).sum()), nNR=lambda s: int((s == 0).sum()))
    vsrcs = sc[(sc["nR"] >= 1) & (sc["nNR"] >= 1)].index.tolist()
    dv = d[d["source"].isin(vsrcs)].copy()
    if len(dv) < 4 or len(vsrcs) == 0:
        return None
    src_effs, src_vars, src_names, dir_signs = [], [], [], []
    for s, g in dv.groupby("source"):
        rv = g.loc[g["resp_bin"] == 1, y_col].values
        nrv = g.loc[g["resp_bin"] == 0, y_col].values
        diff = float(np.mean(rv) - np.mean(nrv))
        dir_signs.append(np.sign(diff))
        if len(rv) >= 2 and len(nrv) >= 2:
            var = float(np.var(rv, ddof=1) / len(rv) + np.var(nrv, ddof=1) / len(nrv))
            if var > 0:
                src_effs.append(diff)
                src_vars.append(var)
                src_names.append(s)
    meta = dl_reml_meta(src_effs, src_vars, src_names)
    src_dum = pd.get_dummies(dv["source"], drop_first=True, dtype=float)
    Z = np.column_stack([np.ones(len(dv))] + ([src_dum.values] if src_dum.shape[1] > 0 else []))
    Qz, _ = np.linalg.qr(Z)
    yv = dv[y_col].values.astype(float)
    yr = yv - Qz @ (Qz.T @ yv)
    ro = dv["resp_bin"].values.astype(float)
    rr = ro - Qz @ (Qz.T @ ro)
    obs = float((rr @ yr) / (rr @ rr)) if (rr @ rr) > 0 else np.nan
    rng = np.random.default_rng(seed)
    sgrps = [np.where(dv["source"].values == s)[0] for s in vsrcs]
    ge = 0
    for _ in range(B_perm):
        rp = ro.copy()
        for sg in sgrps:
            rp[sg] = rng.permutation(rp[sg])
        rrp = rp - Qz @ (Qz.T @ rp)
        bp = float((rrp @ yr) / (rrp @ rrp)) if (rrp @ rrp) > 0 else 0.0
        if abs(bp) >= abs(obs) - 1e-12:
            ge += 1
    return dict(
        n_pats=len(dv), n_R=int((dv["resp_bin"] == 1).sum()), n_NR=int((dv["resp_bin"] == 0).sum()),
        n_sources=len(vsrcs), sources=",".join(sorted(vsrcs)),
        mean_R=float(dv.loc[dv["resp_bin"] == 1, y_col].mean()),
        mean_NR=float(dv.loc[dv["resp_bin"] == 0, y_col].mean()),
        beta_src_adj=obs, p_perm=float((ge + 1) / (B_perm + 1)),
        dir_pos=int(np.sum(np.array(dir_signs) > 0)), dir_total=len(dir_signs),
        **meta
    )


def main():
    t0 = time.time()
    u_elig = pd.read_csv(NICHE_DIR / "p0_audit/unit_eligibility_audit_private.tsv.gz", sep="\t", dtype={"unit_id": str})
    leg = pd.read_csv(NICHE_DIR / "p1_legacy/unit_legacy_scores_private.tsv.gz", sep="\t", dtype={"unit_id": str})
    scores_cell = pd.read_csv(BRIDGE_DIR / "scores.gz", sep="\t", index_col=0)

    full = load_tcr_sources(u_elig)
    full["resp_bin"] = full["response"].map({"R": 1, "NR": 0})

    all_clin_rows = []
    all_state_rows = []
    all_corr_rows = []

    for rule in ["Rule2_trb_unified", "Rule1_separate"]:
        full["clone_key"] = build_clone_keys(full, rule=rule)

        # Patient x Phase metrics (require >= 20 valid TRB CD8 cells; also flag >= 50)
        pp_rows = []
        for (src, ep, pid, rbin, ph), g in full.groupby(["source", "endpoint_family", "pat_uid", "resp_bin", "phase_clean"]):
            m = compute_clonality_metrics(g["clone_key"])
            pp_rows.append(dict(source=src, endpoint_family=ep, pat_uid=pid, resp_bin=rbin, phase=ph, **m))
        pp_df = pd.DataFrame(pp_rows)

        # Paired longitudinal metrics: Δ expansion, persistence, novel replacement (Yost 2019 / Shorer 2025)
        pair_rows = []
        for (src, ep, pid, rbin), g in full.groupby(["source", "endpoint_family", "pat_uid", "resp_bin"]):
            g_pre = g[g["phase_clean"] == "pre"]
            g_post = g[g["phase_clean"] == "post"]
            if len(g_pre) < 20 or len(g_post) < 20:
                continue
            m_pre = compute_clonality_metrics(g_pre["clone_key"])
            m_post = compute_clonality_metrics(g_post["clone_key"])
            pre_clones = set(g_pre["clone_key"])
            post_vc = g_post["clone_key"].value_counts()
            post_exp_mask = g_post["clone_key"].map(post_vc) >= 2
            in_pre_mask = g_post["clone_key"].isin(pre_clones)
            persistence_all = float(in_pre_mask.mean())
            persistence_exp = float(in_pre_mask[post_exp_mask].mean()) if post_exp_mask.any() else np.nan
            novel_exp_frac_of_post = float(((~in_pre_mask) & post_exp_mask).mean())
            novel_exp_share_of_exp = float((~in_pre_mask[post_exp_mask]).mean()) if post_exp_mask.any() else np.nan
            pair_rows.append(dict(
                source=src, endpoint_family=ep, pat_uid=pid, resp_bin=rbin,
                n_pre=len(g_pre), n_post=len(g_post),
                delta_exp_ge2=m_post["exp_ge2"] - m_pre["exp_ge2"],
                delta_exp_ge3=m_post["exp_ge3"] - m_pre["exp_ge3"],
                delta_clonality=m_post["clonality"] - m_pre["clonality"],
                persistence_all=persistence_all,
                persistence_exp=persistence_exp,
                novel_exp_frac_of_post=novel_exp_frac_of_post,
                novel_exp_share_of_exp=novel_exp_share_of_exp
            ))
        pair_df = pd.DataFrame(pair_rows)

        # Evaluate across 3 Provenance Tiers x 2 Endpoints x min_cells (20 primary, 50 sensitivity)
        tiers = [
            ("Tier1_All_Exploratory", set()),
            ("Tier2_NonShorer", SHORER_SOURCES),
            ("Tier3_Strictly_Independent", SHORER_SOURCES | POSCTRL_SOURCES),
        ]
        for min_c in ([20, 50] if rule == "Rule2_trb_unified" else [20]):
            pp_f = pp_df[pp_df["n_cells"] >= min_c].copy()
            pair_f = pair_df[(pair_df["n_pre"] >= min_c) & (pair_df["n_post"] >= min_c)].copy()
            for tier_name, excl_set in tiers:
                pp_t = pp_f[~pp_f["source"].isin(excl_set)]
                pair_t = pair_f[~pair_f["source"].isin(excl_set)]
                for ep in ["imaging_clinical", "pathological"]:
                    # Cross-sectional baseline & post
                    for ph in ["pre", "post"]:
                        sub = pp_t[(pp_t["endpoint_family"] == ep) & (pp_t["phase"] == ph)]
                        for metric in ["exp_ge2", "exp_ge3", "clonality", "gini"]:
                            r = within_source_perm_diff(sub, metric, B_perm=2000, seed=20261227)
                            if r is not None:
                                all_clin_rows.append(dict(key_rule=rule, min_cells=min_c, provenance_tier=tier_name, endpoint_family=ep, contrast=f"{ph}_R_vs_NR", metric=metric, **r))
                    # Longitudinal paired
                    sub_p = pair_t[pair_t["endpoint_family"] == ep]
                    for metric in ["delta_exp_ge2", "delta_exp_ge3", "delta_clonality", "persistence_all", "persistence_exp", "novel_exp_frac_of_post", "novel_exp_share_of_exp"]:
                        r = within_source_perm_diff(sub_p, metric, B_perm=2000, seed=20261227)
                        if r is not None:
                            all_clin_rows.append(dict(key_rule=rule, min_cells=min_c, provenance_tier=tier_name, endpoint_family=ep, contrast="paired_R_vs_NR", metric=metric, **r))

        # Clone-level transcriptional state coupling (Rule2 primary)
        if rule == "Rule2_trb_unified":
            fs = full.join(scores_cell, on="cell_id", how="inner")
            # 1. Expanded (>=2) vs Singleton (==1) within patient x phase
            st_pat_rows = []
            for (src, ep, pid, rbin, ph), g in fs.groupby(["source", "endpoint_family", "pat_uid", "resp_bin", "phase_clean"]):
                vc = g["clone_key"].value_counts()
                exp_mask = g["clone_key"].map(vc) >= 2
                if exp_mask.sum() >= 5 and (~exp_mask).sum() >= 5:
                    st_pat_rows.append(dict(
                        source=src, endpoint_family=ep, pat_uid=pid, resp_bin=rbin, phase=ph,
                        comparison="expanded_minus_singleton",
                        diff_tex=float(g.loc[exp_mask, "prog_terminal_exhaustion"].mean() - g.loc[~exp_mask, "prog_terminal_exhaustion"].mean()),
                        diff_gzmk=float(g.loc[exp_mask, "prog_pre_exhaustion_GZMK"].mean() - g.loc[~exp_mask, "prog_pre_exhaustion_GZMK"].mean())
                    ))
            # 2. Persistent vs Novel clones at Post (within paired patients)
            for (src, ep, pid, rbin), g in fs.groupby(["source", "endpoint_family", "pat_uid", "resp_bin"]):
                g_pre = g[g["phase_clean"] == "pre"]
                g_post = g[g["phase_clean"] == "post"]
                if len(g_pre) < 20 or len(g_post) < 20:
                    continue
                pre_set = set(g_pre["clone_key"])
                pers_mask = g_post["clone_key"].isin(pre_set)
                if pers_mask.sum() >= 5 and (~pers_mask).sum() >= 5:
                    st_pat_rows.append(dict(
                        source=src, endpoint_family=ep, pat_uid=pid, resp_bin=rbin, phase="post",
                        comparison="persistent_minus_novel",
                        diff_tex=float(g_post.loc[pers_mask, "prog_terminal_exhaustion"].mean() - g_post.loc[~pers_mask, "prog_terminal_exhaustion"].mean()),
                        diff_gzmk=float(g_post.loc[pers_mask, "prog_pre_exhaustion_GZMK"].mean() - g_post.loc[~pers_mask, "prog_pre_exhaustion_GZMK"].mean())
                    ))
            st_df = pd.DataFrame(st_pat_rows)
            for (comp, ph), g in st_df.groupby(["comparison", "phase"]):
                for sc_col in ["diff_tex", "diff_gzmk"]:
                    # Overall sign-flip perm
                    vals = g[sc_col].values
                    obs_m = float(np.median(vals))
                    rng = np.random.default_rng(20261227)
                    ge = sum(abs(np.median(vals * rng.choice([-1.0, 1.0], size=len(vals)))) >= abs(obs_m) - 1e-12 for _ in range(2000))
                    all_state_rows.append(dict(
                        comparison=comp, phase=ph, state_score=sc_col, subset="all_patients",
                        n_pats=len(g), n_sources=g["source"].nunique(),
                        median_diff=obs_m, mean_diff=float(np.mean(vals)),
                        frac_positive=float((vals > 0).mean()), p_perm_signflip=float((ge + 1) / 2001)
                    ))
                    # R vs NR comparison across endpoints
                    for ep in ["imaging_clinical", "pathological"]:
                        r_st = within_source_perm_diff(g[g["endpoint_family"] == ep], sc_col, B_perm=2000, seed=20261227)
                        if r_st is not None:
                            all_state_rows.append(dict(
                                comparison=comp, phase=ph, state_score=sc_col, subset=f"R_vs_NR_{ep}",
                                n_pats=r_st["n_pats"], n_sources=r_st["n_sources"],
                                median_diff=r_st["beta_src_adj"], mean_diff=r_st["mean_R"] - r_st["mean_NR"],
                                frac_positive=r_st["dir_pos"] / max(1, r_st["dir_total"]), p_perm_signflip=r_st["p_perm"]
                            ))

            # 3. Correlate patient-level TCR paired dynamics with Δ Fixed Axes (CD8 cytotoxic, Tex, naive/mem, Tph, Mye_CXCL9)
            leg_u = leg.merge(u_elig[["unit_id", "source", "pat_uid", "phase_harmonised", "is_tumour"]], on=["unit_id", "source", "pat_uid", "phase_harmonised"], how="inner")
            leg_u = leg_u[leg_u["is_tumour"] == True].copy()
            leg_u["phase_clean"] = leg_u["phase_harmonised"].map(lambda x: "pre" if str(x).lower() == "pre" else ("post" if str(x).lower() in ("post", "on", "on_or_post") else "other"))
            axes = ["s_H1_ctrl_CD8_cytotoxic", "s_H1_CD8_terminal_exhaustion", "s_H1_ctrl_CD8_naive_mem", "s_diff_preex_minus_terminal", "s_H1_CD4_Tph_CXCL13", "s_H2_Mye_CXCL9_IFN", "s_H3_CD4_Treg"]
            lp = leg_u[leg_u["phase_clean"].isin(["pre", "post"])].groupby(["source", "pat_uid", "phase_clean"])[axes].mean().unstack("phase_clean")
            d_axes = pd.DataFrame({a: lp[(a, "post")] - lp[(a, "pre")] for a in axes}).reset_index()
            m_corr = pair_df.merge(d_axes, on=["source", "pat_uid"], how="inner")
            for tcr_m in ["delta_exp_ge2", "persistence_all", "novel_exp_frac_of_post"]:
                for ax in axes:
                    sub = m_corr[["source", tcr_m, ax]].dropna()
                    if len(sub) < 12:
                        continue
                    # Within-source centered Spearman + within-source perm
                    xc = sub[tcr_m] - sub.groupby("source")[tcr_m].transform("mean")
                    yc = sub[ax] - sub.groupby("source")[ax].transform("mean")
                    obs_r = float(stats.spearmanr(xc, yc).statistic)
                    rng = np.random.default_rng(20261227)
                    sgrps = [np.where(sub["source"].values == s)[0] for s in sub["source"].unique()]
                    xv, yv = xc.values, yc.values
                    ge = 0
                    for _ in range(2000):
                        xp = xv.copy()
                        for sg in sgrps:
                            xp[sg] = rng.permutation(xp[sg])
                        rp = float(stats.spearmanr(xp, yv).statistic)
                        if abs(rp) >= abs(obs_r) - 1e-12:
                            ge += 1
                    all_corr_rows.append(dict(
                        tcr_metric=tcr_m, delta_axis=ax, n_pats=len(sub), n_sources=sub["source"].nunique(),
                        within_src_spearman=obs_r, p_perm=float((ge + 1) / 2001)
                    ))

    df_clin = pd.DataFrame(all_clin_rows)
    if len(df_clin):
        df_clin["q_bh_family"] = np.nan
        for (kr, mc, tier, ep, con), g in df_clin.groupby(["key_rule", "min_cells", "provenance_tier", "endpoint_family", "contrast"]):
            df_clin.loc[g.index, "q_bh_family"] = bh_fdr(g["p_perm"].values)
    df_clin.to_csv(OUT_DIR / "a2_tcr_clinical_all_tiers.tsv", sep="\t", index=False)

    df_st = pd.DataFrame(all_state_rows)
    df_st.to_csv(OUT_DIR / "a2_tcr_clone_state_coupling.tsv", sep="\t", index=False)

    df_cr = pd.DataFrame(all_corr_rows)
    if len(df_cr):
        df_cr["q_bh"] = bh_fdr(df_cr["p_perm"].values)
    df_cr.to_csv(OUT_DIR / "a2_tcr_dynamics_vs_delta_axes.tsv", sep="\t", index=False)

    receipt = dict(
        status="COMPLETE",
        elapsed_sec=round(time.time() - t0, 1),
        n_clin_rows=len(df_clin),
        n_state_rows=len(df_st),
        n_corr_rows=len(df_cr),
    )
    (OUT_DIR / "COMPLETED.json").write_text(json.dumps(receipt, indent=2))
    print(f"[A2] DONE in {receipt['elapsed_sec']}s: {receipt}", flush=True)


if __name__ == "__main__":
    main()
