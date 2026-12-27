#!/usr/bin/env python3
"""Track A1: Full ICI Clinical Association (LMM + REML/DL Random-Effects Meta + Within-Source Permutation).

Protocol: docs/EXPLORATORY_FULL_RERUN_ABC_PROTOCOL_20261227.md (Post-hoc Exploratory Full Rerun)
Guardrails: G-10 (within-source perm primary), G-11 (exploratory), G-13 (CLR sensitivity),
            G-20 (BLAS=1), G-30 (no patient rows exported to public), G-38 (true_ici vs chemo),
            G-50 (neoadjuvant resection=pCR specimen-identity audit).
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import glob
import json
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf

warnings.filterwarnings("ignore")

ROOT = Path("${PANCANCER_ROOT}/Pan-cancer/python/PanCancer/Project_v5/runs")
NICHE_DIR = ROOT / "20261225_ici_atlas_v2_L4_niche_v1"
OUT_DIR = ROOT / "20261227_rerun_trackA_ici_clinical_tcr_v1" / "a1_clinical"
OUT_DIR.mkdir(parents=True, exist_ok=True)

CD8_STRICT_9 = [
    "s_H1_ctrl_CD8_cytotoxic",
    "s_H1_CD8_terminal_exhaustion",
    "s_H1_CD8_pre_exhaustion_GZMK",
    "s_H1_ctrl_CD8_naive_mem",
    "s_diff_preex_minus_terminal",
    "s_H3_CD8_prolif",
    "s_H3_CD4_Treg",
    "s_H1_CD4_Tph_CXCL13",
    "s_H2_Mye_CXCL9_IFN",
]


def bh_fdr(pvals):
    p = np.asarray(pvals, dtype=float)
    out = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    if not np.any(ok):
        return out
    pv = p[ok]
    n = len(pv)
    order = np.argsort(pv)
    ranked = pv[order]
    q = ranked * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    res = np.empty_like(pv)
    res[order] = q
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
        return dict(
            k_meta=0, mu_reml=np.nan, se_reml=np.nan, ci95_lo=np.nan, ci95_hi=np.nan,
            p_reml_desc=np.nan, mu_dl=np.nan, se_dl=np.nan, tau2_reml=np.nan, I2=np.nan,
            Q_p=np.nan, loo_min=np.nan, loo_max=np.nan, loo_same_sign=np.nan, meta_sources=""
        )
    if k == 1:
        se = float(np.sqrt(v[0]))
        z = y[0] / se
        p_d = float(2.0 * stats.norm.sf(abs(z)))
        return dict(
            k_meta=1, mu_reml=float(y[0]), se_reml=se, ci95_lo=float(y[0] - 1.96 * se),
            ci95_hi=float(y[0] + 1.96 * se), p_reml_desc=p_d, mu_dl=float(y[0]), se_dl=se,
            tau2_reml=0.0, I2=0.0, Q_p=np.nan, loo_min=np.nan, loo_max=np.nan,
            loo_same_sign=np.nan, meta_sources=str(s_arr[0])
        )
    w = 1.0 / v
    mu_fe = float(np.sum(w * y) / np.sum(w))
    Q = float(np.sum(w * (y - mu_fe) ** 2))
    C = float(np.sum(w) - np.sum(w ** 2) / np.sum(w))
    tau2_dl = max(0.0, (Q - (k - 1)) / C) if C > 0 else 0.0
    w_dl = 1.0 / (v + tau2_dl)
    mu_dl = float(np.sum(w_dl * y) / np.sum(w_dl))
    se_dl = float(np.sqrt(1.0 / np.sum(w_dl)))
    I2 = max(0.0, 100.0 * (Q - (k - 1)) / Q) if Q > 0 else 0.0
    Q_p = float(1.0 - stats.chi2.cdf(Q, df=k - 1))

    tau2 = tau2_dl
    for _ in range(100):
        wi = 1.0 / (v + tau2)
        sw = np.sum(wi)
        mu = np.sum(wi * y) / sw
        P_diag = wi - (wi ** 2) / sw
        resid = y - mu
        grad = 0.5 * (np.sum((wi * resid) ** 2) - np.sum(P_diag))
        sw2 = np.sum(wi ** 2)
        sw3 = np.sum(wi ** 3)
        tr_P2 = sw2 - 2.0 * sw3 / sw + (sw2 ** 2) / (sw ** 2)
        if tr_P2 <= 1e-12:
            break
        tau2_new = max(0.0, tau2 + grad / (0.5 * tr_P2))
        if abs(tau2_new - tau2) < 1e-10:
            tau2 = tau2_new
            break
        tau2 = tau2_new
    w_reml = 1.0 / (v + tau2)
    mu_reml = float(np.sum(w_reml * y) / np.sum(w_reml))
    se_reml = float(np.sqrt(1.0 / np.sum(w_reml)))
    p_d = float(2.0 * stats.norm.sf(abs(mu_reml / se_reml))) if se_reml > 0 else np.nan

    loo_vals = []
    if k >= 3:
        for i in range(k):
            mask = np.ones(k, dtype=bool)
            mask[i] = False
            sub = dl_reml_meta(y[mask], v[mask])
            loo_vals.append(sub["mu_reml"])
    loo_min = float(np.min(loo_vals)) if loo_vals else np.nan
    loo_max = float(np.max(loo_vals)) if loo_vals else np.nan
    loo_same = bool(np.all(np.sign(loo_vals) == np.sign(mu_reml))) if loo_vals and mu_reml != 0 else np.nan
    return dict(
        k_meta=k, mu_reml=mu_reml, se_reml=se_reml,
        ci95_lo=float(mu_reml - 1.96 * se_reml), ci95_hi=float(mu_reml + 1.96 * se_reml),
        p_reml_desc=p_d, mu_dl=mu_dl, se_dl=se_dl, tau2_reml=float(tau2),
        I2=I2, Q_p=Q_p, loo_min=loo_min, loo_max=loo_max, loo_same_sign=loo_same,
        meta_sources=",".join(str(x) for x in s_arr)
    )


def gls_beta_given_icc(X, y, pat_codes, rho, target_idx):
    p = X.shape[1]
    XtSiX = np.zeros((p, p), dtype=float)
    XtSiy = np.zeros(p, dtype=float)
    rho = float(np.clip(rho, 0.0, 0.999))
    inv_1mr = 1.0 / (1.0 - rho)
    order = np.argsort(pat_codes)
    pc = pat_codes[order]
    Xo = X[order]
    yo = y[order]
    _, idx, counts = np.unique(pc, return_index=True, return_counts=True)
    m1 = counts == 1
    if np.any(m1):
        i1 = idx[m1]
        X1 = Xo[i1]
        y1 = yo[i1]
        XtSiX += X1.T @ X1
        XtSiy += X1.T @ y1
    for start, m in zip(idx[~m1], counts[~m1]):
        Xm = Xo[start:start + m]
        ym = yo[start:start + m]
        d = rho / ((1.0 - rho) * (1.0 + (m - 1) * rho))
        sX = Xm.sum(axis=0)
        sy = ym.sum()
        XtSiX += inv_1mr * (Xm.T @ Xm) - d * np.outer(sX, sX)
        XtSiy += inv_1mr * (Xm.T @ ym) - d * sX * sy
    beta = np.linalg.lstsq(XtSiX, XtSiy, rcond=None)[0]
    return float(beta[target_idx])


def fit_lmm_with_perm(sub_df, y_col, B_perm=2000, seed=20261227, extra_covs=None):
    """Fit patient-level LMM Y ~ time + resp + time:resp + C(source) (+ extra_covs) + (1|pat_uid)
    with within-source patient-level permutation of resp (G-10)."""
    cols = ["source", "pat_uid", "time_bin", "resp_bin", y_col] + (extra_covs or [])
    d = sub_df[cols].dropna().copy()
    if len(d) < 12 or d["resp_bin"].nunique() < 2 or d["time_bin"].nunique() < 2:
        return None
    # Keep sources that have >= 1 obs (for interaction identification, require at least 1 source with both time & resp)
    # Build design matrix
    d["pat_code"] = pd.Categorical(d["pat_uid"]).codes
    n_obs = len(d)
    n_pats = d["pat_uid"].nunique()
    n_paired_pats = int((d.groupby("pat_uid")["time_bin"].nunique() >= 2).sum())
    n_R_pats = int(d.loc[d["resp_bin"] == 1, "pat_uid"].nunique())
    n_NR_pats = int(d.loc[d["resp_bin"] == 0, "pat_uid"].nunique())
    n_sources = d["source"].nunique()

    src_dum = pd.get_dummies(d["source"], drop_first=True, dtype=float)
    cov_list = [np.ones(n_obs), d["time_bin"].values.astype(float), d["resp_bin"].values.astype(float),
                (d["time_bin"] * d["resp_bin"]).values.astype(float)]
    if extra_covs:
        for c in extra_covs:
            v = d[c].values.astype(float)
            sd = np.std(v)
            cov_list.append((v - np.mean(v)) / sd if sd > 0 else np.zeros_like(v))
    if src_dum.shape[1] > 0:
        cov_list.append(src_dum.values)
    X_base = np.column_stack(cov_list)
    y_arr = d[y_col].values.astype(float)
    pat_codes = d["pat_code"].values

    # Fit REML MixedLM
    rhs = "time_bin + resp_bin + time_bin:resp_bin"
    if extra_covs:
        for c in extra_covs:
            d[f"z_{c}"] = (d[c] - d[c].mean()) / (d[c].std() if d[c].std() > 0 else 1.0)
            rhs += f" + z_{c}"
    if n_sources > 1:
        rhs += " + C(source)"
    b3_lmm, se3_lmm, p3_lmm, b1_lmm, b2_lmm, rho_icc, converged = np.nan, np.nan, np.nan, np.nan, np.nan, 0.0, False
    try:
        md = smf.mixedlm(f"{y_col} ~ {rhs}", d, groups=d["pat_uid"])
        fit = md.fit(reml=True, method="lbfgs", maxiter=200)
        b1_lmm = float(fit.params.get("time_bin", np.nan))
        b2_lmm = float(fit.params.get("resp_bin", np.nan))
        b3_lmm = float(fit.params.get("time_bin:resp_bin", np.nan))
        se3_lmm = float(fit.bse.get("time_bin:resp_bin", np.nan))
        p3_lmm = float(fit.pvalues.get("time_bin:resp_bin", np.nan))
        tau2_u = max(0.0, float(fit.cov_re.iloc[0, 0]))
        sig2_e = max(1e-12, float(fit.scale))
        rho_icc = tau2_u / (tau2_u + sig2_e)
        converged = bool(fit.converged)
    except Exception:
        pass

    b3_gls = gls_beta_given_icc(X_base, y_arr, pat_codes, rho_icc, target_idx=3)
    if not np.isfinite(b3_lmm):
        b3_lmm = b3_gls

    # Within-source patient-level permutation of resp_bin
    rng = np.random.default_rng(seed)
    pat_df = d[["pat_uid", "source", "resp_bin"]].drop_duplicates("pat_uid").reset_index(drop=True)
    pat_to_i = {p: i for i, p in enumerate(pat_df["pat_uid"])}
    row_pidx = d["pat_uid"].map(pat_to_i).values
    src_groups = [np.where(pat_df["source"].values == s)[0] for s in pat_df["source"].unique()]
    resp_orig = pat_df["resp_bin"].values.astype(float)
    time_arr = d["time_bin"].values.astype(float)

    ge = 0
    for _ in range(B_perm):
        rp = resp_orig.copy()
        for g in src_groups:
            if len(g) > 1:
                rp[g] = rng.permutation(rp[g])
        r_row = rp[row_pidx]
        Xp = X_base.copy()
        Xp[:, 2] = r_row
        Xp[:, 3] = time_arr * r_row
        bp = gls_beta_given_icc(Xp, y_arr, pat_codes, rho_icc, target_idx=3)
        if abs(bp) >= abs(b3_gls) - 1e-12:
            ge += 1
    p_perm = float((ge + 1) / (B_perm + 1))

    return dict(
        n_obs=n_obs, n_pats=n_pats, n_paired_pats=n_paired_pats, n_R_pats=n_R_pats,
        n_NR_pats=n_NR_pats, n_sources=n_sources,
        b1_time=b1_lmm, b2_resp=b2_lmm, b3_interaction=b3_lmm, b3_gls=b3_gls,
        se3_desc=se3_lmm, p3_lmm_desc=p3_lmm, p_perm_b3=p_perm,
        rho_icc=rho_icc, lmm_converged=converged, B_perm=B_perm
    )


def baseline_and_paired_stats(pat_phase_df, y_col, B_perm=2000, seed=20261227):
    """Compute Baseline R vs NR AND Paired Δ (overall, Δ_R, Δ_NR, Δ_R − Δ_NR) + REML Meta + within-source perm."""
    rng = np.random.default_rng(seed)
    res = {}

    # 1. Baseline R vs NR
    pre = pat_phase_df[(pat_phase_df["time_bin"] == 0) & pat_phase_df[y_col].notna()].copy()
    # Keep sources with >=1 R and >=1 NR for baseline comparison
    src_counts = pre.groupby("source")["resp_bin"].agg(nR=lambda s: int((s == 1).sum()), nNR=lambda s: int((s == 0).sum()))
    valid_srcs = src_counts[(src_counts["nR"] >= 1) & (src_counts["nNR"] >= 1)].index.tolist()
    pre_v = pre[pre["source"].isin(valid_srcs)].copy()
    if len(pre_v) >= 6 and len(valid_srcs) >= 1:
        # Within-source mean diff weighted by harmonic n or equal-weight + pooled OLS adjusted for source
        src_effs, src_vars, src_names, dir_signs = [], [], [], []
        for s, g in pre_v.groupby("source"):
            r_v = g.loc[g["resp_bin"] == 1, y_col].values
            nr_v = g.loc[g["resp_bin"] == 0, y_col].values
            diff = float(np.mean(r_v) - np.mean(nr_v))
            dir_signs.append(np.sign(diff))
            if len(r_v) >= 2 and len(nr_v) >= 2:
                var = float(np.var(r_v, ddof=1) / len(r_v) + np.var(nr_v, ddof=1) / len(nr_v))
                if var > 0:
                    src_effs.append(diff)
                    src_vars.append(var)
                    src_names.append(s)
        meta_b = dl_reml_meta(src_effs, src_vars, src_names)
        # Source-adjusted linear contrast + within-source permutation
        src_dum = pd.get_dummies(pre_v["source"], drop_first=True, dtype=float)
        X = np.column_stack([np.ones(len(pre_v)), pre_v["resp_bin"].values.astype(float)] + ([src_dum.values] if src_dum.shape[1] > 0 else []))
        yv = pre_v[y_col].values.astype(float)
        obs_beta = float(np.linalg.lstsq(X, yv, rcond=None)[0][1])
        # Fast QR projection of source dummies out of y and resp
        Z = np.column_stack([np.ones(len(pre_v))] + ([src_dum.values] if src_dum.shape[1] > 0 else []))
        Q_z, _ = np.linalg.qr(Z)
        y_res = yv - Q_z @ (Q_z.T @ yv)
        r_orig = pre_v["resp_bin"].values.astype(float)
        s_groups = [np.where(pre_v["source"].values == s)[0] for s in valid_srcs]
        r_res = r_orig - Q_z @ (Q_z.T @ r_orig)
        obs_b = float((r_res @ y_res) / (r_res @ r_res)) if (r_res @ r_res) > 0 else np.nan
        ge = 0
        for _ in range(B_perm):
            rp = r_orig.copy()
            for g in s_groups:
                rp[g] = rng.permutation(rp[g])
            rr = rp - Q_z @ (Q_z.T @ rp)
            bp = float((rr @ y_res) / (rr @ rr)) if (rr @ rr) > 0 else 0.0
            if abs(bp) >= abs(obs_b) - 1e-12:
                ge += 1
        p_perm_b = float((ge + 1) / (B_perm + 1))
        n_pos = int(np.sum(np.array(dir_signs) > 0))
        n_neg = int(np.sum(np.array(dir_signs) < 0))
        res["baseline"] = dict(
            n_pats=len(pre_v), n_R=int((pre_v["resp_bin"] == 1).sum()), n_NR=int((pre_v["resp_bin"] == 0).sum()),
            n_sources_all=len(valid_srcs), beta_src_adj=obs_beta, p_perm=p_perm_b,
            dir_pos=n_pos, dir_neg=n_neg, dir_total=len(dir_signs),
            sign_p=float(stats.binomtest(max(n_pos, n_neg), len(dir_signs), 0.5).pvalue) if len(dir_signs) > 0 else np.nan,
            **meta_b
        )
    else:
        res["baseline"] = None

    # 2. Paired Δ = Post - Pre (within patient)
    piv = pat_phase_df.pivot_table(index=["source", "pat_uid", "resp_bin"], columns="time_bin", values=y_col, aggfunc="mean").reset_index()
    if 0 in piv.columns and 1 in piv.columns:
        piv = piv.dropna(subset=[0, 1]).copy()
        piv["delta"] = piv[1] - piv[0]
    else:
        piv = pd.DataFrame()

    if len(piv) >= 4:
        # Overall paired change (sign-flip within-source permutation)
        d_all = piv["delta"].values
        obs_d_all = float(np.mean(d_all))
        ge_all = 0
        for _ in range(B_perm):
            signs = rng.choice([-1.0, 1.0], size=len(d_all))
            if abs(np.mean(d_all * signs)) >= abs(obs_d_all) - 1e-12:
                ge_all += 1
        p_perm_d_all = float((ge_all + 1) / (B_perm + 1))

        # Separate Δ_R and Δ_NR
        dR_all = piv.loc[piv["resp_bin"] == 1, "delta"].values
        dNR_all = piv.loc[piv["resp_bin"] == 0, "delta"].values
        mean_dR = float(np.mean(dR_all)) if len(dR_all) > 0 else np.nan
        mean_dNR = float(np.mean(dNR_all)) if len(dNR_all) > 0 else np.nan

        # Sign-flip perm for Δ_R and Δ_NR separately
        p_dR = np.nan
        if len(dR_all) >= 3:
            ge_r = sum(abs(np.mean(dR_all * rng.choice([-1.0, 1.0], size=len(dR_all)))) >= abs(mean_dR) - 1e-12 for _ in range(B_perm))
            p_dR = float((ge_r + 1) / (B_perm + 1))
        p_dNR = np.nan
        if len(dNR_all) >= 3:
            ge_nr = sum(abs(np.mean(dNR_all * rng.choice([-1.0, 1.0], size=len(dNR_all)))) >= abs(mean_dNR) - 1e-12 for _ in range(B_perm))
            p_dNR = float((ge_nr + 1) / (B_perm + 1))

        # Interaction Δ_R − Δ_NR across ALL paired sources with >=1R and >=1NR
        sc = piv.groupby("source")["resp_bin"].agg(nR=lambda s: int((s == 1).sum()), nNR=lambda s: int((s == 0).sum()))
        vsrcs = sc[(sc["nR"] >= 1) & (sc["nNR"] >= 1)].index.tolist()
        pv = piv[piv["source"].isin(vsrcs)].copy()
        per_src_rows = []
        src_effs, src_vars, src_names, dir_signs, all_diffs = [], [], [], [], []
        for s, g in pv.groupby("source"):
            rv = g.loc[g["resp_bin"] == 1, "delta"].values
            nrv = g.loc[g["resp_bin"] == 0, "delta"].values
            diff = float(np.mean(rv) - np.mean(nrv))
            all_diffs.append(diff)
            dir_signs.append(np.sign(diff))
            var = float(np.var(rv, ddof=1) / len(rv) + np.var(nrv, ddof=1) / len(nrv)) if (len(rv) >= 2 and len(nrv) >= 2) else np.nan
            if np.isfinite(var) and var > 0:
                src_effs.append(diff)
                src_vars.append(var)
                src_names.append(s)
            per_src_rows.append(dict(
                source=s, nR=len(rv), nNR=len(nrv),
                mean_dR=float(np.mean(rv)), mean_dNR=float(np.mean(nrv)),
                diff_dR_minus_dNR=diff, se=float(np.sqrt(var)) if np.isfinite(var) else np.nan,
                in_iv_meta=bool(np.isfinite(var) and var > 0)
            ))
        meta_p = dl_reml_meta(src_effs, src_vars, src_names)
        # Source-adjusted Δ_R - Δ_NR + within-source permutation
        p_perm_int, beta_int = np.nan, np.nan
        if len(pv) >= 6 and len(vsrcs) >= 1:
            src_dum = pd.get_dummies(pv["source"], drop_first=True, dtype=float)
            Z = np.column_stack([np.ones(len(pv))] + ([src_dum.values] if src_dum.shape[1] > 0 else []))
            Q_z, _ = np.linalg.qr(Z)
            yv = pv["delta"].values.astype(float)
            y_res = yv - Q_z @ (Q_z.T @ yv)
            r_orig = pv["resp_bin"].values.astype(float)
            r_res = r_orig - Q_z @ (Q_z.T @ r_orig)
            beta_int = float((r_res @ y_res) / (r_res @ r_res)) if (r_res @ r_res) > 0 else np.nan
            s_groups = [np.where(pv["source"].values == s)[0] for s in vsrcs]
            ge_i = 0
            for _ in range(B_perm):
                rp = r_orig.copy()
                for g in s_groups:
                    rp[g] = rng.permutation(rp[g])
                rr = rp - Q_z @ (Q_z.T @ rp)
                bp = float((rr @ y_res) / (rr @ rr)) if (rr @ rr) > 0 else 0.0
                if abs(bp) >= abs(beta_int) - 1e-12:
                    ge_i += 1
            p_perm_int = float((ge_i + 1) / (B_perm + 1))

        n_pos = int(np.sum(np.array(dir_signs) > 0))
        n_neg = int(np.sum(np.array(dir_signs) < 0))
        res["paired"] = dict(
            n_paired_all=len(piv), n_R_paired_all=len(dR_all), n_NR_paired_all=len(dNR_all),
            mean_delta_all=obs_d_all, p_perm_delta_all=p_perm_d_all,
            mean_dR=mean_dR, p_perm_dR=p_dR, mean_dNR=mean_dNR, p_perm_dNR=p_dNR,
            n_paired_contrast=len(pv), n_R_contrast=int((pv["resp_bin"] == 1).sum()) if len(pv) else 0,
            n_NR_contrast=int((pv["resp_bin"] == 0).sum()) if len(pv) else 0,
            n_sources_all=len(vsrcs), eq_wt_mean_diff=float(np.mean(all_diffs)) if all_diffs else np.nan,
            beta_src_adj_diff=beta_int, p_perm_diff=p_perm_int,
            dir_pos=n_pos, dir_neg=n_neg, dir_total=len(dir_signs),
            sign_p=float(stats.binomtest(max(n_pos, n_neg), len(dir_signs), 0.5).pvalue) if len(dir_signs) > 0 else np.nan,
            **meta_p
        )
        res["per_source_paired"] = per_src_rows
    else:
        res["paired"] = None
        res["per_source_paired"] = []
    return res


def load_all_features():
    """Load unit eligibility + Fixed Axes + DIALOGUE 35 MCPs + CoVarNet 92 modules."""
    u = pd.read_csv(NICHE_DIR / "p0_audit/unit_eligibility_audit_private.tsv.gz", sep="\t", dtype={"unit_id": str})
    leg = pd.read_csv(NICHE_DIR / "p1_legacy/unit_legacy_scores_private.tsv.gz", sep="\t", dtype={"unit_id": str})
    dlg = pd.read_csv(NICHE_DIR / "p2b_dialogue/analysis/p2b_dialogue_unit_scores_private.tsv.gz", sep="\t", dtype={"unit_id": str})
    dlg_sum = pd.read_csv(NICHE_DIR / "p2b_dialogue/analysis/p2b_dialogue_all_mcps_summary.tsv", sep="\t")
    me = pd.read_csv(NICHE_DIR / "p3_eval_integration/module_evidence.tsv", sep="\t")

    # Standardize timepoint
    def map_phase(x):
        s = str(x).lower()
        if s == "pre":
            return 0
        if s in ("post", "on", "on_or_post"):
            return 1
        return np.nan

    u["time_bin"] = u["phase_harmonised"].map(map_phase)
    u["resp_bin"] = u["response"].map({"R": 1, "NR": 0})
    # Composition covariates for mechanism disentanglement
    u["log10_cd8"] = np.log10(u["n_CD8_ab_AB"].fillna(0) + 1.0)
    u["cd8_frac"] = u["n_CD8_ab_AB"].fillna(0) / np.maximum(1.0, u["total_cells"].fillna(1))
    u["epi_frac"] = u["n_Epi_AB"].fillna(0) / np.maximum(1.0, u["total_cells"].fillna(1))
    u["non_immune_frac"] = (u["n_Epi_AB"].fillna(0) + u["n_Stromal_AB"].fillna(0) + u["n_Endo_AB"].fillna(0)) / np.maximum(1.0, u["total_cells"].fillna(1))

    # 1. Fixed axes
    fixed_cols = [c for c in leg.columns if c.startswith("s_")]
    fixed_df = leg[["unit_id"] + fixed_cols].copy()

    # 2. DIALOGUE 35 MCPs: compute cross-view mean of __compstd (primary) and __signed (sensitivity)
    # Priority 15 definition matching Codex's verified criteria:
    # pass_heldout_coupling & ext_query_pats > 0 & eval_bb_mean_r > 0 & ext_query_mean_r > 0 &
    # eval_bb_perm_p < 0.05 & eval_bb_gnull_p < 0.05 & ext_query_perm_p < 0.05 & ext_query_gnull_p < 0.05
    dlg_sum["is_priority15"] = (
        (dlg_sum["eval_bb_mean_r"] > 0) &
        (dlg_sum["ext_query_pats"].fillna(0) > 0) &
        (dlg_sum["ext_query_mean_r"].fillna(-1) > 0) &
        (dlg_sum["eval_bb_perm_p"] < 0.05) &
        (dlg_sum["eval_bb_gnull_p"] < 0.05) &
        (dlg_sum["ext_query_perm_p"].fillna(1) < 0.05) &
        (dlg_sum["ext_query_gnull_p"].fillna(1) < 0.05)
    )
    print(f"[A1] DIALOGUE Priority15 verified count: {int(dlg_sum['is_priority15'].sum())} / {len(dlg_sum)}", flush=True)
    dlg_meta = dlg_sum.set_index("module_id")
    dlg_feat = pd.DataFrame({"unit_id": dlg["unit_id"]})
    dlg_compstd_cols, dlg_signed_cols = [], []
    for mid in dlg_sum["module_id"]:
        c_cs = [c for c in dlg.columns if c.startswith(mid + "__") and c.endswith("__compstd")]
        c_sg = [c for c in dlg.columns if c.startswith(mid + "__") and c.endswith("__signed")]
        if c_cs:
            col_name = f"DLG_cs__{mid}"
            dlg_feat[col_name] = dlg[c_cs].mean(axis=1)
            dlg_compstd_cols.append((col_name, mid, bool(dlg_meta.loc[mid, "is_priority15"])))
        if c_sg:
            col_name = f"DLG_sg__{mid}"
            dlg_feat[col_name] = dlg[c_sg].mean(axis=1)
            dlg_signed_cols.append((col_name, mid, bool(dlg_meta.loc[mid, "is_priority15"])))

    # 3. CoVarNet 92 modules across all designs
    cov_me = me[me["method"] == "CoVarNet"].copy()
    cov_frames = []
    cov_cols_raw, cov_cols_clr = [], []
    for design, g in cov_me.groupby("design"):
        fp = NICHE_DIR / "p2a_covarnet" / design / "H_projected_colsum1_private.tsv.gz"
        if not fp.exists():
            continue
        h = pd.read_csv(fp, sep="\t", index_col=0)  # rows=CM01..CMk, cols=unit_id
        ht = h.T.copy()
        ht.index.name = "unit_id"
        # CLR across modules within each unit (G-13)
        eps = 1e-4
        log_ht = np.log(ht.values + eps)
        clr_vals = log_ht - log_ht.mean(axis=1, keepdims=True)
        ht_clr = pd.DataFrame(clr_vals, index=ht.index, columns=ht.columns)
        sub_raw = {}
        sub_clr = {}
        for _, row in g.iterrows():
            mid = row["module_id"]
            # module_id format e.g. ICI_L4v1__design__CM01 -> suffix CM01
            cm_key = mid.split("__")[-1]
            if cm_key in ht.columns:
                cname = f"CVN_raw__{mid}"
                cname_clr = f"CVN_clr__{mid}"
                sub_raw[cname] = ht[cm_key]
                sub_clr[cname_clr] = ht_clr[cm_key]
                cov_cols_raw.append((cname, mid, design))
                cov_cols_clr.append((cname_clr, mid, design))
        if sub_raw:
            cov_frames.append(pd.DataFrame(sub_raw))
            cov_frames.append(pd.DataFrame(sub_clr))
    cov_df = pd.concat(cov_frames, axis=1).reset_index() if cov_frames else pd.DataFrame({"unit_id": u["unit_id"]})
    print(f"[A1] Loaded Fixed={len(fixed_cols)}, DIALOGUE_compstd={len(dlg_compstd_cols)}, CoVarNet_raw={len(cov_cols_raw)}", flush=True)
    return u, fixed_df, fixed_cols, dlg_feat, dlg_compstd_cols, dlg_signed_cols, dlg_sum, cov_df, cov_cols_raw, cov_cols_clr, me


def main():
    t0 = time.time()
    u, fixed_df, fixed_cols, dlg_feat, dlg_compstd_cols, dlg_signed_cols, dlg_sum, cov_df, cov_cols_raw, cov_cols_clr, me = load_all_features()

    # Merge unit metadata with feature tables
    meta_cols = [
        "unit_id", "source", "pat_uid", "is_tumour", "is_true_ici", "ici_arm_admissible",
        "treatment_arm", "endpoint_family", "phase_harmonised", "time_bin", "resp_bin",
        "total_cells", "n_CD8_ab_AB", "n_Epi_AB", "log10_cd8", "cd8_frac", "epi_frac", "non_immune_frac"
    ]
    base = u[meta_cols].copy()
    # Eligible tumour ICI units vs non-ICI chemo comparator units (G-38)
    ici_tum = base[(base["is_tumour"] == True) & (base["is_true_ici"] == True) & (base["ici_arm_admissible"] == True) & base["resp_bin"].notna() & base["time_bin"].notna()].copy()
    chemo_tum = base[(base["is_tumour"] == True) & (base["is_true_ici"] == False) & base["resp_bin"].notna() & base["time_bin"].notna() & base["endpoint_family"].isin(["imaging_clinical", "pathological"])].copy()

    # Cohort summary audit (desensitized, source-level only -> G-30)
    cohort_rows = []
    for arm_label, df_arm in [("true_ici", ici_tum), ("non_ici_chemo_comparator", chemo_tum)]:
        for (ep, src), g in df_arm.groupby(["endpoint_family", "source"]):
            pp = g.groupby(["pat_uid", "time_bin", "resp_bin"]).size().reset_index(name="n_units")
            piv = pp.pivot_table(index=["pat_uid", "resp_bin"], columns="time_bin", values="n_units")
            pre_R = int(((pp["time_bin"] == 0) & (pp["resp_bin"] == 1)).sum())
            pre_NR = int(((pp["time_bin"] == 0) & (pp["resp_bin"] == 0)).sum())
            post_R = int(((pp["time_bin"] == 1) & (pp["resp_bin"] == 1)).sum())
            post_NR = int(((pp["time_bin"] == 1) & (pp["resp_bin"] == 0)).sum())
            paired = piv.dropna() if (0 in piv.columns and 1 in piv.columns) else pd.DataFrame()
            pair_R = int((paired.index.get_level_values("resp_bin") == 1).sum()) if len(paired) else 0
            pair_NR = int((paired.index.get_level_values("resp_bin") == 0).sum()) if len(paired) else 0
            cohort_rows.append(dict(
                arm_group=arm_label, endpoint_family=ep, source=src,
                n_units=len(g), n_patients=g["pat_uid"].nunique(),
                pre_R=pre_R, pre_NR=pre_NR, post_R=post_R, post_NR=post_NR,
                paired_R=pair_R, paired_NR=pair_NR
            ))
    cohort_df = pd.DataFrame(cohort_rows)
    cohort_df.to_csv(OUT_DIR / "a1_cohort_patient_counts.tsv", sep="\t", index=False)
    print("[A1] Cohort counts:\n" + cohort_df.to_string(index=False), flush=True)

    # G-50 Specimen-identity audit on pathological & imaging cohorts (post-Tx & Δ total_cells, CD8 count/frac, epi_frac)
    g50_rows = []
    for ep in ["imaging_clinical", "pathological"]:
        sub = ici_tum[ici_tum["endpoint_family"] == ep].copy()
        pp = sub.groupby(["source", "pat_uid", "time_bin", "resp_bin"])[["total_cells", "log10_cd8", "cd8_frac", "epi_frac", "non_immune_frac"]].mean().reset_index()
        for metric in ["total_cells", "log10_cd8", "cd8_frac", "epi_frac", "non_immune_frac"]:
            for tp_name, tp_val in [("pre", 0), ("post", 1)]:
                g_tp = pp[pp["time_bin"] == tp_val]
                sc = g_tp.groupby("source")["resp_bin"].agg(nR=lambda s: int((s == 1).sum()), nNR=lambda s: int((s == 0).sum()))
                vs = sc[(sc["nR"] >= 1) & (sc["nNR"] >= 1)].index.tolist()
                gv = g_tp[g_tp["source"].isin(vs)]
                if len(gv) >= 6:
                    # Within-source permutation of difference
                    src_dum = pd.get_dummies(gv["source"], drop_first=True, dtype=float)
                    Z = np.column_stack([np.ones(len(gv))] + ([src_dum.values] if src_dum.shape[1] > 0 else []))
                    Qz, _ = np.linalg.qr(Z)
                    yv = gv[metric].values.astype(float)
                    yr = yv - Qz @ (Qz.T @ yv)
                    ro = gv["resp_bin"].values.astype(float)
                    rr = ro - Qz @ (Qz.T @ ro)
                    obs = float((rr @ yr) / (rr @ rr)) if (rr @ rr) > 0 else np.nan
                    rng = np.random.default_rng(20261227)
                    sgrps = [np.where(gv["source"].values == s)[0] for s in vs]
                    ge = 0
                    for _ in range(2000):
                        rp = ro.copy()
                        for sg in sgrps:
                            rp[sg] = rng.permutation(rp[sg])
                        rrp = rp - Qz @ (Qz.T @ rp)
                        bp = float((rrp @ yr) / (rrp @ rrp)) if (rrp @ rrp) > 0 else 0.0
                        if abs(bp) >= abs(obs) - 1e-12:
                            ge += 1
                    g50_rows.append(dict(
                        endpoint_family=ep, timepoint=tp_name, metric=metric,
                        n_pats=len(gv), n_R=int((gv["resp_bin"] == 1).sum()), n_NR=int((gv["resp_bin"] == 0).sum()),
                        n_sources=len(vs), median_R=float(gv.loc[gv["resp_bin"] == 1, metric].median()),
                        median_NR=float(gv.loc[gv["resp_bin"] == 0, metric].median()),
                        beta_R_minus_NR=obs, p_perm=float((ge + 1) / 2001)
                    ))
    pd.DataFrame(g50_rows).to_csv(OUT_DIR / "a1_g50_specimen_composition_audit.tsv", sep="\t", index=False)

    # Helper to run a family of features on a given arm dataframe + feature table
    def run_family(arm_df, arm_label, feat_df, feature_specs, B_perm_val, export_r_data=False):
        """feature_specs: list of dicts with col, feature_id, family, subfamily, extra_meta."""
        merged = arm_df.merge(feat_df, on="unit_id", how="inner")
        # Patient-phase level aggregation (mean across multiple units in same patient x phase -> zero pseudoreplication!)
        feat_cols = [fs["col"] for fs in feature_specs if fs["col"] in merged.columns]
        cov_cols = ["log10_cd8", "cd8_frac", "epi_frac", "non_immune_frac"]
        pp = merged.groupby(["endpoint_family", "source", "pat_uid", "time_bin", "resp_bin"], as_index=False)[feat_cols + cov_cols].mean()

        if export_r_data:
            # Save private patient-phase table for R lme4/lmerTest independent verification (stays on server only, G-30!)
            pp.to_csv(OUT_DIR / f"_private_pat_phase_{arm_label}.tsv.gz", sep="\t", index=False)

        lmm_rows, base_rows, pair_rows, persrc_rows, mech_rows = [], [], [], [], []
        for ep in ["imaging_clinical", "pathological"]:
            sub_ep = pp[pp["endpoint_family"] == ep].copy()
            if len(sub_ep) < 10:
                continue
            for idx_f, fs in enumerate(feature_specs):
                col = fs["col"]
                if col not in sub_ep.columns:
                    continue
                seed = 20261227 + idx_f * 13 + (0 if ep == "imaging_clinical" else 100000)
                lmm = fit_lmm_with_perm(sub_ep, col, B_perm=B_perm_val, seed=seed)
                bp = baseline_and_paired_stats(sub_ep, col, B_perm=B_perm_val, seed=seed + 7)

                common = dict(
                    arm_group=arm_label, endpoint_family=ep, family=fs["family"],
                    subfamily=fs["subfamily"], feature_id=fs["feature_id"], col=col
                )
                common.update(fs.get("extra_meta", {}))

                if lmm is not None:
                    lmm_rows.append({**common, **lmm})
                if bp["baseline"] is not None:
                    base_rows.append({**common, **bp["baseline"]})
                if bp["paired"] is not None:
                    pair_rows.append({**common, **bp["paired"]})
                for psr in bp["per_source_paired"]:
                    persrc_rows.append({**common, **psr})

                # Mechanism & covariate-adjusted LMM for Fixed Axes & DIALOGUE Priority 15 on true_ici
                if arm_label == "true_ici" and (fs["family"] == "Fixed_Axes" or fs.get("extra_meta", {}).get("is_priority15", False)):
                    lmm_adj = fit_lmm_with_perm(
                        sub_ep, col, B_perm=B_perm_val, seed=seed + 99,
                        extra_covs=["log10_cd8", "cd8_frac", "non_immune_frac"]
                    )
                    if lmm is not None and lmm_adj is not None:
                        mech_rows.append(dict(
                            **common,
                            b3_unadj=lmm["b3_interaction"], p_perm_unadj=lmm["p_perm_b3"],
                            b3_adj_comp=lmm_adj["b3_interaction"], p_perm_adj_comp=lmm_adj["p_perm_b3"],
                            pct_change_b3=float(100.0 * (lmm_adj["b3_interaction"] - lmm["b3_interaction"]) / abs(lmm["b3_interaction"])) if abs(lmm["b3_interaction"]) > 1e-8 else np.nan,
                            mean_dR=bp["paired"]["mean_dR"] if bp["paired"] else np.nan,
                            p_perm_dR=bp["paired"]["p_perm_dR"] if bp["paired"] else np.nan,
                            mean_dNR=bp["paired"]["mean_dNR"] if bp["paired"] else np.nan,
                            p_perm_dNR=bp["paired"]["p_perm_dNR"] if bp["paired"] else np.nan,
                            dir_pos=bp["paired"]["dir_pos"] if bp["paired"] else np.nan,
                            dir_total=bp["paired"]["dir_total"] if bp["paired"] else np.nan,
                            mu_reml_paired=bp["paired"]["mu_reml"] if bp["paired"] else np.nan,
                            I2_paired=bp["paired"]["I2"] if bp["paired"] else np.nan
                        ))
        return lmm_rows, base_rows, pair_rows, persrc_rows, mech_rows

    # Build feature spec lists
    fixed_specs = [
        dict(col=c, feature_id=c, family="Fixed_Axes",
             subfamily="CD8_strict_9" if c in CD8_STRICT_9 else "Legacy_other")
        for c in fixed_cols
    ]

    dlg_meta_map = dlg_sum.set_index("module_id").to_dict(orient="index")
    dlg_specs = []
    for cname, mid, is_p15 in dlg_compstd_cols:
        dm = dlg_meta_map[mid]
        dlg_specs.append(dict(
            col=cname, feature_id=mid, family="DIALOGUE_MCP_compstd",
            subfamily="Priority15_dual_ext" if is_p15 else "Other20",
            extra_meta=dict(
                is_priority15=is_p15,
                eval_bb_mean_r=dm.get("eval_bb_mean_r", np.nan),
                ext_query_pats=dm.get("ext_query_pats", 0),
                ext_query_mean_r=dm.get("ext_query_mean_r", np.nan),
                loso_min_cos=dm.get("loso_min_cos", np.nan),
                is_tech_dominant=dm.get("is_tech_dominant", False)
            )
        ))
    dlg_signed_specs = []
    for cname, mid, is_p15 in dlg_signed_cols:
        dlg_signed_specs.append(dict(
            col=cname, feature_id=mid, family="DIALOGUE_MCP_signed_sens",
            subfamily="Priority15_dual_ext" if is_p15 else "Other20",
            extra_meta=dict(is_priority15=is_p15)
        ))

    me_map = me.set_index("module_id").to_dict(orient="index")
    cov_specs = []
    for cname, mid, design in cov_cols_raw:
        m = me_map.get(mid, {})
        cov_specs.append(dict(
            col=cname, feature_id=mid, family="CoVarNet_92_raw",
            subfamily=design,
            extra_meta=dict(
                seed_min_cos=m.get("seed_min_cos", np.nan),
                loso_min_cos=m.get("loso_min_cos", np.nan),
                conf_cov_max_abs=m.get("conf_cov_max_abs", np.nan),
                eval_perm_p=m.get("eval_perm_p", np.nan),
                gate_status=m.get("gate_status", "")
            )
        ))
    cov_clr_specs = []
    for cname, mid, design in cov_cols_clr:
        cov_clr_specs.append(dict(
            col=cname, feature_id=mid, family="CoVarNet_92_clr_sens",
            subfamily=design, extra_meta={}
        ))

    all_lmm, all_base, all_pair, all_persrc, all_mech = [], [], [], [], []

    print("[A1] Running Fixed Axes (true_ici, B=2000)...", flush=True)
    r = run_family(ici_tum, "true_ici", fixed_df, fixed_specs, B_perm_val=2000, export_r_data=True)
    for lst, part in zip((all_lmm, all_base, all_pair, all_persrc, all_mech), r): lst.extend(part)

    print("[A1] Running Fixed Axes (non_ici_chemo_comparator, B=2000)...", flush=True)
    r = run_family(chemo_tum, "non_ici_chemo_comparator", fixed_df, fixed_specs, B_perm_val=2000, export_r_data=False)
    for lst, part in zip((all_lmm, all_base, all_pair, all_persrc, all_mech), r): lst.extend(part)

    print("[A1] Running DIALOGUE 35 MCPs compstd + signed (true_ici, B=2000)...", flush=True)
    r = run_family(ici_tum, "true_ici", dlg_feat, dlg_specs, B_perm_val=2000, export_r_data=True)
    for lst, part in zip((all_lmm, all_base, all_pair, all_persrc, all_mech), r): lst.extend(part)
    # Save R export under distinct name for DIALOGUE
    (OUT_DIR / "_private_pat_phase_true_ici.tsv.gz").rename(OUT_DIR / "_private_pat_phase_dialogue.tsv.gz")
    # Re-export fixed for R
    merged_fx = ici_tum.merge(fixed_df, on="unit_id", how="inner")
    merged_fx.groupby(["endpoint_family", "source", "pat_uid", "time_bin", "resp_bin"], as_index=False)[fixed_cols + ["log10_cd8", "cd8_frac", "epi_frac", "non_immune_frac"]].mean().to_csv(
        OUT_DIR / "_private_pat_phase_fixed.tsv.gz", sep="\t", index=False
    )

    r = run_family(ici_tum, "true_ici", dlg_feat, dlg_signed_specs, B_perm_val=1000, export_r_data=False)
    for lst, part in zip((all_lmm, all_base, all_pair, all_persrc, all_mech), r): lst.extend(part)

    print("[A1] Running CoVarNet 92 modules raw + CLR (true_ici, B=1000)...", flush=True)
    r = run_family(ici_tum, "true_ici", cov_df, cov_specs, B_perm_val=1000, export_r_data=False)
    for lst, part in zip((all_lmm, all_base, all_pair, all_persrc, all_mech), r): lst.extend(part)
    r = run_family(ici_tum, "true_ici", cov_df, cov_clr_specs, B_perm_val=1000, export_r_data=False)
    for lst, part in zip((all_lmm, all_base, all_pair, all_persrc, all_mech), r): lst.extend(part)

    # Apply family-wise BH FDR
    df_lmm = pd.DataFrame(all_lmm)
    df_base = pd.DataFrame(all_base)
    df_pair = pd.DataFrame(all_pair)
    df_persrc = pd.DataFrame(all_persrc)
    df_mech = pd.DataFrame(all_mech)

    for df_x, p_col, q_col in [
        (df_lmm, "p_perm_b3", "q_bh_family"),
        (df_base, "p_perm", "q_bh_family"),
        (df_pair, "p_perm_diff", "q_bh_family"),
    ]:
        if len(df_x) == 0:
            continue
        df_x[q_col] = np.nan
        for (arm, ep, fam), g in df_x.groupby(["arm_group", "endpoint_family", "family"]):
            df_x.loc[g.index, q_col] = bh_fdr(g[p_col].values)
        # Also compute BH within priority subfamilies (CD8_strict_9, Priority15_dual_ext)
        df_x["q_bh_subfamily"] = np.nan
        for (arm, ep, fam, sf), g in df_x.groupby(["arm_group", "endpoint_family", "family", "subfamily"]):
            df_x.loc[g.index, "q_bh_subfamily"] = bh_fdr(g[p_col].values)

    df_lmm.to_csv(OUT_DIR / "a1_lmm_interaction_all.tsv", sep="\t", index=False)
    df_base.to_csv(OUT_DIR / "a1_baseline_r_vs_nr_all.tsv", sep="\t", index=False)
    df_pair.to_csv(OUT_DIR / "a1_paired_change_and_meta_all.tsv", sep="\t", index=False)
    df_persrc.to_csv(OUT_DIR / "a1_paired_per_source_breakdown.tsv", sep="\t", index=False)
    df_mech.to_csv(OUT_DIR / "a1_mechanism_and_confound_adjustment.tsv", sep="\t", index=False)

    receipt = dict(
        status="COMPLETE",
        elapsed_sec=round(time.time() - t0, 1),
        n_lmm_rows=len(df_lmm),
        n_baseline_rows=len(df_base),
        n_paired_rows=len(df_pair),
        n_mechanism_rows=len(df_mech),
    )
    (OUT_DIR / "COMPLETED.json").write_text(json.dumps(receipt, indent=2))
    print(f"[A1] DONE in {receipt['elapsed_sec']}s: {receipt}", flush=True)


if __name__ == "__main__":
    main()
