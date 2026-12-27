#!/usr/bin/env python3
"""Pre-execution synthetic calibration tests for Track A (LMM, REML/DL Meta, Permutation, TCR G-52/G-53)."""
import numpy as np
import pandas as pd
from scipy import stats


def dl_reml_meta(effects, variances):
    """DerSimonian-Laird and REML random-effects meta-analysis."""
    y = np.asarray(effects, dtype=float)
    v = np.asarray(variances, dtype=float)
    ok = np.isfinite(y) & np.isfinite(v) & (v > 0)
    y, v = y[ok], v[ok]
    k = len(y)
    if k == 0:
        return dict(k=0, mu_dl=np.nan, se_dl=np.nan, mu_reml=np.nan, se_reml=np.nan, tau2_dl=np.nan, tau2_reml=np.nan, I2=np.nan, Q_p=np.nan)
    if k == 1:
        return dict(k=1, mu_dl=float(y[0]), se_dl=float(np.sqrt(v[0])), mu_reml=float(y[0]), se_reml=float(np.sqrt(v[0])), tau2_dl=0.0, tau2_reml=0.0, I2=0.0, Q_p=np.nan)
    w = 1.0 / v
    mu_fe = np.sum(w * y) / np.sum(w)
    Q = float(np.sum(w * (y - mu_fe) ** 2))
    C = float(np.sum(w) - np.sum(w ** 2) / np.sum(w))
    tau2_dl = max(0.0, (Q - (k - 1)) / C) if C > 0 else 0.0
    w_dl = 1.0 / (v + tau2_dl)
    mu_dl = float(np.sum(w_dl * y) / np.sum(w_dl))
    se_dl = float(np.sqrt(1.0 / np.sum(w_dl)))
    I2 = max(0.0, 100.0 * (Q - (k - 1)) / Q) if Q > 0 else 0.0
    Q_p = float(1.0 - stats.chi2.cdf(Q, df=k - 1))

    # Iterative REML (Viechtbauer 2010 Fisher scoring / Paule-Mandel-like REML update)
    tau2 = tau2_dl
    for _ in range(100):
        wi = 1.0 / (v + tau2)
        sw = np.sum(wi)
        mu = np.sum(wi * y) / sw
        P_diag = wi - (wi ** 2) / sw
        resid = y - mu
        # REML score = -0.5 * (sum(P_diag) - sum((wi * resid)^2))
        grad = 0.5 * (np.sum((wi * resid) ** 2) - np.sum(P_diag))
        # Fisher info = 0.5 * tr(P^2)
        sw2 = np.sum(wi ** 2)
        sw3 = np.sum(wi ** 3)
        tr_P2 = sw2 - 2.0 * sw3 / sw + (sw2 ** 2) / (sw ** 2)
        if tr_P2 <= 1e-12:
            break
        step = grad / (0.5 * tr_P2)
        tau2_new = max(0.0, tau2 + step)
        if abs(tau2_new - tau2) < 1e-10:
            tau2 = tau2_new
            break
        tau2 = tau2_new
    w_reml = 1.0 / (v + tau2)
    mu_reml = float(np.sum(w_reml * y) / np.sum(w_reml))
    se_reml = float(np.sqrt(1.0 / np.sum(w_reml)))
    return dict(k=k, mu_dl=mu_dl, se_dl=se_dl, mu_reml=mu_reml, se_reml=se_reml, tau2_dl=tau2_dl, tau2_reml=tau2, I2=I2, Q_p=Q_p)


def fast_within_source_lmm_beta3(df, y_col="y"):
    """Exact balanced/unbalanced random-intercept GLS (or paired-equivalence) for fast permutation."""
    # Fit via statsmodels MixedLM on real data, and fast exact OLS-with-patient-RE-approx/paired estimator
    # Wait: for permutation speed AND exactness, fit exact REML/ML random-intercept closed-form via
    # variance-component estimate (or exact cluster-GLS with fixed rho from observed LMM)!
    # Let's check exactness against statsmodels MixedLM!
    import statsmodels.formula.api as smf
    md = smf.mixedlm(f"{y_col} ~ time + resp + time:resp + C(source)", df, groups=df["pat"])
    fit = md.fit(reml=True, method="lbfgs", maxiter=200)
    b3 = float(fit.params["time:resp"])
    se3 = float(fit.bse["time:resp"])
    p3 = float(fit.pvalues["time:resp"])
    tau2_u = float(fit.cov_re.iloc[0, 0])
    sig2_e = float(fit.scale)
    return b3, se3, p3, tau2_u, sig2_e


def gls_beta3_given_icc(X, y, pat_codes, rho):
    """Exact block-diagonal GLS for random-intercept model Y = X beta + u_i + e_it with ICC=rho."""
    # Whitening each patient block of size m_i (1 or 2):
    # Sigma_i = (1 - rho) I + rho 1 1^T
    # Sigma_i^{-1/2} = a I + b 1 1^T where for m=1: scale 1; for m=2: lambda1=1+rho, lambda2=1-rho
    # Even simpler: accumulate X^T Sigma^{-1} X and X^T Sigma^{-1} y directly!
    # Sigma_i^{-1} = c I - d 1 1^T, c = 1/(1-rho), d = rho / ((1-rho)*(1 + (m_i - 1)*rho))
    p = X.shape[1]
    XtSiX = np.zeros((p, p), dtype=float)
    XtSiy = np.zeros(p, dtype=float)
    inv_1mr = 1.0 / max(1e-6, 1.0 - rho)
    # Vectorized over m=1 and m=2+ blocks
    order = np.argsort(pat_codes)
    pc = pat_codes[order]
    Xo = X[order]
    yo = y[order]
    uniq, idx, counts = np.unique(pc, return_index=True, return_counts=True)
    # m == 1
    m1_mask = counts == 1
    if np.any(m1_mask):
        i1 = idx[m1_mask]
        X1 = Xo[i1]
        y1 = yo[i1]
        XtSiX += X1.T @ X1
        XtSiy += X1.T @ y1
    # m >= 2
    for start, m in zip(idx[~m1_mask], counts[~m1_mask]):
        Xm = Xo[start:start + m]
        ym = yo[start:start + m]
        d = rho / (max(1e-6, 1.0 - rho) * (1.0 + (m - 1) * rho))
        sX = Xm.sum(axis=0)
        sy = ym.sum()
        XtSiX += inv_1mr * (Xm.T @ Xm) - d * np.outer(sX, sX)
        XtSiy += inv_1mr * (Xm.T @ ym) - d * sX * sy
    beta = np.linalg.lstsq(XtSiX, XtSiy, rcond=None)[0]
    return float(beta[3])  # index 3 is time:resp


def test_lmm_and_perm():
    rng = np.random.default_rng(20261227)
    # 1. Null calibration (50 simulations x 199 perms)
    null_ps = []
    for sim in range(40):
        rows = []
        pid = 0
        for s in range(5):
            src_eff = rng.normal(0, 1.5)
            for p_i in range(20):
                pid += 1
                resp = 1 if p_i < 10 else 0
                u_i = rng.normal(0, 1.0)
                # 70% paired, 30% single timepoint
                tps = [0, 1] if p_i < 14 else ([0] if p_i < 17 else [1])
                for t in tps:
                    y = src_eff + 0.5 * t + 0.2 * resp + 0.0 * (t * resp) + u_i + rng.normal(0, 0.7)
                    rows.append((f"S{s}", pid, t, resp, y))
        df = pd.DataFrame(rows, columns=["source", "pat", "time", "resp", "y"])
        b3, se3, p3, tau2_u, sig2_e = fast_within_source_lmm_beta3(df)
        rho = tau2_u / max(1e-8, tau2_u + sig2_e)
        # Verify GLS matches MixedLM beta3 closely
        src_dum = pd.get_dummies(df["source"], drop_first=True, dtype=float).values
        X_base = np.column_stack([np.ones(len(df)), df["time"].values, df["resp"].values, (df["time"] * df["resp"]).values, src_dum])
        b3_gls = gls_beta3_given_icc(X_base, df["y"].values, df["pat"].values, rho)
        assert abs(b3 - b3_gls) < 1e-4, f"GLS mismatch: {b3} vs {b3_gls}"

        # Within-source patient-level permutation
        pat_df = df[["pat", "source", "resp"]].drop_duplicates().reset_index(drop=True)
        pat_to_idx = {p: i for i, p in enumerate(pat_df["pat"])}
        row_pidx = df["pat"].map(pat_to_idx).values
        src_groups = [np.where(pat_df["source"].values == s)[0] for s in pat_df["source"].unique()]
        resp_arr = pat_df["resp"].values.copy()
        time_arr = df["time"].values
        y_arr = df["y"].values
        pat_codes = df["pat"].values
        ge = 0
        B = 199
        for _ in range(B):
            rp = resp_arr.copy()
            for g in src_groups:
                rp[g] = rng.permutation(rp[g])
            r_row = rp[row_pidx]
            Xp = X_base.copy()
            Xp[:, 2] = r_row
            Xp[:, 3] = time_arr * r_row
            bp = gls_beta3_given_icc(Xp, y_arr, pat_codes, rho)
            if abs(bp) >= abs(b3_gls):
                ge += 1
        null_ps.append((ge + 1) / (B + 1))
    fpr = float(np.mean(np.array(null_ps) < 0.05))
    print(f"[SYNTH A1 NULL] 40 sims FPR@0.05 = {fpr:.3f} (expected <= 0.15)")
    assert fpr <= 0.15, f"Null FPR too high: {fpr}"

    # 2. Planted signal beta3 = -1.2
    rows = []
    pid = 0
    src_effs, src_vars = [], []
    for s in range(5):
        src_eff = rng.normal(0, 1.5)
        dR, dNR = [], []
        for p_i in range(24):
            pid += 1
            resp = 1 if p_i < 12 else 0
            u_i = rng.normal(0, 1.0)
            y0 = src_eff + 0.2 * resp + u_i + rng.normal(0, 0.5)
            y1 = src_eff + 0.4 + 0.2 * resp - 1.2 * resp + u_i + rng.normal(0, 0.5)
            rows.append((f"S{s}", pid, 0, resp, y0))
            rows.append((f"S{s}", pid, 1, resp, y1))
            (dR if resp else dNR).append(y1 - y0)
        eff = float(np.mean(dR) - np.mean(dNR))
        var = float(np.var(dR, ddof=1) / len(dR) + np.var(dNR, ddof=1) / len(dNR))
        src_effs.append(eff)
        src_vars.append(var)
    df_sig = pd.DataFrame(rows, columns=["source", "pat", "time", "resp", "y"])
    b3, se3, p3, tau2_u, sig2_e = fast_within_source_lmm_beta3(df_sig)
    meta = dl_reml_meta(src_effs, src_vars)
    print(f"[SYNTH A1 SIGNAL] true=-1.20, LMM b3={b3:.3f} (p={p3:.2e}), REML mu={meta['mu_reml']:.3f} (se={meta['se_reml']:.3f})")
    assert -1.6 < b3 < -0.8 and p3 < 1e-4
    assert -1.6 < meta["mu_reml"] < -0.8


def test_tcr_g52_g53():
    # G-52: drop non-tumour and invalid TRB; G-53: Rule1_separate vs Rule2_trb_unified
    df = pd.DataFrame([
        dict(cell_id="c1", tissue_use="tumour", unit_id="u1", a="TRA1", b="TRB1"),
        dict(cell_id="c2", tissue_use="tumour", unit_id="u1", a="",     b="TRB1"),  # TRB-only matches c1 TRB1!
        dict(cell_id="c3", tissue_use="tumour", unit_id="u1", a="TRA2", b="TRB2"),
        dict(cell_id="c4", tissue_use="blood",  unit_id="u2", a="TRA1", b="TRB1"),  # must exclude (G-52)
        dict(cell_id="c5", tissue_use="tumour", unit_id="u1", a="TRA3", b=""),      # invalid TRB (G-52)
    ])
    tum = df[(df["tissue_use"] == "tumour") & (df["b"].str.len() > 0)].copy()
    assert len(tum) == 3
    # Rule 1 (separate namespace: TRA|TRB vs |TRB)
    k1 = tum["a"] + "|" + tum["b"]
    sz1 = k1.map(k1.value_counts())
    exp1 = float((sz1 >= 2).mean())  # 0/3 because c1 is TRA1|TRB1 and c2 is |TRB1
    # Rule 2 (TRB unified: TRB-only joins unique paired TRB or all cells keyed by TRB when TRA missing)
    trb_to_ab = tum[tum["a"] != ""].groupby("b")["a"].nunique()
    uniq_trb_map = tum[tum["a"] != ""].drop_duplicates(["b", "a"]).set_index("b")["a"].to_dict()
    k2 = []
    for a, b in zip(tum["a"], tum["b"]):
        if a != "":
            k2.append(f"{a}|{b}")
        elif trb_to_ab.get(b, 0) == 1:
            k2.append(f"{uniq_trb_map[b]}|{b}")
        else:
            k2.append(f"|{b}")
    k2 = pd.Series(k2, index=tum.index)
    sz2 = k2.map(k2.value_counts())
    exp2 = float((sz2 >= 2).mean())  # 2/3 because c2 joins c1!
    print(f"[SYNTH A2 G-52/G-53] tum_n={len(tum)}, Rule1_sep exp={exp1:.3f}, Rule2_unified exp={exp2:.3f}")
    assert exp1 == 0.0 and abs(exp2 - 2.0 / 3.0) < 1e-9


if __name__ == "__main__":
    test_lmm_and_perm()
    test_tcr_g52_g53()
    print("ALL TRACK A SYNTHETIC TESTS PASSED.")
