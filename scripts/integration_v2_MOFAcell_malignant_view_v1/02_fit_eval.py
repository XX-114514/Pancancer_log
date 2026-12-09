"""Stage 2: prepare views, fit MOFA, and run the pre-registered checks.

  python 02_fit_eval.py --pb PSEUDOBULK_DIR --layer decontx --out OUTDIR \
      [--min-cells 20] [--sample-key unit_id] [--no-center] [--nperm 200] [--nproc 32]

Outputs (OUTDIR): prepare_log.json, samples.tsv, r2.tsv, factors.tsv,
weights_<view>.tsv.gz, seed_stability.tsv, loso.tsv, perm_null.tsv,
factor_covariates.tsv, summary.json
"""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(v, "1")

import argparse
import json
from multiprocessing import get_context

import numpy as np
import pandas as pd

import mofacell_lib as ml

MAIN_SEED = 20261207
K = 10
_Y = None
_SRC = None


def _init(Y, src):
    global _Y, _SRC
    _Y, _SRC = Y, src


def _seed_fit(seed):
    W, Z, _ = ml.fit_mofa(_Y, K, seed)
    return seed, ml.stack_weights(W), Z


def _perm_fit(i):
    rng = np.random.default_rng(MAIN_SEED + 1000 + i)
    Yp = ml.permute_within_source(_Y, _SRC, rng)
    W, Z, _ = ml.fit_mofa(Yp, K, MAIN_SEED)
    s = ml.second_view_r2(ml.r2_table(Yp, W, Z))
    return i, float(s.sum()), float(s.max())


def _loso_fit(src):
    keep = _SRC != src
    Ys = {v: _Y[v][keep] for v in _Y}
    Ys = {v: y for v, y in Ys.items() if (~np.isnan(y[:, 0])).sum() >= 20}
    W, Z, _ = ml.fit_mofa(Ys, K, MAIN_SEED)
    return src, list(Ys), ml.stack_weights(W)


def run(prep, out, nperm=200, nproc=8, loso=True, extra_seeds=4):
    os.makedirs(out, exist_ok=True)
    Y, meta = prep["Y"], prep["samples"]
    src = meta["source"].values
    json.dump(prep["log"], open(os.path.join(out, "prepare_log.json"), "w"), indent=1)

    W, Z, converged = ml.fit_mofa(Y, K, MAIN_SEED)
    r2 = ml.r2_table(Y, W, Z)
    r2.to_csv(os.path.join(out, "r2.tsv"), sep="\t")
    fcols = list(r2.columns)
    pd.concat([meta, pd.DataFrame(Z, columns=fcols)], axis=1).to_csv(
        os.path.join(out, "samples.tsv"), sep="\t", index=False)
    for v in Y:
        pd.DataFrame(W[v], index=prep["features"][v], columns=fcols).to_csv(
            os.path.join(out, f"weights_{v}.tsv.gz"), sep="\t")
    obs_stat = ml.second_view_r2(r2)

    ctx = get_context("fork")
    with ctx.Pool(nproc, initializer=_init, initargs=(Y, src)) as pool:
        seeds = [MAIN_SEED + i for i in range(1, extra_seeds + 1)]
        seed_res = pool.map(_seed_fit, seeds)
        perm_res = pool.map(_perm_fit, range(nperm)) if nperm else []
        sources = [s for s in np.unique(src)] if loso else []
        loso_res = pool.map(_loso_fit, sources)

    # 1 seed stability (match on factor scores)
    stab = pd.DataFrame({f"seed{s}": ml.match_factors(Z, Zs)[1] for s, _, Zs in seed_res}, index=fcols)
    stab.to_csv(os.path.join(out, "seed_stability.tsv"), sep="\t")
    stable = (stab >= 0.8).sum(1) >= max(1, len(seeds) - 1)

    # 2 leave one source out (match on stacked weights of the views still present)
    Wfull = {v: W[v] for v in Y}
    lo = {}
    for s, views, Ws in loso_res:
        ref = np.vstack([Wfull[v] for v in views])
        lo[s] = ml.match_factors(ref, Ws)[1]
    lo = pd.DataFrame(lo, index=fcols) if lo else pd.DataFrame(index=fcols)
    lo.to_csv(os.path.join(out, "loso.tsv"), sep="\t")
    loso_frac = (lo >= 0.7).mean(1) if lo.shape[1] else pd.Series(np.nan, index=fcols)

    # 3 cross-view permutation null
    null = pd.DataFrame(perm_res, columns=["perm", "sum_second_r2", "max_second_r2"])
    null.to_csv(os.path.join(out, "perm_null.tsv"), sep="\t", index=False)
    if nperm:
        p_global = (1 + (null["sum_second_r2"] >= obs_stat.sum()).sum()) / (nperm + 1)
        p_factor = [(1 + (null["max_second_r2"] >= x).sum()) / (nperm + 1) for x in obs_stat]
    else:
        p_global, p_factor = np.nan, [np.nan] * K

    # 4 what the factor scores track (descriptive only)
    cov = pd.DataFrame(index=fcols)
    cov["eta2_source"] = [ml.eta_squared(Z[:, k], src) for k in range(K)]
    for c in [x for x in meta.columns if x.startswith("meta_")]:
        cov[f"eta2_{c[5:]}"] = [ml.eta_squared(Z[:, k], meta[c]) for k in range(K)]
    for c in [x for x in meta.columns if x.startswith(("tech_", "n_cells_"))]:
        x = np.log1p(meta[c]) if c.startswith("n_cells_") else meta[c]
        cov[f"spearman_{c}"] = [pd.Series(Z[:, k]).corr(x, method="spearman") for k in range(K)]
    cov.to_csv(os.path.join(out, "factor_covariates.tsv"), sep="\t")
    tech = cov[[c for c in cov.columns if c.startswith("spearman_")]].abs().max(1) if any(
        c.startswith("spearman_") for c in cov.columns) else pd.Series(np.nan, index=fcols)

    fac = pd.DataFrame({
        "r2_best_view": r2.max(0), "best_view": r2.idxmax(0),
        "r2_second_view": obs_stat, "n_views_r2_ge_0.01": (r2 >= 0.01).sum(0),
        "p_perm_maxT": p_factor, "seed_stable": stable,
        "loso_fraction_matched": loso_frac, "max_abs_spearman_technical": tech,
    })
    fac["technical_flag"] = fac["max_abs_spearman_technical"] >= 0.5
    fac["passes"] = ((fac["n_views_r2_ge_0.01"] >= 2) & (fac["p_perm_maxT"] < 0.05)
                     & fac["seed_stable"] & ~(fac["loso_fraction_matched"] < 0.9)
                     & ~fac["technical_flag"])
    fac.to_csv(os.path.join(out, "factors.tsv"), sep="\t")
    summary = {
        "samples": int(len(meta)), "sources": int(len(np.unique(src))),
        "views": {v: int((~np.isnan(Y[v][:, 0])).sum()) for v in Y},
        "converged_flag": converged, "n_perm": int(nperm),
        "sum_second_view_r2": float(obs_stat.sum()), "p_perm_global": float(p_global),
        "factors_passing": [f for f in fcols if fac.loc[f, "passes"]],
    }
    json.dump(summary, open(os.path.join(out, "summary.json"), "w"), indent=1)
    return summary, fac, Z


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--pb", required=True)
    ap.add_argument("--layer", default="decontx")
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-cells", type=int, default=20)
    ap.add_argument("--sample-key", default="unit_id")
    ap.add_argument("--no-center", action="store_true")
    ap.add_argument("--nperm", type=int, default=200)
    ap.add_argument("--nproc", type=int, default=32)
    ap.add_argument("--no-loso", action="store_true")
    a = ap.parse_args()
    sums = np.load(os.path.join(a.pb, f"sums_{a.layer}.npy")).astype(np.float64)
    groups = pd.read_csv(os.path.join(a.pb, "groups.tsv"), sep="\t")
    genes = [x.strip() for x in open(os.path.join(a.pb, "genes.txt"))]
    prep = ml.prepare_views(sums, groups, genes, sample_key=a.sample_key,
                            min_cells=a.min_cells, center=not a.no_center)
    summary, fac, _ = run(prep, a.out, a.nperm, a.nproc, loso=not a.no_loso)
    print(json.dumps(summary, indent=1))
    print(fac.round(3).to_string())
