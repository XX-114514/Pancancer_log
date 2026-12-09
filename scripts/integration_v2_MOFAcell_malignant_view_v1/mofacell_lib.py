"""MOFAcell-style pilot on tme_v1: shared functions.

Pseudobulk per (sample, lineage view) -> log2 CPM -> within-source centring ->
per-view feature selection -> MOFA (mofapy2) -> stability / permutation null.
Everything here works on pseudobulk matrices; no single-cell data is read.
"""
import contextlib
import inspect
import io
import re

import numpy as np
import pandas as pd

VIEWS = ["T_NK", "myeloid", "B_plasma", "stromal", "endothelial", "malignant"]
TECH_GENE = re.compile(r"^(MT-|RPL\d|RPS\d|MRPL|MRPS)")


def log_cpm(sums):
    lib = sums.sum(1, keepdims=True)
    return np.log2(1.0 + 1e6 * sums / lib)


def aggregate(sums, groups, sample_key):
    """Collapse pseudobulk rows to one row per (sample_key, view)."""
    key = groups[sample_key].astype(str) + "\t" + groups["view"].astype(str)
    codes, uniq = pd.factorize(key)
    out = np.zeros((len(uniq), sums.shape[1]), dtype=np.float64)
    np.add.at(out, codes, sums)
    g = groups.assign(_c=codes)
    first = g.groupby("_c").first()
    tab = pd.DataFrame({
        "sample": first[sample_key].astype(str).values,
        "view": first["view"].values,
        "source": first["source"].astype(str).values,
        "n_cells": g.groupby("_c")["n_cells"].sum().values,
    })
    for c in groups.columns:
        if c not in tab.columns and c not in (sample_key, "_c", "unit_id") and c.startswith("meta_"):
            tab[c] = first[c].values
    for c in [x for x in groups.columns if x.startswith("tech_")]:
        w = g["n_cells"].values
        tab[c] = (np.bincount(codes, weights=g[c].values * w, minlength=len(uniq))
                  / np.bincount(codes, weights=w, minlength=len(uniq)))
    return out, tab


def prepare_views(sums, groups, genes, sample_key="unit_id", min_cells=20,
                  min_units_per_source=5, min_views=2, n_hvg=2000,
                  min_count=10, min_frac=0.25, bg_margin=1.0, center=True):
    """Return dict(Y={view: N x D array with NaN rows}, features, samples, log)."""
    genes = np.asarray(genes)
    sums, tab = aggregate(sums, groups, sample_key)
    keep = tab["view"].isin(VIEWS).values & (tab["n_cells"].values >= min_cells)
    sums, tab = sums[keep], tab[keep].reset_index(drop=True)
    log = {"groups_after_min_cells": int(len(tab))}

    # genes with counts in every source (a gene absent from a source is a
    # structural zero there, not zero expression), minus technical genes
    src_codes, src_names = pd.factorize(tab["source"])
    by_src = np.zeros((len(src_names), sums.shape[1]))
    np.add.at(by_src, src_codes, sums)
    g0 = (by_src > 0).all(0) & ~np.array([bool(TECH_GENE.match(g)) for g in genes])
    log["genes_all_sources_nontechnical"] = int(g0.sum())
    sums, genes = sums[:, g0], genes[g0]
    lcpm = log_cpm(sums)

    view_mean = np.vstack([
        lcpm[(tab["view"] == v).values].mean(0) if (tab["view"] == v).any()
        else np.full(len(genes), -np.inf) for v in VIEWS])

    per_view = {}
    for vi, v in enumerate(VIEWS):
        rows = np.nonzero((tab["view"] == v).values)[0]
        if center:
            n_src = tab.loc[rows, "source"].map(tab.loc[rows, "source"].value_counts())
            rows = rows[n_src.values >= min_units_per_source]
        if len(rows) < 20:
            log[f"{v}_dropped"] = "fewer than 20 samples"
            continue
        expressed = (sums[rows] >= min_count).mean(0) >= min_frac
        others = np.delete(view_mean, vi, axis=0).max(0)
        not_background = (others - view_mean[vi]) <= bg_margin
        y = lcpm[rows]
        if center:
            s = tab.loc[rows, "source"].values
            for name in np.unique(s):
                m = s == name
                y[m] = y[m] - y[m].mean(0)
        else:
            y = y - y.mean(0)
        ok = expressed & not_background
        var = np.where(ok, y.var(0), -1.0)
        top = np.argsort(-var, kind="stable")[: min(n_hvg, int(ok.sum()))]
        top = np.sort(top)
        y = y[:, top]
        y = y / np.sqrt((y ** 2).mean())
        per_view[v] = (tab.loc[rows].reset_index(drop=True), y, genes[top])
        log[f"{v}_samples"] = int(len(rows))
        log[f"{v}_genes_expressed"] = int(expressed.sum())
        log[f"{v}_genes_after_background_filter"] = int(ok.sum())
        log[f"{v}_features"] = int(len(top))

    # assemble samples that have at least min_views views
    counts = pd.concat([t["sample"] for t, _, _ in per_view.values()]).value_counts()
    samples = np.sort(counts.index[counts >= min_views].values)
    pos = {s: i for i, s in enumerate(samples)}
    meta = pd.DataFrame({"sample": samples})
    Y, feats = {}, {}
    for v, (t, y, g) in per_view.items():
        full = np.full((len(samples), y.shape[1]), np.nan)
        m = t["sample"].isin(pos).values
        idx = t.loc[m, "sample"].map(pos).values
        full[idx] = y[m]
        Y[v], feats[v] = full, np.array([f"{v}::{x}" for x in g])
        col = np.full(len(samples), np.nan)
        col[idx] = t.loc[m, "n_cells"].values
        meta[f"n_cells_{v}"] = col
        for c in [x for x in t.columns if x.startswith("tech_")]:
            col = np.full(len(samples), np.nan)
            col[idx] = t.loc[m, c].values
            meta[f"{c}_{v}"] = col
    any_tab = pd.concat([t for t, _, _ in per_view.values()]).drop_duplicates("sample").set_index("sample")
    meta["source"] = any_tab.loc[samples, "source"].values
    for c in [x for x in any_tab.columns if x.startswith("meta_")]:
        meta[c] = any_tab.loc[samples, c].values
    meta["n_views"] = sum((~np.isnan(Y[v][:, 0])).astype(int) for v in Y)
    log["samples"] = int(len(samples))
    log["sources"] = int(meta["source"].nunique())
    log["samples_with_all_views"] = int((meta["n_views"] == len(Y)).sum())
    return {"Y": Y, "features": feats, "samples": meta, "log": log}


def fit_mofa(Y, n_factors=10, seed=1, max_iter=1000):
    """Gaussian MOFA with ARD on weights only. Returns (W dict, Z)."""
    from mofapy2.run.entry_point import entry_point
    views = list(Y)
    n = next(iter(Y.values())).shape[0]
    with contextlib.redirect_stdout(io.StringIO()):
        ent = entry_point()
        opts = {"scale_groups": False, "scale_views": False}
        if "center_groups" in inspect.signature(ent.set_data_options).parameters:
            opts["center_groups"] = False
        ent.set_data_options(**opts)
        ent.set_data_matrix(
            [[Y[v]] for v in views], likelihoods=["gaussian"] * len(views),
            views_names=views, groups_names=["g"],
            samples_names=[[f"s{i}" for i in range(n)]],
            features_names=[[f"{v}::{j}" for j in range(Y[v].shape[1])] for v in views])
        ent.set_model_options(factors=n_factors, spikeslab_factors=False,
                              spikeslab_weights=False, ard_factors=False, ard_weights=True)
        ent.set_train_options(iter=max_iter, convergence_mode="medium", dropR2=None,
                              gpu_mode=False, verbose=False, seed=seed, quiet=True)
        ent.build()
        ent.run()
    def E(x):
        return x["E"] if isinstance(x, dict) else x
    W = [E(w) for w in ent.model.nodes["W"].getExpectation()]
    Z = E(ent.model.nodes["Z"].getExpectation())
    converged = bool(getattr(ent.model, "trained", True))
    return {v: np.asarray(w) for v, w in zip(views, W)}, np.asarray(Z), converged


def r2_table(Y, W, Z):
    """Per-view, per-factor variance explained on observed rows (fraction)."""
    out = np.zeros((len(Y), Z.shape[1]))
    for i, v in enumerate(Y):
        obs = ~np.isnan(Y[v][:, 0])
        y, z = Y[v][obs], Z[obs]
        tot = (y ** 2).sum()
        for k in range(Z.shape[1]):
            out[i, k] = 1.0 - ((y - np.outer(z[:, k], W[v][:, k])) ** 2).sum() / tot
    return pd.DataFrame(out, index=list(Y), columns=[f"F{k+1}" for k in range(Z.shape[1])])


def second_view_r2(r2):
    """Per factor: variance explained in its second-best view."""
    return np.sort(r2.values, axis=0)[-2]


def permute_within_source(Y, source, rng):
    """Shuffle sample rows within each source, independently per view.

    Each view keeps its own values and its own source structure; only the
    pairing of views within a sample is broken."""
    source = np.asarray(source)
    out = {}
    for v in Y:
        idx = np.arange(len(source))
        for s in np.unique(source):
            m = np.nonzero(source == s)[0]
            idx[m] = rng.permutation(m)
        out[v] = Y[v][idx]
    return out


def match_factors(A, B):
    """One-to-one matching of columns by |correlation|. Returns (perm, |r|)."""
    from scipy.optimize import linear_sum_assignment
    k = A.shape[1]
    c = np.abs(np.corrcoef(A.T, B.T)[:k, k:])
    c = np.nan_to_num(c)
    r, col = linear_sum_assignment(-c)
    return col, c[r, col]


def stack_weights(W):
    return np.vstack([W[v] for v in W])


def eta_squared(x, labels):
    labels = pd.Series(labels).astype(str).values
    grand = x.mean()
    ssb = sum((labels == l).sum() * (x[labels == l].mean() - grand) ** 2 for l in np.unique(labels))
    sst = ((x - grand) ** 2).sum()
    return float(ssb / sst) if sst > 0 else np.nan
