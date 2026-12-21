#!/usr/bin/env python3
"""Leave-one-source-out clinical score check with train-fold-only gene scaling."""

from __future__ import annotations

import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score, brier_score_loss
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression

PROGRAMS = {
    "cytotoxic_effector": (
        "CD8",
        "GZMB PRF1 GNLY NKG7 KLRD1 FGFBP2 FCGR3A KLRG1".split(),
    ),
    "CD4_Tph_CXCL13": ("CD4", "CXCL13 TOX2 IL21 CD200 BTLA POU2AF1 MAF".split()),
    "terminal_exhaustion": (
        "CD8",
        "PDCD1 CTLA4 LAG3 HAVCR2 TIGIT TOX ENTPD1 LAYN RBPJ BATF".split(),
    ),
}
MODELS = {
    "cytotoxic alone": ["cytotoxic_effector"],
    "+Tph": ["cytotoxic_effector", "CD4_Tph_CXCL13"],
    "+Tex": ["cytotoxic_effector", "terminal_exhaustion"],
    "+both": ["cytotoxic_effector", "CD4_Tph_CXCL13", "terminal_exhaustion"],
    "Tph only": ["CD4_Tph_CXCL13"],
    "Tph+Tex": ["CD4_Tph_CXCL13", "terminal_exhaustion"],
}


def load_npz(path: Path) -> tuple[np.ndarray, np.ndarray, dict[str, np.ndarray]]:
    with np.load(path, allow_pickle=True) as z:
        units = z["units"].astype(str)
        genes = z["genes"].astype(str)
        if len(set(units)) != len(units) or len(set(genes)) != len(genes):
            raise ValueError(f"duplicate units or genes in {path.name}")
        arrays = {c: np.asarray(z[f"mean_{c}"], dtype=float) for c in ("CD4", "CD8")}
    if any(a.shape != (len(units), len(genes)) for a in arrays.values()):
        raise ValueError(f"expression shape mismatch in {path.name}")
    return units, genes, arrays


def prepare(
    orig: Path, new: Path, meta: pd.DataFrame
) -> tuple[pd.DataFrame, dict[str, np.ndarray], pd.Index]:
    u0, g0, x0 = load_npz(orig)
    u1, g1, x1 = load_npz(new)
    if not np.array_equal(g0, g1):
        raise ValueError("orig/new gene panels differ or are ordered differently")
    if len(set(u0) & set(u1)):
        raise ValueError("orig and new NPZ unit keys overlap")
    units = np.concatenate([u0, u1])
    if len(set(units)) != len(units):
        raise ValueError("duplicate expression unit key")
    if not meta.index.is_unique:
        raise ValueError("metadata unit index is duplicated")
    wanted = meta.phase.astype(str).eq("pre") & meta.resp_img.astype(str).isin(
        ["R", "NR"]
    )
    missing_units = set(meta.index[wanted]) - set(units)
    if missing_units:
        raise ValueError(
            f"{len(missing_units)} pre/R/NR metadata units are absent from both NPZs"
        )
    common = [u for u in units if u in meta.index]
    if not common:
        raise ValueError("no matching unit keys between NPZs and metadata")
    pos0, pos1 = {u: i for i, u in enumerate(u0)}, {u: i for i, u in enumerate(u1)}
    arrays = {}
    for comp in ("CD4", "CD8"):
        arrays[comp] = np.vstack(
            [x0[comp][pos0[u]] if u in pos0 else x1[comp][pos1[u]] for u in common]
        )
    m = meta.loc[common].copy()
    m.index = pd.Index(common, name="unit")
    m["source"] = m.source.astype(str)
    m["patient_key"] = m.patient_key.astype(str)
    keep = m.phase.astype(str).eq("pre") & m.resp_img.astype(str).isin(["R", "NR"])
    m, arrays = m.loc[keep], {c: a[keep.to_numpy()] for c, a in arrays.items()}
    for program, (comp, pg) in PROGRAMS.items():
        cols = [int(np.flatnonzero(g0 == gene)[0]) for gene in pg if gene in set(g0)]
        if len(cols) != len(pg):
            raise ValueError(f"gene panel lacks required genes for {program}")
        if not np.isfinite(arrays[comp][:, cols]).all():
            raise ValueError(f"program genes are not fully measured for {program}")
    patient_source_n = m.reset_index().groupby("patient_key").source.nunique()
    if patient_source_n.gt(1).any():
        raise ValueError("patient_key maps to multiple sources")
    if m.groupby("patient_key").resp_img.nunique().gt(1).any():
        raise ValueError("patient has conflicting response labels")
    # Patient mean expression is computed before any program score.
    group = m.groupby(["source", "patient_key"], sort=True)
    patient_meta = group.agg(
        resp_img=("resp_img", "first"), unit_count=("source", "size")
    ).reset_index()
    group_indices = group.indices
    patient_arrays = {}
    for comp, arr in arrays.items():
        keys = list(
            patient_meta[["source", "patient_key"]].itertuples(index=False, name=None)
        )
        patient_arrays[comp] = np.vstack(
            [arr[group_indices[k]].mean(axis=0) for k in keys]
        )
    return patient_meta, patient_arrays, pd.Index(g0)


def score_fold(
    train: dict[str, np.ndarray], test: dict[str, np.ndarray], genes: pd.Index
) -> tuple[pd.DataFrame, pd.DataFrame]:
    gi = {g: i for i, g in enumerate(genes)}
    gene_z = {}
    train_scores, test_scores = {}, {}
    for comp in ("CD4", "CD8"):
        xtr, xte = train[comp], test[comp]
        mu = np.nanmean(xtr, axis=0)
        sd = np.nanstd(xtr, axis=0)
        sd = np.where(np.isfinite(sd) & (sd > 0), sd, 1.0)
        gene_z[comp] = (mu, sd)
    for name, (comp, program_genes) in PROGRAMS.items():
        idx = [gi[g] for g in program_genes if g in gi]
        if not idx:
            raise ValueError(f"no genes found for program {name}")
        mu, sd = gene_z[comp]
        train_scores[name] = np.nanmean(
            (train[comp][:, idx] - mu[idx]) / sd[idx], axis=1
        )
        test_scores[name] = np.nanmean((test[comp][:, idx] - mu[idx]) / sd[idx], axis=1)
    return pd.DataFrame(train_scores), pd.DataFrame(test_scores)


def stratified_boot(
    y: np.ndarray, pa: np.ndarray, pb: np.ndarray, seed: int, n_boot: int = 2000
) -> dict[str, float]:
    rng = np.random.default_rng(seed)
    strata = [np.flatnonzero(y == k) for k in (0, 1)]
    if any(len(s) == 0 for s in strata):
        return {
            "delta_auc_lo": np.nan,
            "delta_auc_hi": np.nan,
            "delta_brier_lo": np.nan,
            "delta_brier_hi": np.nan,
        }
    da, db = [], []
    for _ in range(n_boot):
        ix = np.concatenate([rng.choice(s, size=len(s), replace=True) for s in strata])
        da.append(roc_auc_score(y[ix], pb[ix]) - roc_auc_score(y[ix], pa[ix]))
        db.append(brier_score_loss(y[ix], pb[ix]) - brier_score_loss(y[ix], pa[ix]))
    alo, ahi = np.quantile(da, [0.025, 0.975])
    blo, bhi = np.quantile(db, [0.025, 0.975])
    return {
        "delta_auc_lo": float(alo),
        "delta_auc_hi": float(ahi),
        "delta_brier_lo": float(blo),
        "delta_brier_hi": float(bhi),
    }


def run(
    patient_meta: pd.DataFrame,
    arrays: dict[str, np.ndarray],
    genes: pd.Index,
    n_boot: int = 2000,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    patient_meta = patient_meta.reset_index(drop=True)
    if set(patient_meta.resp_img.unique()) != {"R", "NR"}:
        raise ValueError("both R and NR patients are required")
    rows, diffs = [], []
    for fold, source in enumerate(sorted(patient_meta.source.unique())):
        test_mask = patient_meta.source.eq(source).to_numpy()
        tr_idx, te_idx = np.flatnonzero(~test_mask), np.flatnonzero(test_mask)
        train = {k: v[tr_idx] for k, v in arrays.items()}
        test = {k: v[te_idx] for k, v in arrays.items()}
        ts, vs = score_fold(train, test, genes)
        ytr = patient_meta.resp_img.iloc[tr_idx].eq("R").astype(int).to_numpy()
        y = patient_meta.resp_img.iloc[te_idx].eq("R").astype(int).to_numpy()
        if len(np.unique(ytr)) < 2 or len(np.unique(y)) < 2:
            raise ValueError(
                f"fold {source} requires R and NR in train and held-out patients"
            )
        probs = {}
        for model, cols in MODELS.items():
            fit = make_pipeline(
                StandardScaler(), LogisticRegression(C=1, max_iter=1000, random_state=0)
            )
            fit.fit(ts[cols], ytr)
            p = fit.predict_proba(vs[cols])[:, 1]
            probs[model] = p
            rows.append(
                {
                    "heldout_source": source,
                    "model": model,
                    "N": len(y),
                    "R": int(y.sum()),
                    "NR": int((1 - y).sum()),
                    "AUC": float(roc_auc_score(y, p)),
                    "Brier": float(brier_score_loss(y, p)),
                }
            )
        raw_tph = vs["CD4_Tph_CXCL13"].to_numpy()
        raw_both = vs[["CD4_Tph_CXCL13", "terminal_exhaustion"]].mean(axis=1).to_numpy()
        for label, p in (
            ("Tph only fixed direction", raw_tph),
            ("Tph+Tex fixed direction", raw_both),
        ):
            rows.append(
                {
                    "heldout_source": source,
                    "model": label,
                    "N": len(y),
                    "R": int(y.sum()),
                    "NR": int((1 - y).sum()),
                    "AUC": float(roc_auc_score(y, p)),
                    "Brier": np.nan,
                }
            )
        for against in ("cytotoxic alone", "+Tph"):
            ci = stratified_boot(
                y,
                probs[against],
                probs["+both"],
                seed=20261229 + fold * 13 + len(against),
                n_boot=n_boot,
            )
            diffs.append(
                {"heldout_source": source, "contrast": f"+both vs {against}", **ci}
            )
    return pd.DataFrame(rows), pd.DataFrame(diffs)


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--orig", required=True, type=Path)
    p.add_argument("--new", required=True, type=Path)
    p.add_argument("--meta", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--boot", type=int, default=2000)
    a = p.parse_args()
    meta = pd.read_csv(
        a.meta, sep="\t", compression="infer", index_col=0, low_memory=False
    )
    if "unit" in meta.columns:
        raise ValueError("metadata first column must be unit index, not data column")
    patient_meta, arrays, genes = prepare(a.orig, a.new, meta)
    if patient_meta.source.nunique() != 3:
        raise ValueError(
            f"expected exactly 3 sources after pre/R/NR filtering, found {patient_meta.source.nunique()}"
        )
    scores, diffs = run(patient_meta, arrays, genes, n_boot=a.boot)
    a.out.mkdir(parents=True, exist_ok=True)
    scores.to_csv(a.out / "heldout_metrics.tsv", sep="\t", index=False)
    diffs.to_csv(a.out / "heldout_bootstrap_differences.tsv", sep="\t", index=False)
    print(
        f"sources={patient_meta.source.nunique()} patients={len(patient_meta)} metrics={len(scores)} bootstrap_replicates={a.boot}; patient rows suppressed"
    )


if __name__ == "__main__":
    main()
