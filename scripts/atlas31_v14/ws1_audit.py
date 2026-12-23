"""WS1 pre-wet-lab HYPO audit and ISG sub-axis deconvolution on Atlas31 L4 v1.4.

Implements docs/ATLAS31_V14_WS1_AUDIT_PREREG_20261223.md.
Run from V31_ROOT with BLAS threads=1:
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
        python ws1_audit.py "$ROOT" "$BASE" "$OUT" [WORKERS]

Outputs contain aggregate summaries only (no patient-level rows).
"""
from __future__ import annotations

import gzip
import json
import multiprocessing as mp
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import hypergeom, rankdata

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))
from panpairs import MODES, evaluate, holm, normalized

EPI_CORE = ["EPCAM", "CDH1"]
EPI_EXT = ["EPCAM", "KRT8", "KRT18", "KRT19", "CDH1", "CLDN4", "MUC1"]
FIB_CORE = ["COL1A1", "COL1A2", "DCN", "LUM", "FAP", "PDGFRA"]
FIB_EXTRA = ["COL11A1", "ACTA2", "RGS5"]

HYPO_MONO_GENES = [
    "HILPDA", "SPP1", "SLC2A1", "BNIP3", "VEGFA", "ANGPTL4",
    "ADM", "NDRG1", "LDHA", "PGK1", "ERO1A", "PDK1",
]
HYPO_MONO_COMBOS = [
    ("HILPDA|SLC2A1", "or", "HILPDA", "SLC2A1"),
    ("HILPDA&SPP1", "and", "HILPDA", "SPP1"),
    ("SLC2A1&BNIP3", "and", "SLC2A1", "BNIP3"),
    ("SPP1&SLC2A1", "and", "SPP1", "SLC2A1"),
]

HYPO_FIB_GENES = [
    "CA9", "HILPDA", "SLC2A1", "BNIP3", "VEGFA", "NDRG1",
    "ANGPTL4", "LDHA", "PGK1", "COL11A1", "FAP",
]
HYPO_FIB_COMBOS = [
    ("CA9&FAP", "and", "CA9", "FAP"),
    ("CA9&COL11A1", "and", "CA9", "COL11A1"),
    ("SLC2A1&BNIP3", "and", "SLC2A1", "BNIP3"),
]

HYPO6 = ["SLC2A1", "BNIP3", "LDHA", "PGK1", "NDRG1", "ADM"]
HYPO4 = ["LDHA", "PGK1", "NDRG1", "ADM"]

TARGET_GENES = sorted(set(
    EPI_EXT + FIB_CORE + FIB_EXTRA + HYPO_MONO_GENES + HYPO_FIB_GENES + HYPO6
))

ISG_PAIRS = [
    ("IFIT1_CD8", "MonoMac_MacLike_IFIT1", "CD8T_ISG_IFIT1"),
    ("CXCL9_CD8", "MonoMac_MacLike_CXCL9", "CD8T_ISG_IFIT1"),
    ("IFIT1_EC", "MonoMac_MacLike_IFIT1", "EC_ISG_CXCL10"),
    ("CXCL9_EC", "MonoMac_MacLike_CXCL9", "EC_ISG_CXCL10"),
    ("IFIT1_FIB", "MonoMac_MacLike_IFIT1", "Fib_ISG_CXCL10"),
    ("CXCL9_FIB", "MonoMac_MacLike_CXCL9", "Fib_ISG_CXCL10"),
    ("IFIT1_CXCL9", "MonoMac_MacLike_IFIT1", "MonoMac_MacLike_CXCL9"),
    ("CD8_FIB", "CD8T_ISG_IFIT1", "Fib_ISG_CXCL10"),
]

ISG_PAIRED_DIFF = [
    ("CD8_IFIT1_vs_CXCL9", "CD8T_ISG_IFIT1", "CD8T"),
    ("EC_IFIT1_vs_CXCL9", "EC_ISG_CXCL10", "EC"),
    ("FIB_IFIT1_vs_CXCL9", "Fib_ISG_CXCL10", "FibMural"),
]


def exact_auroc(y_pos: np.ndarray, scores: np.ndarray) -> float:
    """Exact AUROC via average-rank Mann-Whitney U (handles ties)."""
    y = np.asarray(y_pos, dtype=bool)
    s = np.asarray(scores, dtype=float)
    ok = np.isfinite(s)
    y, s = y[ok], s[ok]
    n1 = int(y.sum())
    n0 = len(y) - n1
    if n1 == 0 or n0 == 0:
        return np.nan
    r = rankdata(s)
    u = r[y].sum() - n1 * (n1 + 1) / 2.0
    return float(u / (n1 * n0))


def marker_metrics(
    y_pos: np.ndarray,
    detected: np.ndarray,
    measured: np.ndarray,
    score: np.ndarray,
    sources: np.ndarray,
) -> dict:
    """Mask-aware TPR, FPR, PPV, F1, pooled AUROC and median per-source AUROC."""
    meas = np.asarray(measured, dtype=bool)
    y = np.asarray(y_pos, dtype=bool)[meas]
    det = np.asarray(detected, dtype=bool)[meas]
    sc = np.asarray(score, dtype=float)[meas]
    src = np.asarray(sources)[meas]

    n_meas = len(y)
    n_pos = int(y.sum())
    n_neg = n_meas - n_pos
    tp = int((det & y).sum())
    fp = int((det & ~y).sum())
    tpr = tp / n_pos if n_pos else np.nan
    fpr = fp / n_neg if n_neg else np.nan
    ppv = tp / (tp + fp) if (tp + fp) else np.nan
    f1 = 2 * tp / (2 * tp + fp + (n_pos - tp)) if (tp + fp + n_pos) else np.nan
    auroc_all = exact_auroc(y, sc)

    # Per-source AUROC for sources with >=5 target and >=5 non-target measured cells
    src_aucs = []
    pos_counts = {}
    for s_val in np.unique(src):
        m = src == s_val
        ys = y[m]
        np_s = int(ys.sum())
        nn_s = len(ys) - np_s
        if np_s > 0:
            pos_counts[s_val] = np_s
        if np_s >= 5 and nn_s >= 5:
            src_aucs.append(exact_auroc(ys, sc[m]))
    top_src_share = max(pos_counts.values()) / n_pos if n_pos and pos_counts else np.nan
    return dict(
        measured_cells=n_meas,
        target_measured=n_pos,
        sources_target=len(pos_counts),
        top_source_share=top_src_share,
        tpr=tpr,
        fpr=fpr,
        ppv=ppv,
        f1=f1,
        auroc_pooled=auroc_all,
        auroc_source_median=float(np.nanmedian(src_aucs)) if src_aucs else np.nan,
        sources_ge5=len(src_aucs),
    )


def eval_gate_a(
    fib_clean_frac: float,
    any_epi_core_frac: float,
    clean_holm: float,
    clean_pos_frac: float,
    clean_omit_min: float,
) -> str:
    """Prespecified Gate A decision per ATLAS31_V14_WS1_AUDIT_PREREG_20261223.md."""
    fail = (
        (any_epi_core_frac > 0.30)
        or (fib_clean_frac < 0.50)
        or (not np.isfinite(clean_holm))
        or (clean_holm >= 0.05)
        or (clean_pos_frac < 0.75)
    )
    if fail:
        return "FAIL"
    passed = (
        (fib_clean_frac >= 0.70)
        and (any_epi_core_frac <= 0.15)
        and (clean_holm < 0.05)
        and (clean_pos_frac >= 0.75)
        and (np.isfinite(clean_omit_min) and clean_omit_min > 0.0)
    )
    return "PASS" if passed else "CAUTION"


def source_centered_spearman_perm(
    x: np.ndarray,
    y: np.ndarray,
    sources: np.ndarray,
    seed: int,
    nperm: int = 9999,
    min_per_source: int = 3,
) -> dict:
    """Within-source centered Spearman correlation with within-source permutation."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    s = np.asarray(sources, dtype=str)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y, s = x[ok], y[ok], s[ok]
    counts = pd.Series(s).value_counts()
    keep = np.isin(s, counts[counts >= min_per_source].index.values)
    x, y, s = x[keep], y[keep], s[keep]
    n = len(x)
    n_src = len(np.unique(s))
    if n < 10 or n_src == 0:
        return dict(units=n, sources=n_src, rho=np.nan, p=1.0)

    def center_rank(v):
        ser = pd.Series(v)
        c = ser - ser.groupby(s).transform("mean")
        r = rankdata(c.values)
        r = r - r.mean()
        norm = np.linalg.norm(r)
        return r / norm if norm > 0 else np.zeros_like(r)

    a = center_rank(x)
    b = center_rank(y)
    if np.all(a == 0) or np.all(b == 0):
        return dict(units=n, sources=n_src, rho=np.nan, p=1.0)
    rho = float(a @ b)
    rng = np.random.default_rng(seed)
    code = pd.factorize(s)[0]
    order = np.argsort(code, kind="stable")
    # Build per-source slices for fast exact within-source permutation
    groups = [np.flatnonzero(code == c) for c in range(code.max() + 1)]
    null = np.empty(nperm, dtype=float)
    b_perm = np.empty_like(b)
    for k in range(nperm):
        for g in groups:
            b_perm[g] = rng.permutation(b[g])
        null[k] = a @ b_perm
    p = float((1 + np.sum(np.abs(null) >= abs(rho) - 1e-12)) / (nperm + 1))
    return dict(units=n, sources=n_src, rho=rho, p=p)


def paired_diff_evaluate(t: pd.DataFrame, seed: int, nperm: int = 9999) -> tuple[dict, list[dict]]:
    """Evaluate delta_rho = mean_code[rho(x1, y) - rho(x2, y)] on common patient strata."""
    z = t.loc[t.depth >= 20].dropna(subset=["x1", "x2", "y"])
    keys = ["oncotree", "source", "patient"]
    z = z.groupby(keys, as_index=False)[["x1", "x2", "y"]].mean()
    groups: dict[str, list[tuple[str, np.ndarray, np.ndarray, np.ndarray]]] = {}
    for (c, s), g in z.groupby(keys[:2]):
        if len(g) >= 5 and min(g.x1.nunique(), g.x2.nunique(), g.y.nunique()) > 1:
            groups.setdefault(c, []).append(
                (s, normalized(g.x1), normalized(g.x2), normalized(g.y))
            )
    groups = {
        c: layers for c, layers in groups.items()
        if sum(len(x1) for _, x1, _, _ in layers) >= 15
    }
    k = len(groups)
    if k == 0:
        return dict(
            codes=0, n=0, sources=0, largest=np.nan,
            mean_rho1=np.nan, mean_rho2=np.nan, mean_delta=np.nan,
            codes_delta_pos=0, omit_min=np.nan, omit_max=np.nan, p=1.0,
        ), []

    rng = np.random.default_rng(seed)
    null_delta = np.zeros(nperm, dtype=float)
    details = []
    by_source: dict[str, int] = {}
    for c, layers in sorted(groups.items()):
        n = sum(len(x1) for _, x1, _, _ in layers)
        r1 = 0.0
        r2 = 0.0
        for s, x1, x2, y in layers:
            w = (len(x1) - 1) / (n - len(layers))
            r1 += w * float(x1 @ y)
            r2 += w * float(x2 @ y)
            by_source[s] = by_source.get(s, 0) + len(x1)
            perm = rng.permuted(np.broadcast_to(y, (nperm, len(y))), axis=1)
            null_delta += (w / k) * (perm @ (x1 - x2))
        details.append(dict(
            code=c, n=n, sources=len(layers),
            rho1=r1, rho2=r2, delta=r1 - r2,
            largest=max(len(x1) for _, x1, _, _ in layers) / n,
        ))
    r1s = np.array([d["rho1"] for d in details])
    r2s = np.array([d["rho2"] for d in details])
    deltas = np.array([d["delta"] for d in details])
    avg_delta = float(deltas.mean())
    loo = (deltas.sum() - deltas) / (k - 1) if k > 1 else np.array([np.nan])
    total = sum(by_source.values())
    p = float((1 + np.sum(np.abs(null_delta) >= abs(avg_delta) - 1e-12)) / (nperm + 1))
    row = dict(
        codes=k,
        n=total,
        sources=len(by_source),
        largest=max(by_source.values()) / total,
        mean_rho1=float(r1s.mean()),
        mean_rho2=float(r2s.mean()),
        mean_delta=avg_delta,
        codes_delta_pos=int((deltas > 1e-12).sum()),
        omit_min=float(loo.min()),
        omit_max=float(loo.max()),
        p=p,
    )
    return row, details


def support_breakdown(t: pd.DataFrame) -> dict:
    """G-47 co-detection breakdown across patient keys in main eligible strata."""
    z = t.loc[t.depth >= 20].dropna(subset=["x", "y"])
    z = z.groupby(["oncotree", "source", "patient"])[["x", "y"]].mean()
    z = z.groupby(level=[0, 1]).filter(lambda g: len(g) >= 5 and g.nunique().min() > 1)
    z = z.groupby(level=0).filter(lambda g: len(g) >= 15)
    labels = 2 * (z.x > 0).astype(int) + (z.y > 0).astype(int)
    vc = labels.value_counts().reindex(range(4), fill_value=0)
    return dict(
        n_keys=int(len(z)),
        codes=int(z.index.get_level_values(0).nunique()),
        neither=int(vc.loc[0]),
        right_only=int(vc.loc[1]),
        left_only=int(vc.loc[2]),
        both=int(vc.loc[3]),
    )


def detection_branches(
    meta: pd.DataFrame,
    n_left: np.ndarray,
    den_left: np.ndarray,
    n_right: np.ndarray,
    den_right: np.ndarray,
    seed_base: int,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Run remove_00, both_present, and detect20 diagnostics per G-47."""
    frac_l = n_left / den_left
    frac_r = n_right / den_right
    both_zero = (n_left == 0) & (n_right == 0)
    both_pos = (n_left > 0) & (n_right > 0)
    specs = [
        ("remove_00", np.where(~both_zero, frac_l, np.nan), np.where(~both_zero, frac_r, np.nan)),
        ("both_present", np.where(both_pos, frac_l, np.nan), np.where(both_pos, frac_r, np.nan)),
        ("detect20", hypergeom.sf(0, den_left, n_left, 20), hypergeom.sf(0, den_right, n_right, 20)),
    ]
    rows, details = [], []
    for i, (name, vx, vy) in enumerate(specs):
        t = meta.copy()
        t["x"] = vx
        t["y"] = vy
        r, det = evaluate(t, "main", seed_base + i)
        rows.append(dict(test=name, **r))
        details.extend(dict(test=name, **d) for d in det)
    df = pd.DataFrame(rows)
    df["holm"] = holm(df["p"])
    return df, pd.DataFrame(details)


# ---- Globals for forked worker pool ----
_B = None
_OFFSET = None
_UMI = None
_CODES = None
_TARGET_GENES = None


def _extract_library(i: int):
    lo, hi = int(_OFFSET[i]), int(_OFFSET[i + 1])
    ids = _CODES[lo:hi]
    rows = np.flatnonzero(ids >= 0)
    if not len(rows):
        return None
    symbols = _B.symbols(i)
    qc = pd.read_table(
        _B.path(i) / "qc.tsv.gz",
        usecols=["base", "scrub_score", "scrub_high", "high_contam", "mixed"],
    )
    keep = qc["base"].astype(str).eq("True").values
    if int(keep.sum()) != (hi - lo):
        raise AssertionError(f"lib {i}: base True count {keep.sum()} != {hi - lo}")
    with gzip.open(Path(_B.a.corrected_rds[i]).parent / "csr.bin.gz") as stream:
        raw = np.frombuffer(stream.read(), "<i4")
    ptr = raw[: len(keep) + 1]
    idx, data = np.split(raw[len(ptr) :], [ptr[-1]])
    x = sp.csr_matrix((data, idx, ptr), shape=(len(keep), len(symbols)))[keep]
    row_umi = np.asarray(x.sum(1)).ravel()
    np.testing.assert_array_equal(row_umi, _UMI[lo:hi])

    x_sub = x[rows]
    target_idx = pd.Index(_TARGET_GENES).get_indexer(symbols)
    hit = np.flatnonzero(target_idx >= 0)
    mapping = sp.csr_matrix(
        (np.ones(len(hit), dtype=np.int32), (hit, target_idx[hit])),
        shape=(len(symbols), len(_TARGET_GENES)),
    )
    sub_counts = (x_sub @ mapping).toarray().astype(np.int32)
    measured = np.isin(_TARGET_GENES, symbols)

    qc_keep = qc.iloc[np.flatnonzero(keep)].iloc[rows]
    scrub_score = qc_keep["scrub_score"].astype(np.float32).values
    scrub_high = qc_keep["scrub_high"].astype(str).eq("True").values
    high_contam = qc_keep["high_contam"].astype(str).eq("True").values
    mixed = qc_keep["mixed"].astype(str).eq("True").values
    return ids[rows], i, sub_counts, measured, scrub_score, scrub_high, high_contam, mixed


def _read_tsv(path: Path) -> pd.DataFrame:
    z = pd.read_table(path, dtype=str, keep_default_na=False, index_col=0)
    assert z.index.is_unique and z.columns.is_unique
    return z


def main():
    global _B, _OFFSET, _UMI, _CODES, _TARGET_GENES

    if len(sys.argv) < 4:
        raise SystemExit("usage: ws1_audit.py ROOT BASE OUT [WORKERS]")
    R = Path(sys.argv[1]).resolve()
    B = Path(sys.argv[2]).resolve()
    OUT = Path(sys.argv[3]).resolve()
    WORKERS = int(sys.argv[4]) if len(sys.argv) > 4 else 8

    for env_k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        if os.environ.get(env_k) != "1":
            raise RuntimeError(f"G-20 violation: {env_k} must be 1, got {os.environ.get(env_k)!r}")

    OUT.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, str(R / "atlas31_l3_identity_v12"))
    import base3 as b
    import zarr

    # Verify all 29 audit genes are canonical and inside gene_space.npy
    gs = set(np.load(R / "atlas31_l3_identity_v12/gene_space.npy", allow_pickle=True))
    missing_gs = [g for g in TARGET_GENES if g not in gs]
    assert not missing_gs, f"Genes missing from 16,048 gene_space: {missing_gs}"
    for g in TARGET_GENES:
        assert b.canon(g) == g, f"Gene {g} canonicalizes to {b.canon(g)}"

    # Load master_v14_private.pkl & units_private.tsv
    master = pd.read_pickle(B / "master_v14_private.pkl")
    assert len(master) == 2375295 and master.row.is_unique
    assert int(master.admit.sum()) == 2152883

    units_df = _read_tsv(B / "units_private.tsv")
    state_meta = _read_tsv(B / "state/unit_meta.tsv")
    state_den = _read_tsv(B / "state/denominator.tsv").astype(int)
    state_freq = _read_tsv(B / "state/frequency_na.tsv").T.replace("", np.nan).astype(float)
    assert len(state_meta) == 1084

    # Sanity replication assert: reproduce published panpairs HYPO exactly
    t_rep = state_meta[["source", "patient", "oncotree", "site"]].copy()
    t_rep["depth"] = state_den[["MonoMac", "FibMural"]].min(axis=1)
    t_rep["x"] = state_freq["MonoMac_Hypoxia"]
    t_rep["y"] = state_freq["FibMural_Hypoxia"]
    rep_row, _ = evaluate(t_rep, "main", 20261228)
    assert rep_row["codes"] == 12 and rep_row["n"] == 375, f"HYPO mismatch: {rep_row}"
    assert abs(rep_row["mean"] - 0.510775) < 1e-5, f"HYPO mean drift: {rep_row['mean']}"
    print(f"[PASS] Replicated baseline panpairs HYPO: codes={rep_row['codes']} n={rep_row['n']} mean={rep_row['mean']:.6f}", flush=True)

    # Filter admitted FibMural & MonoMac cells for single-pass gene extraction
    sub = master.loc[
        master.admit & master.group.isin(["FibMural", "MonoMac"]),
        ["row", "group", "cluster_key", "l4_name", "unit", "source"],
    ].copy()
    for col in ("group", "cluster_key", "l4_name", "unit", "source"):
        sub[col] = sub[col].astype(str)
    sub = sub.reset_index(drop=True)
    n_cells = len(sub)
    n_fib = int((sub.group == "FibMural").sum())
    n_mono = int((sub.group == "MonoMac").sum())
    assert n_fib == 186468 and n_mono == 405408, f"Unexpected counts: fib={n_fib}, mono={n_mono}"
    print(f"[INFO] Extracting {len(TARGET_GENES)} genes across {n_cells} admitted FibMural+MonoMac cells using Pool({WORKERS})...", flush=True)

    offset = np.load(b.O / "offset.npy")
    meta_all = pd.read_pickle(b.O / "meta.pkl")
    umi_all = meta_all["umi"].values
    cell_umi = umi_all[sub.row.values].astype(np.float64)
    cell_genes = meta_all["genes"].values[sub.row.values].astype(np.int32)
    cell_mt = meta_all["mt"].values[sub.row.values].astype(np.float32)

    codes = np.full(len(umi_all), -1, dtype=np.int32)
    codes[sub.row.values] = np.arange(n_cells, dtype=np.int32)

    _B = b
    _OFFSET = offset
    _UMI = umi_all
    _CODES = codes
    _TARGET_GENES = TARGET_GENES

    counts = np.zeros((n_cells, len(TARGET_GENES)), dtype=np.int32)
    cell_lib = np.full(n_cells, -1, dtype=np.int32)
    lib_measured = np.zeros((len(b.a), len(TARGET_GENES)), dtype=bool)
    scrub_score = np.full(n_cells, np.nan, dtype=np.float32)
    scrub_high = np.zeros(n_cells, dtype=bool)
    high_contam = np.zeros(n_cells, dtype=bool)
    mixed = np.zeros(n_cells, dtype=bool)

    with mp.get_context("fork").Pool(WORKERS) as pool:
        for k, res in enumerate(pool.imap_unordered(_extract_library, range(len(b.a)), chunksize=8)):
            if res is not None:
                c_idx, lib_i, sub_c, meas, sc, sh, hc, mx = res
                counts[c_idx] = sub_c
                cell_lib[c_idx] = lib_i
                lib_measured[lib_i] = meas
                scrub_score[c_idx] = sc
                scrub_high[c_idx] = sh
                high_contam[c_idx] = hc
                mixed[c_idx] = mx
            if (k + 1) % 300 == 0:
                print(f"  processed {k + 1}/{len(b.a)} libraries", flush=True)

    assert (cell_lib >= 0).all(), "Some admitted cells were not mapped to a library"
    gene_idx = {g: j for j, g in enumerate(TARGET_GENES)}
    cell_meas = lib_measured[cell_lib]  # (n_cells, n_genes) bool
    # Mask-aware log1p(CP10K)
    log_expr = np.log1p(counts.astype(np.float32) * (1e4 / cell_umi.astype(np.float32)[:, None]))
    log_expr[~cell_meas] = np.nan

    # =========================================================================
    # MODULE A: Fib_MatrixCAFLike_CA9 epithelial contamination & ambient audit
    # =========================================================================
    print("[MODULE A] Running Fib_MatrixCAFLike_CA9 purity & ambient audit...", flush=True)
    fib_mask = (sub.group == "FibMural").values
    fib_df = sub.loc[fib_mask].copy().reset_index(drop=True)
    fib_c = counts[fib_mask]
    fib_m = cell_meas[fib_mask]
    fib_e = log_expr[fib_mask]
    fib_umi = cell_umi[fib_mask]
    fib_genes = cell_genes[fib_mask]
    fib_mt = cell_mt[fib_mask]
    fib_sc = scrub_score[fib_mask]
    fib_sh = scrub_high[fib_mask]
    fib_hc = high_contam[fib_mask]
    fib_mx = mixed[fib_mask]

    idx_epi_core = [gene_idx[g] for g in EPI_CORE]
    idx_epi_ext = [gene_idx[g] for g in EPI_EXT]
    idx_fib_core = [gene_idx[g] for g in FIB_CORE]

    epi_core_meas_cnt = fib_m[:, idx_epi_core].sum(axis=1)
    epi_core_eval = epi_core_meas_cnt >= 1
    any_epi_core = (fib_c[:, idx_epi_core] > 0) & fib_m[:, idx_epi_core]
    any_epi_core_flag = any_epi_core.any(axis=1)

    epi_ext_meas_cnt = fib_m[:, idx_epi_ext].sum(axis=1)
    epi_ext_eval = epi_ext_meas_cnt >= 4
    epi_ext_pos_cnt = ((fib_c[:, idx_epi_ext] > 0) & fib_m[:, idx_epi_ext]).sum(axis=1)
    epi_panel_ge2 = epi_ext_pos_cnt >= 2

    epi_umi_sum = np.where(fib_m[:, idx_epi_ext], fib_c[:, idx_epi_ext], 0).sum(axis=1)
    epi_umi_frac = epi_umi_sum / fib_umi

    fib_core_meas_cnt = fib_m[:, idx_fib_core].sum(axis=1)
    fib_core_eval = fib_core_meas_cnt >= 1
    any_fib_core_flag = ((fib_c[:, idx_fib_core] > 0) & fib_m[:, idx_fib_core]).any(axis=1)

    clean_eval = epi_core_eval & epi_ext_eval & fib_core_eval
    fib_clean = clean_eval & any_fib_core_flag & (~any_epi_core_flag) & (~epi_panel_ge2)
    fib_strict = fib_clean & (~fib_sh) & (~fib_hc) & (~fib_mx)

    def summarize_fib_subset(label: str, mask_rows: np.ndarray) -> dict:
        n = int(mask_rows.sum())
        src_vc = fib_df.loc[mask_rows, "source"].value_counts()
        ce = clean_eval[mask_rows]
        ece = epi_core_eval[mask_rows]
        eee = epi_ext_eval[mask_rows]
        fce = fib_core_eval[mask_rows]
        row = dict(
            cluster=label,
            cells=n,
            sources=int(len(src_vc)),
            top_source_share=float(src_vc.iloc[0] / n) if n else np.nan,
            clean_eval_frac=float(ce.mean()) if n else np.nan,
            fib_clean_frac=float(fib_clean[mask_rows][ce].mean()) if ce.any() else np.nan,
            fib_strict_frac=float(fib_strict[mask_rows][ce].mean()) if ce.any() else np.nan,
            any_fib_core_frac=float(any_fib_core_flag[mask_rows][fce].mean()) if fce.any() else np.nan,
            any_epi_core_frac=float(any_epi_core_flag[mask_rows][ece].mean()) if ece.any() else np.nan,
            epi_panel_ge2_frac=float(epi_panel_ge2[mask_rows][eee].mean()) if eee.any() else np.nan,
            epi_umi_frac_mean=float(epi_umi_frac[mask_rows].mean()) if n else np.nan,
            epi_umi_frac_p90=float(np.percentile(epi_umi_frac[mask_rows], 90)) if n else np.nan,
            scrub_score_med=float(np.nanmedian(fib_sc[mask_rows])) if n else np.nan,
            scrub_score_p90=float(np.nanpercentile(fib_sc[mask_rows], 90)) if n else np.nan,
            scrub_high_frac=float(fib_sh[mask_rows].mean()) if n else np.nan,
            high_contam_frac=float(fib_hc[mask_rows].mean()) if n else np.nan,
            mixed_frac=float(fib_mx[mask_rows].mean()) if n else np.nan,
            umi_med=float(np.median(fib_umi[mask_rows])) if n else np.nan,
            genes_med=float(np.median(fib_genes[mask_rows])) if n else np.nan,
            mt_med=float(np.median(fib_mt[mask_rows])) if n else np.nan,
        )
        for g in EPI_EXT + FIB_CORE + FIB_EXTRA + ["CA9", "HILPDA", "SLC2A1", "BNIP3"]:
            j = gene_idx[g]
            mg = fib_m[mask_rows, j]
            row[f"det_{g}"] = float((fib_c[mask_rows, j][mg] > 0).mean()) if mg.any() else np.nan
        return row

    ca9_mask = (fib_df.l4_name == "Fib_MatrixCAFLike_CA9").values
    purity_rows = [
        summarize_fib_subset("Fib_MatrixCAFLike_CA9", ca9_mask),
        summarize_fib_subset("FibMural_other_all", ~ca9_mask),
    ]
    for cname in sorted(fib_df.l4_name.unique()):
        if cname != "Fib_MatrixCAFLike_CA9":
            purity_rows.append(summarize_fib_subset(cname, (fib_df.l4_name == cname).values))
    purity_df = pd.DataFrame(purity_rows)
    purity_df.to_csv(OUT / "moduleA_fib_purity_by_cluster.tsv", sep="\t", index=False, float_format="%.6f", na_rep="NA")

    # Ambient correlation with parenchymal CA9 / EPCAM
    par_npz = np.load(B / "confound/parenchyma.npz")
    par_genes = pd.Index(par_npz["genes"])
    par_lib = pd.read_csv(B / "confound/libraries.tsv", sep="\t", index_col=0)
    u_par = units_df.copy()
    u_par["lib_int"] = u_par["lib"].astype(int)
    u_par = u_par[u_par["lib_int"].map(par_lib["cells"]).ge(50)]
    assert u_par["lib_int"].is_unique
    assert (u_par["source"].values == par_lib.loc[u_par["lib_int"], "source"].values).all()
    L = u_par["lib_int"].values
    par_umi = par_lib.loc[L, "umi"].values.astype(float)

    ca9_cells_df = pd.DataFrame(dict(
        unit=fib_df.loc[ca9_mask, "unit"].values,
        ca9_expr=fib_e[ca9_mask, gene_idx["CA9"]],
        ca9_meas=fib_m[ca9_mask, gene_idx["CA9"]],
        epi_umi_frac=epi_umi_frac[ca9_mask],
    ))
    ca9_unit_n = ca9_cells_df.groupby("unit").size()
    ca9_unit_ge5 = ca9_unit_n[ca9_unit_n >= 5].index
    ca9_unit_ca9 = ca9_cells_df[ca9_cells_df["ca9_meas"]].groupby("unit")["ca9_expr"].mean()
    ca9_unit_epi = ca9_cells_df.groupby("unit")["epi_umi_frac"].mean()

    ambient_rows = []
    for tname, f_ser, pg_name, seed in [
        ("fibCA9_expr_vs_parenchyma_CA9", ca9_unit_ca9, "CA9", 20261241),
        ("fibCA9_epi_umi_frac_vs_parenchyma_EPCAM", ca9_unit_epi, "EPCAM", 20261249),
    ]:
        pg_j = par_genes.get_loc(pg_name)
        p_meas = pd.Series(par_npz["measured"][L, pg_j], index=u_par.index)
        p_val = pd.Series(np.log1p(par_npz["counts"][L, pg_j] / par_umi * 1e4), index=u_par.index)
        p_val = p_val[p_meas]
        common = ca9_unit_ge5.intersection(f_ser.index).intersection(p_val.index)
        res = source_centered_spearman_perm(
            f_ser.loc[common].values,
            p_val.loc[common].values,
            u_par.loc[common, "source"].values,
            seed=seed,
            nperm=9999,
        )
        ambient_rows.append(dict(test=tname, **res))
    ambient_df = pd.DataFrame(ambient_rows)
    ambient_df["holm"] = holm(ambient_df["p"])
    ambient_df.to_csv(OUT / "moduleA_ambient_corr.tsv", sep="\t", index=False, float_format="%.6f", na_rep="NA")

    # Cleaned HYPO co-variation sensitivity
    # Reconstruct raw MonoMac_Hypoxia count & FibMural_Hypoxia raw/clean/strict counts per unit
    all_units = state_meta.index
    mono_n = (state_freq["MonoMac_Hypoxia"] * state_den["MonoMac"]).reindex(all_units)
    fib_ca9_raw_n = (
        fib_df.loc[ca9_mask].groupby("unit").size().reindex(all_units, fill_value=0).astype(int)
    )
    fib_ca9_clean_n = (
        fib_df.loc[ca9_mask & fib_clean].groupby("unit").size().reindex(all_units, fill_value=0).astype(int)
    )
    fib_ca9_strict_n = (
        fib_df.loc[ca9_mask & fib_strict].groupby("unit").size().reindex(all_units, fill_value=0).astype(int)
    )
    # Cross-check raw fib_ca9 count matches state/frequency_na * denominator where den >= 20
    fib_ge20 = state_den["FibMural"] >= 20
    expected_fib_n = (state_freq.loc[fib_ge20, "FibMural_Hypoxia"] * state_den.loc[fib_ge20, "FibMural"]).round().astype(int)
    np.testing.assert_array_equal(fib_ca9_raw_n.loc[fib_ge20].values, expected_fib_n.values)

    clean_rows, clean_codes_rows, clean_det_rows, clean_det_code_rows = [], [], [], []
    clean_support = {}
    for variant, fn_ser, seed_m, seed_d in [
        ("raw_baseline", fib_ca9_raw_n, 20261228, 20261301),
        ("fib_clean", fib_ca9_clean_n, 20261242, 20261311),
        ("fib_strict", fib_ca9_strict_n, 20261243, 20261321),
    ]:
        t = state_meta[["source", "patient", "oncotree", "site"]].copy()
        t["depth"] = state_den[["MonoMac", "FibMural"]].min(axis=1)
        t["x"] = state_freq["MonoMac_Hypoxia"]
        t["y"] = np.where(state_den["FibMural"] >= 20, fn_ser.values / state_den["FibMural"].values, np.nan)
        for mode in MODES:
            r, det = evaluate(t, mode, seed_m)
            clean_rows.append(dict(variant=variant, mode=mode, **r))
            clean_codes_rows.extend(dict(variant=variant, mode=mode, **d) for d in det)
        clean_support[variant] = support_breakdown(t)
        # G-47 detection diagnostics on units with depth >= 20
        ok_u = t.depth >= 20
        t_ok = t.loc[ok_u, ["source", "patient", "oncotree", "site", "depth"]].copy()
        nl = mono_n.loc[ok_u].round().astype(int).values
        dl = state_den.loc[ok_u, "MonoMac"].values
        nr = fn_ser.loc[ok_u].values
        dr = state_den.loc[ok_u, "FibMural"].values
        ddf, dcd = detection_branches(t_ok, nl, dl, nr, dr, seed_d)
        ddf.insert(0, "variant", variant)
        dcd.insert(0, "variant", variant)
        clean_det_rows.append(ddf)
        clean_det_code_rows.append(dcd)

    clean_df = pd.DataFrame(clean_rows)
    # 2-test Holm across the two prespecified cleaned main branches (fib_clean, fib_strict)
    mask_2 = (clean_df["mode"] == "main") & (clean_df["variant"].isin(["fib_clean", "fib_strict"]))
    clean_df["holm_2test"] = np.nan
    clean_df.loc[mask_2, "holm_2test"] = holm(clean_df.loc[mask_2, "p"].values)
    clean_df.to_csv(OUT / "moduleA_hypo_clean_sensitivity.tsv", sep="\t", index=False, float_format="%.6f", na_rep="NA")
    pd.DataFrame(clean_codes_rows).to_csv(OUT / "moduleA_hypo_clean_codes.tsv", sep="\t", index=False, float_format="%.6f", na_rep="NA")
    pd.concat(clean_det_rows, ignore_index=True).to_csv(OUT / "moduleA_hypo_clean_detection.tsv", sep="\t", index=False, float_format="%.6f", na_rep="NA")
    pd.concat(clean_det_code_rows, ignore_index=True).to_csv(OUT / "moduleA_hypo_clean_detection_codes.tsv", sep="\t", index=False, float_format="%.6f", na_rep="NA")

    ca9_p = purity_df.loc[purity_df["cluster"] == "Fib_MatrixCAFLike_CA9"].iloc[0]
    fc_main = clean_df.loc[(clean_df["variant"] == "fib_clean") & (clean_df["mode"] == "main")].iloc[0]
    gate_a_verdict = eval_gate_a(
        fib_clean_frac=float(ca9_p["fib_clean_frac"]),
        any_epi_core_frac=float(ca9_p["any_epi_core_frac"]),
        clean_holm=float(fc_main["holm_2test"]),
        clean_pos_frac=float(fc_main["positive"] / fc_main["codes"]) if fc_main["codes"] else 0.0,
        clean_omit_min=float(fc_main["omit_min"]),
    )
    print(
        f"[MODULE A] Gate A = {gate_a_verdict} | fib_clean={ca9_p['fib_clean_frac']:.3f} "
        f"any_epi_core={ca9_p['any_epi_core_frac']:.3f} | clean HYPO rho={fc_main['mean']:.4f} "
        f"({int(fc_main['positive'])}/{int(fc_main['codes'])}, Holm={fc_main['holm_2test']:.4f})",
        flush=True,
    )

    # =========================================================================
    # MODULE B: Wet-lab marker sensitivity & specificity audit
    # =========================================================================
    print("[MODULE B] Running MonoMac & FibMural marker assay audit...", flush=True)
    mono_mask = (sub.group == "MonoMac").values
    mono_df = sub.loc[mono_mask].copy().reset_index(drop=True)
    mono_c = counts[mono_mask]
    mono_m = cell_meas[mono_mask]
    mono_e = log_expr[mono_mask]

    def run_marker_audit(df_lin, c_lin, m_lin, e_lin, target_name, single_genes, combos):
        y_pos = (df_lin["l4_name"] == target_name).values
        src = df_lin["source"].values
        rows = []
        for g in single_genes:
            j = gene_idx[g]
            res = marker_metrics(y_pos, c_lin[:, j] > 0, m_lin[:, j], e_lin[:, j], src)
            rows.append(dict(lineage=df_lin["group"].iloc[0], target=target_name, marker=g, kind="single", **res))
        for cname, op, g1, g2 in combos:
            j1, j2 = gene_idx[g1], gene_idx[g2]
            both_m = m_lin[:, j1] & m_lin[:, j2]
            if op == "and":
                det = (c_lin[:, j1] > 0) & (c_lin[:, j2] > 0)
                sc = np.minimum(e_lin[:, j1], e_lin[:, j2])
            else:
                det = (c_lin[:, j1] > 0) | (c_lin[:, j2] > 0)
                sc = np.maximum(e_lin[:, j1], e_lin[:, j2])
            res = marker_metrics(y_pos, det, both_m, sc, src)
            rows.append(dict(lineage=df_lin["group"].iloc[0], target=target_name, marker=cname, kind=f"combo_{op}", **res))
        return pd.DataFrame(rows)

    mb_mono = run_marker_audit(mono_df, mono_c, mono_m, mono_e, "MonoMac_SPP1MacLike_HILPDA", HYPO_MONO_GENES, HYPO_MONO_COMBOS)
    mb_fib = run_marker_audit(fib_df, fib_c, fib_m, fib_e, "Fib_MatrixCAFLike_CA9", HYPO_FIB_GENES, HYPO_FIB_COMBOS)
    pd.concat([mb_mono, mb_fib], ignore_index=True).to_csv(
        OUT / "moduleB_marker_performance.tsv", sep="\t", index=False, float_format="%.6f", na_rep="NA"
    )

    def sister_table(df_lin, c_lin, m_lin, e_lin, genes_list):
        rows = []
        for cname, grp in df_lin.groupby("l4_name", sort=True):
            idx = grp.index.values
            r = dict(cluster=cname, cells=len(idx))
            for g in genes_list:
                j = gene_idx[g]
                mg = m_lin[idx, j]
                r[f"det_{g}"] = float((c_lin[idx, j][mg] > 0).mean()) if mg.any() else np.nan
                r[f"mean_{g}"] = float(np.nanmean(e_lin[idx, j])) if mg.any() else np.nan
            rows.append(r)
        return pd.DataFrame(rows)

    sister_table(mono_df, mono_c, mono_m, mono_e, HYPO_MONO_GENES).to_csv(
        OUT / "moduleB_sister_clusters_monomac.tsv", sep="\t", index=False, float_format="%.6f", na_rep="NA"
    )
    sister_table(fib_df, fib_c, fib_m, fib_e, HYPO_FIB_GENES).to_csv(
        OUT / "moduleB_sister_clusters_fibmural.tsv", sep="\t", index=False, float_format="%.6f", na_rep="NA"
    )

    # Descriptive sensitivity: MonoMac_Hypoxia + MonoMac_Unresolved_SERPINB2 vs FibMural_Hypoxia
    serp_n = (
        mono_df.loc[mono_df.l4_name.isin(["MonoMac_SPP1MacLike_HILPDA", "MonoMac_Unresolved_SERPINB2"])]
        .groupby("unit").size().reindex(all_units, fill_value=0).astype(int)
    )
    t_serp = state_meta[["source", "patient", "oncotree", "site"]].copy()
    t_serp["depth"] = state_den[["MonoMac", "FibMural"]].min(axis=1)
    t_serp["x"] = np.where(state_den["MonoMac"] >= 20, serp_n.values / state_den["MonoMac"].values, np.nan)
    t_serp["y"] = state_freq["FibMural_Hypoxia"]
    serp_rows = []
    for mode in MODES:
        r, _ = evaluate(t_serp, mode, 20261248)
        serp_rows.append(dict(test="MonoMac_Hypoxia_plus_SERPINB2", mode=mode, **r))
    pd.DataFrame(serp_rows).to_csv(
        OUT / "moduleB_serpinb2_sensitivity.tsv", sep="\t", index=False, float_format="%.6f", na_rep="NA"
    )

    # =========================================================================
    # MODULE C: Continuous non-circular hypoxia, asymmetric detection & BRCA
    # =========================================================================
    print("[MODULE C] Running continuous hypoxia & asymmetric detection diagnostics...", flush=True)

    def unit_continuous_score(df_lin, e_lin, m_lin, genes_core, exclude_cluster: str | None = None):
        js = [gene_idx[g] for g in genes_core]
        n_meas = m_lin[:, js].sum(axis=1)
        ok_cell = n_meas >= (len(genes_core) / 2.0)
        if exclude_cluster is not None:
            ok_cell = ok_cell & (df_lin["l4_name"].values != exclude_cluster)
        # Mask-aware mean across measured genes per cell
        vals = e_lin[ok_cell][:, js]
        c_score = np.nanmean(vals, axis=1)
        tmp = pd.DataFrame(dict(unit=df_lin.loc[ok_cell, "unit"].values, score=c_score))
        agg = tmp.groupby("unit")["score"].agg(["size", "mean"])
        return agg.reindex(all_units)

    cont_rows, cont_code_rows = [], []
    cont_specs = [
        ("cont_hypo6_all", HYPO6, None, None, 20261244),
        ("cont_hypo6_no_hypocluster", HYPO6, "MonoMac_SPP1MacLike_HILPDA", "Fib_MatrixCAFLike_CA9", 20261245),
        ("cont_hypo4_all", HYPO4, None, None, 20261246),
        ("cont_hypo4_no_hypocluster", HYPO4, "MonoMac_SPP1MacLike_HILPDA", "Fib_MatrixCAFLike_CA9", 20261247),
    ]
    for cname, gcore, ex_m, ex_f, seed in cont_specs:
        am = unit_continuous_score(mono_df, mono_e, mono_m, gcore, ex_m)
        af = unit_continuous_score(fib_df, fib_e, fib_m, gcore, ex_f)
        t = state_meta[["source", "patient", "oncotree", "site"]].copy()
        dm = am["size"].fillna(0).astype(int)
        df_ = af["size"].fillna(0).astype(int)
        t["depth"] = np.minimum(dm, df_)
        t["x"] = np.where(dm >= 20, am["mean"].values, np.nan)
        t["y"] = np.where(df_ >= 20, af["mean"].values, np.nan)
        for mode in MODES:
            r, det = evaluate(t, mode, seed)
            cont_rows.append(dict(test=cname, mode=mode, **r))
            cont_code_rows.extend(dict(test=cname, mode=mode, **d) for d in det)

    cont_df = pd.DataFrame(cont_rows)
    m_main = cont_df["mode"] == "main"
    cont_df["holm_4test"] = np.nan
    cont_df.loc[m_main, "holm_4test"] = holm(cont_df.loc[m_main, "p"].values)
    cont_df.to_csv(OUT / "moduleC_continuous_hypo.tsv", sep="\t", index=False, float_format="%.6f", na_rep="NA")
    pd.DataFrame(cont_code_rows).to_csv(OUT / "moduleC_continuous_hypo_codes.tsv", sep="\t", index=False, float_format="%.6f", na_rep="NA")

    # Asymmetric detection & BRCA/COADREAD unit metadata from integration_v2.zarr
    zobs = zarr.open(str(R / "from_WEHI_20261107/zarr/integration_v2.zarr"), mode="r")["obs"]

    def read_zarr_col(k):
        c = np.asarray(zobs[k]["categories"][:], dtype=object)
        return pd.Categorical.from_codes(zobs[k]["codes"][:], c).astype(str)

    zmeta = pd.DataFrame({
        k: read_zarr_col(k)
        for k in ["source", "sample_id", "fresh_frozen", "technology", "suspension", "treatment_detail"]
    }).drop_duplicates()
    zmeta["unit"] = zmeta["source"] + "|" + zmeta["sample_id"]
    zunit = zmeta.groupby("unit", sort=False).agg(
        fresh_frozen=("fresh_frozen", lambda s: s.iloc[0] if s.nunique() == 1 else "mixed"),
        technology=("technology", lambda s: s.iloc[0] if s.nunique() == 1 else "mixed"),
        suspension=("suspension", lambda s: s.iloc[0] if s.nunique() == 1 else "mixed"),
        treatment_detail=("treatment_detail", lambda s: s.iloc[0] if s.nunique() == 1 else "mixed"),
    )

    # Patient-level table for the exact 375 HYPO keys (aggregated ONLY; never written out at patient level)
    hu = state_meta[["source", "patient", "oncotree", "site", "treatment", "patient_id_rule"]].copy()
    hu = hu.join(zunit, how="left")
    hu["den_mono"] = state_den["MonoMac"]
    hu["den_fib"] = state_den["FibMural"]
    hu["depth"] = hu[["den_mono", "den_fib"]].min(axis=1)
    hu["x"] = state_freq["MonoMac_Hypoxia"]
    hu["y"] = state_freq["FibMural_Hypoxia"]
    hu_ok = hu.loc[hu.depth >= 20].dropna(subset=["x", "y"])

    def collapse_cat(s):
        u = s.dropna().astype(str).unique()
        return u[0] if len(u) == 1 else "mixed"

    hp = hu_ok.groupby(["oncotree", "source", "patient"]).agg(
        x=("x", "mean"),
        y=("y", "mean"),
        den_mono=("den_mono", "mean"),
        den_fib=("den_fib", "mean"),
        depth=("depth", "mean"),
        n_units=("x", "size"),
        site=("site", collapse_cat),
        treatment=("treatment", collapse_cat),
        patient_id_rule=("patient_id_rule", collapse_cat),
        fresh_frozen=("fresh_frozen", collapse_cat),
        technology=("technology", collapse_cat),
    )
    hp = hp.groupby(level=[0, 1]).filter(lambda g: len(g) >= 5 and g[["x", "y"]].nunique().min() > 1)
    hp = hp.groupby(level=0).filter(lambda g: len(g) >= 15)
    assert len(hp) == 375, f"Expected 375 HYPO keys, got {len(hp)}"
    hp["observed"] = np.where(
        (hp.x > 0) & (hp.y > 0), "both",
        np.where(hp.x > 0, "myeloid_only", np.where(hp.y > 0, "fib_only", "neither")),
    )
    hp_reset = hp.reset_index()

    sup_rows = []
    for grp_name in ["neither", "myeloid_only", "fib_only", "both"]:
        g = hp_reset[hp_reset["observed"] == grp_name]
        sup_rows.append(dict(
            observed=grp_name,
            n_keys=len(g),
            codes=int(g["oncotree"].nunique()),
            sources=int(g["source"].nunique()),
            med_den_mono=float(g["den_mono"].median()) if len(g) else np.nan,
            med_den_fib=float(g["den_fib"].median()) if len(g) else np.nan,
            med_depth=float(g["depth"].median()) if len(g) else np.nan,
            frac_primary=float((g["site"] == "primary_organ_site").mean()) if len(g) else np.nan,
            frac_recorded_pid=float((g["patient_id_rule"] == "recorded").mean()) if len(g) else np.nan,
            frac_fresh=float((g["fresh_frozen"] == "fresh").mean()) if len(g) else np.nan,
            treatments=json.dumps(g["treatment"].value_counts().to_dict(), sort_keys=True),
            technologies=json.dumps(g["technology"].value_counts().to_dict(), sort_keys=True),
        ))
    pd.DataFrame(sup_rows).to_csv(
        OUT / "moduleC_support_diagnostics.tsv", sep="\t", index=False, float_format="%.4f", na_rep="NA"
    )

    by_c = hp_reset.pivot_table(index="oncotree", columns="observed", values="x", aggfunc="size", fill_value=0)
    for col in ["neither", "myeloid_only", "fib_only", "both"]:
        if col not in by_c:
            by_c[col] = 0
    by_c = by_c[["neither", "myeloid_only", "fib_only", "both"]]
    by_c["total"] = by_c.sum(axis=1)
    by_c["both_rate"] = by_c["both"] / by_c["total"]
    by_c["fib_given_mye"] = by_c["both"] / (by_c["both"] + by_c["myeloid_only"]).replace(0, np.nan)
    by_c["mye_given_fib"] = by_c["both"] / (by_c["both"] + by_c["fib_only"]).replace(0, np.nan)
    by_c.reset_index().to_csv(
        OUT / "moduleC_support_by_cancer.tsv", sep="\t", index=False, float_format="%.4f", na_rep="NA"
    )

    # Source-level summary for BRCA & COADREAD (aggregates only)
    bc_rows = []
    for (c, s), g in hp_reset[hp_reset["oncotree"].isin(["BRCA", "COADREAD"])].groupby(["oncotree", "source"]):
        bc_rows.append(dict(
            oncotree=c,
            source=s,
            n_keys=len(g),
            both=int((g["observed"] == "both").sum()),
            myeloid_only=int((g["observed"] == "myeloid_only").sum()),
            fib_only=int((g["observed"] == "fib_only").sum()),
            neither=int((g["observed"] == "neither").sum()),
            med_den_mono=float(g["den_mono"].median()),
            med_den_fib=float(g["den_fib"].median()),
            sites=json.dumps(g["site"].value_counts().to_dict(), sort_keys=True),
            treatments=json.dumps(g["treatment"].value_counts().to_dict(), sort_keys=True),
            fresh_frozen=json.dumps(g["fresh_frozen"].value_counts().to_dict(), sort_keys=True),
            technologies=json.dumps(g["technology"].value_counts().to_dict(), sort_keys=True),
        ))
    pd.DataFrame(bc_rows).to_csv(
        OUT / "moduleC_brca_coadread_sources.tsv", sep="\t", index=False, float_format="%.4f", na_rep="NA"
    )

    # BRCA 6-node state correlation matrix (within-source weighted Spearman)
    nodes6 = [
        "MonoMac_Hypoxia", "FibMural_Hypoxia",
        "MonoMac_Inflammation", "FibMural_Inflammation",
        "MonoMac_ISG", "FibMural_ISG",
    ]
    brca_u = state_meta.loc[(state_meta["oncotree"] == "BRCA") & (state_den[["MonoMac", "FibMural"]].min(axis=1) >= 20)].copy()
    for nd in nodes6:
        brca_u[nd] = state_freq.loc[brca_u.index, nd]
    brca_p = brca_u.groupby(["source", "patient"], as_index=False)[nodes6].mean()
    brca_corr = pd.DataFrame(index=nodes6, columns=nodes6, dtype=float)
    for n1 in nodes6:
        for n2 in nodes6:
            layers = []
            for s, g in brca_p.groupby("source"):
                if len(g) >= 5 and g[n1].nunique() > 1 and g[n2].nunique() > 1:
                    layers.append((len(g), normalized(g[n1]), normalized(g[n2])))
            if not layers:
                brca_corr.loc[n1, n2] = np.nan
            else:
                tot_n = sum(L_n for L_n, _, _ in layers)
                brca_corr.loc[n1, n2] = sum((L_n - 1) / (tot_n - len(layers)) * float(a @ b_) for L_n, a, b_ in layers)
    brca_corr.to_csv(OUT / "moduleC_brca_state_corr.tsv", sep="\t", float_format="%.4f", na_rep="NA")

    # =========================================================================
    # MODULE D: ISG sub-axis deconvolution (IFIT1 vs CXCL9)
    # =========================================================================
    print("[MODULE D] Running ISG sub-axis deconvolution (IFIT1 vs CXCL9)...", flush=True)
    cl_meta = _read_tsv(B / "cluster/unit_meta.tsv")
    cl_den = _read_tsv(B / "cluster/denominator.tsv").astype(int)
    cl_freq = _read_tsv(B / "cluster/frequency_na.tsv").T.replace("", np.nan).astype(float)

    isg_rows, isg_code_rows, isg_sup_rows = [], [], []
    for i, (label, left, right) in enumerate(ISG_PAIRS):
        g_l = left.split("_")[0]
        g_r = right.split("_")[0]
        # Map cluster prefix Fib -> FibMural
        g_l = "FibMural" if g_l == "Fib" else g_l
        g_r = "FibMural" if g_r == "Fib" else g_r
        t = cl_meta[["source", "patient", "oncotree", "site"]].copy()
        t["depth"] = cl_den[[g_l, g_r]].min(axis=1)
        t["x"] = cl_freq[left]
        t["y"] = cl_freq[right]
        for mode in MODES:
            r, det = evaluate(t, mode, 20261251 + i)
            isg_rows.append(dict(pair=label, left=left, right=right, mode=mode, **r))
            isg_code_rows.extend(dict(pair=label, mode=mode, **d) for d in det)
        # G-47 breakdown + both_present/remove_00
        sb = support_breakdown(t)
        ok_u = t.depth >= 20
        nl = (cl_freq.loc[ok_u, left] * cl_den.loc[ok_u, g_l]).round().astype(int).values
        nr = (cl_freq.loc[ok_u, right] * cl_den.loc[ok_u, g_r]).round().astype(int).values
        t_bp = t.loc[ok_u].copy()
        both_pos = (nl > 0) & (nr > 0)
        t_bp["x"] = np.where(both_pos, t_bp["x"], np.nan)
        t_bp["y"] = np.where(both_pos, t_bp["y"], np.nan)
        bp_row, _ = evaluate(t_bp, "main", 20261351 + i)
        isg_sup_rows.append(dict(
            pair=label, **sb,
            bp_codes=bp_row["codes"], bp_n=bp_row["n"],
            bp_pos=bp_row["positive"], bp_mean=bp_row["mean"], bp_p=bp_row["p"],
        ))

    # G-13 closure-free log-ratio for within-MonoMac IFIT1 vs CXCL9
    ok_m = cl_den["MonoMac"] >= 20
    n_ifit = (cl_freq.loc[ok_m, "MonoMac_MacLike_IFIT1"] * cl_den.loc[ok_m, "MonoMac"]).round().astype(int)
    n_cxcl = (cl_freq.loc[ok_m, "MonoMac_MacLike_CXCL9"] * cl_den.loc[ok_m, "MonoMac"]).round().astype(int)
    n_rest = cl_den.loc[ok_m, "MonoMac"] - n_ifit - n_cxcl
    assert (n_rest >= 0).all()
    t_lr = cl_meta.loc[ok_m, ["source", "patient", "oncotree", "site"]].copy()
    t_lr["depth"] = cl_den.loc[ok_m, "MonoMac"]
    t_lr["x"] = np.log((n_ifit + 0.5) / (n_rest + 0.5))
    t_lr["y"] = np.log((n_cxcl + 0.5) / (n_rest + 0.5))
    lr_row, _ = evaluate(t_lr, "main", 20261259)
    isg_rows.append(dict(
        pair="IFIT1_CXCL9_logratio_G13",
        left="MonoMac_MacLike_IFIT1",
        right="MonoMac_MacLike_CXCL9",
        mode="main",
        **lr_row,
    ))

    isg_df = pd.DataFrame(isg_rows)
    mask_8 = (isg_df["mode"] == "main") & (isg_df["pair"].isin([p[0] for p in ISG_PAIRS]))
    isg_df["holm_8test"] = np.nan
    isg_df.loc[mask_8, "holm_8test"] = holm(isg_df.loc[mask_8, "p"].values)
    isg_df.to_csv(OUT / "moduleD_isg_subaxis.tsv", sep="\t", index=False, float_format="%.6f", na_rep="NA")
    pd.DataFrame(isg_code_rows).to_csv(OUT / "moduleD_isg_subaxis_codes.tsv", sep="\t", index=False, float_format="%.6f", na_rep="NA")
    pd.DataFrame(isg_sup_rows).to_csv(OUT / "moduleD_isg_support.tsv", sep="\t", index=False, float_format="%.6f", na_rep="NA")

    # Paired difference tests: IFIT1 vs CXCL9 against each cross-lineage partner
    pd_rows, pd_code_rows = [], []
    for i, (label, partner, pgroup) in enumerate(ISG_PAIRED_DIFF):
        t = cl_meta[["source", "patient", "oncotree", "site"]].copy()
        t["depth"] = cl_den[["MonoMac", pgroup]].min(axis=1)
        t["x1"] = cl_freq["MonoMac_MacLike_IFIT1"]
        t["x2"] = cl_freq["MonoMac_MacLike_CXCL9"]
        t["y"] = cl_freq[partner]
        r, det = paired_diff_evaluate(t, 20261261 + i, nperm=9999)
        pd_rows.append(dict(comparison=label, partner=partner, **r))
        pd_code_rows.extend(dict(comparison=label, **d) for d in det)
    pd_df = pd.DataFrame(pd_rows)
    pd_df["holm_3test"] = holm(pd_df["p"].values)
    pd_df.to_csv(OUT / "moduleD_isg_paired_diff.tsv", sep="\t", index=False, float_format="%.6f", na_rep="NA")
    pd.DataFrame(pd_code_rows).to_csv(OUT / "moduleD_isg_paired_diff_codes.tsv", sep="\t", index=False, float_format="%.6f", na_rep="NA")

    # Write completion receipt
    receipt = dict(
        status="COMPLETE",
        prereg="docs/ATLAS31_V14_WS1_AUDIT_PREREG_20261223.md",
        cells_admit_total=int(master.admit.sum()),
        cells_fib_admit=n_fib,
        cells_mono_admit=n_mono,
        genes_audited=len(TARGET_GENES),
        baseline_hypo_replicated=dict(codes=int(rep_row["codes"]), n=int(rep_row["n"]), mean=float(rep_row["mean"])),
        gate_a_verdict=gate_a_verdict,
        fib_ca9_purity=dict(
            cells=int(ca9_p["cells"]),
            fib_clean_frac=float(ca9_p["fib_clean_frac"]),
            fib_strict_frac=float(ca9_p["fib_strict_frac"]),
            any_epi_core_frac=float(ca9_p["any_epi_core_frac"]),
            epi_panel_ge2_frac=float(ca9_p["epi_panel_ge2_frac"]),
        ),
        clean_support=clean_support,
    )
    (OUT / "complete.json").write_text(json.dumps(receipt, indent=2))
    print("[PASS] WS1 audit complete. Receipt written to", OUT / "complete.json", flush=True)


if __name__ == "__main__":
    main()
