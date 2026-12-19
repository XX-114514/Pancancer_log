"""L0 upstream triage rules for the v3.1 raw-count atlas (V2). Pure functions, no I/O.

Every cell gets exactly one status: Contam > Review > Unresolved > Keep. No row is removed.
Evidence lines (independent):
  E1 dbl_auto  : Scrublet refit per capture library, automatic threshold
  E2 coexp     : mutually exclusive lineage panels co-detected in raw counts
  E3 high_contam: upstream DecontX contamination >= 0.5 (existing V2 flag)
Contam needs >= 2 of the 3 lines. One line, an expected-rate doublet call, the existing V2 review
flag, or membership of a flagged single-source cluster gives Review. A cell without a confident
marker identity and no other flag is Unresolved.
Rare populations (pDC, Neutrophil, Mast, Erythroid, Platelet) are protected: library/lineage QC
outliers alone do not send them to Review, because low gene counts are part of their biology.
"""
import numpy as np
import pandas as pd

MARKER_NAMES = ['T', 'NK', 'B', 'Plasma', 'Monocyte', 'Macrophage', 'DC', 'pDC', 'Neutrophil', 'Mast',
                'Endothelial', 'Fibroblast', 'Pericyte_SMC', 'Epithelial', 'Melanocytic', 'Glial',
                'Neuroendocrine', 'Hepatocyte', 'Mesothelial', 'Erythroid', 'Platelet']
RARE = {'pDC', 'Neutrophil', 'Mast', 'Erythroid', 'Platelet'}
RARE_CODES = np.array([MARKER_NAMES.index(n) for n in sorted(RARE)])

# Core genes only; avoid genes shared between the paired lineages (e.g. CD79A in B and plasma).
PANELS = {
    'T': ['CD3D', 'CD3E', 'CD3G', 'TRAC', 'CD2'],
    'B': ['MS4A1', 'CD79B', 'CD19', 'BANK1', 'PAX5'],
    'Myeloid': ['CD14', 'LYZ', 'C1QA', 'C1QB', 'CD68', 'CSF1R', 'FCN1'],
    'Epithelial': ['EPCAM', 'KRT8', 'KRT18', 'KRT19', 'CDH1'],
    'Fibroblast': ['COL1A1', 'COL1A2', 'COL3A1', 'DCN', 'LUM'],
    'Endothelial': ['PECAM1', 'VWF', 'CDH5', 'CLDN5', 'EMCN'],
}
PAIRS = [('T', 'B'), ('T', 'Myeloid'), ('B', 'Myeloid'),
         ('Epithelial', 'T'), ('Epithelial', 'B'), ('Epithelial', 'Myeloid'),
         ('Fibroblast', 'T'), ('Fibroblast', 'B'), ('Fibroblast', 'Myeloid'),
         ('Endothelial', 'T'), ('Endothelial', 'B'), ('Endothelial', 'Myeloid'),
         ('Epithelial', 'Fibroblast'), ('Epithelial', 'Endothelial'), ('Fibroblast', 'Endothelial')]
MIN_GENES, MIN_UMI = 2, 3

REASONS = ['dbl_auto', 'coexp', 'high_contam', 'dbl_rate', 'v2_review', 'ss_cluster', 'unmarked']


def panel_support(x, genes):
    """x: cells x genes raw integer counts (scipy CSR or ndarray); genes: symbols.
    Returns dict panel -> (n_genes_detected, panel_umi)."""
    genes = np.asarray(genes)
    out = {}
    for name, gs in PANELS.items():
        cols = []
        for g in gs:  # symbols can repeat in a unit's feature table: sum duplicate columns per gene
            j = np.flatnonzero(genes == g)
            if len(j) == 0:
                continue
            sub = x[:, j]
            sub = sub.toarray() if hasattr(sub, 'toarray') else np.asarray(sub)
            cols.append(sub.sum(1))
        if not cols:
            out[name] = (np.zeros(x.shape[0], int), np.zeros(x.shape[0], int))
            continue
        m = np.stack(cols, 1)
        out[name] = ((m > 0).sum(1), m.sum(1))
    return out


def coexpression(x, genes):
    """Returns (bool coexp flag, int code of first matching pair or -1)."""
    s = panel_support(x, genes)
    on = {k: (g >= MIN_GENES) & (u >= MIN_UMI) for k, (g, u) in s.items()}
    code = np.full(x.shape[0], -1, int)
    for k, (p, q) in enumerate(PAIRS):
        hit = on[p] & on[q] & (code < 0)
        code[hit] = k
    return code >= 0, code


# v2 calibration: panel -> V2 marker codes that legitimately express it (excluded from its background).
OWNERS = {
    'T': {'T', 'NK'},
    'B': {'B', 'Plasma'},
    'Myeloid': {'Monocyte', 'Macrophage', 'DC', 'pDC', 'Neutrophil'},
    'Epithelial': {'Epithelial', 'Hepatocyte', 'Mesothelial'},
    'Fibroblast': {'Fibroblast', 'Pericyte_SMC'},
    'Endothelial': {'Endothelial'},
}
QUANTILES = (0.90, 0.95, 0.99)
MIN_BG = 50


def calibrated_coexpression(x, genes, marker, umi, quantiles=QUANTILES, min_bg=MIN_BG):
    """Per-unit background calibration of the co-expression line.
    A panel counts as expressed only if the fixed floor holds AND its UMI fraction exceeds the
    q-quantile of that fraction among confidently marked cells of non-owner lineages in the same
    unit. With fewer than `min_bg` background cells the fixed floor alone is used (fallback).
    Returns {q: (flag, code)}, fallback (bool per cell: any panel used fallback), thresholds rows."""
    s = panel_support(x, genes)
    umi = np.maximum(np.asarray(umi, float), 1)
    marker = np.asarray(marker)
    names = np.array(MARKER_NAMES + ['unmarked'])
    lin = names[np.where(marker >= 0, marker, len(MARKER_NAMES))]
    floor = {k: (g >= MIN_GENES) & (u >= MIN_UMI) for k, (g, u) in s.items()}
    frac = {k: u / umi for k, (g, u) in s.items()}
    fallback = np.zeros(len(marker), bool)
    thr_rows = []
    on = {q: {} for q in quantiles}
    for k in PANELS:
        bg = (marker >= 0) & ~np.isin(lin, list(OWNERS[k]))
        ok = bg.sum() >= min_bg
        if not ok:
            fallback |= floor[k]
        for q in quantiles:
            t = float(np.quantile(frac[k][bg], q)) if ok else np.nan
            on[q][k] = floor[k] & (frac[k] > t) if ok else floor[k]
            thr_rows.append(dict(panel=k, q=q, n_bg=int(bg.sum()), threshold=t))
    out = {}
    for q in quantiles:
        code = np.full(len(marker), -1, int)
        for j, (p, r) in enumerate(PAIRS):
            hit = on[q][p] & on[q][r] & (code < 0)
            code[hit] = j
        out[q] = (code >= 0, code)
    return out, fallback, thr_rows


def expected_rate(n_cells_library, removed_fraction=0.0):
    """10x loading rule of thumb: ~0.8% per 1,000 recovered cells, capped at 15%.
    Doublets already removed upstream are subtracted. Platform-specific rates are not modelled."""
    r = np.minimum(0.008 * np.asarray(n_cells_library, float) / 1000.0, 0.15)
    return np.clip(r - removed_fraction, 0.0, 0.15)


def rate_call(scores, rate):
    """Top `rate` fraction of scores within one library."""
    scores = np.asarray(scores, float)
    out = np.zeros(len(scores), bool)
    ok = np.isfinite(scores)
    if rate <= 0 or ok.sum() == 0:
        return out
    k = int(np.floor(rate * ok.sum()))
    if k == 0:
        return out
    thr = np.sort(scores[ok])[-k]
    out[ok] = scores[ok] >= thr
    return out


def single_source_clusters(review_table, max_source=0.98, review_min=0.2, marked_max=0.6):
    """review_table: Codex *_cluster_review.tsv as DataFrame indexed by cluster.
    Single-source alone is not contamination (malignant cells cluster by patient); flag only when
    the cluster is also review-rich or poorly marked."""
    t = review_table
    ss = t.max_source > max_source
    return sorted(t.index[ss & ((t.review >= review_min) | (t.marked < marked_max))].tolist())


def assign_status(df):
    """df columns: marker(int, -1 unmarked), dbl_auto, coexp, high_contam, dbl_rate, review,
    library, lineage, mixed, scrub_high, ss_cluster (all bool). Returns (status, reason bitmask, protected)."""
    protected = np.isin(df.marker.values, RARE_CODES)
    v2 = df.review.values.copy()
    # For protected cells drop the library&lineage outlier term of the V2 review flag.
    v2_protected = (df.mixed.values & df.scrub_high.values) | df.high_contam.values
    v2 = np.where(protected, v2_protected, v2)
    bits = {
        'dbl_auto': df.dbl_auto.values, 'coexp': df.coexp.values, 'high_contam': df.high_contam.values,
        'dbl_rate': df.dbl_rate.values, 'v2_review': v2, 'ss_cluster': df.ss_cluster.values,
        'unmarked': df.marker.values < 0,
    }
    mask = np.zeros(len(df), np.int16)
    for k, r in enumerate(REASONS):
        mask |= (bits[r].astype(bool).astype(np.int16) << k)
    lines = bits['dbl_auto'].astype(int) + bits['coexp'].astype(int) + bits['high_contam'].astype(int)
    review = (lines >= 1) | bits['dbl_rate'] | v2 | bits['ss_cluster']
    status = np.where(lines >= 2, 'Contam', np.where(review, 'Review', np.where(bits['unmarked'], 'Unresolved', 'Keep')))
    return status, mask, protected


def decode(mask):
    return {r: (np.asarray(mask) >> k) & 1 == 1 for k, r in enumerate(REASONS)}
