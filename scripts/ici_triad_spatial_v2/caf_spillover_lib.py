"""§5 CXCL13-positive CAF spillover diagnostic: shared helpers.

Frozen by docs/ICI_TRIAD_SPATIAL_SCALE_REANALYSIS_PREREG_20261227.md §5 + R2.
Nothing here reads a run directory of another session (G-03) and no spatial data
is downloaded or re-annotated (G-25); only the 2026-12-23 annotation products and
the raw count matrices already on disk are opened.

The question §5 asks is narrow: `CD4_CXCL13` is a *single-transcript* threshold on
a CD4T cell, and Bilous et al. 2026 (Nat Methods, SPLIT) show that Xenium
segmentation spillover lands disproportionately on low-RNA cells, T cells among
them.  CXCL13 is also expressed by a fibroblast population.  So a CD4T cell that
happens to sit against a CXCL13-capable stromal cell can be called `CD4_CXCL13`
on one borrowed transcript.  This module measures how big that effect is and lets
the downstream tests be recomputed with those cells removed.
"""

from __future__ import annotations

import numpy as np

# Adjacency as Bilous et al. 2026 define it for Xenium: centroid distance <= 15 um.
ADJ_UM = 15.0

# R2 item 1: the layer-1 vocabulary of the 2026-12-23 annotation has no "CAF"
# class, so the stromal pool is spelled out here and frozen.
STROMAL_MAIN = ("Fibroblast", "Stromal")
STROMAL_WIDE = ("Fibroblast", "Stromal", "Mural")

MIN_CD4_PER_SIDE = 20  # a section contributes to the diagnostic only with this
                       # many CD4T cells on each side of the adjacency split


def adjacent_to(
    x: np.ndarray,
    y: np.ndarray,
    query: np.ndarray,
    source: np.ndarray,
    radius: float = ADJ_UM,
) -> np.ndarray:
    """Boolean, one per cell in `query`: is some `source` cell within `radius`?

    `query` and `source` are index arrays into the same coordinate vectors, so a
    cell that is in both sets would match itself.  That cannot happen here (a CD4T
    cell is never in the stromal pool), but the function stays honest about it by
    excluding exact self-matches rather than relying on the caller.
    """
    from scipy.spatial import cKDTree

    if query.size == 0 or source.size == 0:
        return np.zeros(query.size, dtype=bool)
    tree = cKDTree(np.column_stack([x[source], y[source]]))
    hit = tree.query_ball_point(np.column_stack([x[query], y[query]]), r=radius)
    src_set = {int(i): k for k, i in enumerate(source)}
    out = np.zeros(query.size, dtype=bool)
    for k, nb in enumerate(hit):
        qi = int(query[k])
        self_k = src_set.get(qi)
        out[k] = any(j != self_k for j in nb)
    return out


def contrast(flag_pos: np.ndarray, adj: np.ndarray) -> tuple:
    """Positivity rate among adjacent cells, among the rest, and their difference.

    Returns (rate_adjacent, rate_other, difference).  The difference, not the
    ratio, is the statistic: a ratio blows up when the non-adjacent rate is near
    zero, which is exactly the regime of a single-transcript marker.
    """
    a, o = adj, ~adj
    if a.sum() == 0 or o.sum() == 0:
        return (np.nan, np.nan, np.nan)
    ra, ro = float(flag_pos[a].mean()), float(flag_pos[o].mean())
    return (ra, ro, ra - ro)


def perm_contrast(
    flag_pos: np.ndarray, adj: np.ndarray, nperm: int, rng: np.random.Generator
) -> np.ndarray:
    """Null for `contrast`: shuffle the marker label within the CD4T pool.

    This is the 12-26 within-section within-pool permutation, kept unchanged on
    purpose (R2 item 3).  It is anticonservative under spatial autocorrelation, as
    §3 showed, and that bias points towards declaring spillover, i.e. towards
    doing the exclusion re-analysis.  The discriminative work is done by the
    matched-gene baseline, which does not depend on this null at all.
    """
    n = flag_pos.size
    k = int(adj.sum())
    out = np.full(nperm, np.nan)
    if k == 0 or k == n:
        return out
    base = flag_pos.astype(np.float64)
    # The adjacency mask is held fixed and the marker label is permuted across
    # the pool, so the null keeps both the number of adjacent cells and the
    # number of marker-positive cells exactly as observed.
    for b in range(nperm):
        p = base[rng.permutation(n)]
        out[b] = p[adj].mean() - p[~adj].mean()
    return out


def perm_p(obs: float, null: np.ndarray) -> float:
    """One-sided (upper) permutation p with the observed value included.

    Reported as a floor of 1/(nperm+1) when nothing in the null reaches it (G-19).
    """
    v = null[np.isfinite(null)]
    if not np.isfinite(obs) or v.size == 0:
        return np.nan
    return float((1 + (v >= obs).sum()) / (1 + v.size))


def control_q95(vals: np.ndarray) -> float:
    """95th percentile of one value per control gene (G-43 aggregation level)."""
    v = np.asarray(vals, dtype=float)
    v = v[np.isfinite(v)]
    return float(np.percentile(v, 95)) if v.size else np.nan


def read_gene_counts(h5path, genes, keep_idx, chunk: int = 200000):
    """Integer counts for a few genes, for the `CXCL13 >= 2` sensitivity.

    The 12-26 reader returns binary positivity only; everything else about the
    read path (layers/counts first, X as fallback; the same var index) is
    identical to it so the two cannot drift apart.
    """
    import h5py

    with h5py.File(h5path, "r") as f:
        vg = f["var"]
        allg = [x.decode() if isinstance(x, bytes) else str(x) for x in vg[vg.attrs["_index"]][:]]
        g2i = {g: i for i, g in enumerate(allg)}
        found = [g for g in genes if g in g2i]
        cols = np.array([g2i[g] for g in found], dtype=int)
        X = f["layers/counts"] if ("layers" in f and "counts" in f["layers"]) else f["X"]
        indptr = X["indptr"][:]
        n = len(indptr) - 1
        col_of = -np.ones(len(allg), dtype=int)
        col_of[cols] = np.arange(len(found))
        want = np.zeros(len(allg), dtype=bool)
        want[cols] = True
        cnt = np.zeros((n, len(found)), dtype=np.int32)
        for s in range(0, n, chunk):
            e = min(s + chunk, n)
            lo, hi = int(indptr[s]), int(indptr[e])
            idx = X["indices"][lo:hi]
            dat = X["data"][lo:hi]
            r = np.repeat(np.arange(s, e), np.diff(indptr[s : e + 1]))
            ok = want[idx]
            np.add.at(cnt, (r[ok], col_of[idx[ok]]), dat[ok].astype(np.int32))
    return cnt[keep_idx], found


def total_depth(h5path, keep_idx, chunk: int = 200000) -> np.ndarray:
    """Transcripts per cell, for the depth confounder check (R2 item 2)."""
    import h5py

    with h5py.File(h5path, "r") as f:
        X = f["layers/counts"] if ("layers" in f and "counts" in f["layers"]) else f["X"]
        indptr = X["indptr"][:]
        n = len(indptr) - 1
        dep = np.zeros(n, dtype=np.float64)
        for s in range(0, n, chunk):
            e = min(s + chunk, n)
            lo, hi = int(indptr[s]), int(indptr[e])
            dat = X["data"][lo:hi]
            r = np.repeat(np.arange(s, e), np.diff(indptr[s : e + 1]))
            np.add.at(dep, r, dat)
    return dep[keep_idx]


def pool_median(per_section: dict) -> float:
    """Per-unit median, then median across units: the 12-26 pooling, unchanged."""
    per_unit = []
    for _u, vals in per_section.items():
        v = [x for x in vals if np.isfinite(x)]
        if v:
            per_unit.append(float(np.median(v)))
    return float(np.median(per_unit)) if per_unit else np.nan
