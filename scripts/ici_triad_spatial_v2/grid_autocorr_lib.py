"""Autocorrelation-preserving nulls for the 200 um grid readout.

Implements docs/ICI_TRIAD_SPATIAL_SCALE_REANALYSIS_PREREG_20261227.md section 3.

Why this exists: the 12-26 run and the 12-27 G-43 baseline both drew their grid-level
null by freely re-pairing tile values inside a section. Neighbouring 200 um tiles are
spatially autocorrelated, so that null is less dispersed than the true sampling
distribution and the p-values come out too small. The statistic is unaffected; only the
denominator is. Two nulls here keep each field's own spatial structure intact and break
only the pairing between them:

  scheme T (primary)  -- toroidal shift of the B field on the tile lattice.
  scheme B (reported alongside) -- permutation of whole 3x3 superblocks (600 um).

Moran's I and the Clifford-Richardson / Dutilleul effective sample size are computed as
descriptive diagnostics only. Per G-10 no p-value or interval is taken from them.
"""
from __future__ import annotations

import numpy as np


def rankdata(v: np.ndarray) -> np.ndarray:
    """Average ranks, matching pandas Series.rank() and so grid_g43_lib.spearman.

    Written out with numpy rather than pulled from scipy so this module adds no dependency
    to the run environment, and so ties -- which the per-tile positivity rates produce in
    quantity -- are handled the same way as in the 12-26 and 12-27 code.
    """
    v = np.asarray(v, dtype=np.float64)
    n = len(v)
    order = np.argsort(v, kind="mergesort")
    sv = v[order]
    r = np.empty(n, dtype=np.float64)
    i = 0
    while i < n:
        j = i + 1
        while j < n and sv[j] == sv[i]:
            j += 1
        r[order[i:j]] = 0.5 * (i + j + 1)
        i = j
    return r

MIN_OVERLAP = 5
MIN_SUPERBLOCKS = 3


def _corr(a: np.ndarray, b: np.ndarray) -> float:
    if len(a) < 3:
        return np.nan
    sa, sb = a.std(), b.std()
    if sa < 1e-12 or sb < 1e-12:
        return np.nan
    return float(((a - a.mean()) * (b - b.mean())).mean() / (sa * sb))


def spearman_fast(a: np.ndarray, b: np.ndarray) -> float:
    """Spearman with average ranks, matching grid_g43_lib.spearman to machine precision."""
    if len(a) < 3:
        return np.nan
    return _corr(rankdata(a), rankdata(b))


def lattice(gi: np.ndarray, gj: np.ndarray) -> tuple:
    """Place the eligible tiles on a dense rectangular lattice.

    Returns (rows, cols, shape, n). Ineligible lattice cells simply have no tile, and any
    shift that maps a tile onto one of them produces no pair -- "missing tiles do not
    participate", as the rules put it.
    """
    r = gi - gi.min()
    c = gj - gj.min()
    return r, c, (int(r.max()) + 1, int(c.max()) + 1), len(r)


def toroidal_shifts(shape: tuple, nperm: int, rng: np.random.Generator) -> list:
    """Exactly nperm shifts drawn uniformly from the non-zero shifts of the lattice.

    The rules say "(di, dj) drawn uniformly from all non-zero shifts, nperm = 1,000", so
    the count is fixed at nperm and small lattices draw with replacement. Fixing the count
    also keeps every section's null the same length, which the unit-level pooling needs.
    """
    I, J = shape
    total = I * J - 1
    if total <= 0:
        return []
    k = rng.integers(1, I * J, size=nperm)
    return [(int(x // J), int(x % J)) for x in k]


def _field(rows, cols, shape, vals):
    F = np.full(shape, np.nan, dtype=np.float64)
    F[rows, cols] = vals
    return F


def shifted_pairs(rows, cols, shape, a_vals, b_field, di, dj):
    """Pair each tile's A value with the B value rolled onto it; drop pairs with no source."""
    B = np.roll(np.roll(b_field, di, axis=0), dj, axis=1)
    b_at = B[rows, cols]
    ok = np.isfinite(b_at)
    return a_vals[ok], b_at[ok]


def superblock_permutation(rows, cols, shape, b_field, rng, size: int = 3):
    """Permute whole size x size blocks of the B field, keeping their interior intact."""
    I, J = shape
    nbi = -(-I // size)
    nbj = -(-J // size)
    nblocks = nbi * nbj
    if nblocks < MIN_SUPERBLOCKS:
        return None
    pad = np.full((nbi * size, nbj * size), np.nan, dtype=np.float64)
    pad[:I, :J] = b_field
    blocks = pad.reshape(nbi, size, nbj, size).transpose(0, 2, 1, 3).reshape(nblocks, size, size)
    order = rng.permutation(nblocks)
    out = (
        blocks[order]
        .reshape(nbi, nbj, size, size)
        .transpose(0, 2, 1, 3)
        .reshape(nbi * size, nbj * size)[:I, :J]
    )
    b_at = out[rows, cols]
    ok = np.isfinite(b_at)
    return ok, b_at


def n_superblocks(shape: tuple, size: int = 3) -> int:
    I, J = shape
    return (-(-I // size)) * (-(-J // size))


def autocorr_null(
    rows,
    cols,
    shape,
    a_vals: np.ndarray,
    b_vals: np.ndarray,
    scheme: str,
    nperm: int,
    rng: np.random.Generator,
    ranked: bool,
) -> tuple:
    """Null distribution of the correlation under scheme 'T' or 'B'.

    ranked=True  -> Spearman, re-ranked inside each overlap (the raw readout).
    ranked=False -> Pearson on values already residualised against Z (the partial readout).
    Returns (null array, n_draws, note).
    """
    b_field = _field(rows, cols, shape, b_vals)
    out = []
    if scheme == "T":
        shifts = toroidal_shifts(shape, nperm, rng)
        note = "uniform_shift_draws"
        for di, dj in shifts:
            av, bv = shifted_pairs(rows, cols, shape, a_vals, b_field, di, dj)
            if len(av) < MIN_OVERLAP:
                out.append(np.nan)
                continue
            out.append(spearman_fast(av, bv) if ranked else _corr(av, bv))
    elif scheme == "B":
        if n_superblocks(shape) < MIN_SUPERBLOCKS:
            return np.zeros(0), 0, "too_few_superblocks"
        note = "superblock_600um"
        for _ in range(nperm):
            got = superblock_permutation(rows, cols, shape, b_field, rng)
            if got is None:
                continue
            ok, b_at = got
            if int(ok.sum()) < MIN_OVERLAP:
                out.append(np.nan)
                continue
            av, bv = a_vals[ok], b_at[ok]
            out.append(spearman_fast(av, bv) if ranked else _corr(av, bv))
    else:
        raise ValueError(scheme)
    arr = np.asarray(out, dtype=np.float64)
    return arr, int(np.isfinite(arr).sum()), note


def morans_i(rows, cols, vals: np.ndarray) -> float:
    """Moran's I with first-order rook adjacency on the tile lattice."""
    n = len(vals)
    if n < 4:
        return np.nan
    v = np.asarray(vals, dtype=np.float64)
    z = v - v.mean()
    denom = float((z ** 2).sum())
    if denom < 1e-12:
        return np.nan
    pos = {(int(r), int(c)): k for k, (r, c) in enumerate(zip(rows, cols))}
    num, w = 0.0, 0
    for (r, c), k in pos.items():
        for dr, dc in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            m = pos.get((r + dr, c + dc))
            if m is not None:
                num += z[k] * z[m]
                w += 1
    if w == 0:
        return np.nan
    return float((n / w) * (num / denom))


def _lag_autocorr(rows, cols, vals: np.ndarray, max_lag: int) -> np.ndarray:
    """Empirical autocorrelation by integer Euclidean lag class on the lattice."""
    v = np.asarray(vals, dtype=np.float64)
    z = v - v.mean()
    s2 = float((z ** 2).mean())
    rho = np.zeros(max_lag + 1, dtype=np.float64)
    rho[0] = 1.0
    dr = rows[:, None] - rows[None, :]
    dc = cols[:, None] - cols[None, :]
    lag = np.rint(np.sqrt(dr.astype(float) ** 2 + dc.astype(float) ** 2)).astype(int)
    if s2 >= 1e-12:
        prod = np.outer(z, z)
        for d in range(1, max_lag + 1):
            m = lag == d
            if m.sum() >= 10:
                rho[d] = float(prod[m].mean() / s2)
    return rho, lag


def n_eff_clifford(rows, cols, a_vals: np.ndarray, b_vals: np.ndarray, max_lag: int = 12):
    """Effective sample size for correlating two autocorrelated fields.

    Clifford-Richardson (1989) / Dutilleul (1993): under the null the variance of the
    correlation is approximately tr(Ca Cb) / n^2, where Ca and Cb are each field's
    correlation matrix; equating that to the independent-case 1/(n-1) gives

        n_eff = 1 + n^2 / tr(Ca Cb).

    Ca and Cb are built from the empirical autocorrelation binned by integer Euclidean lag
    on the tile lattice, with lags beyond max_lag or with fewer than ten pairs set to zero.
    This is an approximation and it is descriptive only: per G-10 no p-value or interval is
    derived from it anywhere in this run.
    """
    n = len(a_vals)
    if n < 6:
        return np.nan
    ra, lag = _lag_autocorr(rows, cols, a_vals, max_lag)
    rb, _ = _lag_autocorr(rows, cols, b_vals, max_lag)
    lc = np.clip(lag, 0, max_lag)
    Ca = ra[lc]
    Cb = rb[lc]
    tr = float((Ca * Cb).sum())
    if tr <= 0:
        return np.nan
    return float(1.0 + (n ** 2) / tr)


def pool_obs_null_nan(by_unit: dict) -> tuple:
    """Unit-level pooling that tolerates NaN draws.

    Same scheme as grid_g43_lib.pool_obs_null -- median over a unit's sections, then median
    over units -- but nan-aware, because a shift that leaves too few overlapping tiles
    contributes no usable value for that section while the null still has to stay the same
    length across sections.
    """
    u_obs = np.array([np.median([o for o, _ in v]) for v in by_unit.values()], dtype=np.float64)
    u_null = np.vstack(
        [np.nanmedian(np.vstack([nl for _, nl in v]), axis=0) for v in by_unit.values()]
    )
    return float(np.median(u_obs)), np.nanmedian(u_null, axis=0)
