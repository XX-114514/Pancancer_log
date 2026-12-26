"""Grid-level G-43 matched random marker baseline for the 200 um regional readout.

Implements docs/ICI_TRIAD_SPATIAL_SCALE_REANALYSIS_PREREG_20261227.md section 2
(with revision R1). The 12-26 run computed the 200 um grid correlations with no
matched-gene control arm at all, while the 30 um side ran thirty genes across
every radius and both nulls. G-43 requires that baseline before any colocalization
claim, so this module adds it for the grid scale without touching the 12-26 outputs.

Design constraints:
- The grid construction, inclusion thresholds and permutation scheme are byte-for-byte
  the same code path for candidates and controls (prereg R1-T2). The only thing that
  changes between them is the B-end binary flag.
- The permutation is unchanged from the 12-26 run: free re-pairing of grid values
  within one (unit, section) block for the raw correlation, Freedman-Lane residual
  permutation for the partial correlation. Spatial autocorrelation is deliberately
  NOT addressed here -- that is prereg section 3, which this run does not cover.
  The audit's finding on that point stands and is restated in the run record.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

TILE_SIZE = 200.0
MIN_CELLS_GRID = 20
MIN_LIN = 5
MIN_GRIDS = 5


def tile_ids(xy: np.ndarray, size: float = TILE_SIZE) -> np.ndarray:
    """Identical to triad_spatial_lib.tile_ids (v1), copied so the v2 run is self-contained."""
    gx = np.floor(xy[:, 0] / size).astype(np.int64)
    gy = np.floor(xy[:, 1] / size).astype(np.int64)
    gx -= gx.min() if len(gx) else 0
    gy -= gy.min() if len(gy) else 0
    return (gx << 32) | gy


def perm_p(obs: float, null: np.ndarray) -> float:
    """Identical to triad_spatial_lib.perm_p (v1). One-sided, (1 + #{null >= obs}) / (n + 1)."""
    null = np.asarray(null, dtype=np.float64)
    null = null[np.isfinite(null)]
    if len(null) == 0 or not np.isfinite(obs):
        return np.nan
    return float((1 + np.sum(null >= obs)) / (len(null) + 1))


def spearman(a: np.ndarray, b: np.ndarray) -> float:
    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    if len(a) < 3:
        return np.nan
    ra = pd.Series(a).rank().to_numpy()
    rb = pd.Series(b).rank().to_numpy()
    sa, sb = ra.std(), rb.std()
    if sa == 0 or sb == 0:
        return np.nan
    return float(((ra - ra.mean()) * (rb - rb.mean())).mean() / (sa * sb))


def partial_spearman(a: np.ndarray, b: np.ndarray, Z: np.ndarray) -> float:
    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    Z = np.asarray(Z, dtype=np.float64)
    if Z.ndim == 1:
        Z = Z[:, None]
    n = len(a)
    if n <= Z.shape[1] + 2:
        return np.nan
    ra = pd.Series(a).rank().to_numpy()
    rb = pd.Series(b).rank().to_numpy()
    rZ = np.column_stack([pd.Series(Z[:, j]).rank().to_numpy() for j in range(Z.shape[1])])
    X = np.column_stack([np.ones(n), rZ])
    ba, _, _, _ = np.linalg.lstsq(X, ra, rcond=None)
    bb, _, _, _ = np.linalg.lstsq(X, rb, rcond=None)
    ea, eb = ra - X @ ba, rb - X @ bb
    sa, sb = ea.std(), eb.std()
    if sa < 1e-12 or sb < 1e-12:
        return np.nan
    return float(((ea - ea.mean()) * (eb - eb.mean())).mean() / (sa * sb))


def grid_frames(
    xy: np.ndarray,
    pool_a: np.ndarray,
    pool_b: np.ndarray,
    isg_pool: np.ndarray,
    isg_flag: np.ndarray,
    immune_mask: np.ndarray,
    size: float = TILE_SIZE,
    min_cells_grid: int = MIN_CELLS_GRID,
    min_lin: int = MIN_LIN,
) -> dict | None:
    """Build the eligible-grid index once per (A pool, B pool) pair.

    Returns the per-grid boolean masks for A and B members plus the covariate columns,
    so that the candidate flag and all thirty control-gene flags are scored on exactly
    the same grids (prereg R1-T2). Eligibility does not look at any marker flag, so it
    is identical for the candidate and for every control gene.
    """
    g = tile_ids(xy, size=size)
    idx_a, idx_b, risg, dimm = [], [], [], []
    for k in np.unique(g):
        m = g == k
        if int(m.sum()) < min_cells_grid:
            continue
        ma = m & pool_a
        mb = m & pool_b
        mi = m & isg_pool
        if ma.sum() < min_lin or mb.sum() < min_lin or mi.sum() < min_lin:
            continue
        idx_a.append(np.flatnonzero(ma))
        idx_b.append(np.flatnonzero(mb))
        risg.append(float(isg_flag[mi].mean()))
        dimm.append(float(immune_mask[m].mean()))
    if len(idx_a) < MIN_GRIDS:
        return None
    return dict(
        idx_a=idx_a,
        idx_b=idx_b,
        Z=np.column_stack([np.asarray(risg), np.asarray(dimm)]),
        n_grids=len(idx_a),
    )


def rates(idx: list[np.ndarray], flag: np.ndarray) -> np.ndarray:
    return np.asarray([float(flag[i].mean()) for i in idx], dtype=np.float64)


def grid_test_from_frames(
    frames: dict,
    flag_a: np.ndarray,
    flag_b: np.ndarray,
    nperm: int,
    rng: np.random.Generator,
) -> dict | None:
    """Raw and ISG/density-adjusted Spearman with the 12-26 permutation scheme.

    Numerically equivalent to triad_spatial_lib.grid_regional_test for the same inputs;
    the only change is that the eligible-grid index is passed in rather than rebuilt,
    so candidate and control share it exactly.
    """
    ra_arr = rates(frames["idx_a"], flag_a)
    rb_arr = rates(frames["idx_b"], flag_b)
    Z = frames["Z"]
    obs_raw = spearman(ra_arr, rb_arr)
    obs_part = partial_spearman(ra_arr, rb_arr, Z)
    if not np.isfinite(obs_raw):
        return None
    null_raw = np.array(
        [spearman(ra_arr, rng.permutation(rb_arr)) for _ in range(nperm)], dtype=np.float64
    )
    n = len(ra_arr)
    rZ = np.column_stack([pd.Series(Z[:, j]).rank().to_numpy() for j in range(Z.shape[1])])
    X = np.column_stack([np.ones(n), rZ])
    rb_rank = pd.Series(rb_arr).rank().to_numpy()
    ra_rank = pd.Series(ra_arr).rank().to_numpy()
    ba, _, _, _ = np.linalg.lstsq(X, ra_rank, rcond=None)
    bb, _, _, _ = np.linalg.lstsq(X, rb_rank, rcond=None)
    ea = ra_rank - X @ ba
    eb = rb_rank - X @ bb
    yhat_b = X @ bb
    sa = ea.std()
    null_part = np.full(nperm, np.nan, dtype=np.float64)
    if sa > 1e-12 and eb.std() > 1e-12:
        ea_c = ea - ea.mean()
        for i in range(nperm):
            y_star = yhat_b + rng.permutation(eb)
            bs, _, _, _ = np.linalg.lstsq(X, y_star, rcond=None)
            es = y_star - X @ bs
            ss = es.std()
            if ss > 1e-12:
                null_part[i] = float((ea_c * (es - es.mean())).mean() / (sa * ss))
    return dict(
        grids=int(n),
        rho_raw=float(obs_raw),
        p_raw=perm_p(obs_raw, null_raw),
        null_raw=null_raw,
        rho_partial=float(obs_part) if np.isfinite(obs_part) else np.nan,
        p_partial=perm_p(obs_part, null_part) if np.isfinite(obs_part) else np.nan,
        null_partial=null_part,
    )


def pick_matched_controls(
    cpos_pool: np.ndarray,
    cgenes: np.ndarray,
    target_frac: float,
    exclude: set,
    n_ctrl: int = 30,
) -> tuple[np.ndarray, np.ndarray]:
    """Identical to triad_spatial_lib.pick_matched_controls (v1)."""
    frac = cpos_pool.mean(axis=0)
    ok = np.flatnonzero((frac > 0.001) & (frac < 0.99) & ~np.isin(cgenes, list(exclude)))
    if len(ok) == 0:
        return np.zeros(0, dtype=int), frac
    sel = ok[np.argsort(np.abs(frac[ok] - target_frac))[:n_ctrl]]
    return sel, frac


def control_q95(ctrl_df: pd.DataFrame, value: str) -> tuple[float, float, int]:
    """(gene_level_q95, gene_x_unit_q95, n_genes) per G-43 and the P3.5 correction 9.

    Gene level: median over units per gene, then the 95th percentile over genes.
    Strict level: the 95th percentile over all (gene, unit) medians.
    """
    if len(ctrl_df) == 0:
        return np.nan, np.nan, 0
    gu = ctrl_df.groupby(["gene", "unit"])[value].median().dropna()
    if len(gu) == 0:
        return np.nan, np.nan, 0
    g = gu.groupby("gene").median()
    return float(np.quantile(g.values, 0.95)), float(np.quantile(gu.values, 0.95)), int(len(g))


def pool_obs_null(by_unit: dict) -> tuple[float, np.ndarray]:
    """Unit-level pooling, identical to the 12-26 scheme.

    Per unit: median over its sections, element-wise for the null. Then median over units.
    """
    u_obs = np.array([np.median([o for o, _ in v]) for v in by_unit.values()], dtype=np.float64)
    u_null = np.vstack(
        [np.median(np.vstack([nl for _, nl in v]), axis=0) for v in by_unit.values()]
    )
    return float(np.median(u_obs)), np.median(u_null, axis=0)


def maxt(obs_list: list, null_list: list, labels: list) -> pd.DataFrame:
    """Westfall-Young one-sided maxT, identical to triad_spatial_lib.maxt (v1)."""
    if not obs_list:
        return pd.DataFrame(columns=["test", "pooled_obs", "p_unadj", "maxT_p", "family_null_q95"])
    obs = np.asarray(obs_list, dtype=np.float64)
    null_mat = np.vstack(null_list)
    max_null = np.nanmax(null_mat, axis=0)
    q95 = float(np.nanquantile(max_null, 0.95))
    return pd.DataFrame(
        [
            dict(
                test=lab,
                pooled_obs=float(o),
                p_unadj=perm_p(o, nl),
                maxT_p=perm_p(o, max_null),
                family_null_q95=q95,
            )
            for lab, o, nl in zip(labels, obs, null_mat)
        ]
    )
