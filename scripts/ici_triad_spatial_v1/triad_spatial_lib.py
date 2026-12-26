"""Core spatial proximity and 3-way triad primitives for ICI triad spatial validation.

Implements docs/ICI_TRIAD_SPATIAL_PROXIMITY_PREREG_20261226.md:
- Fixed radii (15, 30, 50 um) and spillover-free annulus (15-50 um, strictly 15 < d <= 50).
- Two exact permutation nulls with unconditional self-pairing exclusion (WS2 R3: pool_mask & ~a_mask):
  1. null_section: permute B marker-positive flag inside B's broad lineage across the section.
  2. null_tile200: permute B marker-positive flag strictly within each 200 x 200 um spatial tile,
     preserving 200 um local immune density and regional cytokine/ISG microdomains (P5-1 falsification).
- 3-way triadic co-occurrence: fraction of A cells with >=1 B1 AND >=1 B2 within scale, under both
  null_section and null_tile200.
- 200 um grid-level Spearman and partial Spearman controlling for tile-level Type-I ISG rate and
  total immune density (WS2 R1 grid-pairing null).
- G-43 matched random marker controls (gene-level q95 primary + gene x unit q95 strict).
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.spatial import cKDTree

MIN_CELLS_SECTION = 30
TILE_SIZE = 200.0


def tile_ids(xy: np.ndarray, size: float = TILE_SIZE) -> np.ndarray:
    gx = np.floor(xy[:, 0] / size).astype(np.int64)
    gy = np.floor(xy[:, 1] / size).astype(np.int64)
    # Offset to avoid negative bit-shift collisions
    gx -= gx.min() if len(gx) else 0
    gy -= gy.min() if len(gy) else 0
    return (gx << 32) | gy


def incidence(xy_a: np.ndarray, xy_pool: np.ndarray, r_max: float, r_min: float = 0.0) -> sp.csr_matrix:
    """Sparse boolean A x pool incidence matrix for r_min < d <= r_max (or d <= r_max when r_min == 0)."""
    n_a, n_p = len(xy_a), len(xy_pool)
    if n_a == 0 or n_p == 0:
        return sp.csr_matrix((n_a, n_p), dtype=np.int8)
    tree = cKDTree(xy_pool)
    nb_hi = tree.query_ball_point(xy_a, r_max)
    if r_min > 0.0:
        nb_lo = tree.query_ball_point(xy_a, r_min)
        rows = []
        for hi, lo in zip(nb_hi, nb_lo):
            if not hi:
                rows.append(np.zeros(0, dtype=np.int32))
            elif not lo:
                rows.append(np.asarray(hi, dtype=np.int32))
            else:
                lo_set = set(lo)
                rows.append(np.asarray([j for j in hi if j not in lo_set], dtype=np.int32))
        nb = rows
    else:
        nb = [np.asarray(v, dtype=np.int32) for v in nb_hi]
    lengths = np.fromiter((len(v) for v in nb), dtype=np.int64, count=n_a)
    ind = np.concatenate(nb) if lengths.sum() > 0 else np.zeros(0, dtype=np.int32)
    ptr = np.empty(n_a + 1, dtype=np.int64)
    ptr[0] = 0
    np.cumsum(lengths, out=ptr[1:])
    return sp.csr_matrix((np.ones(len(ind), dtype=np.int8), ind, ptr), shape=(n_a, n_p))


def make_perm_matrix_section(n_pool: int, k: int, nperm: int, rng: np.random.Generator) -> np.ndarray:
    """Binary (n_pool x nperm) matrix where each column has exactly k ones uniformly at random."""
    P = np.zeros((n_pool, nperm), dtype=np.int8)
    if k <= 0:
        return P
    if k >= n_pool:
        P[:] = 1
        return P
    for i in range(nperm):
        P[rng.choice(n_pool, k, replace=False), i] = 1
    return P


def make_perm_matrix_tile(
    pool_tiles: np.ndarray,
    in_pool_pos: np.ndarray,
    nperm: int,
    rng: np.random.Generator,
) -> np.ndarray:
    """Binary (n_pool x nperm) matrix permuting positive flags strictly within each spatial tile.

    Tiles with 0 or all positives remain fixed across permutations (exact conditional distribution).
    """
    n_pool = len(pool_tiles)
    P = np.zeros((n_pool, nperm), dtype=np.int8)
    if n_pool == 0:
        return P
    order = np.argsort(pool_tiles, kind="mergesort")
    sorted_t = pool_tiles[order]
    splits = np.flatnonzero(np.diff(sorted_t)) + 1
    groups = np.split(order, splits)
    pos_bool = np.asarray(in_pool_pos, dtype=bool)
    for g in groups:
        n_g = len(g)
        k_g = int(pos_bool[g].sum())
        if k_g == 0:
            continue
        if k_g == n_g:
            P[g, :] = 1
            continue
        # Vectorized within-tile random selection of k_g rows per permutation column
        u = rng.random((n_g, nperm))
        top_idx = np.argpartition(u, k_g - 1, axis=0)[:k_g, :]
        col_idx = np.broadcast_to(np.arange(nperm)[None, :], (k_g, nperm))
        P[g[top_idx], col_idx] = 1
    return P


def make_perm_matrix_section_active(
    n_pool: int,
    k: int,
    active_cols: np.ndarray,
    nperm: int,
    rng: np.random.Generator,
) -> np.ndarray:
    """Exact vectorized binary (len(active_cols) x nperm) permutation matrix on active columns.

    Sampling k of n_pool uniformly without replacement induces an exact Hypergeometric(m_act, n_pool-m_act, k)
    count h_i in active_cols, followed by a uniform size-h_i subset of active_cols per permutation i.
    """
    m_act = len(active_cols)
    P = np.zeros((m_act, nperm), dtype=np.int8)
    if m_act == 0 or k <= 0:
        return P
    if k >= n_pool:
        P[:] = 1
        return P
    n_inact = n_pool - m_act
    if m_act == 1:
        P[0, :] = (rng.random(nperm) < (k / n_pool)).astype(np.int8)
        return P
    if n_inact == 0:
        counts = np.full(nperm, k, dtype=np.int64)
    else:
        counts = rng.hypergeometric(m_act, n_inact, k, size=nperm)
    cmax = int(counts.max())
    if cmax == 0:
        return P
    if int(counts.min()) == m_act:
        P[:] = 1
        return P
    order = np.argsort(rng.random((m_act, nperm)), axis=0)
    mask = np.arange(m_act)[:, None] < counts[None, :]
    r_i, c_i = np.nonzero(mask)
    P[order[r_i, c_i], c_i] = 1
    return P


def build_tile_groups(pool_tiles: np.ndarray) -> tuple[np.ndarray, list[np.ndarray]]:
    """Pre-group pool indices by tile_id once per (pool, section)."""
    if len(pool_tiles) == 0:
        return np.zeros(0, dtype=np.int64), []
    order = np.argsort(pool_tiles, kind="mergesort")
    sorted_t = pool_tiles[order]
    splits = np.flatnonzero(np.diff(sorted_t)) + 1
    groups = np.split(order, splits)
    tids = np.array([int(pool_tiles[g[0]]) for g in groups], dtype=np.int64)
    return tids, groups


def make_perm_matrix_tile_active(
    pool_tiles: np.ndarray,
    in_pool_pos: np.ndarray,
    active_cols: np.ndarray,
    nperm: int,
    rng: np.random.Generator,
    tile_groups_cache: tuple[np.ndarray, list[np.ndarray]] | None = None,
) -> np.ndarray:
    """Exact vectorized binary (len(active_cols) x nperm) within-tile permutation matrix on active columns."""
    m_act = len(active_cols)
    P = np.zeros((m_act, nperm), dtype=np.int8)
    if m_act == 0:
        return P
    n_pool = len(pool_tiles)
    act_loc = np.full(n_pool, -1, dtype=np.int32)
    act_loc[active_cols] = np.arange(m_act, dtype=np.int32)
    active_tile_set = set(np.unique(pool_tiles[active_cols]).tolist())

    if tile_groups_cache is None:
        tids, groups = build_tile_groups(pool_tiles)
    else:
        tids, groups = tile_groups_cache
    pos_bool = np.asarray(in_pool_pos, dtype=bool)
    for t_id, g in zip(tids, groups):
        if int(t_id) not in active_tile_set:
            continue
        n_g = len(g)
        k_g = int(pos_bool[g].sum())
        if k_g == 0:
            continue
        loc_g = act_loc[g]
        act_in_g = loc_g[loc_g >= 0]
        if k_g == n_g:
            P[act_in_g, :] = 1
            continue
        m_ag = len(act_in_g)
        if m_ag == 1:
            P[act_in_g[0], :] = (rng.random(nperm) < (k_g / n_g)).astype(np.int8)
            continue
        n_inact_g = n_g - m_ag
        if n_inact_g == 0:
            counts = np.full(nperm, k_g, dtype=np.int64)
        else:
            counts = rng.hypergeometric(m_ag, n_inact_g, k_g, size=nperm)
        if int(counts.max()) == 0:
            continue
        if int(counts.min()) == m_ag:
            P[act_in_g, :] = 1
            continue
        order = np.argsort(rng.random((m_ag, nperm)), axis=0)
        mask = np.arange(m_ag)[:, None] < counts[None, :]
        r_i, c_i = np.nonzero(mask)
        P[act_in_g[order[r_i, c_i]], c_i] = 1
    return P


def log2e(obs: float, nullmean: float) -> float:
    return float(np.log2(obs / nullmean)) if (obs > 0.0 and nullmean > 0.0) else np.nan


def perm_p(obs: float, null: np.ndarray) -> float:
    null = np.asarray(null, dtype=np.float64)
    null = null[np.isfinite(null)]
    if len(null) == 0 or not np.isfinite(obs):
        return np.nan
    return float((1 + np.sum(null >= obs)) / (len(null) + 1))


def _active_submatrix(M: sp.csr_matrix) -> tuple[sp.csr_matrix, np.ndarray]:
    col_nnz = np.bincount(M.indices, minlength=M.shape[1])
    active = np.flatnonzero(col_nnz > 0)
    if len(active) == M.shape[1]:
        return M, active
    return M[:, active].tocsr(), active


def prox_test(
    xy: np.ndarray,
    a_mask: np.ndarray,
    b_mask: np.ndarray,
    pool_mask: np.ndarray,
    r_max: float,
    nperm: int,
    rng: np.random.Generator,
    r_min: float = 0.0,
    mode: str = "section",
    tile_size: float = TILE_SIZE,
    min_cells: int = MIN_CELLS_SECTION,
    M_cache: sp.csr_matrix | None = None,
    active_cache: tuple[sp.csr_matrix, np.ndarray] | None = None,
    tile_cache: tuple[np.ndarray, tuple[np.ndarray, list[np.ndarray]]] | None = None,
) -> tuple[float, float, np.ndarray] | None:
    """Pairwise proximity test: fraction of A cells with >=1 B cell in (r_min, r_max].

    Always enforces pool_mask & ~a_mask (WS2 R3 self-pairing fix).
    mode in ("section", "tile200").
    """
    a_mask = np.asarray(a_mask, dtype=bool)
    pool_mask = np.asarray(pool_mask, dtype=bool) & ~a_mask
    b_mask = np.asarray(b_mask, dtype=bool) & pool_mask
    n_a = int(a_mask.sum())
    pool = np.flatnonzero(pool_mask)
    k = int(b_mask.sum())
    if n_a < min_cells or k < min_cells or len(pool) <= k:
        return None
    if active_cache is not None:
        M_act, active = active_cache
    else:
        M = M_cache if M_cache is not None else incidence(xy[a_mask], xy[pool], r_max=r_max, r_min=r_min)
        M_act, active = _active_submatrix(M)
    v = b_mask[pool].astype(np.int8)
    if len(active) == 0:
        return 0.0, 0.0, np.zeros(nperm, dtype=np.float64)
    obs = float((M_act @ v[active] > 0).mean())
    if mode == "section":
        P = make_perm_matrix_section_active(len(pool), k, active, nperm, rng)
    elif mode == "tile200":
        if tile_cache is not None:
            pt, tg = tile_cache
        else:
            pt = tile_ids(xy[pool], size=tile_size)
            tg = build_tile_groups(pt)
        P = make_perm_matrix_tile_active(pt, v, active, nperm, rng, tile_groups_cache=tg)
    else:
        raise ValueError(f"Unknown mode: {mode}")
    null = np.asarray((M_act @ P > 0).mean(axis=0), dtype=np.float64).ravel()
    return obs, float(null.mean()), null


def triad_test(
    xy: np.ndarray,
    a_mask: np.ndarray,
    b1_mask: np.ndarray,
    pool1_mask: np.ndarray,
    b2_mask: np.ndarray,
    pool2_mask: np.ndarray,
    r_max: float,
    nperm: int,
    rng: np.random.Generator,
    r_min: float = 0.0,
    mode: str = "section",
    tile_size: float = TILE_SIZE,
    min_cells: int = MIN_CELLS_SECTION,
    M1_cache: sp.csr_matrix | None = None,
    M2_cache: sp.csr_matrix | None = None,
    active1_cache: tuple[sp.csr_matrix, np.ndarray] | None = None,
    active2_cache: tuple[sp.csr_matrix, np.ndarray] | None = None,
    tile1_cache: tuple[np.ndarray, tuple[np.ndarray, list[np.ndarray]]] | None = None,
    tile2_cache: tuple[np.ndarray, tuple[np.ndarray, list[np.ndarray]]] | None = None,
) -> tuple[float, float, np.ndarray] | None:
    """3-way triad test: fraction of A cells with >=1 B1 AND >=1 B2 within (r_min, r_max]."""
    a_mask = np.asarray(a_mask, dtype=bool)
    pool1_mask = np.asarray(pool1_mask, dtype=bool) & ~a_mask
    pool2_mask = np.asarray(pool2_mask, dtype=bool) & ~a_mask
    b1_mask = np.asarray(b1_mask, dtype=bool) & pool1_mask
    b2_mask = np.asarray(b2_mask, dtype=bool) & pool2_mask
    n_a = int(a_mask.sum())
    pool1 = np.flatnonzero(pool1_mask)
    pool2 = np.flatnonzero(pool2_mask)
    k1, k2 = int(b1_mask.sum()), int(b2_mask.sum())
    if n_a < min_cells or k1 < min_cells or k2 < min_cells or len(pool1) <= k1 or len(pool2) <= k2:
        return None
    if active1_cache is not None:
        M1_act, act1 = active1_cache
    else:
        M1 = M1_cache if M1_cache is not None else incidence(xy[a_mask], xy[pool1], r_max=r_max, r_min=r_min)
        M1_act, act1 = _active_submatrix(M1)
    if active2_cache is not None:
        M2_act, act2 = active2_cache
    else:
        M2 = M2_cache if M2_cache is not None else incidence(xy[a_mask], xy[pool2], r_max=r_max, r_min=r_min)
        M2_act, act2 = _active_submatrix(M2)
    v1 = b1_mask[pool1].astype(np.int8)
    v2 = b2_mask[pool2].astype(np.int8)
    if len(act1) == 0 or len(act2) == 0:
        return 0.0, 0.0, np.zeros(nperm, dtype=np.float64)
    obs = float(((M1_act @ v1[act1] > 0) & (M2_act @ v2[act2] > 0)).mean())
    if mode == "section":
        P1 = make_perm_matrix_section_active(len(pool1), k1, act1, nperm, rng)
        P2 = make_perm_matrix_section_active(len(pool2), k2, act2, nperm, rng)
    elif mode == "tile200":
        if tile1_cache is not None:
            pt1, tg1 = tile1_cache
        else:
            pt1 = tile_ids(xy[pool1], size=tile_size)
            tg1 = build_tile_groups(pt1)
        if tile2_cache is not None:
            pt2, tg2 = tile2_cache
        else:
            pt2 = tile_ids(xy[pool2], size=tile_size)
            tg2 = build_tile_groups(pt2)
        P1 = make_perm_matrix_tile_active(pt1, v1, act1, nperm, rng, tile_groups_cache=tg1)
        P2 = make_perm_matrix_tile_active(pt2, v2, act2, nperm, rng, tile_groups_cache=tg2)
    else:
        raise ValueError(f"Unknown mode: {mode}")
    null = np.asarray(((M1_act @ P1 > 0) & (M2_act @ P2 > 0)).mean(axis=0), dtype=np.float64).ravel()
    return obs, float(null.mean()), null


def pick_matched_controls(
    cpos_pool: np.ndarray,
    cgenes: np.ndarray,
    target_frac: float,
    exclude: set[str],
    n_ctrl: int = 30,
) -> tuple[np.ndarray, np.ndarray]:
    """Select n_ctrl random genes matching target_frac positivity inside the B pool (G-43)."""
    frac = cpos_pool.mean(axis=0)
    ok = np.flatnonzero((frac > 0.001) & (frac < 0.99) & ~np.isin(cgenes, list(exclude)))
    if len(ok) == 0:
        return np.zeros(0, dtype=int), frac
    sel = ok[np.argsort(np.abs(frac[ok] - target_frac))[:n_ctrl]]
    return sel, frac


def control_q95(ctrl_df: pd.DataFrame, value: str = "log2_enrich") -> tuple[float, float, int]:
    """Return (gene_level_q95, gene_x_unit_q95, n_genes) per G-43 & P3.5 correction 9."""
    if len(ctrl_df) == 0:
        return np.nan, np.nan, 0
    gu = ctrl_df.groupby(["gene", "unit"])[value].median().dropna()
    if len(gu) == 0:
        return np.nan, np.nan, 0
    g = gu.groupby("gene").median()
    return float(np.quantile(g.values, 0.95)), float(np.quantile(gu.values, 0.95)), int(len(g))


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
    """Rank-based partial correlation between a and b adjusting for covariate matrix Z."""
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


def grid_regional_test(
    xy: np.ndarray,
    pool_a: np.ndarray,
    flag_a: np.ndarray,
    pool_b: np.ndarray,
    flag_b: np.ndarray,
    isg_pool: np.ndarray,
    isg_flag: np.ndarray,
    immune_mask: np.ndarray,
    nperm: int,
    rng: np.random.Generator,
    size: float = TILE_SIZE,
    min_cells_grid: int = 20,
    min_lin: int = 5,
    min_grids: int = 5,
) -> dict | None:
    """200 um grid-level raw and ISG/density-adjusted Spearman correlation (WS2 R1 grid-pairing null)."""
    g = tile_ids(xy, size=size)
    ra, rb, risg, dimm = [], [], [], []
    for k in np.unique(g):
        m = g == k
        n_m = int(m.sum())
        if n_m < min_cells_grid:
            continue
        ma = m & pool_a
        mb = m & pool_b
        mi = m & isg_pool
        if ma.sum() < min_lin or mb.sum() < min_lin or mi.sum() < min_lin:
            continue
        ra.append(float(flag_a[ma].mean()))
        rb.append(float(flag_b[mb].mean()))
        risg.append(float(isg_flag[mi].mean()))
        dimm.append(float(immune_mask[m].mean()))
    if len(ra) < min_grids:
        return None
    ra_arr, rb_arr = np.asarray(ra), np.asarray(rb)
    Z = np.column_stack([np.asarray(risg), np.asarray(dimm)])
    obs_raw = spearman(ra_arr, rb_arr)
    obs_part = partial_spearman(ra_arr, rb_arr, Z)
    if not np.isfinite(obs_raw):
        return None
    # R1 grid-pairing permutation for raw; residual-preserving permutation for partial
    null_raw = np.array([spearman(ra_arr, rng.permutation(rb_arr)) for _ in range(nperm)], dtype=np.float64)
    # Freedman-Lane style: regress rb_arr on Z in rank space, permute residuals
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
        for i in range(nperm):
            y_star = yhat_b + rng.permutation(eb)
            bs, _, _, _ = np.linalg.lstsq(X, y_star, rcond=None)
            es = y_star - X @ bs
            ss = es.std()
            if ss > 1e-12:
                null_part[i] = float(((ea - ea.mean()) * (es - es.mean())).mean() / (sa * ss))
    return dict(
        grids=int(len(ra)),
        rho_raw=float(obs_raw),
        p_raw=perm_p(obs_raw, null_raw),
        null_raw=null_raw,
        rho_partial_isg_imm=float(obs_part) if np.isfinite(obs_part) else np.nan,
        p_partial=perm_p(obs_part, null_part) if np.isfinite(obs_part) else np.nan,
        null_partial=null_part,
    )


def maxt(obs_list: list[float], null_list: list[np.ndarray], labels: list[str]) -> pd.DataFrame:
    """Westfall-Young maxT one-sided family-wise correction over a family of pooled tests."""
    if not obs_list:
        return pd.DataFrame(columns=["test", "pooled_obs", "p_unadj", "maxT_p", "family_null_q95"])
    obs = np.asarray(obs_list, dtype=np.float64)
    null_mat = np.vstack(null_list)  # (n_tests, nperm)
    max_null = np.nanmax(null_mat, axis=0)
    q95 = float(np.nanquantile(max_null, 0.95))
    rows = []
    for lab, o, nl in zip(labels, obs, null_mat):
        rows.append(
            dict(
                test=lab,
                pooled_obs=float(o),
                p_unadj=perm_p(o, nl),
                maxT_p=perm_p(o, max_null),
                family_null_q95=q95,
            )
        )
    return pd.DataFrame(rows)
