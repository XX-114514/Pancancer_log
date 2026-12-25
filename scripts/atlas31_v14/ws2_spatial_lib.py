"""Shared machinery for WS2, per docs/ATLAS31_V14_WS2_SPATIAL_PANPAIRS_PREREG_20261224.md.

Holds the cell loading, broad-lineage mapping, marker positivity, grid assignment, the proximity
statistic and the permutation helpers that both tracks use. Permutation units follow the prereg
after revision R1: grid-level statistics permute at the grid level, cell-level proximity statistics
permute the positive flag within section/stratum and within broad lineage.
"""
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.spatial import cKDTree

MIN_TX = 40                 # same as S0
MIN_CELLS_SECTION = 30      # a subgroup below this does not enter a section's test
MIN_CELLS_GRID = 50         # a grid below this is dropped
MIN_CELLS_STRATUM = 100     # a stratum below this is dropped
RADII = (15.0, 30.0, 50.0, 80.0)
R_MAIN = 30.0
GRID_MAIN, GRID_SENS = 200.0, (100.0, 300.0)
N_CTRL = 30
MIN_LEVEL_SHARE = 0.05   # an occupied stratifier level must hold at least this share of cells
NPERM, NPERM_CTRL, NPERM_GRAD = 1000, 200, 9999

# S0 fine classes -> broad lineage. Classes absent or not_measurable on a panel are dropped by
# usable_broad() so each panel's membership is explicit in the receipt.
BROAD = {
    "Mono_Mac": ("Mye_Mono", "Mye_Mac_MARCO", "Myeloid_other"),
    "CD8T": ("CD8T_Temra", "CD8T_Tex"),
    "CD4T": ("CD4T_CXCL13", "CD4T_Treg"),
    "EC": ("EC_arterial", "EC_venous", "EC_tip", "EC_lymphatic", "Endothelial_other"),
    "Fib": ("Str_CAF_matrix", "Str_CAF_inflam", "Str_Fib_PI16", "Stromal_other"),
    "Str_CAF_matrix": ("Str_CAF_matrix",),
    "Malignant": ("Malignant",),
    "Epi": ("Malignant", "Epithelial_nonmalignant"),
}
LINEAGE_CONTROLS = ("B_naive", "Str_Pericyte")

# per-panel programme gene sets; only genes present in the panel are used and the set is recorded
ISG_TYPE1 = ("IFIT1", "IFIT2", "IFIT3", "MX1", "RSAD2", "OAS1")
ISG_TYPE2 = ("CXCL9", "CXCL10", "CXCL11", "GBP1", "IDO1")
ISG_DESCRIPTIVE = ("STAT1",)            # shared by both axes, never in a verdict set
IFN_LIGANDS = ("IFNG", "IFNB1", "IFNL1")
PROLIF = ("MKI67", "TOP2A", "MCM2")
HYPO_MYE = {"xenium": (("SLC2A1", "BNIP3"), ("SLC2A1",)),
            "cosmx": (("HILPDA", "SPP1"), ("SPP1", "SLC2A1"))}
HYPO_FIB = {"xenium": (("CA9",), ("CA9", "FAP")),
            "cosmx": (("SLC2A1",), ("HILPDA",))}
HYPO_CORE = ("LDHA", "PGK1", "NDRG1", "ADM")      # never CA9/HILPDA/SPP1 (self-confirmation)
VESSEL = ("PECAM1", "CDH5")
EPI_GATE = ("EPCAM",)
KERATIN = ("KRT8", "KRT18", "KRT19")
ALL_TARGETS = tuple(sorted(set(ISG_TYPE1 + ISG_TYPE2 + ISG_DESCRIPTIVE + IFN_LIGANDS + PROLIF
                               + HYPO_CORE + VESSEL + EPI_GATE + KERATIN
                               + ("SLC2A1", "BNIP3", "HILPDA", "SPP1", "CA9", "FAP", "COL11A1"))))

HYPO_NB = 50.0        # radius of the malignant neighbourhood the independent hypoxia score is read over
DIST_BINS = (0.0, 20.0, 50.0, 100.0, 200.0, np.inf)


def usable_broad(name, usable):
    """members of a broad lineage that this panel's S0 gate calls usable"""
    return [c for c in BROAD[name] if c in usable]


def load_cells(annot_dir, usable):
    """the annotator's per-cell table, low-depth cells and cells without coordinates dropped.

    The 2026-12-09 TNBC tier-B table predates the generic annotator and carries no `section`
    column. TNBC has one section per patient (44 patients, 44 sections, identical keys, Stage 0),
    so the patient key is the section key there; the fallback is recorded in the receipt."""
    m = pd.read_pickle(f"{annot_dir}/cells_pred_PRIVATE.pkl")
    if "section" not in m.columns:
        m = m.assign(section=m.patient, section_from_patient=True)
    keep = (m.pred != "low_depth") & m.x.notna() & m.y.notna()
    row = np.flatnonzero(keep.to_numpy())
    m = m[keep].reset_index(drop=True)
    # Spatial unit = one patient's tissue inside one section. CRC CosMx multiplexes 2-4 donors per
    # section (one donor spans up to 4 sections), so looping over sections alone both mislabels the
    # unit and mixes donors in one permutation pool. Blocking is a no-op where a section holds one
    # patient, which is every other panel in this round.
    m["block"] = m.section.astype(str) + "|" + m.patient.astype(str)
    m["broad"] = ""
    for b in ("Mono_Mac", "CD8T", "CD4T", "EC", "Fib"):
        mem = usable_broad(b, usable)
        if mem:
            m.loc[m.pred.isin(mem) & (m.broad == ""), "broad"] = b
    return m, row


def read_positivity(h5ad, genes, rows=None, chunk=100_000):
    """per-cell positivity for named genes, read from the FULL var (not the S0 shared subset, which
    omits e.g. the TNBC add-on keratins). Returns (bool matrix, genes found)."""
    import h5py
    with h5py.File(h5ad, "r") as f:
        v = f["var"]
        allg = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in v[v.attrs["_index"]][:]])
        found = [g for g in genes if g in set(allg)]
        col = pd.Index(allg).get_indexer(found)
        X = f["layers/counts"] if ("layers" in f and "counts" in f["layers"]) else f["X"]
        indptr = X["indptr"][:]
        n = len(indptr) - 1
        want = np.zeros(len(allg), bool); want[col] = True
        col_of = -np.ones(len(allg), int); col_of[col] = np.arange(len(found))
        pos = np.zeros((n, len(found)), bool)
        for s in range(0, n, chunk):
            e = min(s + chunk, n)
            lo, hi = indptr[s], indptr[e]
            idx = X["indices"][lo:hi]; dat = X["data"][lo:hi]
            r = np.repeat(np.arange(s, e), np.diff(indptr[s:e + 1]))
            k = want[idx] & (dat > 0)
            pos[r[k], col_of[idx[k]]] = True
    if rows is not None:
        pos = pos[rows]
    return pos, found


def combo(pos, found, genes, how="and"):
    """boolean marker from a gene combination; None when any gene is off-panel"""
    if any(g not in found for g in genes):
        return None
    j = [found.index(g) for g in genes]
    return pos[:, j].all(1) if how == "and" else pos[:, j].any(1)


def programme_score(pos, found, genes, k=2):
    """programme positivity = at least k of the panel's measurable member genes"""
    j = [found.index(g) for g in genes if g in found]
    if not j:
        return None, []
    return pos[:, j].sum(1) >= k, [g for g in genes if g in found]


def grid_id(x, y, size):
    return (np.floor(x / size).astype(np.int64) << 32) + np.floor(y / size).astype(np.int64)


def incidence(xy_a, xy_pool, r):
    """sparse boolean A x pool 'within r' matrix (same construction as spatial_prox.py)"""
    nb = cKDTree(xy_pool).query_ball_point(xy_a, r)
    ind = np.concatenate([np.asarray(v, int) for v in nb]) if len(nb) else np.zeros(0, int)
    ptr = np.concatenate([[0], np.cumsum([len(v) for v in nb])])
    return sp.csr_matrix((np.ones(len(ind), np.int8), ind, ptr), shape=(len(xy_a), len(xy_pool)))


def prox_test(xy, a_mask, b_mask, pool_mask, r, nperm, rng, min_cells=MIN_CELLS_SECTION):
    """fraction of A cells with >=1 B cell within r, and the within-pool permutation null.
    The permuted unit is the positive flag inside the B pool: this matches the cell-level
    statistic (prereg R1 keeps this unchanged).

    A cells are removed from the B pool first. Without this the null lets a permuted B land on
    the A cell itself at distance 0, while the observed data never can when A and B are disjoint
    subsets of one pool, which biases the enrichment downward by 0.15-0.24 log2 (measured on
    synthetic null sections, 2026-12-24). P3.5 never hit it because its A group always sat in a
    different broad lineage from its pool; the stratified and lineage-control paths here can
    overlap, so the guard is unconditional.
    """
    pool_mask = pool_mask & ~a_mask
    b_mask = b_mask & pool_mask
    pool = np.flatnonzero(pool_mask)
    k = int(b_mask.sum())
    if a_mask.sum() < min_cells or k < min_cells or len(pool) <= k:
        return None
    M = incidence(xy[a_mask], xy[pool], r)
    v = np.zeros(len(pool), np.int8); v[np.flatnonzero(b_mask[pool])] = 1
    obs = float((M @ v > 0).mean())
    P = np.zeros((len(pool), nperm), np.int8)
    for i in range(nperm):
        P[rng.choice(len(pool), k, replace=False), i] = 1
    null = np.asarray((M @ P > 0).mean(0)).ravel()
    return obs, float(null.mean()), null


def log2e(obs, nullmean):
    return float(np.log2(obs / nullmean)) if obs > 0 and nullmean > 0 else np.nan


def spearman(a, b):
    """Spearman rho on 1-D arrays, average ranks, nan when either side is constant"""
    a, b = np.asarray(a, float), np.asarray(b, float)
    if len(a) < 3:
        return np.nan
    ra, rb = pd.Series(a).rank().to_numpy(), pd.Series(b).rank().to_numpy()
    sa, sb = ra.std(), rb.std()
    if sa == 0 or sb == 0:
        return np.nan
    return float(((ra - ra.mean()) * (rb - rb.mean())).mean() / (sa * sb))


def grid_pairing_null(ra, rb, nperm, rng):
    """R1 null for the grid-level cross-lineage correlation: keep one side's grid order, permute
    the other side's grids inside the section. Breaks the grid-to-grid pairing and keeps both
    marginal distributions."""
    return np.array([spearman(ra, rng.permutation(rb)) for _ in range(nperm)])


def label_shuffle_null(flag, group, nperm, rng):
    """R1 null for the ligand test: permute the grid-level high/low label across grids, keeping
    each grid's cell count and the section-wide positive rate. `group` indexes cells to grids."""
    gids, inv = np.unique(group, return_inverse=True)
    npos = np.bincount(inv, weights=flag.astype(float), minlength=len(gids))
    ncell = np.bincount(inv, minlength=len(gids)).astype(float)
    out = np.empty(nperm)
    for i in range(nperm):
        hi = rng.permutation(len(gids)) < max(1, len(gids) // 4)
        a, b = npos[hi].sum(), ncell[hi].sum()
        c, d = npos[~hi].sum(), ncell[~hi].sum()
        out[i] = (a / b if b else np.nan) - (c / d if d else np.nan)
    return out


def bin_shuffle_null(flag, bins, nperm, rng):
    """R1 null for the gradient test: reassign cells to distance bins inside section and lineage,
    keeping each bin's cell count and the lineage's section-wide positive rate."""
    order = np.arange(len(bins))
    out = np.empty(nperm)
    for i in range(nperm):
        b = bins[rng.permutation(order)]
        out[i] = bin_trend(flag, b)
    return out


def bin_trend(flag, bins):
    """Spearman between bin index and that bin's positive rate"""
    u = np.unique(bins)
    if len(u) < 3:
        return np.nan
    rate = np.array([flag[bins == k].mean() for k in u])
    return spearman(u.astype(float), rate)


def perm_p(obs, null):
    """one-sided permutation p with its floor made explicit (G-19: report p < 1/(nboot+1))"""
    null = np.asarray(null, float)
    null = null[np.isfinite(null)]
    if not len(null) or not np.isfinite(obs):
        return np.nan
    return float((1 + (null >= obs).sum()) / (len(null) + 1))


def control_genes(cpos, cgenes, pool_mask, target, n=N_CTRL, exclude=()):
    """matched random markers: genes whose positive fraction inside the SAME broad lineage is
    closest to the candidate marker's. G-43 requires this baseline at every radius."""
    frac = cpos[pool_mask].mean(0)
    ok = np.flatnonzero((frac > 0.001) & (frac < 0.9)
                        & ~np.isin(cgenes, list(exclude) + list(ALL_TARGETS)))
    if not len(ok):
        return np.zeros(0, int), frac
    sel = ok[np.argsort(np.abs(frac[ok] - target))[:n]]
    return sel, frac


def aggregate(df, value="log2_enrich", unit="unit"):
    """block values -> per-unit median (the prereg's aggregation order)"""
    return df.groupby(unit)[value].median().dropna()


def control_q95(ctrl, value="log2_enrich"):
    """(gene-level q95, (gene x unit)-level q95, n genes). The gene level is the main criterion;
    P3.5 correction 9 requires both to be reported."""
    if not len(ctrl):
        return np.nan, np.nan, 0
    gu = ctrl.groupby(["gene", "unit"])[value].median().dropna()
    if not len(gu):
        return np.nan, np.nan, 0
    g = gu.groupby("gene").median()
    return (float(np.quantile(g, .95)), float(np.quantile(gu, .95)), int(len(g)))


# ---------------------------------------------------------------- track-level core computations

def grid_decompose(x, y, broad, flag_a, flag_b, lin_a, lin_b, size, nperm, rng,
                   min_cells=MIN_CELLS_GRID, min_lin=10):
    """Prereg 3.1 component 2: within one block, the grid-level correlation between the two
    lineages' programme-positive rates. Null is the R1 grid-pairing permutation.
    Returns None when fewer than 3 grids carry enough cells of both lineages."""
    g = grid_id(x, y, size)
    ia, ib = broad == lin_a, broad == lin_b
    ra, rb, keep = [], [], []
    for k in np.unique(g):
        m = g == k
        if m.sum() < min_cells:
            continue
        na, nb = (m & ia).sum(), (m & ib).sum()
        if na < min_lin or nb < min_lin:
            continue
        ra.append(flag_a[m & ia].mean()); rb.append(flag_b[m & ib].mean()); keep.append(k)
    if len(keep) < 3:
        return None
    ra, rb = np.array(ra), np.array(rb)
    obs = spearman(ra, rb)
    if not np.isfinite(obs):
        return None
    null = grid_pairing_null(ra, rb, nperm, rng)
    return dict(grids=len(keep), rho=obs, null_mean=float(np.nanmean(null)),
                p=perm_p(obs, null), nperm=nperm, null=null)


def vessel_distance(xy, vessel_mask):
    """distance from every cell to the nearest vessel-positive endothelial cell"""
    if vessel_mask.sum() == 0:
        return np.full(len(xy), np.nan)
    d, _ = cKDTree(xy[vessel_mask]).query(xy, k=1)
    return d


def bin_index(d, edges=DIST_BINS):
    b = np.digitize(d, np.asarray(edges[1:-1], float))
    return np.where(np.isfinite(d), b, -1)


def gradient_step1(flag, bins, lin_mask, nperm, rng):
    """Prereg 4.1: does this lineage's hypoxia-proxy positive rate rise along the gradient?
    Statistic is the bin-index/rate Spearman; null is the R1 within-section within-lineage
    reassignment of cells to bins."""
    f, b = flag[lin_mask], bins[lin_mask]
    ok = b >= 0
    f, b = f[ok], b[ok]
    if len(f) < MIN_CELLS_SECTION or len(np.unique(b)) < 3:
        return None
    obs = bin_trend(f, b)
    if not np.isfinite(obs):
        return None
    null = bin_shuffle_null(f, b, nperm, rng)
    return dict(cells=int(len(f)), bins=int(len(np.unique(b))), rho=obs,
                p=perm_p(obs, null), nperm=nperm, null=null)



def gradient_controls(cpos, cgenes, sel, lin_mask, bins, nperm, rng):
    """Prereg 4.1 requires BOTH sides to beat the matched random gene baseline, not merely to rise.
    The first version computed matched genes for the proximity statistic only, so the step 1
    criterion as written could not be evaluated at all (found 2026-12-26). Here each matched gene
    is carried through the SAME gradient statistic, within the same lineage."""
    out = []
    for gi in sel:
        r = gradient_step1(cpos[:, gi], bins, lin_mask, nperm, rng)
        if r is None:
            continue
        out.append(dict(gene=str(cgenes[gi]), cells=r["cells"], bins=r["bins"], rho=r["rho"]))
    return out

# Prereg revision R2: the stratification ladder. The full 4-way design can be numerically empty
# (5 distance bins x 3 compartments x 3 density x 3 hypoxia = up to 135 strata, each needing
# MIN_CELLS_STRATUM cells and MIN_CELLS_SECTION cells on both sides), which a synthetic smoke run
# showed produces no testable stratum at all. The rung is chosen by CELL COUNTS ONLY, never by any
# effect size, and the rung actually used is reported for every test.
STRATA_LADDER = ("L0_full", "L1_no_density", "L2_hypo_median", "L3_coarse_distance",
                 "L4_compartment_only")


def coarse_bins(bins):
    """5 distance bins -> 3 (0-50 / 50-200 / >200 um), keeping -1 as dropped"""
    out = np.where(bins < 0, -1, np.where(bins <= 1, 0, np.where(bins <= 3, 1, 2)))
    return out


def median_split(t):
    """tertile index -> 2 levels, keeping -1 as dropped"""
    return np.where(t < 0, -1, (t >= 1).astype(int))


def strata_rung(rung, bins, compartment, density, hypo):
    """build the stratum code for one rung of the R2 ladder"""
    zero = np.zeros(len(bins), int)
    if rung == "L0_full":
        return strata_codes(bins, compartment, density, hypo)
    if rung == "L1_no_density":
        return strata_codes(bins, compartment, zero, hypo)
    if rung == "L2_hypo_median":
        return strata_codes(bins, compartment, zero, median_split(hypo))
    if rung == "L3_coarse_distance":
        return strata_codes(coarse_bins(bins), compartment, zero, median_split(hypo))
    if rung == "L4_compartment_only":
        return strata_codes(zero, compartment, zero, zero)
    raise ValueError(rung)


def testable_strata(codes, a_mask, b_mask, pool_mask,
                    min_stratum=MIN_CELLS_STRATUM, min_cells=MIN_CELLS_SECTION):
    """how many strata could actually run the proximity test; counts only, no geometry"""
    n = 0
    for c in np.unique(codes):
        if c < 0:
            continue
        m = codes == c
        if m.sum() < min_stratum:
            continue
        pool = pool_mask & m & ~a_mask
        if (a_mask & m).sum() >= min_cells and (b_mask & pool).sum() >= min_cells:
            n += 1
    return n


def choose_rung(bins, compartment, density, hypo, a_mask, b_mask, pool_mask, need=3):
    """first ladder rung giving >= `need` testable strata; returns (rung, codes, n_testable)"""
    last = None
    for rung in STRATA_LADDER:
        codes = strata_rung(rung, bins, compartment, density, hypo)
        n = testable_strata(codes, a_mask, b_mask, pool_mask)
        last = (rung, codes, n)
        if n >= need:
            return rung, codes, n
    return last


def strata_codes(bins, compartment, density, hypo):
    """Prereg 4.2 stratification: vessel-distance bin x tumour/stroma x density tertile x
    independent-hypoxia tertile. -1 in any component drops the cell."""
    parts = [np.asarray(p) for p in (bins, compartment, density, hypo)]
    bad = np.zeros(len(parts[0]), bool)
    for p in parts:
        bad |= (p < 0)
    code = np.zeros(len(parts[0]), np.int64)
    for p in parts:
        code = code * 100 + np.maximum(p, 0)
    return np.where(bad, -1, code)


def local_hypoxia(xy, mal_mask, core_flag, radius=HYPO_NB):
    """Prereg 4.1/4.2: the independent, non-circular hypoxia read-out is the SURROUNDING MALIGNANT
    cells' core-gene score (LDHA/PGK1/NDRG1/ADM, never CA9/HILPDA/SPP1) - a neighbourhood mean, not
    the cell's own flag. Both steps must read the same variable: step 2 is only a conditional test
    if it strata on the very gradient step 1 tests. The first version of ws2_spatial_hypo.py used
    this mean in step 1 but each cell's OWN binary core flag in step 2 (found 2026-12-25), which
    conditioned on the wrong variable and could not form tertiles from a 0/1 value.

    Returns nan for cells with no malignant neighbour, and nan everywhere when malignant cells are
    too few to define the gradient at all."""
    xy = np.asarray(xy, float)
    mal_mask = np.asarray(mal_mask, bool)
    if core_flag is None or mal_mask.sum() < MIN_CELLS_SECTION:
        return np.full(len(xy), np.nan)
    hc = np.asarray(core_flag, float)[mal_mask]
    nb = cKDTree(xy[mal_mask]).query_ball_point(xy, radius)
    return np.array([hc[v].mean() if len(v) else np.nan for v in nb])


def hypoxia_strata(local):
    """tertiles of local_hypoxia for the R2 ladder, degraded to a single constant level (not -1)
    when the gradient cannot be cut, so the remaining factors still stratify instead of every cell
    being dropped. Count-based only - never keyed on any effect size (G-11)."""
    t = tertile(np.asarray(local, float))
    if n_levels(t) >= 2:
        return t, int(n_levels(t))
    return np.zeros(len(t), int), 0


def tertile(v, want=3):
    """Tie-aware quantile grouping, -1 for nan. A heavily tied variable (for example the mean of a
    0/1 hypoxia flag over a cell's malignant neighbours, which piles up at 0) cannot be cut with
    np.digitize on quantile edges: when an edge equals the minimum every cell lands above it and
    the bottom group comes back empty (observed on synthetic data, 2026-12-24).

    Instead group the UNIQUE values by their cumulative share so equal values always stay together,
    then relabel the occupied groups to consecutive levels from 0. Returns -1 everywhere when fewer
    than two groups can be filled. Read n_levels() off the result and report it."""
    v = np.asarray(v, float)
    ok = np.isfinite(v)
    out = np.full(len(v), -1)
    if ok.sum() < 3:
        return out
    vals, counts = np.unique(v[ok], return_counts=True)
    if len(vals) < 2:
        return out
    total = counts.sum()
    below = (np.cumsum(counts) - counts) / total   # share strictly below each unique value
    for k in range(want, 1, -1):
        # a unique value joins the group its lower share edge falls in; ties are never split.
        # Using the lower edge keeps a large bottom mass (e.g. 80% zeros) in the bottom group
        # instead of pushing every cell into the top one.
        grp = np.minimum((below * k).astype(int), k - 1)
        grp = np.maximum.accumulate(grp)
        occupied, where = np.unique(grp, return_inverse=True)
        if len(occupied) < 2:
            continue
        filled = np.bincount(where, weights=counts, minlength=len(occupied)) / total
        if filled.min() < MIN_LEVEL_SHARE:        # a level holding almost nothing is not a stratum
            continue
        out[ok] = where[np.searchsorted(vals, v[ok])]
        return out
    return out


def n_levels(t):
    """how many occupied levels a stratifier actually produced (-1 excluded)"""
    return int(len(np.unique(t[t >= 0])))


def stratified_step2(xy, a_mask, b_mask, pool_mask, codes, r, nperm, rng,
                     min_stratum=MIN_CELLS_STRATUM):
    """Prereg 4.2: repeat the cell-level proximity test inside each stratum, permuting the
    positive flag within that stratum only, then pool strata by their cell weight."""
    rows, w, obs_l, null_l = [], [], [], []
    for c in np.unique(codes):
        if c < 0:
            continue
        m = codes == c
        if m.sum() < min_stratum:
            continue
        idx = np.flatnonzero(m)
        res = prox_test(xy[idx], a_mask[idx], b_mask[idx], pool_mask[idx], r, nperm, rng)
        if res is None:
            continue
        o, nm, null = res
        e = log2e(o, nm)
        if not np.isfinite(e):
            continue
        rows.append(dict(stratum=int(c), cells=int(m.sum()), obs=o, null_mean=nm, log2_enrich=e))
        w.append(int(a_mask[idx].sum()))
        obs_l.append(e)
        with np.errstate(divide="ignore", invalid="ignore"):
            null_l.append(np.log2(np.maximum(null, 1e-9) / nm))
    if not rows:
        return None
    w = np.asarray(w, float); w /= w.sum()
    pooled = float(np.sum(w * np.asarray(obs_l)))
    pooled_null = (w[:, None] * np.vstack(null_l)).sum(0)
    return dict(strata=len(rows), pooled_log2_enrich=pooled, p=perm_p(pooled, pooled_null),
                nperm=nperm, rows=rows, null=pooled_null)


def radius_controls(xy, a_mask, pool_mask, cpos, cgenes, sel, radii, nperm, rng, unit, block):
    """G-43 at EVERY radius: repeat the main test with each matched random marker. P3.5 only did
    this at 30 um, which left its 15 um observation incomparable."""
    out = []
    for gi in sel:
        b = pool_mask & cpos[:, gi]
        for r in radii:
            res = prox_test(xy, a_mask, b, pool_mask, r, nperm, rng)
            if res is None:
                continue
            o, nm, _ = res
            out.append(dict(gene=str(cgenes[gi]), radius=float(r), block=block, unit=unit,
                            obs=o, null_mean=nm, log2_enrich=log2e(o, nm)))
    return out


def stratified_radius_controls(xy, a_mask, pool_mask, cpos, cgenes, sel, codes, radii, nperm, rng,
                               unit, block, min_stratum=MIN_CELLS_STRATUM):
    """G-43 for Track 2B. The candidate there is stratified_step2, so the matched random markers
    must run through the SAME strata and the same pooling - the first version compared a stratified
    candidate against an unstratified control (found 2026-12-25), so the two were not comparable and
    the control percentile did not bound the candidate's own null."""
    out = []
    for gi in sel:
        b = pool_mask & cpos[:, gi]
        for r in radii:
            res = stratified_step2(xy, a_mask, b, pool_mask, codes, r, nperm, rng, min_stratum)
            if res is None:
                continue
            out.append(dict(gene=str(cgenes[gi]), radius=float(r), block=block, unit=unit,
                            strata=res["strata"], log2_enrich=res["pooled_log2_enrich"],
                            stratified=True))
    return out


def maxt(obs, null, labels):
    """family-wise maxT over aligned permutation indices. The family is one platform x one track
    (G-40: groups whose unit counts differ several-fold must not share a maxT)."""
    null = np.vstack(null)
    m = np.nanmax(null, axis=0)
    obs = np.asarray(obs, float)
    p = (1 + (m[None, :] >= obs[:, None]).sum(1)) / (null.shape[1] + 1)
    return pd.DataFrame(dict(test=labels, pooled_obs=obs, maxT_p=p,
                             family_null_q95=float(np.nanquantile(m, .95)),
                             family_nperm=int(null.shape[1])))


def read_random_positivity(h5ad, n, seed, rows=None, exclude=()):
    """positivity for a random gene subset, the pool the matched markers are drawn from"""
    import h5py
    with h5py.File(h5ad, "r") as f:
        v = f["var"]
        allg = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in v[v.attrs["_index"]][:]])
    bad = set(exclude) | set(ALL_TARGETS)
    cand = np.flatnonzero(~np.isin(allg, list(bad)))
    rng = np.random.default_rng(seed)
    pick = np.sort(rng.choice(cand, min(n, len(cand)), replace=False))
    return read_positivity(h5ad, list(allg[pick]), rows=rows)


def panel_platform(panel):
    return "cosmx" if "CosMx" in panel else "xenium"


def load_usable(s0, panel):
    labels = pd.read_csv(f"{s0}/gate/{panel}/final_labels.tsv", sep="\t")
    return set(labels.label[labels.status == "usable"]), labels


def summarise(sections, ctrl, radii=RADII, unit="unit"):
    """per-radius summary with both control aggregation levels (P3.5 correction 9)"""
    out = []
    for r in radii:
        g = sections[sections.radius == r]
        if not len(g):
            continue
        per = aggregate(g, unit=unit)
        c = ctrl[ctrl.radius == r] if len(ctrl) else ctrl
        q_gene, q_gene_unit, ng = control_q95(c)
        med = float(per.median()) if len(per) else np.nan
        out.append(dict(radius=float(r), blocks=int(len(g)), units=int(len(per)),
                        median_log2_enrich=med,
                        units_positive=int((per > 0).sum()),
                        frac_units_positive=float((per > 0).mean()) if len(per) else np.nan,
                        control_q95_gene=q_gene, control_q95_gene_unit=q_gene_unit,
                        control_genes=ng,
                        beats_control_gene=bool(med > q_gene) if np.isfinite(q_gene) and np.isfinite(med) else None,
                        beats_control_gene_unit=bool(med > q_gene_unit)
                        if np.isfinite(q_gene_unit) and np.isfinite(med) else None))
    return pd.DataFrame(out)
