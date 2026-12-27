"""B-cell aggregate proxy mask and the conditionings built on it.

Implements docs/ICI_TRIAD_SPATIAL_SCALE_REANALYSIS_PREREG_20261227.md section 4.

The mask is a B-cell aggregate proxy and nothing more. CCL21, LTB and ACKR1 are all absent
from the three Xenium Prime 5K panels, so a follicle or HEV definition cannot be built on
this platform and no TLS claim is made from it either way.

Thresholds are the ones frozen in the rules before any of this was computed: a 200 um tile
counts as an aggregate when it holds at least 45 cells with broad_label == "B", from
Barmpoutis et al. 2021 (PLoS ONE), who measured a minimum of 45 lymphocytes and a minimum
TLS area of 6,245 um2; a 200 um tile is 40,000 um2, so the threshold is deliberately on the
permissive side. Three further tiers (20, 100, and a within-section upper quartile of the
tile's B fraction) run alongside as sensitivity and do not replace the main one.
"""
from __future__ import annotations

import numpy as np

TIERS = ("b20", "b45", "b100", "q75")
MAIN_TIER = "b45"


def tile_b_counts(idx_all: list, b_mask: np.ndarray, n_cells_per_tile: np.ndarray):
    """Per-tile count of B cells and the tile's B fraction."""
    cnt = np.asarray([int(b_mask[i].sum()) for i in idx_all], dtype=np.int64)
    frac = cnt / np.maximum(n_cells_per_tile, 1)
    return cnt, frac


def bagg_flags(cnt: np.ndarray, frac: np.ndarray) -> dict:
    """The four frozen tiers, as boolean masks over the tiles of one section.

    q75 is the within-section upper quartile of the tile B fraction, so it marks a quarter
    of the tiles by construction; the absolute tiers mark whatever they mark. Which of them
    can actually discriminate is an empirical question answered in the run record, not here.
    """
    out = {
        "b20": cnt >= 20,
        "b45": cnt >= 45,
        "b100": cnt >= 100,
    }
    if len(frac) >= 4 and np.isfinite(frac).any():
        thr = float(np.quantile(frac, 0.75))
        out["q75"] = frac > thr if thr > 0 else (frac > 0)
    else:
        out["q75"] = np.zeros(len(frac), dtype=bool)
    return out


def subset_frames(frames: dict, keep: np.ndarray) -> dict | None:
    """Restrict an eligible-tile index to a subset of its tiles, keeping everything aligned."""
    k = np.flatnonzero(keep)
    if len(k) < 5:
        return None
    return dict(
        idx_a=[frames["idx_a"][i] for i in k],
        idx_b=[frames["idx_b"][i] for i in k],
        Z=frames["Z"][k],
        gi=frames["gi"][k],
        gj=frames["gj"][k],
        n_grids=len(k),
    )


def add_covariate(frames: dict, extra: np.ndarray) -> dict:
    """Third covariate for the covariate-conditioned readout (section 4.2 item 3)."""
    out = dict(frames)
    out["Z"] = np.column_stack([frames["Z"], np.asarray(extra, dtype=np.float64)])
    return out


def partition_ids(cell_tile_pos: np.ndarray, bagg_tile: np.ndarray) -> np.ndarray:
    """Stratum id per cell for the Kontextual-style partitioned permutation (section 4.3).

    Cells inside an aggregate tile get 1, cells outside get 0, and the permutation of the
    B-end marker label is then confined to a stratum rather than running over the whole
    lineage pool of the section. Cells whose tile is not in the eligible set get -1 and form
    their own stratum, so no cell is silently dropped or moved between contexts.
    """
    out = np.full(len(cell_tile_pos), -1, dtype=np.int64)
    ok = cell_tile_pos >= 0
    out[ok] = bagg_tile[cell_tile_pos[ok]].astype(np.int64)
    return out
