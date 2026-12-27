#!/usr/bin/env python
"""Synthetic calibration for the B-cell aggregate proxy mask and its conditionings.

These are cases 6 and 7 of the frozen test list (prereg section 7), which cover section 4
and were deferred when the earlier runs went ahead, plus checks on the pieces this run
adds.

  case 6 -> test_1, test_2  (the mask finds a planted aggregate and the tiers are nested)
  case 7 -> test_3, test_4  (an association confined to aggregates dies under exclusion;
                             one spread everywhere survives it)
  pieces -> test_5 (subsetting keeps every array aligned and refuses fewer than five tiles)
            test_6 (the third covariate enters Z and changes the partial correlation)
            test_7 (the cell-level stratum id is built from tiles, with no cell dropped)
            test_8 (a partitioned permutation really is confined to its stratum)
"""
from __future__ import annotations

import os
import unittest

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np

import grid_g43_lib as L
import tls_proxy_lib as T


def fake_frames(n_tiles=60, per_tile=40, seed=0):
    """A section of n_tiles tiles laid out in a square, each with per_tile cells."""
    rng = np.random.default_rng(seed)
    side = int(np.ceil(np.sqrt(n_tiles)))
    idx_all, idx_a, idx_b, gi, gj = [], [], [], [], []
    k = 0
    for t in range(n_tiles):
        w = np.arange(k, k + per_tile)
        k += per_tile
        idx_all.append(w)
        idx_a.append(w[:12])
        idx_b.append(w[12:24])
        gi.append(t // side)
        gj.append(t % side)
    return dict(
        idx_all=idx_all, idx_a=idx_a, idx_b=idx_b,
        Z=rng.random((n_tiles, 2)),
        gi=np.asarray(gi), gj=np.asarray(gj),
        n_cells=np.asarray([per_tile] * n_tiles),
        cell_pos=np.repeat(np.arange(n_tiles), per_tile),
        n_grids=n_tiles,
    ), k


class TestTlsProxy(unittest.TestCase):
    def test_1_mask_finds_a_planted_aggregate(self):
        """prereg 7.6: tiles seeded with many B cells are the ones the mask marks.

        per_tile is 60 here because a 200 um tile has to hold at least 45 B cells to be
        marked at all, so a 40-cell tile could never qualify however many of its cells are
        B. That is a property of the frozen threshold, not of the code.
        """
        fr, ncells = fake_frames(per_tile=60)
        b = np.zeros(ncells, dtype=bool)
        planted = [3, 11, 25]
        for t in planted:
            b[fr["idx_all"][t][:50]] = True  # 50 B cells, over the frozen 45 threshold
        cnt, frac = T.tile_b_counts(fr["idx_all"], b, fr["n_cells"])
        flags = T.bagg_flags(cnt, frac)
        self.assertEqual(sorted(np.flatnonzero(flags["b45"]).tolist()), planted)
        self.assertEqual(int(cnt[planted[0]]), 50)

    def test_2_tiers_are_nested(self):
        """A tile over the 100 threshold is over 45, and one over 45 is over 20."""
        rng = np.random.default_rng(1)
        cnt = rng.integers(0, 200, size=80)
        frac = cnt / 200
        f = T.bagg_flags(cnt, frac)
        self.assertTrue((f["b100"] <= f["b45"]).all())
        self.assertTrue((f["b45"] <= f["b20"]).all())
        self.assertAlmostEqual(float(f["q75"].mean()), 0.25, delta=0.06)

    def test_3_aggregate_confined_association_dies_under_exclusion(self):
        """prereg 7.7: if the only coupling lives inside aggregate tiles, dropping those
        tiles should take the correlation with it."""
        fr, ncells = fake_frames(n_tiles=80, per_tile=60, seed=2)
        rng = np.random.default_rng(3)
        b = np.zeros(ncells, dtype=bool)
        agg = np.zeros(80, dtype=bool)
        agg[:24] = True
        fa = np.zeros(ncells, dtype=bool)
        fb = np.zeros(ncells, dtype=bool)
        for t in range(80):
            if agg[t]:
                b[fr["idx_all"][t][:50]] = True
                fa[fr["idx_a"][t][:12]] = True   # both ends at ceiling, together
                fb[fr["idx_b"][t][:12]] = True
            else:
                fa[fr["idx_a"][t][: rng.integers(0, 5)]] = True
                fb[fr["idx_b"][t][: rng.integers(0, 5)]] = True
        cnt, frac = T.tile_b_counts(fr["idx_all"], b, fr["n_cells"])
        flags = T.bagg_flags(cnt, frac)
        full = L.spearman(L.rates(fr["idx_a"], fa), L.rates(fr["idx_b"], fb))
        sub = T.subset_frames(fr, ~flags["b45"])
        kept = L.spearman(L.rates(sub["idx_a"], fa), L.rates(sub["idx_b"], fb))
        self.assertGreater(full, 0.4)
        self.assertLess(kept, 0.2)

    def test_4_ubiquitous_association_survives_exclusion(self):
        """prereg 7.7, the other arm: coupling spread over every tile is still there after
        the aggregate tiles are dropped."""
        fr, ncells = fake_frames(n_tiles=80, per_tile=60, seed=4)
        rng = np.random.default_rng(5)
        b = np.zeros(ncells, dtype=bool)
        for t in range(0, 80, 7):
            b[fr["idx_all"][t][:50]] = True
        fa = np.zeros(ncells, dtype=bool)
        fb = np.zeros(ncells, dtype=bool)
        for t in range(80):
            lv = rng.integers(0, 11)
            fa[fr["idx_a"][t][:lv]] = True
            fb[fr["idx_b"][t][:lv]] = True
        cnt, frac = T.tile_b_counts(fr["idx_all"], b, fr["n_cells"])
        flags = T.bagg_flags(cnt, frac)
        full = L.spearman(L.rates(fr["idx_a"], fa), L.rates(fr["idx_b"], fb))
        sub = T.subset_frames(fr, ~flags["b45"])
        kept = L.spearman(L.rates(sub["idx_a"], fa), L.rates(sub["idx_b"], fb))
        self.assertGreater(full, 0.8)
        self.assertGreater(kept, 0.6)

    def test_5_subsetting_stays_aligned_and_refuses_tiny_sets(self):
        fr, _ = fake_frames(n_tiles=30, seed=6)
        keep = np.zeros(30, dtype=bool)
        keep[[2, 5, 9, 14, 20, 27]] = True
        sub = T.subset_frames(fr, keep)
        self.assertEqual(sub["n_grids"], 6)
        self.assertEqual(len(sub["idx_a"]), 6)
        self.assertEqual(sub["Z"].shape, (6, 2))
        self.assertTrue((sub["gi"] == fr["gi"][keep]).all())
        self.assertTrue((sub["gj"] == fr["gj"][keep]).all())
        tiny = np.zeros(30, dtype=bool)
        tiny[[1, 2, 3, 4]] = True
        self.assertIsNone(T.subset_frames(fr, tiny))

    def test_6_third_covariate_enters_Z_and_changes_the_partial(self):
        fr, _ = fake_frames(n_tiles=40, seed=7)
        rng = np.random.default_rng(8)
        a = rng.random(40)
        extra = a + 0.05 * rng.random(40)     # a confounder almost equal to the A end
        b = extra + 0.05 * rng.random(40)
        before = L.partial_spearman(a, b, fr["Z"])
        fr2 = T.add_covariate(fr, extra)
        self.assertEqual(fr2["Z"].shape, (40, 3))
        self.assertEqual(fr["Z"].shape, (40, 2))   # the original is not mutated
        after = L.partial_spearman(a, b, fr2["Z"])
        self.assertGreater(before, 0.8)
        self.assertLess(abs(after), 0.5)

    def test_7_cell_stratum_ids_cover_every_cell(self):
        fr, ncells = fake_frames(n_tiles=20, per_tile=30, seed=9)
        bagg = np.zeros(20, dtype=bool)
        bagg[[1, 4, 17]] = True
        s = T.partition_ids(fr["cell_pos"], bagg)
        self.assertEqual(len(s), ncells)
        self.assertEqual(set(np.unique(s).tolist()), {0, 1})
        self.assertEqual(int((s == 1).sum()), 3 * 30)
        # a cell in no eligible tile keeps its own stratum rather than being folded in
        cp = fr["cell_pos"].copy()
        cp[:10] = -1
        s2 = T.partition_ids(cp, bagg)
        self.assertEqual(int((s2 == -1).sum()), 10)

    def test_8_partitioned_permutation_stays_inside_its_stratum(self):
        """The permutation must not move a marker-positive label across the mask boundary;
        that is the whole point of the context restriction."""
        import triad_spatial_lib as V1

        strata = np.array([0] * 60 + [1] * 40, dtype=np.int64)
        v = np.zeros(100, dtype=np.int8)
        v[:12] = 1            # 12 positives, all on the "outside" side
        v[60:66] = 1          # 6 positives on the "inside" side
        groups = V1.build_tile_groups(strata)
        P = V1.make_perm_matrix_tile_active(
            strata, v, np.arange(100), 200, np.random.default_rng(0), tile_groups_cache=groups
        )
        Pd = np.asarray(P.todense()) if hasattr(P, "todense") else np.asarray(P)
        self.assertEqual(Pd.shape[0], 100)
        out_counts = Pd[:60].sum(axis=0)
        in_counts = Pd[60:].sum(axis=0)
        self.assertTrue((out_counts == 12).all())
        self.assertTrue((in_counts == 6).all())


if __name__ == "__main__":
    unittest.main(verbosity=2)
