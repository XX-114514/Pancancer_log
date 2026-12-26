#!/usr/bin/env python
"""Synthetic calibration for the autocorrelation-preserving grid nulls.

These are cases 1-4 of the frozen test list (prereg section 7), which cover section 3 and
were deferred when only the baseline ran, plus two checks on the diagnostics.

  case 1 -> test_1, test_2  (false-positive rate: on two INDEPENDENT autocorrelated fields
                             the free-reshuffle null fires far too often; scheme T does not)
  case 2 -> test_3          (toroidal shift preserves each field's own autocorrelation)
  case 3 -> test_4          (a real planted association is still detected, i.e. the new
                             null costs power but does not destroy it)
  case 4 -> test_5, test_6  (superblock permutation keeps blocks intact and refuses a
                             lattice with fewer than three of them)
  diagnostics -> test_7, test_8 (Moran's I near zero on noise and high on a smooth field;
                                 n_eff below n when autocorrelated and near n when not)
"""
from __future__ import annotations

import os
import unittest

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np

import grid_autocorr_lib as A
import grid_g43_lib as L


def smooth_field(I, J, rng, scale=3.0):
    """A spatially autocorrelated field: white noise smoothed with a Gaussian kernel."""
    z = rng.normal(size=(I, J))
    x = np.arange(-6, 7)
    k = np.exp(-(x ** 2) / (2 * scale ** 2))
    k /= k.sum()
    # np.convolve "same" returns max(len(v), len(k)) elements, so trim back to the
    # lattice size; otherwise a lattice narrower than the kernel silently grows.
    sm = lambda v: np.convolve(v, k, mode="same")[: len(v)]
    out = np.apply_along_axis(sm, 0, z)
    out = np.apply_along_axis(sm, 1, out)
    return (out - out.mean()) / out.std()


def full_lattice(I, J):
    r, c = np.meshgrid(np.arange(I), np.arange(J), indexing="ij")
    return r.ravel(), c.ravel(), (I, J)


class TestAutocorrNulls(unittest.TestCase):
    def test_1_free_reshuffle_is_anticonservative(self):
        """prereg 7.1: two independent autocorrelated fields, free re-pairing null.

        This is the 12-26 and 12-27 scheme. It should reject far more than 5% of the time,
        which is the whole reason section 3 exists.
        """
        rng = np.random.default_rng(0)
        rows, cols, shape = full_lattice(14, 14)
        hits = 0
        reps = 60
        for s in range(reps):
            a = smooth_field(*shape, np.random.default_rng(1000 + s)).ravel()
            b = smooth_field(*shape, np.random.default_rng(5000 + s)).ravel()
            obs = L.spearman(a, b)
            null = np.array([L.spearman(a, rng.permutation(b)) for _ in range(200)])
            if L.perm_p(obs, null) < 0.05:
                hits += 1
        self.assertGreater(hits / reps, 0.20)

    def test_2_toroidal_null_is_calibrated(self):
        """prereg 7.1: the same independent fields under scheme T reject near the nominal
        rate. Tested one-sided at 0.05 with a loose upper bound for 60 replicates."""
        rows, cols, shape = full_lattice(14, 14)
        hits = 0
        reps = 60
        for s in range(reps):
            a = smooth_field(*shape, np.random.default_rng(1000 + s)).ravel()
            b = smooth_field(*shape, np.random.default_rng(5000 + s)).ravel()
            obs = L.spearman(a, b)
            null, k, note = A.autocorr_null(
                rows, cols, shape, a, b, "T", 1000, np.random.default_rng(s), True
            )
            self.assertEqual(note, "uniform_shift_draws")
            self.assertEqual(k, 1000)
            if L.perm_p(obs, null) < 0.05:
                hits += 1
        self.assertLess(hits / reps, 0.20)

    def test_3_shift_preserves_each_fields_autocorrelation_up_to_the_seam(self):
        """prereg 7.2, with the limitation it exposes.

        A toroidal shift moves the field rigidly, so its interior autocorrelation is
        untouched. But a tissue section is not periodic: wrapping joins the left edge to
        the right, which creates adjacencies that were not there. Moran's I is therefore
        preserved only up to that seam, and the discrepancy shrinks as the lattice grows.
        Both facts are asserted here and the limitation is carried into the run record.
        """
        def gap(side):
            rows, cols, shape = full_lattice(side, side)
            b = smooth_field(*shape, np.random.default_rng(3)).ravel()
            i0 = A.morans_i(rows, cols, b)
            field = np.full(shape, np.nan)
            field[rows, cols] = b
            shifted = np.roll(np.roll(field, side // 3, axis=0), side // 4, axis=1)[rows, cols]
            return abs(A.morans_i(rows, cols, shifted) - i0), i0

        g12, i12 = gap(12)
        g40, i40 = gap(40)
        self.assertGreater(i12, 0.5)
        self.assertLess(g12, 0.12)
        self.assertLess(g40, g12)
        self.assertLess(g40, 0.03)

    def test_4_planted_association_survives_the_new_null(self):
        """prereg 7.3: when the two fields really are coupled, scheme T still detects it."""
        rows, cols, shape = full_lattice(14, 14)
        lat = smooth_field(*shape, np.random.default_rng(7)).ravel()
        a = lat + 0.3 * np.random.default_rng(8).normal(size=len(lat))
        b = lat + 0.3 * np.random.default_rng(9).normal(size=len(lat))
        obs = L.spearman(a, b)
        null, k, _ = A.autocorr_null(rows, cols, shape, a, b, "T", 1000, np.random.default_rng(1), True)
        self.assertGreater(obs, 0.5)
        self.assertLess(L.perm_p(obs, null), 0.01)

    def test_5_superblocks_move_as_units(self):
        """prereg 7.4: after a block permutation every 3x3 block of the original field is
        still present intact somewhere on the lattice."""
        rows, cols, shape = full_lattice(9, 9)
        b = np.arange(81, dtype=float)
        field = np.full(shape, np.nan)
        field[rows, cols] = b
        ok, moved = A.superblock_permutation(rows, cols, shape, field, np.random.default_rng(2))
        got = moved.reshape(9, 9)
        orig = {
            tuple(field[3 * i : 3 * i + 3, 3 * j : 3 * j + 3].ravel())
            for i in range(3)
            for j in range(3)
        }
        new = {
            tuple(got[3 * i : 3 * i + 3, 3 * j : 3 * j + 3].ravel())
            for i in range(3)
            for j in range(3)
        }
        self.assertEqual(orig, new)

    def test_6_too_few_superblocks_is_refused_not_faked(self):
        """prereg 7.4: a lattice that cannot hold three superblocks returns no null rather
        than a degenerate one."""
        rows, cols, shape = full_lattice(3, 3)
        b = np.arange(9, dtype=float)
        null, k, note = A.autocorr_null(
            rows, cols, shape, b, b, "B", 100, np.random.default_rng(0), True
        )
        self.assertEqual(k, 0)
        self.assertEqual(note, "too_few_superblocks")

    def test_7_morans_i_separates_noise_from_structure(self):
        rows, cols, shape = full_lattice(14, 14)
        noise = np.random.default_rng(4).normal(size=196)
        smooth = smooth_field(*shape, np.random.default_rng(5)).ravel()
        self.assertLess(abs(A.morans_i(rows, cols, noise)), 0.2)
        self.assertGreater(A.morans_i(rows, cols, smooth), 0.5)

    def test_8_n_eff_below_n_when_autocorrelated(self):
        rows, cols, shape = full_lattice(14, 14)
        n = 196
        a_s = smooth_field(*shape, np.random.default_rng(6)).ravel()
        b_s = smooth_field(*shape, np.random.default_rng(7)).ravel()
        self.assertLess(A.n_eff_clifford(rows, cols, a_s, b_s), 0.5 * n)
        a_n = np.random.default_rng(8).normal(size=n)
        b_n = np.random.default_rng(9).normal(size=n)
        self.assertGreater(A.n_eff_clifford(rows, cols, a_n, b_n), 0.5 * n)

    def test_9_spearman_fast_matches_the_baseline_implementation(self):
        rng = np.random.default_rng(11)
        for _ in range(5):
            a = rng.integers(0, 5, size=60).astype(float) / 4
            b = rng.integers(0, 5, size=60).astype(float) / 4
            self.assertAlmostEqual(A.spearman_fast(a, b), L.spearman(a, b), places=12)


    def test_10_null_length_is_fixed_across_lattices(self):
        """Regression: the first real run died pooling sections whose nulls had different
        lengths, because the shift set was exhausted on small lattices and sampled on large
        ones. Every section must now return exactly nperm draws, usable or not, so the
        unit-level pooling can stack them."""
        lens = []
        for side in (6, 9, 23):
            rows, cols, shape = full_lattice(side, side)
            a = smooth_field(*shape, np.random.default_rng(1)).ravel()
            b = smooth_field(*shape, np.random.default_rng(2)).ravel()
            for scheme in ("T", "B"):
                null, k, _ = A.autocorr_null(
                    rows, cols, shape, a, b, scheme, 250, np.random.default_rng(0), True
                )
                if k:
                    lens.append(len(null))
        self.assertTrue(lens)
        self.assertEqual(set(lens), {250})

    def test_11_pooling_tolerates_nan_draws(self):
        bu = {
            "U1": [(0.2, np.array([0.0, np.nan, 1.0])), (0.4, np.array([0.0, 0.0, 1.0]))],
            "U2": [(0.6, np.array([1.0, 1.0, np.nan]))],
        }
        obs, null = A.pool_obs_null_nan(bu)
        self.assertAlmostEqual(obs, 0.45, places=12)
        self.assertEqual(len(null), 3)
        self.assertTrue(np.isfinite(null).all())


if __name__ == "__main__":
    unittest.main(verbosity=2)
