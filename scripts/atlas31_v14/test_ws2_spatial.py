"""Synthetic tests for the WS2 primitives, run before any real-data job (prereg 6).

Covers the three areas the plan names: the grid decomposition, the two-step gradient conditional
permutation, and the G-43 all-radius matched control. Each area gets a planted-effect case and a
null case, plus the regression test for revision R1 (a within-grid permutation is degenerate).
"""
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ws2_spatial_lib as L  # noqa: E402


def ring(n, rng, size=1000.0):
    return rng.uniform(0, size, n), rng.uniform(0, size, n)


class GridDecomposition(unittest.TestCase):
    """prereg 3.1: grid-level cross-lineage correlation of programme-positive rates"""

    def _section(self, rng, coupling, n=6000, size=1000.0, grid=200.0):
        x, y = ring(n, rng, size)
        broad = np.where(rng.random(n) < .5, "Mono_Mac", "CD8T").astype(object)
        g = L.grid_id(x, y, grid)
        gids = np.unique(g)
        # a latent per-grid field; coupling=1 both lineages follow it, coupling=0 they are independent
        field = dict(zip(gids, rng.random(len(gids))))
        f = np.array([field[k] for k in g])
        pa = .1 + .8 * f
        pb = .1 + .8 * (f if coupling else np.array([field[k] for k in rng.permutation(g)]))
        fa = rng.random(n) < pa
        fb = rng.random(n) < pb
        return x, y, broad, fa, fb

    def test_planted_coupling_is_detected(self):
        rng = np.random.default_rng(1)
        x, y, b, fa, fb = self._section(rng, coupling=True)
        r = L.grid_decompose(x, y, b, fa, fb, "Mono_Mac", "CD8T", 200.0, 500, rng)
        self.assertIsNotNone(r)
        self.assertGreater(r["rho"], .5)
        self.assertLessEqual(r["p"], 1 / 501 + 1e-12)

    def test_independent_grids_are_not_called(self):
        hits = 0
        for seed in range(12):
            rng = np.random.default_rng(100 + seed)
            x, y, b, fa, fb = self._section(rng, coupling=False)
            r = L.grid_decompose(x, y, b, fa, fb, "Mono_Mac", "CD8T", 200.0, 500, rng)
            if r is not None and r["p"] < .05:
                hits += 1
        self.assertLessEqual(hits, 2, f"{hits}/12 false positives under the null")

    def test_R1_within_grid_permutation_would_be_degenerate(self):
        """the pre-registered original null: permuting the positive flag inside a grid leaves that
        grid's rate untouched, so the null equals the observed. This is why R1 replaced it."""
        rng = np.random.default_rng(7)
        g = np.repeat(np.arange(40), 50)
        flag = rng.random(len(g)) < .3
        rate = np.array([flag[g == k].mean() for k in np.unique(g)])
        perm = flag.copy()
        for k in np.unique(g):
            m = g == k
            perm[m] = rng.permutation(flag[m])
        rate_perm = np.array([perm[g == k].mean() for k in np.unique(g)])
        np.testing.assert_allclose(rate, rate_perm)

    def test_grid_pairing_null_preserves_marginals(self):
        rng = np.random.default_rng(3)
        a, b = rng.random(30), rng.random(30)
        null = L.grid_pairing_null(a, b, 200, rng)
        self.assertEqual(len(null), 200)
        self.assertLess(abs(np.nanmean(null)), .2)
        self.assertGreater(np.nanstd(null), .05)

    def test_grid_and_cell_minimums_are_enforced(self):
        rng = np.random.default_rng(5)
        x, y = ring(60, rng, 1000.0)
        b = np.array(["Mono_Mac"] * 30 + ["CD8T"] * 30, dtype=object)
        f = np.ones(60, bool)
        self.assertIsNone(L.grid_decompose(x, y, b, f, f, "Mono_Mac", "CD8T", 200.0, 50, rng))

    def test_grid_size_sensitivity_runs_at_all_three_scales(self):
        rng = np.random.default_rng(11)
        x, y, b, fa, fb = self._section(rng, coupling=True, n=60000, size=2000.0)
        for s in (L.GRID_MAIN,) + L.GRID_SENS:
            r = L.grid_decompose(x, y, b, fa, fb, "Mono_Mac", "CD8T", s, 200, rng)
            self.assertIsNotNone(r, f"grid {s} um produced nothing")
            self.assertGreater(r["grids"], 2)


class TwoStepGradient(unittest.TestCase):
    """prereg 4.1 / 4.2: shared gradient, then residual local enrichment inside matched strata"""

    def test_step1_detects_a_planted_gradient(self):
        rng = np.random.default_rng(21)
        n = 4000
        d = rng.uniform(0, 400, n)
        flag = rng.random(n) < np.clip(.05 + d / 500, 0, .95)
        bins = L.bin_index(d)
        r = L.gradient_step1(flag, bins, np.ones(n, bool), 999, rng)
        self.assertIsNotNone(r)
        self.assertGreater(r["rho"], .8)
        self.assertLess(r["p"], .02)

    def test_step1_p_floor_is_set_by_the_bin_count_not_nperm(self):
        """G-19 again: with 5 distance bins only 5! orderings exist, so the smallest reachable p is
        ~1/120 however large nperm is. The run report must give the bin count beside nperm."""
        rng = np.random.default_rng(22)
        n = 6000
        d = rng.uniform(0, 400, n)
        flag = rng.random(n) < np.clip(.02 + d / 420, 0, .98)
        r = L.gradient_step1(flag, L.bin_index(d), np.ones(n, bool), 9999, rng)
        self.assertEqual(r["bins"], 5)
        self.assertGreater(r["p"], 1 / 10000)
        self.assertLess(r["p"], 1 / 50)

    def test_step1_is_null_without_a_gradient(self):
        hits = 0
        for seed in range(12):
            rng = np.random.default_rng(300 + seed)
            n = 4000
            d = rng.uniform(0, 400, n)
            flag = rng.random(n) < .3
            r = L.gradient_step1(flag, L.bin_index(d), np.ones(n, bool), 999, rng)
            if r is not None and r["p"] < .05:
                hits += 1
        self.assertLessEqual(hits, 2, f"{hits}/12 false positives under the null")

    def test_bin_shuffle_null_keeps_bin_sizes_and_overall_rate(self):
        rng = np.random.default_rng(23)
        bins = np.repeat([0, 1, 2, 3], [100, 200, 300, 400])
        flag = rng.random(1000) < .4
        before = (np.bincount(bins), flag.mean())
        null = L.bin_shuffle_null(flag, bins, 50, rng)
        self.assertEqual(len(null), 50)
        self.assertEqual(before[0].tolist(), np.bincount(bins).tolist())
        self.assertAlmostEqual(before[1], flag.mean())

    def test_step2_finds_enrichment_that_survives_stratification(self):
        """A and B co-locate INSIDE every stratum, so step 2 must stay positive."""
        rng = np.random.default_rng(31)
        xy, a, b, pool, codes = [], [], [], [], []
        for s in range(4):
            # sparse enough that the permutation null is not saturated at r = 30 um
            c = rng.uniform(0, 1400, (3000, 2))
            seeds = c[rng.choice(3000, 30, replace=False)]
            from scipy.spatial import cKDTree
            near = cKDTree(seeds).query(c, k=1)[0] < 45
            am = near & (rng.random(3000) < .6)
            bm = near & ~am & (rng.random(3000) < .6)
            xy.append(c); a.append(am); b.append(bm)
            pool.append(np.ones(3000, bool)); codes.append(np.full(3000, s))
        xy = np.vstack(xy)
        r = L.stratified_step2(xy, np.concatenate(a), np.concatenate(b), np.concatenate(pool),
                               np.concatenate(codes), 30.0, 500, rng)
        self.assertIsNotNone(r)
        self.assertEqual(r["strata"], 4)
        self.assertGreater(r["pooled_log2_enrich"], .3)
        self.assertLess(r["p"], .05)

    def test_step2_removes_enrichment_that_is_only_the_shared_gradient(self):
        """A and B are both driven by the stratum and are placed independently inside it. A test
        that ignored strata would call this positive; conditioning must not."""
        rng = np.random.default_rng(37)
        xy, a, b, pool, codes = [], [], [], [], []
        for s, p in enumerate((.05, .2, .45, .8)):
            c = rng.uniform(0, 1400, (3000, 2))
            am = rng.random(3000) < p
            bm = (~am) & (rng.random(3000) < p)
            xy.append(c); a.append(am); b.append(bm)
            pool.append(np.ones(3000, bool)); codes.append(np.full(3000, s))
        xy = np.vstack(xy)
        r = L.stratified_step2(xy, np.concatenate(a), np.concatenate(b), np.concatenate(pool),
                               np.concatenate(codes), 30.0, 500, rng)
        self.assertIsNotNone(r)
        self.assertLess(abs(r["pooled_log2_enrich"]), .15)
        self.assertGreater(r["p"], .05)

    def test_R2_ladder_backs_off_only_on_cell_counts(self):
        """The full 4-way stratification can be numerically empty. The ladder must fall back by
        cell counts alone, and must report which rung was used."""
        rng = np.random.default_rng(71)
        n = 1200
        bins = rng.integers(0, 5, n)
        comp = rng.integers(0, 2, n)
        dens = rng.integers(0, 3, n)
        hyp = rng.integers(0, 3, n)
        a = rng.random(n) < .25
        pool = ~a
        b = pool & (rng.random(n) < .5)
        rung, codes, k = L.choose_rung(bins, comp, dens, hyp, a, b, pool)
        self.assertIn(rung, L.STRATA_LADDER)
        self.assertGreaterEqual(k, 3)
        # the full rung alone cannot carry 1200 cells over 90 strata
        self.assertLess(L.testable_strata(L.strata_rung("L0_full", bins, comp, dens, hyp),
                                          a, b, pool), 3)

    def test_R2_ladder_keeps_the_full_rung_when_it_is_feasible(self):
        rng = np.random.default_rng(73)
        n = 120000
        bins = rng.integers(0, 5, n)
        comp = rng.integers(0, 2, n)
        dens = rng.integers(0, 3, n)
        hyp = rng.integers(0, 3, n)
        a = rng.random(n) < .25
        pool = ~a
        b = pool & (rng.random(n) < .5)
        rung, _, k = L.choose_rung(bins, comp, dens, hyp, a, b, pool)
        self.assertEqual(rung, "L0_full")
        self.assertGreaterEqual(k, 3)

    def test_R2_coarsening_helpers_keep_dropped_cells_dropped(self):
        self.assertEqual(L.coarse_bins(np.array([-1, 0, 1, 2, 3, 4])).tolist(), [-1, 0, 0, 1, 1, 2])
        self.assertEqual(L.median_split(np.array([-1, 0, 1, 2])).tolist(), [-1, 0, 1, 1])

    def test_testable_strata_excludes_a_cells_from_the_pool(self):
        """same self-match rule as prox_test, so the feasibility count matches what will run"""
        codes = np.zeros(400, int)
        a = np.zeros(400, bool); a[:200] = True
        self.assertEqual(L.testable_strata(codes, a, a, np.ones(400, bool)), 0)

    def test_self_match_bias_is_removed_from_the_pool(self):
        """A and B disjoint inside one pool: the observed can never pair a cell with itself while
        the null can, which biased the statistic by -0.15 to -0.24 log2 before the fix."""
        rng = np.random.default_rng(39)
        xy = rng.uniform(0, 1400, (3000, 2))
        a = rng.random(3000) < .45
        b = (~a) & (rng.random(3000) < .45)
        o, nm, _ = L.prox_test(xy, a, b, np.ones(3000, bool), 30.0, 300, rng)
        self.assertLess(abs(L.log2e(o, nm)), .06)

    def test_strata_codes_drop_any_incomplete_cell(self):
        c = L.strata_codes(np.array([0, 1, -1, 2]), np.array([1, 0, 1, 1]),
                           np.array([2, 2, 0, -1]), np.array([0, 1, 1, 1]))
        self.assertEqual((c < 0).tolist(), [False, False, True, True])
        self.assertEqual(len(np.unique(c[c >= 0])), 2)

    def test_tertile_and_bins(self):
        self.assertEqual(sorted(set(L.tertile(np.arange(30.0)))), [0, 1, 2])
        self.assertTrue((L.tertile(np.ones(30)) == -1).all())
        self.assertEqual(L.tertile(np.array([np.nan, np.nan, np.nan]))[0], -1)

    def test_tertile_never_returns_an_empty_level(self):
        """A heavily tied stratifier (mean of a 0/1 flag over neighbours piles up at 0) used to
        produce an empty bottom level under plain quantile cuts."""
        rng = np.random.default_rng(81)
        for v in (np.concatenate([np.zeros(800), rng.random(200)]),
                  np.repeat([0.0, 0.0, 0.0, 0.5, 1.0], 200),
                  rng.integers(0, 3, 500).astype(float)):
            t = L.tertile(v)
            occupied = np.unique(t[t >= 0])
            self.assertGreaterEqual(L.n_levels(t), 2, "collapsed to a single level")
            self.assertEqual(occupied.tolist(), list(range(len(occupied))),
                             "levels must be consecutive from 0")
            counts = np.bincount(t[t >= 0])
            self.assertTrue((counts > 0).all(), "an occupied level came back empty")

    def test_tertile_reports_fewer_levels_rather_than_faking_three(self):
        t = L.tertile(np.concatenate([np.zeros(500), np.ones(500)]))
        self.assertEqual(L.n_levels(t), 2)
        self.assertEqual(L.n_levels(L.tertile(np.ones(100))), 0)
        # 999 ties and one outlier cannot stratify: the honest answer is "no levels", not a fake cut
        self.assertEqual(L.n_levels(L.tertile(np.concatenate([np.zeros(999), [1.0]]))), 0)
        self.assertEqual(L.bin_index(np.array([5.0, 30.0, 70.0, 150.0, 500.0])).tolist(), [0, 1, 2, 3, 4])
        self.assertEqual(L.bin_index(np.array([np.nan]))[0], -1)

    def test_vessel_distance_without_vessels_is_nan(self):
        d = L.vessel_distance(np.zeros((5, 2)), np.zeros(5, bool))
        self.assertTrue(np.isnan(d).all())


class G43AllRadiusControls(unittest.TestCase):
    """prereg 3.3: matched random markers at every radius, gene-level q95 as the main criterion"""

    def _panel(self, rng, n=3000):
        xy = rng.uniform(0, 800, (n, 2))
        pool = np.ones(n, bool)
        cpos = rng.random((n, 60)) < rng.uniform(.05, .4, 60)
        cgenes = np.array([f"CTRL{i}" for i in range(60)])
        return xy, pool, cpos, cgenes

    def test_controls_are_produced_at_every_radius(self):
        rng = np.random.default_rng(41)
        xy, pool, cpos, cgenes = self._panel(rng)
        a = rng.random(len(xy)) < .2
        sel, _ = L.control_genes(cpos, cgenes, pool, target=.2, n=8)
        rows = L.radius_controls(xy, a, pool, cpos, cgenes, sel, L.RADII, 50, rng, "U1", "S1|U1")
        got = {r["radius"] for r in rows}
        self.assertEqual(got, set(L.RADII), "a radius is missing its G-43 control")
        self.assertEqual(len(rows), len(sel) * len(L.RADII))

    def test_matching_targets_the_positive_fraction_inside_the_pool(self):
        rng = np.random.default_rng(43)
        n = 4000
        cpos = np.zeros((n, 5), bool)
        for j, f in enumerate((.02, .10, .20, .50, .85)):
            cpos[:, j] = rng.random(n) < f
        cgenes = np.array(["g02", "g10", "g20", "g50", "g85"])
        sel, frac = L.control_genes(cpos, cgenes, np.ones(n, bool), target=.20, n=2)
        self.assertEqual(cgenes[sel][0], "g20")
        self.assertAlmostEqual(frac[sel[0]], .20, places=1)

    def test_target_genes_are_never_used_as_controls(self):
        rng = np.random.default_rng(45)
        n = 2000
        cgenes = np.array(["CA9", "SPP1", "MX1", "FOO", "BAR"])
        cpos = rng.random((n, 5)) < .2
        sel, _ = L.control_genes(cpos, cgenes, np.ones(n, bool), target=.2, n=5)
        self.assertEqual(set(cgenes[sel]), {"FOO", "BAR"})

    def test_two_aggregation_levels_both_reported_and_ordered(self):
        """P3.5 correction 9: the gene level is the main criterion, (gene x unit) is stricter."""
        import pandas as pd
        rng = np.random.default_rng(47)
        rows = [dict(gene=f"g{g}", unit=f"u{u}", log2_enrich=rng.normal(0, .6))
                for g in range(20) for u in range(6)]
        gq, guq, ng = L.control_q95(pd.DataFrame(rows))
        self.assertEqual(ng, 20)
        self.assertGreater(guq, gq)

    def test_empty_controls_do_not_crash(self):
        import pandas as pd
        self.assertEqual(L.control_q95(pd.DataFrame(columns=["gene", "unit", "log2_enrich"]))[2], 0)

    def test_proximity_statistic_recovers_planted_colocalization(self):
        rng = np.random.default_rng(51)
        from scipy.spatial import cKDTree
        xy = rng.uniform(0, 600, (2500, 2))
        seeds = xy[rng.choice(2500, 30, replace=False)]
        near = cKDTree(seeds).query(xy, k=1)[0] < 20
        a = near & (rng.random(2500) < .7)
        b = near & ~a & (rng.random(2500) < .7)
        res = L.prox_test(xy, a, b, np.ones(2500, bool), 30.0, 300, rng)
        self.assertIsNotNone(res)
        o, nm, null = res
        self.assertGreater(L.log2e(o, nm), .3)
        self.assertLess(L.perm_p(o, null), .05)

    def test_proximity_statistic_is_null_for_random_placement(self):
        rng = np.random.default_rng(53)
        xy = rng.uniform(0, 600, (2500, 2))
        a = rng.random(2500) < .2
        b = (~a) & (rng.random(2500) < .2)
        o, nm, null = L.prox_test(xy, a, b, np.ones(2500, bool), 30.0, 300, rng)
        self.assertLess(abs(L.log2e(o, nm)), .2)

    def test_proximity_respects_the_minimum_cell_rule(self):
        rng = np.random.default_rng(55)
        xy = rng.uniform(0, 100, (200, 2))
        a = np.zeros(200, bool); a[:5] = True
        b = np.zeros(200, bool); b[100:160] = True
        self.assertIsNone(L.prox_test(xy, a, b, np.ones(200, bool), 30.0, 50, rng))


class Loading(unittest.TestCase):
    def test_missing_section_column_falls_back_to_the_patient_key(self):
        """the 2026-12-09 TNBC table has no section column; TNBC is one section per patient"""
        import tempfile
        import pandas as pd
        with tempfile.TemporaryDirectory() as d:
            pd.DataFrame(dict(cell=list("abcd"), patient=["P1", "P1", "P2", "P2"],
                              x=[1., 2., 3., 4.], y=[1., 2., 3., 4.],
                              pred=["Mye_Mono", "low_depth", "CD8T_Temra", "Str_CAF_matrix"],
                              prob=[.9] * 4)).to_pickle(f"{d}/cells_pred_PRIVATE.pkl")
            m, row = L.load_cells(d, {"Mye_Mono", "CD8T_Temra", "Str_CAF_matrix"})
        self.assertEqual(len(m), 3)
        self.assertEqual(m.section.tolist(), ["P1", "P2", "P2"])
        self.assertEqual(m.block.tolist(), ["P1|P1", "P2|P2", "P2|P2"])
        self.assertTrue(m.section_from_patient.all())
        self.assertEqual(row.tolist(), [0, 2, 3])
        self.assertEqual(m.broad.tolist(), ["Mono_Mac", "CD8T", "Fib"])


    def test_multiplexed_sections_split_into_one_block_per_patient(self):
        """CRC CosMx puts 2-4 donors in one section. Looping over sections alone would label the
        whole section with one donor and mix donors in a single permutation pool."""
        import tempfile
        import pandas as pd
        with tempfile.TemporaryDirectory() as d:
            pd.DataFrame(dict(cell=list("abcdef"),
                              patient=["D1", "D1", "D2", "D2", "D3", "D1"],
                              section=["S1", "S1", "S1", "S1", "S1", "S2"],
                              x=[1., 2., 3., 4., 5., 6.], y=[1.] * 6,
                              pred=["Mye_Mono"] * 6,
                              prob=[.9] * 6)).to_pickle(f"{d}/cells_pred_PRIVATE.pkl")
            m, _ = L.load_cells(d, {"Mye_Mono"})
        self.assertEqual(m.section.nunique(), 2)
        self.assertEqual(m.block.nunique(), 4)
        self.assertEqual(m.groupby("block").patient.nunique().max(), 1,
                         "a block must hold exactly one patient")

    def test_blocking_is_a_no_op_for_one_patient_per_section(self):
        import tempfile
        import pandas as pd
        with tempfile.TemporaryDirectory() as d:
            pd.DataFrame(dict(cell=list("abcd"), patient=["P1", "P1", "P2", "P2"],
                              section=["P1", "P1", "P2", "P2"],
                              x=[1., 2., 3., 4.], y=[1.] * 4,
                              pred=["Mye_Mono"] * 4, prob=[.9] * 4)).to_pickle(
                                  f"{d}/cells_pred_PRIVATE.pkl")
            m, _ = L.load_cells(d, {"Mye_Mono"})
        self.assertEqual(m.block.nunique(), m.section.nunique())


class Reporting(unittest.TestCase):
    def test_perm_p_has_an_explicit_floor(self):
        """G-19: p cannot be smaller than 1/(nboot+1); report the floor, never 'highly significant'"""
        self.assertAlmostEqual(L.perm_p(10.0, np.zeros(999)), 1 / 1000)
        self.assertAlmostEqual(L.perm_p(-10.0, np.zeros(999)), 1.0)
        self.assertTrue(np.isnan(L.perm_p(np.nan, np.zeros(10))))

    def test_maxt_family_is_per_platform_and_track(self):
        """G-40: a test whose null is wide must not raise the threshold for a separate family"""
        rng = np.random.default_rng(61)
        tight = rng.normal(0, .1, (1, 2000))
        wide = rng.normal(0, 2.0, (1, 2000))
        shared = L.maxt([.5, .5], [tight[0], wide[0]], ["a", "b"])
        alone = L.maxt([.5], [tight[0]], ["a"])
        self.assertGreater(shared.maxT_p.iloc[0], alone.maxT_p.iloc[0])
        self.assertLess(alone.maxT_p.iloc[0], .05)

    def test_programme_score_needs_two_member_genes(self):
        pos = np.array([[1, 0, 0], [1, 1, 0], [0, 0, 0]], bool)
        found = ["IFIT1", "MX1", "OAS1"]
        s, used = L.programme_score(pos, found, ("IFIT1", "MX1", "OAS1"), k=2)
        self.assertEqual(s.tolist(), [False, True, False])
        self.assertEqual(used, ["IFIT1", "MX1", "OAS1"])
        s1, _ = L.programme_score(pos, found, ("IFIT1", "MX1", "OAS1"), k=1)
        self.assertEqual(s1.tolist(), [True, True, False])
        self.assertEqual(L.programme_score(pos, found, ("NOPE",))[0], None)

    def test_combo_returns_none_when_a_gene_is_off_panel(self):
        pos = np.array([[1, 1], [1, 0]], bool)
        self.assertIsNone(L.combo(pos, ["SLC2A1", "BNIP3"], ("SLC2A1", "CA9")))
        self.assertEqual(L.combo(pos, ["SLC2A1", "BNIP3"], ("SLC2A1", "BNIP3")).tolist(), [True, False])

    def test_hypoxia_core_excludes_self_confirming_genes(self):
        """prereg 4.1 forbids CA9/HILPDA/SPP1 in the independent hypoxia read-out"""
        self.assertFalse({"CA9", "HILPDA", "SPP1"} & set(L.HYPO_CORE))

    def test_stat1_is_not_in_either_verdict_set(self):
        self.assertNotIn("STAT1", L.ISG_TYPE1)
        self.assertNotIn("STAT1", L.ISG_TYPE2)

    def test_usable_broad_drops_classes_a_panel_cannot_measure(self):
        usable = {"CD8T_Temra", "Mye_Mono", "Myeloid_other"}
        self.assertEqual(L.usable_broad("CD8T", usable), ["CD8T_Temra"])
        self.assertEqual(L.usable_broad("Mono_Mac", usable), ["Mye_Mono", "Myeloid_other"])
        self.assertEqual(L.usable_broad("EC", usable), [])



class SharedHypoxiaGradient(unittest.TestCase):
    """2026-12-25: step 1 read the surrounding malignant cells' core score while step 2 strata on
    each cell's OWN binary flag, so step 2 was not conditional on the gradient step 1 tested."""

    def test_local_hypoxia_is_a_neighbourhood_mean_of_malignant_cells(self):
        rng = np.random.default_rng(0)
        xy = np.column_stack([rng.uniform(0, 400, 600), rng.uniform(0, 400, 600)])
        mal = np.zeros(600, bool); mal[:300] = True
        core = np.zeros(600, bool)
        core[:300] = xy[:300, 0] > 200          # malignant cells hypoxic on the right half
        core[300:] = True                       # non-malignant own flag: deliberately all positive
        local = L.local_hypoxia(xy, mal, core, radius=60.0)
        ok = np.isfinite(local)
        # the read-out must track the NEIGHBOURHOOD, not the cell's own flag
        self.assertGreater(np.nanmean(local[ok & (xy[:, 0] > 250)]),
                           np.nanmean(local[ok & (xy[:, 0] < 150)]) + .5)
        # every non-malignant cell carries own flag True; on the left their neighbourhood is
        # hypoxia-negative, so a score near 0 proves the own flag never enters the read-out
        left_non_mal = local[300:][np.isfinite(local[300:]) & (xy[300:, 0] < 140)]
        self.assertLess(left_non_mal.mean(), .2, "own all-positive flag leaked into the score")

    def test_local_hypoxia_is_nan_when_malignant_cells_are_too_few(self):
        xy = np.column_stack([np.arange(200.0), np.zeros(200)])
        mal = np.zeros(200, bool); mal[:5] = True
        out = L.local_hypoxia(xy, mal, np.ones(200, bool))
        self.assertTrue(np.all(np.isnan(out)))
        self.assertTrue(np.all(np.isnan(L.local_hypoxia(xy, mal.copy(), None))))

    def test_hypoxia_strata_degrade_to_one_constant_level_not_minus_one(self):
        """an uncuttable gradient must not drop every cell from the stratification"""
        t, n = L.hypoxia_strata(np.full(500, np.nan))
        self.assertEqual(n, 0)
        self.assertTrue(np.all(t == 0), "all -1 would drop every cell from every stratum")
        g = np.repeat([0.0, 0.5, 1.0], 200)
        t2, n2 = L.hypoxia_strata(g)
        self.assertGreaterEqual(n2, 2)
        self.assertEqual(L.n_levels(t2), n2)

    def test_binary_own_flag_cannot_form_the_gradient_the_prereg_names(self):
        """the old step-2 variable: tertiles of a 0/1 value can never give three levels"""
        own = np.repeat([0.0, 1.0], 400)
        self.assertLessEqual(L.n_levels(L.tertile(own)), 2)


class StratifiedControls(unittest.TestCase):
    """G-43 requires the control to run at the candidate's own aggregation level."""

    def _fixture(self, n=2400, seed=3):
        rng = np.random.default_rng(seed)
        xy = np.column_stack([rng.uniform(0, 900, n), rng.uniform(0, 900, n)])
        pool = np.zeros(n, bool); pool[: n // 2] = True
        a = ~pool & (rng.random(n) < .5)
        codes = (xy[:, 0] // 450).astype(int) + 2 * (xy[:, 1] // 450).astype(int)
        cpos = np.zeros((n, 6), bool)
        for g in range(6):
            cpos[:, g] = rng.random(n) < .25
        return xy, a, pool, codes, cpos, np.array([f"G{g}" for g in range(6)]), rng

    def test_controls_run_through_the_same_strata_as_the_candidate(self):
        xy, a, pool, codes, cpos, cg, rng = self._fixture()
        rows = L.stratified_radius_controls(xy, a, pool, cpos, cg, [0, 1, 2], codes,
                                            (30.0,), 100, rng, "U1", "B1", min_stratum=100)
        self.assertTrue(rows, "no stratified control rows produced")
        self.assertTrue(all(d["stratified"] for d in rows))
        self.assertTrue(all(d["strata"] >= 1 for d in rows))
        self.assertEqual({d["gene"] for d in rows}, {"G0", "G1", "G2"})

    def test_stratified_and_unstratified_controls_are_not_interchangeable(self):
        """the two were silently mixed before 2026-12-25; show they differ on the same data"""
        xy, a, pool, codes, cpos, cg, rng = self._fixture(seed=7)
        st = L.stratified_radius_controls(xy, a, pool, cpos, cg, [0], codes, (30.0,), 200,
                                          np.random.default_rng(1), "U1", "B1", min_stratum=100)
        un = L.radius_controls(xy, a, pool, cpos, cg, [0], (30.0,), 200,
                               np.random.default_rng(1), "U1", "B1")
        self.assertTrue(st and un)
        self.assertEqual(st[0]["gene"], un[0]["gene"])
        self.assertNotIn("strata", un[0], "the unstratified control reports no strata at all")

    def test_controls_use_each_blocks_own_strata(self):
        """the control loop sits outside the per-block loop; a leaked `codes` would mis-stratify"""
        src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "ws2_spatial_hypo.py")).read()
        self.assertIn("codes_by_block[sec] = codes", src)
        self.assertIn("codes_by_block[sec], L.RADII", src)


class JointVerdict(unittest.TestCase):
    """Codex counterexample 2026-12-25: one panel with two passing pairs read as replicated."""

    def _panel(self, base, panel, pairs, premise=True, units=4):
        for track, sub in (("2A", "isg"), ("2B", "hypo")):
            d = base / panel / sub
            d.mkdir(parents=True, exist_ok=True)
            rows, obs, keys = [], [], []
            for name in pairs:
                prog, la, lb = name
                r = dict(radius=30.0, median_log2_enrich=1.0, beats_control_gene=True,
                         beats_control_gene_unit=True, frac_units_positive=.8, units_positive=units, units=units)
                if track == "2A":
                    r.update(programme=prog, lineage_a=la, lineage_b=lb)
                    keys.append(f"2A|{prog}|{la}|{lb}|30.0")
                else:
                    r.update(proxy=f"raw|mye_{la}|fib_{lb}")
                    keys.append(f"2B|raw|mye_{la}|fib_{lb}|30.0")
                rows.append(r); obs.append(1.0)
            pd.DataFrame(rows).to_csv(d / "summary.tsv", sep="\t", index=False)
            np.savez(d / "pooled_null.npz", obs=np.array(obs),
                     null=np.zeros((len(obs), 200)), keys=np.array(keys))
            if track == "2B":
                v = [dict(side=s, gradient="vessel_distance", units=5,
                          median_rho=.4 if premise else -.4,
                          frac_units_positive=.8 if premise else .2, sections=5)
                     for s in ("myeloid", "fibroblast")]
                pd.DataFrame(v).to_csv(d / "step1_verdict.tsv", sep="\t", index=False)

    def _run(self, base, panels):
        here = os.path.dirname(os.path.abspath(__file__))
        r = subprocess.run([sys.executable, os.path.join(here, "ws2_spatial_combine.py"),
                            str(base), *panels], capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        return json.loads((base / "combined" / "complete.json").read_text())

    def test_one_panel_with_two_passing_pairs_is_not_replicated(self):
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            self._panel(base, "TNBC_Xenium5K",
                        [("typeI", "Mono_Mac", "CD8T"), ("typeII", "Mono_Mac", "EC")])
            v = self._run(base, ["TNBC_Xenium5K"])
            for track in ("2A", "2B"):
                self.assertEqual(v[track]["panels_tested"], 1)
                self.assertEqual(v[track]["pairs_pass_on_2plus_platforms"], 0)
                self.assertNotEqual(v[track]["verdict"], "spatially supported")

    def test_different_pairs_on_one_panel_do_not_collapse_into_one_key(self):
        """the pair key is read off the test string; reading it off the frame gave "||" for all"""
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            pairs = [("typeI", "Mono_Mac", "CD8T"), ("typeII", "Mono_Mac", "EC")]
            for panel in ("TNBC_Xenium5K", "RCC_Xenium5K", "MEL_Xenium5K"):
                self._panel(base, panel, pairs)
            self._run(base, ["TNBC_Xenium5K", "RCC_Xenium5K", "MEL_Xenium5K"])
            V = pd.read_csv(base / "combined" / "verdicts_main_radius.tsv", sep="\t")
            a = V[V.track == "2A"]
            self.assertEqual(a.pair.nunique(), 2, f"pairs collapsed: {sorted(set(a.pair))}")
            self.assertNotIn("||", set(a.pair))

    def test_the_same_pair_on_two_panels_is_replicated(self):
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            pair = [("typeI", "Mono_Mac", "CD8T")]
            self._panel(base, "TNBC_Xenium5K", pair)
            self._panel(base, "RCC_Xenium5K", pair)
            v = self._run(base, ["TNBC_Xenium5K", "RCC_Xenium5K"])
            self.assertEqual(v["2A"]["pairs_pass_on_one_platform"], 1)
            self.assertEqual(v["2A"]["cohort_panels_per_passing_pair"],
                             {"typeI|Mono_Mac|CD8T": 2})

    def test_a_panel_whose_step1_was_impossible_does_not_break_the_combine(self):
        """PDAC writes an empty step1_verdict.tsv when Malignant is not measurable"""
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            pair = [("typeI", "Mono_Mac", "CD8T")]
            self._panel(base, "TNBC_Xenium5K", pair)
            self._panel(base, "PDAC_CosMx1k", pair)
            (base / "PDAC_CosMx1k" / "hypo" / "step1_verdict.tsv").write_text("\n")
            v = self._run(base, ["TNBC_Xenium5K", "PDAC_CosMx1k"])
            self.assertNotIn("PDAC_CosMx1k", v["2B"]["gradient_premise_panels"])

    def test_three_cohorts_on_one_platform_are_partial_not_supported(self):
        """prereg 5 counts measurable platforms; three Xenium cohorts are one platform"""
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            pair = [("typeI", "Mono_Mac", "CD8T")]
            for panel in ("TNBC_Xenium5K", "RCC_Xenium5K", "MEL_Xenium5K"):
                self._panel(base, panel, pair)
            v = self._run(base, ["TNBC_Xenium5K", "RCC_Xenium5K", "MEL_Xenium5K"])
            self.assertEqual(v["2A"]["pairs_pass_on_2plus_platforms"], 0)
            self.assertEqual(v["2A"]["pairs_pass_on_one_platform"], 1)
            self.assertEqual(v["2A"]["cohort_panels_per_passing_pair"],
                             {"typeI|Mono_Mac|CD8T": 3})
            self.assertEqual(v["2A"]["verdict"], "partial (one platform only)")

    def test_a_pair_with_too_few_units_reads_not_measurable_not_failed(self):
        """CosMx yields 0 units for most 2A pairs at 30 um; that is a measurability limit, and
        reporting it as a failing test implies the platform disagreed"""
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            pair = [("typeI", "Mono_Mac", "CD8T")]
            self._panel(base, "TNBC_Xenium5K", pair)
            self._panel(base, "CRC_CosMx1k", pair, units=1)
            v = self._run(base, ["TNBC_Xenium5K", "CRC_CosMx1k"])
            self.assertEqual(v["2A"]["tests_not_measurable"], 1)
            self.assertEqual(v["2A"]["platforms_evaluable"], ["xenium"])
            self.assertEqual(v["2A"]["verdict"], "partial (one platform only)")
            V = pd.read_csv(base / "combined" / "verdicts_main_radius.tsv", sep="\t")
            self.assertEqual(set(V[V.panel == "CRC_CosMx1k"].status), {"not_measurable"})
            self.assertFalse(V[V.panel == "CRC_CosMx1k"].pair_pass.any(),
                             "a row that was never measured must not count as passing")

    def test_two_platforms_on_the_same_pair_is_supported(self):
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            pair = [("typeI", "Mono_Mac", "CD8T")]
            self._panel(base, "TNBC_Xenium5K", pair)
            self._panel(base, "CRC_CosMx1k", pair)
            v = self._run(base, ["TNBC_Xenium5K", "CRC_CosMx1k"])
            self.assertEqual(v["2A"]["pairs_pass_on_2plus_platforms"], 1)
            self.assertEqual(v["2A"]["verdict"], "spatially supported")

    def test_track_2b_needs_the_gradient_premise_on_the_same_panel(self):
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            pair = [("typeI", "Mono_Mac", "CD8T")]
            self._panel(base, "TNBC_Xenium5K", pair, premise=False)
            self._panel(base, "RCC_Xenium5K", pair, premise=False)
            v = self._run(base, ["TNBC_Xenium5K", "RCC_Xenium5K"])
            self.assertEqual(v["2B"]["pairs_pass_on_2plus_platforms"], 0,
                             "residual enrichment claimed where no gradient was established")
            self.assertEqual(v["2B"]["gradient_premise_panels"], [])
            self.assertEqual(v["2A"]["pairs_pass_on_one_platform"], 1,
                             "the 2B premise must not gate track 2A")


class Step1MatchedGeneBaseline(unittest.TestCase):
    """prereg 4.1 requires both sides to beat the matched random gene baseline; the first version
    computed matched genes for the proximity statistic only (found 2026-12-26)."""

    def test_gradient_controls_carry_genes_through_the_same_statistic(self):
        rng = np.random.default_rng(5)
        n = 1200
        bins = np.repeat(np.arange(4), n // 4)
        lin = np.ones(n, bool)
        cpos = np.zeros((n, 5), bool)
        for g in range(5):
            cpos[:, g] = rng.random(n) < .2
        cpos[:, 0] = rng.random(n) < (.05 + .2 * bins)      # one gene planted on the gradient
        rows = L.gradient_controls(cpos, np.array([f"G{g}" for g in range(5)]),
                                   [0, 1, 2, 3, 4], lin, bins, 50, rng)
        self.assertEqual({d["gene"] for d in rows}, {f"G{g}" for g in range(5)})
        by = {d["gene"]: d["rho"] for d in rows}
        self.assertGreater(by["G0"], max(by[g] for g in ("G1", "G2", "G3", "G4")),
                           "the planted gene must rank above the flat ones")

    def test_a_side_without_a_baseline_does_not_satisfy_the_premise(self):
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            pair = [("typeI", "Mono_Mac", "CD8T")]
            for panel in ("TNBC_Xenium5K", "RCC_Xenium5K"):
                self._writer(base, panel, pair)
            v = self._run2(base, ["TNBC_Xenium5K", "RCC_Xenium5K"])
            self.assertEqual(v["2B"]["gradient_premise_panels"], [],
                             "a premise with no gene baseline must not read as established")

    # reuse the JointVerdict fixture
    _writer = JointVerdict._panel
    _run2 = JointVerdict._run

if __name__ == "__main__":
    unittest.main(verbosity=2)
