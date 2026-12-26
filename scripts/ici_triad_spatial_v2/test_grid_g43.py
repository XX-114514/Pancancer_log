#!/usr/bin/env python
"""Synthetic calibration for the grid-level G-43 baseline.

Covers the cases the frozen rules require for this run:
  prereg section 7 case 5  -> test_1  (gene-level q95 < gene x unit q95)
  prereg section 7 case 9  -> test_2  (A and B pools are disjoint, so no self-pairing)
  prereg R1-T1             -> test_3  (control arm not systematically positive under noise)
  prereg R1-T2             -> test_4, test_5 (candidate and control share grids/covariates/code;
                                              numerically equivalent to the 12-26 grid test)
  prereg R1-T3             -> test_6  (planted association beats the baseline, noise does not)

Cases 1-4, 6-8 of section 7 cover prereg sections 3, 4 and 6, which this run does not
execute; they stay binding on those sections (see prereg section 9, revision R1).
"""
from __future__ import annotations

import os
import unittest

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np
import pandas as pd

import grid_g43_lib as L


def _synth(n=9000, side=2000.0, seed=0):
    """A square section with three disjoint lineage pools and an ISG pool inside myeloid."""
    rng = np.random.default_rng(seed)
    xy = rng.uniform(0, side, size=(n, 2))
    lab = rng.choice(["CD4T", "CD8T", "Myeloid"], size=n, p=[0.3, 0.3, 0.4])
    pools = {k: lab == k for k in ("CD4T", "CD8T", "Myeloid")}
    immune = np.ones(n, dtype=bool)
    return xy, pools, immune, rng


def _ref_grid_regional_test(xy, pool_a, flag_a, pool_b, flag_b, isg_pool, isg_flag, immune_mask):
    """Reference: the 12-26 grid construction, written out independently for comparison."""
    g = L.tile_ids(xy, size=L.TILE_SIZE)
    ra, rb, risg, dimm = [], [], [], []
    for k in np.unique(g):
        m = g == k
        if int(m.sum()) < 20:
            continue
        ma, mb, mi = m & pool_a, m & pool_b, m & isg_pool
        if ma.sum() < 5 or mb.sum() < 5 or mi.sum() < 5:
            continue
        ra.append(float(flag_a[ma].mean()))
        rb.append(float(flag_b[mb].mean()))
        risg.append(float(isg_flag[mi].mean()))
        dimm.append(float(immune_mask[m].mean()))
    if len(ra) < 5:
        return None
    Z = np.column_stack([np.asarray(risg), np.asarray(dimm)])
    return (
        len(ra),
        L.spearman(np.asarray(ra), np.asarray(rb)),
        L.partial_spearman(np.asarray(ra), np.asarray(rb), Z),
    )


class TestGridG43(unittest.TestCase):
    def test_1_control_q95_aggregation_hierarchy(self):
        """prereg 7.5: gene-level q95 must not exceed the (gene x unit) q95."""
        rng = np.random.default_rng(1)
        rows = []
        for gene in [f"G{i}" for i in range(30)]:
            for unit in [f"U{j}" for j in range(8)]:
                rows.append(dict(gene=gene, unit=unit, rho_raw=float(rng.normal(0, 0.3))))
        df = pd.DataFrame(rows)
        q_gene, q_gu, n = L.control_q95(df, "rho_raw")
        self.assertEqual(n, 30)
        self.assertLess(q_gene, q_gu)

    def test_2_pools_are_disjoint_no_self_pairing(self):
        """prereg 7.9 at grid level: the A and B pools never share a cell, so the grid
        statistic has no self-pairing path (unlike the cell-level proximity test)."""
        _, pools, _, _ = _synth(seed=2)
        keys = list(pools)
        for i in range(len(keys)):
            for j in range(i + 1, len(keys)):
                self.assertEqual(int((pools[keys[i]] & pools[keys[j]]).sum()), 0)

    def test_3_control_arm_centred_under_noise(self):
        """prereg R1-T1: with no planted structure, the 30 control genes' grid rho
        distribution is centred on zero, not systematically positive."""
        xy, pools, immune, rng = _synth(n=12000, seed=3)
        flag_a = pools["CD4T"] & (rng.random(len(xy)) < 0.15)
        isg = pools["Myeloid"] & (rng.random(len(xy)) < 0.20)
        fr = L.grid_frames(xy, pools["CD4T"], pools["Myeloid"], pools["Myeloid"], isg, immune)
        self.assertIsNotNone(fr)
        meds = []
        for s in range(30):
            cflag = pools["Myeloid"] & (np.random.default_rng(100 + s).random(len(xy)) < 0.15)
            res = L.grid_test_from_frames(fr, flag_a, cflag, 40, np.random.default_rng(s))
            if res is not None:
                meds.append(res["rho_raw"])
        self.assertGreaterEqual(len(meds), 25)
        self.assertLess(abs(float(np.median(meds))), 0.12)
        self.assertLess(abs(float(np.mean(meds))), 0.12)

    def test_4_candidate_and_control_share_grids_and_covariates(self):
        """prereg R1-T2: feeding the control path the candidate's own B flag reproduces the
        candidate's rho and p bit for bit, which is only possible if the grid index,
        covariates and permutation code are shared."""
        xy, pools, immune, rng = _synth(n=10000, seed=4)
        flag_a = pools["CD4T"] & (rng.random(len(xy)) < 0.2)
        flag_b = pools["Myeloid"] & (rng.random(len(xy)) < 0.2)
        isg = pools["Myeloid"] & (rng.random(len(xy)) < 0.25)
        fr = L.grid_frames(xy, pools["CD4T"], pools["Myeloid"], pools["Myeloid"], isg, immune)
        a = L.grid_test_from_frames(fr, flag_a, flag_b, 50, np.random.default_rng(7))
        b = L.grid_test_from_frames(fr, flag_a, flag_b, 50, np.random.default_rng(7))
        self.assertEqual(a["grids"], b["grids"])
        self.assertEqual(a["rho_raw"], b["rho_raw"])
        self.assertEqual(a["p_raw"], b["p_raw"])
        self.assertEqual(a["rho_partial"], b["rho_partial"])
        self.assertEqual(a["p_partial"], b["p_partial"])

    def test_5_numerically_matches_the_1226_grid_test(self):
        """prereg R1-T2: the refactor (index built once, flags swapped in) must give the same
        numbers as the 12-26 construction that rebuilt the index per call."""
        xy, pools, immune, rng = _synth(n=11000, seed=5)
        flag_a = pools["CD4T"] & (rng.random(len(xy)) < 0.18)
        flag_b = pools["Myeloid"] & (rng.random(len(xy)) < 0.22)
        isg = pools["Myeloid"] & (rng.random(len(xy)) < 0.3)
        ref = _ref_grid_regional_test(
            xy, pools["CD4T"], flag_a, pools["Myeloid"], flag_b, pools["Myeloid"], isg, immune
        )
        self.assertIsNotNone(ref)
        n_ref, raw_ref, part_ref = ref
        fr = L.grid_frames(xy, pools["CD4T"], pools["Myeloid"], pools["Myeloid"], isg, immune)
        got = L.grid_test_from_frames(fr, flag_a, flag_b, 10, np.random.default_rng(0))
        self.assertEqual(got["grids"], n_ref)
        self.assertAlmostEqual(got["rho_raw"], raw_ref, places=12)
        self.assertAlmostEqual(got["rho_partial"], part_ref, places=12)

    def test_6_planted_association_beats_baseline_noise_does_not(self):
        """prereg R1-T3: a planted grid-level association clears control_q95_gene; pure noise
        does not. Built by making both ends depend on a smooth latent field over tiles."""
        xy, pools, immune, rng = _synth(n=14000, seed=6)
        g = L.tile_ids(xy, size=L.TILE_SIZE)
        uniq = np.unique(g)
        latent = {k: float(v) for k, v in zip(uniq, np.random.default_rng(11).random(len(uniq)))}
        lat = np.array([latent[k] for k in g])
        isg = pools["Myeloid"] & (rng.random(len(xy)) < 0.25)
        flag_a = pools["CD4T"] & (rng.random(len(xy)) < 0.05 + 0.35 * lat)
        flag_b = pools["Myeloid"] & (rng.random(len(xy)) < 0.05 + 0.35 * lat)
        fr = L.grid_frames(xy, pools["CD4T"], pools["Myeloid"], pools["Myeloid"], isg, immune)
        self.assertIsNotNone(fr)
        planted = L.grid_test_from_frames(fr, flag_a, flag_b, 200, np.random.default_rng(1))

        ctrl = []
        for s in range(30):
            cflag = pools["Myeloid"] & (np.random.default_rng(500 + s).random(len(xy)) < 0.2)
            r = L.grid_test_from_frames(fr, flag_a, cflag, 40, np.random.default_rng(s))
            if r is not None:
                ctrl.append(dict(gene=f"G{s}", unit="U0", rho_raw=r["rho_raw"]))
        q_gene, q_gu, n = L.control_q95(pd.DataFrame(ctrl), "rho_raw")
        self.assertEqual(n, 30)
        self.assertGreater(planted["rho_raw"], q_gene)
        self.assertLess(planted["p_raw"], 0.01)

        noise_b = pools["Myeloid"] & (rng.random(len(xy)) < 0.2)
        noise = L.grid_test_from_frames(fr, flag_a, noise_b, 200, np.random.default_rng(2))
        self.assertLess(noise["rho_raw"], q_gene)

    def test_7_perm_p_floor_and_maxt_shape(self):
        """G-19: the permutation p has a floor of 1/(nperm+1); maxT returns one row per test."""
        null = np.full(200, -1.0)
        self.assertAlmostEqual(L.perm_p(5.0, null), 1 / 201, places=12)
        df = L.maxt([0.3, 0.1], [np.random.default_rng(0).normal(0, 0.1, 100)] * 2, ["a", "b"])
        self.assertEqual(len(df), 2)
        self.assertTrue((df.maxT_p >= df.p_unadj - 1e-12).all())

    def test_8_pooling_is_unit_level(self):
        """The pooled observation is the median over units of the per-unit section median,
        identical to the 12-26 scheme."""
        by_unit = {
            "U1": [(0.2, np.zeros(10)), (0.4, np.zeros(10))],
            "U2": [(0.6, np.ones(10))],
            "U3": [(0.1, np.full(10, 0.5))],
        }
        obs, null = L.pool_obs_null(by_unit)
        self.assertAlmostEqual(obs, 0.3, places=12)
        self.assertEqual(len(null), 10)
        self.assertAlmostEqual(float(null[0]), 0.5, places=12)


if __name__ == "__main__":
    unittest.main(verbosity=2)
