"""Synthetic calibration tests for ICI triad spatial proximity primitives (pre-run gate, PREREG §5).

Must pass 100% before executing on any real spatial coordinates.
"""
from __future__ import annotations

import os
import sys
import unittest
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import triad_spatial_lib as L  # noqa: E402


class TestTriadSpatialPrimitives(unittest.TestCase):
    def test_1_null_tissue_no_false_positive_enrichment(self):
        """Pure random spatial tissue yields log2 enrichment ~0 for pairwise and 3-way triad."""
        rng = np.random.default_rng(101)
        n = 4500
        xy = rng.uniform(0.0, 1000.0, size=(n, 2))
        lin = rng.choice(["CD4T", "Myeloid", "CD8T"], size=n, p=[0.2, 0.5, 0.3])
        a = (lin == "CD4T") & (rng.random(n) < 0.25)
        p1 = lin == "Myeloid"
        b1 = p1 & (rng.random(n) < 0.20)
        p2 = lin == "CD8T"
        b2 = p2 & (rng.random(n) < 0.25)

        for mode in ("section", "tile200"):
            obs, nm, nl = L.prox_test(xy, a, b1, p1, r_max=30.0, nperm=300, rng=rng, mode=mode)
            e = L.log2e(obs, nm)
            self.assertLess(abs(e), 0.25, f"Unexpected null pairwise enrichment ({mode}): {e}")
            obs3, nm3, nl3 = L.triad_test(xy, a, b1, p1, b2, p2, r_max=30.0, nperm=300, rng=rng, mode=mode)
            e3 = L.log2e(obs3, nm3)
            self.assertLess(abs(e3), 0.35, f"Unexpected null triad enrichment ({mode}): {e3}")

    def test_2_planted_local_triad_survives_section_tile200_and_ring(self):
        """Planted 20-35 um local triad clusters are detected under section, tile200, and 15-50 um ring."""
        rng = np.random.default_rng(202)
        n_bg = 5000
        xy_bg = rng.uniform(0.0, 1200.0, size=(n_bg, 2))
        lin_bg = rng.choice(["CD4T", "Myeloid", "CD8T"], size=n_bg, p=[0.25, 0.45, 0.30])
        a_bg = (lin_bg == "CD4T") & (rng.random(n_bg) < 0.05)
        b1_bg = (lin_bg == "Myeloid") & (rng.random(n_bg) < 0.06)
        b2_bg = (lin_bg == "CD8T") & (rng.random(n_bg) < 0.06)

        # Plant 120 local triads with partner offsets at 18-26 um (inside both 30 um and 15-50 um ring)
        centers = rng.uniform(50.0, 1150.0, size=(120, 2))
        ang1 = rng.uniform(0, 2 * np.pi, 120)
        rad1 = rng.uniform(18.0, 25.0, 120)
        c_b1 = centers + np.column_stack([rad1 * np.cos(ang1), rad1 * np.sin(ang1)])
        ang2 = rng.uniform(0, 2 * np.pi, 120)
        rad2 = rng.uniform(18.0, 25.0, 120)
        c_b2 = centers + np.column_stack([rad2 * np.cos(ang2), rad2 * np.sin(ang2)])

        xy = np.vstack([xy_bg, centers, c_b1, c_b2])
        lin = np.concatenate([lin_bg, ["CD4T"] * 120, ["Myeloid"] * 120, ["CD8T"] * 120])
        a = np.concatenate([a_bg, np.ones(120, bool), np.zeros(240, bool)])
        b1 = np.concatenate([b1_bg, np.zeros(120, bool), np.ones(120, bool), np.zeros(120, bool)])
        b2 = np.concatenate([b2_bg, np.zeros(240, bool), np.ones(120, bool)])
        p1, p2 = lin == "Myeloid", lin == "CD8T"

        for mode in ("section", "tile200"):
            for r_min, r_max in ((0.0, 30.0), (15.0, 50.0)):
                obs, nm, nl = L.triad_test(xy, a, b1, p1, b2, p2, r_max=r_max, r_min=r_min, nperm=300, rng=rng, mode=mode)
                e = L.log2e(obs, nm)
                pv = L.perm_p(obs, nl)
                self.assertGreater(e, 0.45, f"Planted triad missed ({mode}, {r_min}-{r_max}): {e}")
                self.assertLess(pv, 0.01, f"Planted triad p too high ({mode}, {r_min}-{r_max}): {pv}")

    def test_3_p5_falsification_diffuse_200um_field_vanishes_under_tile200(self):
        """Diffuse 200 um regional field ONLY: positive under section null, collapses to ~0 under tile200."""
        rng = np.random.default_rng(303)
        n = 12000
        xy = rng.uniform(0.0, 1200.0, size=(n, 2))
        lin = rng.choice(["CD4T", "Myeloid", "CD8T"], size=n, p=[0.25, 0.45, 0.30])
        # Define 6x6 tiles of 200 um; 9 hot tiles have 6x higher positivity for all 3 markers,
        # but cells are COMPLETELY UNIFORM inside each 200 um tile (zero <30 um contact mechanism).
        tids = L.tile_ids(xy, size=200.0)
        uniq = np.unique(tids)
        hot_tiles = set(rng.choice(uniq, size=9, replace=False).tolist())
        is_hot = np.isin(tids, list(hot_tiles))
        p_pos = np.where(is_hot, 0.45, 0.04)
        a = (lin == "CD4T") & (rng.random(n) < p_pos)
        b1 = (lin == "Myeloid") & (rng.random(n) < p_pos)
        b2 = (lin == "CD8T") & (rng.random(n) < p_pos)
        p1, p2 = lin == "Myeloid", lin == "CD8T"

        # Under section null: strongly positive (regional clustering!)
        o_sec, nm_sec, nl_sec = L.triad_test(xy, a, b1, p1, b2, p2, r_max=30.0, nperm=300, rng=rng, mode="section")
        self.assertGreater(L.log2e(o_sec, nm_sec), 0.50)
        self.assertLess(L.perm_p(o_sec, nl_sec), 0.01)

        # Under tile200 null: collapses to ~0 and non-significant!
        o_t, nm_t, nl_t = L.triad_test(xy, a, b1, p1, b2, p2, r_max=30.0, nperm=300, rng=rng, mode="tile200")
        e_t = L.log2e(o_t, nm_t)
        self.assertLess(abs(e_t), 0.15, f"Diffuse field leaked into tile200 null: {e_t}")
        self.assertGreater(L.perm_p(o_t, nl_t), 0.05)

    def test_4_ws2_r3_self_pairing_exclusion(self):
        """When A and B are disjoint subsets of the SAME pool, null enrichment stays ~0 (no -0.2 bias)."""
        rng = np.random.default_rng(404)
        n = 3000
        xy = rng.uniform(0.0, 500.0, size=(n, 2))
        pool = np.ones(n, dtype=bool)
        idx = rng.permutation(n)
        a = np.zeros(n, dtype=bool); a[idx[:300]] = True
        b = np.zeros(n, dtype=bool); b[idx[300:600]] = True
        obs, nm, _ = L.prox_test(xy, a, b, pool, r_max=20.0, nperm=400, rng=rng, mode="section")
        self.assertLess(abs(L.log2e(obs, nm)), 0.08)

    def test_5_annulus_excludes_inner_radius(self):
        """15-50 um ring strictly ignores cells at d <= 15 um and captures cells at 15 < d <= 50 um."""
        xy_a = np.array([[0.0, 0.0]])
        xy_p = np.array([[5.0, 0.0], [15.0, 0.0], [15.1, 0.0], [50.0, 0.0], [50.1, 0.0]])
        M = L.incidence(xy_a, xy_p, r_max=50.0, r_min=15.0).toarray().ravel()
        np.testing.assert_array_equal(M, np.array([0, 0, 1, 1, 0], dtype=np.int8))

    def test_6_g43_control_q95_hierarchy(self):
        """gene-level q95 aggregates across units per gene before taking quantile; differs from gene x unit."""
        rng = np.random.default_rng(606)
        rows = []
        for g in range(30):
            for u in range(10):
                rows.append(dict(gene=f"G{g}", unit=f"U{u}", log2_enrich=float(rng.normal(0.0, 0.5))))
        df = pd.DataFrame(rows)
        q_gene, q_gu, ng = L.control_q95(df)
        self.assertEqual(ng, 30)
        self.assertLess(q_gene, q_gu)

    def test_7_grid_partial_spearman_removes_isg_confounder(self):
        """If two markers only covary via a shared tile ISG field, partial_spearman collapses while raw is high."""
        rng = np.random.default_rng(707)
        n = 15000
        xy = rng.uniform(0.0, 1200.0, size=(n, 2))
        lin = rng.choice(["CD4T", "Myeloid", "CD8T"], size=n, p=[0.25, 0.45, 0.30])
        tids = L.tile_ids(xy, size=200.0)
        uniq = np.unique(tids)
        isg_field = dict(zip(uniq, rng.uniform(0.05, 0.85, len(uniq))))
        p = np.array([isg_field[t] for t in tids])
        # Pure shared ISG driver
        fa = rng.random(n) < p
        fb = rng.random(n) < p
        fisg = rng.random(n) < p
        res = L.grid_regional_test(
            xy, lin == "CD4T", fa, lin == "CD8T", fb,
            lin == "Myeloid", fisg, np.ones(n, bool), nperm=300, rng=rng
        )
        self.assertIsNotNone(res)
        self.assertGreater(res["rho_raw"], 0.65)
        self.assertLess(abs(res["rho_partial_isg_imm"]), 0.35)

    def test_8_combine_verdicts_level_a_b_c_d(self):
        """End-to-end check of combine_triad_spatial.py Level A/B/C/D rules from CSV roundtrip."""
        import subprocess, tempfile
        from pathlib import Path

        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            rng = np.random.default_rng(808)
            null_sig = rng.normal(0.0, 0.05, size=200)
            for p_idx, panel in enumerate(["P1", "P2", "P3"]):
                d = base / panel
                d.mkdir(parents=True, exist_ok=True)
                rows, keys, obs_l, null_l = [], [], [], []
                for tname in ["E1_CD4_CXCL13__CD8_Tex", "E2_CD8_Tex__Mye_CXCL9", "E3_CD4_CXCL13__Mye_CXCL9", "T3_Triad_CD4_anchor"]:
                    for sc in ["r15", "r30", "ring15_50", "r50"]:
                        for mode in ["section", "tile200"]:
                            # E1: Level A (passes section, tile200, ring on P1 & P2)
                            # E2: Level B (passes section r30 on P1 & P2, fails tile200)
                            # E3: Level C (passes section r30 on P1 only)
                            # T3: Level D (fails G-43 control everywhere)
                            med = 0.05
                            q95 = 0.20
                            if tname == "E1_CD4_CXCL13__CD8_Tex" and p_idx < 2:
                                med = 0.80
                            elif tname == "E2_CD8_Tex__Mye_CXCL9" and p_idx < 2 and mode == "section":
                                med = 0.80
                            elif tname == "E3_CD4_CXCL13__Mye_CXCL9" and p_idx == 0 and mode == "section":
                                med = 0.80
                            elif tname == "T3_Triad_CD4_anchor":
                                med = 0.80; q95 = 0.90  # significant p, but fails G-43!
                            rows.append(dict(
                                panel=panel, test=tname, family="primary", scale=sc, mode=mode,
                                sections=10, units=10, median_log2_enrich=med, iqr_lo=med - 0.1, iqr_hi=med + 0.1,
                                units_positive=9 if med > 0.5 else 5, frac_units_positive=0.9 if med > 0.5 else 0.5,
                                sections_p05=9, pooled_obs=med, pooled_p_unadj=0.005 if med > 0.5 else 0.4,
                                control_q95_gene=q95, control_q95_gu=q95 + 0.1, control_genes=30,
                                beats_ctrl_gene=(med > q95), beats_ctrl_gu=(med > q95 + 0.1),
                            ))
                            keys.append(f"{tname}|{sc}|{mode}")
                            obs_l.append(med)
                            null_l.append(null_sig)
                pd.DataFrame(rows).to_csv(d / "summary.tsv", sep="\t", index=False)
                np.savez_compressed(d / "pooled_null.npz", keys=np.array(keys), obs=np.array(obs_l), null=np.vstack(null_l))
            comb = Path(__file__).with_name("combine_triad_spatial.py")
            res = subprocess.run([sys.executable, str(comb), str(base), "P1", "P2", "P3"], check=True, capture_output=True, text=True)
            V = pd.read_csv(base / "combined/verdicts_primary.tsv", sep="\t").set_index("test")["verdict"].to_dict()
            self.assertEqual(V["E1_CD4_CXCL13__CD8_Tex"], "Level_A_single_platform_local_contact_niche")
            self.assertEqual(V["E2_CD8_Tex__Mye_CXCL9"], "Level_B_regional_colocalized_microdomain")
            self.assertEqual(V["E3_CD4_CXCL13__Mye_CXCL9"], "Level_C_single_panel_partial")
            self.assertEqual(V["T3_Triad_CD4_anchor"], "Level_D_not_supported")

    def test_9_active_column_hypergeometric_matches_full_pool_null(self):
        """Active-column exact hypergeometric sampler matches brute-force full-pool permutation null."""
        rng1 = np.random.default_rng(909)
        rng2 = np.random.default_rng(910)
        n = 4000
        xy = rng1.uniform(0.0, 2000.0, size=(n, 2))
        # A cells clustered in [0, 400]^2 so only ~4% of pool is active!
        a = (xy[:, 0] < 400) & (xy[:, 1] < 400) & (rng1.random(n) < 0.5)
        pool = ~a
        b = pool & (rng1.random(n) < 0.15)
        idx_p = np.flatnonzero(pool)
        M = L.incidence(xy[a], xy[idx_p], r_max=30.0)
        v = b[idx_p].astype(np.int8)
        for mode in ("section", "tile200"):
            obs_opt, nm_opt, nl_opt = L.prox_test(xy, a, b, pool, r_max=30.0, nperm=2000, rng=rng1, mode=mode)
            if mode == "section":
                P_full = L.make_perm_matrix_section(len(idx_p), int(v.sum()), 2000, rng2)
            else:
                P_full = L.make_perm_matrix_tile(L.tile_ids(xy[idx_p]), v, 2000, rng2)
            nl_full = np.asarray((M @ P_full > 0).mean(axis=0)).ravel()
            self.assertAlmostEqual(obs_opt, float((M @ v > 0).mean()), places=12)
            self.assertAlmostEqual(nm_opt, float(nl_full.mean()), delta=0.015)
            self.assertAlmostEqual(float(nl_opt.std()), float(nl_full.std()), delta=0.015)


if __name__ == "__main__":
    unittest.main(verbosity=2)
