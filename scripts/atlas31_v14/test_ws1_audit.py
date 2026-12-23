"""Synthetic unit tests for ws1_audit.py before running on real data."""
import unittest
import numpy as np
import pandas as pd
from ws1_audit import (
    eval_gate_a,
    exact_auroc,
    marker_metrics,
    paired_diff_evaluate,
    source_centered_spearman_perm,
)


class TestWS1Audit(unittest.TestCase):
    def test_exact_auroc_and_ties(self):
        y = np.array([1, 1, 0, 0], dtype=bool)
        self.assertAlmostEqual(exact_auroc(y, np.array([3.0, 2.0, 1.0, 0.0])), 1.0)
        self.assertAlmostEqual(exact_auroc(y, np.array([1.0, 1.0, 1.0, 1.0])), 0.5)
        self.assertAlmostEqual(exact_auroc(y, np.array([0.0, 1.0, 2.0, 3.0])), 0.0)
        # NaN values ignored cleanly
        self.assertAlmostEqual(
            exact_auroc(np.array([1, 1, 0, 0, 1], dtype=bool), np.array([4.0, 3.0, 1.0, 0.0, np.nan])),
            1.0,
        )

    def test_marker_metrics_mask(self):
        # Unmeasured cells must be excluded from both numerator & denominator (G-33)
        y = np.array([1, 1, 1, 0, 0, 0], dtype=bool)
        det = np.array([1, 0, 0, 0, 0, 1], dtype=bool)
        meas = np.array([1, 1, 0, 1, 1, 0], dtype=bool)  # index 2 & 5 unmeasured
        sc = np.array([5.0, 2.0, np.nan, 1.0, 0.0, np.nan])
        src = np.array(["s1", "s1", "s2", "s1", "s1", "s2"])
        res = marker_metrics(y, det, meas, sc, src)
        self.assertEqual(res["measured_cells"], 4)
        self.assertEqual(res["target_measured"], 2)
        self.assertAlmostEqual(res["tpr"], 0.5)
        self.assertAlmostEqual(res["fpr"], 0.0)
        self.assertAlmostEqual(res["ppv"], 1.0)
        self.assertAlmostEqual(res["auroc_pooled"], 1.0)

    def test_gate_a_boundaries(self):
        self.assertEqual(eval_gate_a(0.80, 0.05, 0.001, 0.90, 0.30), "PASS")
        self.assertEqual(eval_gate_a(0.60, 0.20, 0.001, 0.90, 0.30), "CAUTION")
        self.assertEqual(eval_gate_a(0.45, 0.05, 0.001, 0.90, 0.30), "FAIL")
        self.assertEqual(eval_gate_a(0.85, 0.35, 0.001, 0.90, 0.30), "FAIL")
        self.assertEqual(eval_gate_a(0.85, 0.05, 0.08, 0.90, 0.30), "FAIL")
        self.assertEqual(eval_gate_a(0.85, 0.05, 0.001, 0.60, 0.30), "FAIL")

    def test_paired_diff_evaluate(self):
        n = 30
        rng = np.random.default_rng(7)
        y = np.arange(n, dtype=float)
        x1 = y + rng.normal(0, 0.1, n)      # strongly correlated with y
        x2 = rng.permutation(y)              # uncorrelated with y
        t = pd.DataFrame(dict(
            oncotree="BRCA",
            source=np.where(np.arange(n) < 15, "S1", "S2"),
            patient=[f"P{i}" for i in range(n)],
            site="primary_organ_site",
            depth=50,
            x1=x1,
            x2=x2,
            y=y,
        ))
        row, det = paired_diff_evaluate(t, seed=42, nperm=999)
        self.assertEqual(row["codes"], 1)
        self.assertGreater(row["mean_delta"], 0.7)
        self.assertLess(row["p"], 0.01)
        self.assertEqual(len(det), 1)

    def test_source_centered_spearman(self):
        x = np.concatenate([np.arange(10.0), np.arange(10.0) + 100.0])
        y = np.concatenate([np.arange(10.0), np.arange(10.0) - 50.0])
        s = np.array(["A"] * 10 + ["B"] * 10)
        res = source_centered_spearman_perm(x, y, s, seed=1, nperm=499)
        self.assertAlmostEqual(res["rho"], 1.0, places=5)
        self.assertAlmostEqual(res["p"], 1.0 / 500.0)


if __name__ == "__main__":
    unittest.main()
