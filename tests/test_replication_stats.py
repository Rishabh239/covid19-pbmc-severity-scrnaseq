"""Unit tests for preregistered COVID-19 replication statistics."""
import sys
from pathlib import Path
import unittest
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.replication_stats import (
    covariate_sensitivity_ols,
    holm_bonferroni,
    one_sided_hypothesis_test,
    random_effects_meta,
    score_donor_modules,
)


class TestReplicationStats(unittest.TestCase):
    def test_one_sided_directionality(self):
        sev = [2.0, 2.2, 2.5, 2.1]
        mod = [-1.0, -0.8, -1.2, -0.9]
        r_right = one_sided_hypothesis_test(sev, mod, direction="greater")
        r_wrong = one_sided_hypothesis_test(sev, mod, direction="lower")
        self.assertLess(r_right["p_one_sided"], 0.001)
        self.assertGreater(r_wrong["p_one_sided"], 0.999)
        self.assertGreater(r_right["hedges_g"], 0.0)

    def test_holm_bonferroni(self):
        adj = holm_bonferroni([0.01, 0.04, 0.20])
        self.assertAlmostEqual(adj[0], 0.03, places=9)
        self.assertAlmostEqual(adj[1], 0.08, places=9)
        self.assertAlmostEqual(adj[2], 0.20, places=9)

    def test_score_donor_modules(self):
        df = pd.DataFrame(
            {
                "D1": [10.0, 12.0, 2.0],
                "D2": [11.0, 13.0, 3.0],
                "D3": [1.0, 2.0, 12.0],
                "D4": [2.0, 3.0, 13.0],
            },
            index=["G1", "G2", "G3"],
        )
        scores, cov = score_donor_modules(df, {"A": ["G1", "G2", "MISSING"], "B": ["G3"]})
        self.assertEqual(cov["A"]["n_genes_total"], 3)
        self.assertEqual(cov["A"]["n_genes_present"], 2)
        self.assertGreater(scores.loc["D1", "A"], scores.loc["D4", "A"])
        self.assertGreater(scores.loc["D4", "B"], scores.loc["D1", "B"])

    def test_random_effects_meta_identical_effects(self):
        res = random_effects_meta([1.0, 1.0, 1.0], [0.5, 0.5, 0.5])
        self.assertAlmostEqual(res["pooled_effect"], 1.0, places=6)
        self.assertAlmostEqual(res["tau2"], 0.0, places=6)
        self.assertAlmostEqual(res["I2"], 0.0, places=6)

    def test_covariate_sensitivity_handles_collinearity(self):
        df = pd.DataFrame({
            "condition": ["severe", "severe", "severe", "moderate", "moderate", "moderate"],
            "score": [1.5, 1.2, 1.8, -1.0, -1.3, -1.1],
            "age": [60, 55, 70, 52, 48, 65],
            "sex": ["M", "F", "M", "F", "F", "F"],
            "days": [15, 12, 16, 5, 4, 8],
        })
        res = covariate_sensitivity_ols(df, "score", "condition", "moderate", "severe", ["age", "sex", "days"], "greater")
        self.assertEqual(res["n_obs"], 6)
        self.assertTrue(np.isfinite(res["coef_test"]))


if __name__ == "__main__":
    unittest.main()
