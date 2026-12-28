"""Cross-check evidence_stats.analyze against independent statistical libraries."""

from pathlib import Path
import runpy
import unittest

import numpy as np
from scipy import stats
from statsmodels.stats.meta_analysis import combine_effects
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.proportion import proportion_confint


ANALYZE = runpy.run_path(
    str(
        Path(__file__).resolve().parents[1]
        / "mods/sci-figure/templates/evidence_stats.py"
    )
)["analyze"]

VOLCANO_HEADERS = ["Feature", "log2FC", "p", "SE"]
VOLCANO_ROWS = [
    ["GeneC", -1.80, 0.030, 0.42],
    ["GeneA", 2.10, 0.0005, 0.35],
    ["GeneD", 0.20, 0.610, 0.18],
    ["GeneB", 1.25, 0.012, 0.50],
    ["GeneE", -2.40, 0.046, 0.55],
]

FOREST_HEADERS = ["Study", "Effect", "SE"]
FOREST_ROWS = [
    ["Study 1", 0.10, 0.12],
    ["Study 2", 0.45, 0.18],
    ["Study 3", 0.95, 0.22],
    ["Study 4", 1.55, 0.30],
    ["Study 5", 0.20, 0.15],
]

ENRICH_HEADERS = ["Term", "Hits", "Selected", "SetSize", "Background"]
ENRICH_ROWS = [
    ["Pathway 1", 4, 20, 30, 240],
    ["Pathway 2", 9, 20, 28, 240],
    ["Pathway 3", 0, 20, 12, 240],
    ["Pathway 4", 2, 20, 15, 240],
    ["Pathway 5", 6, 20, 22, 240],
]


class EvidenceStatsTests(unittest.TestCase):
    def test_volcano_bh_and_normal_intervals(self):
        result = ANALYZE("volcano", VOLCANO_HEADERS, VOLCANO_ROWS)
        self.assertIsInstance(result, dict)
        items = result["items"]
        self.assertIsInstance(items, list)
        self.assertEqual(len(items), len(VOLCANO_ROWS))
        self.assertTrue(all(isinstance(item, dict) for item in items))

        effects = np.asarray([row[1] for row in VOLCANO_ROWS], dtype=float)
        pvalues = np.asarray([row[2] for row in VOLCANO_ROWS], dtype=float)
        standard_errors = np.asarray(
            [row[3] for row in VOLCANO_ROWS], dtype=float
        )
        expected_q = multipletests(pvalues, method="fdr_bh")[1]
        z_value = stats.norm.ppf(0.975)

        np.testing.assert_allclose(
            [item["q"] for item in items],
            expected_q,
            rtol=1e-12,
            atol=1e-15,
        )
        np.testing.assert_allclose(
            [item["lower95"] for item in items],
            effects - z_value * standard_errors,
            rtol=1e-12,
            atol=1e-14,
        )
        np.testing.assert_allclose(
            [item["upper95"] for item in items],
            effects + z_value * standard_errors,
            rtol=1e-12,
            atol=1e-14,
        )

    def test_forest_dl_and_fixed_effects(self):
        result = ANALYZE("forest", FOREST_HEADERS, FOREST_ROWS)
        self.assertIsInstance(result, dict)
        summary = result["summary"]
        self.assertIsInstance(summary, dict)

        effects = np.asarray([row[1] for row in FOREST_ROWS], dtype=float)
        variances = np.asarray(
            [row[2] ** 2 for row in FOREST_ROWS], dtype=float
        )
        reference = combine_effects(
            effects, variances, method_re="chi2"
        )
        self.assertGreater(reference.q, 20.0)
        self.assertGreater(reference.tau2, 0.0)
        self.assertGreater(reference.i2, 0.5)

        self.assertAlmostEqual(
            summary["fixed"], reference.mean_effect_fe, delta=1e-12
        )
        self.assertAlmostEqual(
            summary["random"], reference.mean_effect_re, delta=1e-12
        )
        self.assertAlmostEqual(summary["tau2"], reference.tau2, delta=1e-12)
        self.assertAlmostEqual(summary["Q"], reference.q, delta=1e-12)
        self.assertAlmostEqual(
            summary["I2"], 100.0 * reference.i2, delta=1e-12
        )

    def test_enrich_hypergeometric_bh_and_wilson(self):
        result = ANALYZE("enrich", ENRICH_HEADERS, ENRICH_ROWS)
        self.assertIsInstance(result, dict)
        items = result["items"]
        self.assertIsInstance(items, list)
        self.assertEqual(len(items), len(ENRICH_ROWS))
        self.assertTrue(all(isinstance(item, dict) for item in items))

        expected_p = []
        expected_intervals = []
        for _, hits, selected, set_size, background in ENRICH_ROWS:
            table = [
                [hits, selected - hits],
                [set_size - hits, background - set_size - selected + hits],
            ]
            expected_p.append(
                stats.fisher_exact(table, alternative="greater").pvalue
            )
            expected_intervals.append(
                proportion_confint(
                    hits, selected, alpha=0.05, method="wilson"
                )
            )

        expected_p = np.asarray(expected_p, dtype=float)
        expected_q = multipletests(expected_p, method="fdr_bh")[1]
        expected_low = [interval[0] for interval in expected_intervals]
        expected_high = [interval[1] for interval in expected_intervals]

        np.testing.assert_allclose(
            [item["p"] for item in items],
            expected_p,
            rtol=1e-12,
            atol=1e-15,
        )
        np.testing.assert_allclose(
            [item["q"] for item in items],
            expected_q,
            rtol=1e-12,
            atol=1e-15,
        )
        np.testing.assert_allclose(
            [item["lower95"] for item in items],
            expected_low,
            rtol=1e-12,
            atol=1e-14,
        )
        np.testing.assert_allclose(
            [item["upper95"] for item in items],
            expected_high,
            rtol=1e-12,
            atol=1e-14,
        )


if __name__ == "__main__":
    unittest.main()
