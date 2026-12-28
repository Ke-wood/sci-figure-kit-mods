"""Cross-check design_stats.analyze against independent statistical libraries."""

from itertools import combinations
from pathlib import Path
import runpy
import unittest

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.formula.api import ols
from statsmodels.stats.anova import AnovaRM, anova_lm
from statsmodels.stats.multitest import multipletests


MODULE_PATH = (
    Path(__file__).resolve().parent
    / "../mods/sci-figure/templates/design_stats.py"
)
ANALYZE = runpy.run_path(str(MODULE_PATH))["analyze"]


def two_post_rows():
    rng = np.random.default_rng(20261228)
    rows = []
    for ia, a in enumerate(("A1", "A2")):
        for ib, b in enumerate(("B1", "B2", "B3")):
            for _ in range(3):
                value = (
                    4.0
                    + 0.6 * ia
                    - 0.35 * ib
                    + 0.7 * ia * int(ib == 1)
                    + rng.normal(0.0, 0.75)
                )
                rows.append([a, b, float(value)])
    return rows


def three_way_rows():
    rng = np.random.default_rng(20261229)
    rows = []
    for ia, a in enumerate(("A1", "A2")):
        for ib, b in enumerate(("B1", "B2", "B3")):
            for ic, c in enumerate(("C1", "C2")):
                for _ in range(2):
                    value = (
                        2.0
                        + 0.55 * ia
                        + 0.4 * (ib - 1)
                        - 0.35 * ic
                        + 0.65 * ia * int(ib == 1)
                        - 0.45 * ia * ic
                        + 0.5 * int(ib == 2) * ic
                        + 0.45 * ia * int(ib == 2) * ic
                        + rng.normal(0.0, 0.65)
                    )
                    rows.append([a, b, c, float(value)])
    return rows


def repeated_rows():
    rng = np.random.default_rng(20261230)
    conditions = ("C1", "C2", "C3")
    subjects = tuple(f"S{index}" for index in range(1, 7))
    condition_effects = (0.0, 0.85, -0.55)
    subject_effects = rng.normal(0.0, 0.8, size=len(subjects))
    rows = []
    for subject_index, subject in enumerate(subjects):
        for condition_index, condition in enumerate(conditions):
            value = (
                5.0
                + subject_effects[subject_index]
                + condition_effects[condition_index]
                + rng.normal(0.0, 0.65)
            )
            rows.append([condition, float(value), subject])
    return rows


def factorial_effects(factors):
    return [
        ":".join(term)
        for order in range(1, len(factors) + 1)
        for term in combinations(factors, order)
    ]


class DesignStatsTests(unittest.TestCase):
    def assert_holm_matches_statsmodels(self, result):
        self.assertIsInstance(result, dict)
        self.assertIn("pairs", result)
        pairs = result["pairs"]
        self.assertGreater(len(pairs), 1)

        for index, pair in enumerate(pairs):
            with self.subTest(pair=index):
                self.assertIsInstance(pair, dict)
                self.assertIn("p", pair)
                self.assertIn("p_holm", pair)

        raw = np.asarray([pair["p"] for pair in pairs], dtype=float)
        adjusted = np.asarray([pair["p_holm"] for pair in pairs], dtype=float)
        self.assertTrue(np.isfinite(raw).all())
        self.assertTrue(np.all((raw >= 0.0) & (raw <= 1.0)))
        expected = multipletests(raw, method="holm")[1]
        np.testing.assert_allclose(adjusted, expected, rtol=1e-12, atol=1e-15)

    def assert_factorial_matches_statsmodels(self, method, rows, factors):
        result = ANALYZE(method, rows)
        self.assertIsInstance(result, dict)
        self.assertIn("anova", result)
        self.assertIn("pairs", result)

        expected_names = factorial_effects(factors)
        anova = result["anova"]
        self.assertIsInstance(anova, list)
        self.assertEqual(len(anova), len(expected_names))
        for index, entry in enumerate(anova):
            with self.subTest(method=method, entry=index):
                self.assertIsInstance(entry, dict)
                self.assertTrue({"effect", "F", "p"} <= set(entry))
        self.assertCountEqual([entry["effect"] for entry in anova], expected_names)

        factor_columns = {
            factor: f"factor_{index}" for index, factor in enumerate(factors)
        }
        data = pd.DataFrame(
            {
                factor_columns[factor]: [row[index] for row in rows]
                for index, factor in enumerate(factors)
            }
        )
        data["value"] = [row[-1] for row in rows]
        formula = "value ~ " + " * ".join(
            f"C({factor_columns[factor]})" for factor in factors
        )
        reference = anova_lm(ols(formula, data=data).fit(), typ=2)
        residual_df = float(reference.loc["Residual", "df"])
        actual_by_effect = {entry["effect"]: entry for entry in anova}

        for order in range(1, len(factors) + 1):
            for term in combinations(factors, order):
                effect = ":".join(term)
                formula_term = ":".join(
                    f"C({factor_columns[factor]})" for factor in term
                )
                with self.subTest(method=method, effect=effect):
                    expected_f = float(reference.loc[formula_term, "F"])
                    expected_p = float(reference.loc[formula_term, "PR(>F)"])
                    df1 = float(reference.loc[formula_term, "df"])
                    scipy_p = float(stats.f.sf(expected_f, df1, residual_df))
                    np.testing.assert_allclose(
                        expected_p, scipy_p, rtol=1e-12, atol=1e-15
                    )
                    np.testing.assert_allclose(
                        actual_by_effect[effect]["F"],
                        expected_f,
                        rtol=1e-10,
                        atol=1e-12,
                    )
                    np.testing.assert_allclose(
                        actual_by_effect[effect]["p"],
                        expected_p,
                        rtol=1e-10,
                        atol=1e-12,
                    )

        self.assert_holm_matches_statsmodels(result)

    def test_two_post_factorial_matches_statsmodels_and_holm(self):
        self.assert_factorial_matches_statsmodels(
            "two_post", two_post_rows(), ("A", "B")
        )

    def test_three_way_factorial_matches_statsmodels_and_holm(self):
        self.assert_factorial_matches_statsmodels(
            "three", three_way_rows(), ("A", "B", "C")
        )

    def test_rm_matches_anovarm_and_holm(self):
        rows = repeated_rows()
        result = ANALYZE("rm", rows)
        self.assertIsInstance(result, dict)
        self.assertIn("anova", result)
        self.assertIn("pairs", result)
        self.assertEqual(len(result["anova"]), 1)

        entry = result["anova"][0]
        self.assertIsInstance(entry, dict)
        self.assertTrue({"effect", "F", "p"} <= set(entry))

        frame = pd.DataFrame(
            rows, columns=["condition", "value", "subject"], dtype=object
        )
        frame["value"] = frame["value"].astype(float)
        reference = AnovaRM(
            frame, depvar="value", subject="subject", within=["condition"]
        ).fit()
        row = reference.anova_table.iloc[0]
        expected_f = float(row["F Value"])
        expected_p = float(row["Pr > F"])
        df1 = float(row["Num DF"])
        df2 = float(row["Den DF"])
        scipy_p = float(stats.f.sf(expected_f, df1, df2))

        np.testing.assert_allclose(expected_p, scipy_p, rtol=1e-12, atol=1e-15)
        np.testing.assert_allclose(
            entry["F"], expected_f, rtol=1e-10, atol=1e-12
        )
        np.testing.assert_allclose(entry["p"], expected_p, rtol=1e-10, atol=1e-12)
        self.assert_holm_matches_statsmodels(result)


if __name__ == "__main__":
    unittest.main()
