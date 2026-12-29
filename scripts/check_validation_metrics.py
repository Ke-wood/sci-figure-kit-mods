"""Unit checks for the standalone validation metrics template."""

import json
import math
from pathlib import Path
import runpy
import unittest

import numpy as np
from scipy import stats


TEMPLATE = (
    Path(__file__).resolve().parents[1]
    / "mods/sci-figure/templates/validation_metrics.py"
)
evaluate = runpy.run_path(str(TEMPLATE))["evaluate"]
EPSILON = float(np.finfo(np.float64).eps)


def reference_auc(y, prob):
    positive = prob[y == 1.0]
    negative = prob[y == 0.0]
    pairs = (positive[:, None] > negative[None, :]).astype(float)
    pairs += 0.5 * (positive[:, None] == negative[None, :])
    return float(pairs.mean())


def reference_brier(y, prob):
    return float(np.mean((prob - y) ** 2))


def reference_log_loss(y, prob):
    losses = np.empty(y.size, dtype=float)
    positive = y == 1.0
    losses[positive] = -np.log(np.maximum(prob[positive], EPSILON))
    negative = ~positive
    losses[negative] = -np.log1p(
        -np.minimum(prob[negative], 1.0 - EPSILON)
    )
    return float(losses.mean())


def reference_bootstrap(y, prob, reps, seed):
    rng = np.random.default_rng(seed)
    negative = np.flatnonzero(y == 0.0)
    positive = np.flatnonzero(y == 1.0)
    estimates = np.empty((reps, 3), dtype=float)
    for replicate in range(reps):
        sample = np.concatenate(
            (
                rng.choice(negative, size=negative.size, replace=True),
                rng.choice(positive, size=positive.size, replace=True),
            )
        )
        sampled_y = y[sample]
        sampled_prob = prob[sample]
        estimates[replicate] = (
            reference_auc(sampled_y, sampled_prob),
            reference_brier(sampled_y, sampled_prob),
            reference_log_loss(sampled_y, sampled_prob),
        )
    return np.percentile(estimates, [2.5, 97.5], axis=0)


def reference_wilson(successes, count):
    z_value = float(stats.norm.ppf(0.975))
    proportion = successes / count
    denominator = 1.0 + z_value**2 / count
    center = (proportion + z_value**2 / (2.0 * count)) / denominator
    half_width = (
        z_value
        * math.sqrt(
            proportion * (1.0 - proportion) / count
            + z_value**2 / (4.0 * count**2)
        )
        / denominator
    )
    return max(0.0, center - half_width), min(1.0, center + half_width)


class ValidationMetricsTests(unittest.TestCase):
    def assert_plain_json(self, value):
        if type(value) is dict:
            for key, item in value.items():
                self.assertIs(type(key), str)
                self.assert_plain_json(item)
        elif type(value) is list:
            for item in value:
                self.assert_plain_json(item)
        elif type(value) is str:
            return
        elif type(value) is int:
            return
        elif type(value) is float:
            self.assertTrue(math.isfinite(value))
        else:
            self.fail(f"非纯 Python JSON 类型: {type(value)!r}")

    def test_schema_ties_metrics_and_stratified_paired_bootstrap(self):
        y = np.array([0.0, 0.0, 1.0, 1.0])
        prob = np.array([0.2, 0.5, 0.5, 0.8])
        reps, seed = 41, 7
        result = evaluate(y, prob, reps=reps, seed=seed)

        self.assertEqual(set(result), {"Validation", "Calibration"})
        self.assertEqual(
            result["Validation"][0],
            ["Metric", "Estimate", "lower95", "upper95"],
        )
        self.assertEqual(
            [row[0] for row in result["Validation"][1:]],
            ["AUC", "Brier", "Log loss"],
        )
        self.assertEqual(
            result["Calibration"][0],
            [
                "Bin",
                "N",
                "Mean probability",
                "Observed",
                "lower95",
                "upper95",
            ],
        )
        self.assert_plain_json(result)
        encoded = json.dumps(result, allow_nan=False)
        self.assertEqual(json.loads(encoded), result)

        expected = [
            reference_auc(y, prob),
            reference_brier(y, prob),
            reference_log_loss(y, prob),
        ]
        self.assertAlmostEqual(expected[0], 0.875, places=15)
        np.testing.assert_allclose(
            [row[1] for row in result["Validation"][1:]],
            expected,
            rtol=0.0,
            atol=1e-15,
        )

        intervals = reference_bootstrap(y, prob, reps, seed)
        actual_intervals = np.array(
            [[row[2], row[3]] for row in result["Validation"][1:]]
        )
        np.testing.assert_allclose(
            actual_intervals, intervals.T, rtol=0.0, atol=1e-15
        )

    def test_calibration_deciles_boundaries_and_wilson_intervals(self):
        y = np.array([0.0, 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 1.0])
        prob = np.array([0.0, 0.05, 0.1, 0.3, 0.7, 0.9, 0.95, 1.0])
        result = evaluate(y, prob, reps=31, seed=3)
        rows = result["Calibration"][1:]

        expected_groups = [
            ("0.0-0.1", [0, 1]),
            ("0.1-0.2", [2]),
            ("0.3-0.4", [3]),
            ("0.7-0.8", [4]),
            ("0.9-1.0", [5, 6, 7]),
        ]
        self.assertEqual([row[0] for row in rows], [item[0] for item in expected_groups])
        for row, (_, indices) in zip(rows, expected_groups):
            count = len(indices)
            successes = int(y[indices].sum())
            low, high = reference_wilson(successes, count)
            self.assertEqual(row[1], count)
            self.assertAlmostEqual(row[2], prob[indices].mean(), places=15)
            self.assertAlmostEqual(row[3], successes / count, places=15)
            self.assertAlmostEqual(row[4], low, places=13)
            self.assertAlmostEqual(row[5], high, places=13)

    def test_probability_boundaries_remain_finite_json(self):
        perfect = evaluate(
            np.array([0.0, 1.0]),
            np.array([0.0, 1.0]),
            reps=1,
            seed=0,
        )
        self.assertEqual(
            [row[1] for row in perfect["Validation"][1:]],
            [1.0, 0.0, 0.0],
        )
        self.assertEqual(
            [row[0] for row in perfect["Calibration"][1:]],
            ["0.0-0.1", "0.9-1.0"],
        )
        self.assert_plain_json(perfect)

        reversed_boundaries = evaluate(
            np.array([0.0, 1.0]),
            np.array([1.0, 0.0]),
            reps=1,
            seed=0,
        )
        self.assertEqual(
            [row[1] for row in reversed_boundaries["Validation"][1:]],
            [0.0, 1.0, -math.log(EPSILON)],
        )
        self.assert_plain_json(reversed_boundaries)
        json.dumps(reversed_boundaries, allow_nan=False)

    def test_reproducibility_and_no_input_mutation(self):
        y = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0])
        prob = np.array([0.02, 0.18, 0.41, 0.63, 0.88, 0.09, 0.31, 0.57, 0.74, 0.97])
        y_before = y.copy()
        prob_before = prob.copy()

        first = evaluate(y, prob, reps=73, seed=2026)
        second = evaluate(y, prob, reps=73, seed=2026)
        other = evaluate(y, prob, reps=73, seed=2027)

        self.assertEqual(first, second)
        self.assertNotEqual(first["Validation"], other["Validation"])
        np.testing.assert_array_equal(y, y_before)
        np.testing.assert_array_equal(prob, prob_before)

    def test_invalid_inputs(self):
        valid_y = np.array([0.0, 1.0])
        valid_prob = np.array([0.2, 0.8])
        invalid_vectors = [
            (np.empty(0), np.empty(0)),
            (np.array([0.0, 0.0]), valid_prob),
            (valid_y, np.array([0.2])),
            (np.array([0.0, 2.0]), valid_prob),
            (np.array([0.0, 0.5]), valid_prob),
            (np.array([0.0, np.nan]), valid_prob),
            (valid_y, np.array([0.2, np.inf])),
            (valid_y, np.array([-0.01, 0.8])),
            (valid_y, np.array([0.2, 1.01])),
            (np.array([[0.0, 1.0]]), np.array([[0.2, 0.8]])),
            (np.array([False, True]), np.array([0.2, 0.8])),
            (valid_y, np.array([False, True])),
            (np.array([0, 1], dtype=object), valid_prob),
            (np.array([0.0 + 0.0j, 1.0 + 0.0j]), valid_prob),
            (np.array(["0", "1"]), valid_prob),
            (np.array(0.0), np.array(0.5)),
        ]
        for y, prob in invalid_vectors:
            with self.subTest(y=y, prob=prob):
                with self.assertRaises(ValueError):
                    evaluate(y, prob, reps=5, seed=1)

        for reps in (0, -1, 1.5, True, "5", None, np.array(5)):
            with self.subTest(reps=reps):
                with self.assertRaises(ValueError):
                    evaluate(valid_y, valid_prob, reps=reps, seed=1)

        for seed in (-1, 1.5, True, "42", None, np.array(42)):
            with self.subTest(seed=seed):
                with self.assertRaises(ValueError):
                    evaluate(valid_y, valid_prob, reps=5, seed=seed)


if __name__ == "__main__":
    unittest.main()
