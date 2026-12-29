"""Numerical and end-to-end checks for the rms external prediction audit."""

from __future__ import annotations

import hashlib
import inspect
import json
import math
from pathlib import Path
import runpy
import struct
import tempfile
import unittest

import numpy as np


TEMPLATE = (
    Path(__file__).resolve().parents[1]
    / "mods/rms/templates/prediction_audit.py"
)
MODULE = runpy.run_path(str(TEMPLATE))
EVALUATE = MODULE["evaluate"]
RUN = MODULE["run"]

OUTCOME = np.asarray([0.0] * 10 + [1.0] * 10)
PROBABILITY = np.asarray(
    [
        0.02,
        0.08,
        0.12,
        0.18,
        0.22,
        0.28,
        0.35,
        0.45,
        0.55,
        0.70,
        0.25,
        0.38,
        0.48,
        0.55,
        0.62,
        0.70,
        0.78,
        0.84,
        0.91,
        0.97,
    ],
    dtype=float,
)


def reference_audit(
    outcome: np.ndarray,
    probability: np.ndarray,
    replicates: int,
    seed: int,
) -> dict:
    """Independent brute-force calculation of all reported quantities."""
    thresholds = np.arange(1, 100, dtype=float) / 100.0
    bin_edges = np.arange(1, 10, dtype=float) / 10.0
    rng = np.random.default_rng(seed)
    negative = np.flatnonzero(outcome == 0.0)
    positive = np.flatnonzero(outcome == 1.0)
    brier_draws = []
    decision_draws = []
    calibration_draws = np.full((replicates, 10), np.nan, dtype=float)

    for replicate in range(replicates):
        sampled_negative = rng.choice(
            negative, size=negative.size, replace=True
        )
        sampled_positive = rng.choice(
            positive, size=positive.size, replace=True
        )
        indices = np.concatenate((sampled_negative, sampled_positive))
        sampled_outcome = outcome[indices]
        sampled_probability = probability[indices]
        brier_draws.append(
            np.mean((sampled_probability - sampled_outcome) ** 2)
        )

        for bin_index in range(10):
            left = bin_index / 10.0
            right = (bin_index + 1) / 10.0
            if bin_index == 9:
                mask = (sampled_probability >= left) & (
                    sampled_probability <= 1.0
                )
            else:
                mask = (sampled_probability >= left) & (
                    sampled_probability < right
                )
            count = int(np.count_nonzero(mask))
            if count:
                calibration_draws[replicate, bin_index] = (
                    float(np.sum(sampled_outcome[mask])) / count
                )

        replicate_curve = []
        for threshold in thresholds:
            selected = sampled_probability >= threshold
            true_positive = np.count_nonzero(
                selected & (sampled_outcome == 1.0)
            )
            false_positive = np.count_nonzero(
                selected & (sampled_outcome == 0.0)
            )
            odd = threshold / (1.0 - threshold)
            replicate_curve.append(
                true_positive / len(sampled_outcome)
                - false_positive / len(sampled_outcome) * odd
            )
        decision_draws.append(replicate_curve)

    brier_draws_array = np.asarray(brier_draws, dtype=float)
    decision_draws_array = np.asarray(decision_draws, dtype=float)
    prevalence = float(np.mean(outcome))
    original_bins = np.digitize(
        probability, bin_edges, right=False
    )
    calibration_reference = []
    for bin_index in range(10):
        mask = original_bins == bin_index
        count = int(np.count_nonzero(mask))
        if not count:
            continue
        observed = float(np.mean(outcome[mask]))
        draws = calibration_draws[:, bin_index]
        draws = draws[np.isfinite(draws)]
        if draws.size:
            lower, upper = np.percentile(draws, [2.5, 97.5])
        else:
            lower = upper = observed
        calibration_reference.append(
            {
                "bin": f"{bin_index / 10.0:.1f}-{(bin_index + 1) / 10.0:.1f}",
                "n": count,
                "events": int(np.sum(outcome[mask])),
                "mean_probability": float(np.mean(probability[mask])),
                "observed_event_rate": observed,
                "lower95": float(np.clip(lower, 0.0, 1.0)),
                "upper95": float(np.clip(upper, 0.0, 1.0)),
            }
        )

    point_curve = []
    for threshold in thresholds:
        selected = probability >= threshold
        true_positive = np.count_nonzero(
            selected & (outcome == 1.0)
        )
        false_positive = np.count_nonzero(
            selected & (outcome == 0.0)
        )
        odd = threshold / (1.0 - threshold)
        point_curve.append(
            true_positive / len(outcome)
            - false_positive / len(outcome) * odd
        )
    decision_lower, decision_upper = np.percentile(
        decision_draws_array, [2.5, 97.5], axis=0
    )
    treat_all = prevalence - (1.0 - prevalence) * (
        thresholds / (1.0 - thresholds)
    )
    decision_reference = [
        {
            "threshold": float(threshold),
            "model_net_benefit": float(point),
            "model_lower95": float(lower),
            "model_upper95": float(upper),
            "treat_all": float(reference),
            "treat_none": 0.0,
        }
        for threshold, point, lower, upper, reference in zip(
            thresholds,
            point_curve,
            decision_lower,
            decision_upper,
            treat_all,
        )
    ]
    brier_lower, brier_upper = np.percentile(
        brier_draws_array, [2.5, 97.5]
    )
    return {
        "summary": {
            "n": len(outcome),
            "events": int(np.sum(outcome)),
            "non_events": int(len(outcome) - np.sum(outcome)),
            "prevalence": prevalence,
        },
        "brier": {
            "estimate": float(np.mean((probability - outcome) ** 2)),
            "lower95": float(brier_lower),
            "upper95": float(brier_upper),
        },
        "calibration": calibration_reference,
        "decision_curve": decision_reference,
    }


def write_csv(path: Path, outcome: np.ndarray, probability: np.ndarray) -> bytes:
    lines = ["\ufeffoutcome, probability,id"]
    lines.extend(
        f"{int(y)},{p:.15g},row-{index + 1}"
        for index, (y, p) in enumerate(zip(outcome, probability))
    )
    raw = ("\r\n".join(lines) + "\r\n").encode("utf-8")
    path.write_bytes(raw)
    return raw


class PredictionAuditTests(unittest.TestCase):
    def assert_plain_finite_json(self, value) -> None:
        if type(value) is dict:
            for key, item in value.items():
                self.assertIs(type(key), str)
                self.assert_plain_finite_json(item)
        elif type(value) is list:
            for item in value:
                self.assert_plain_finite_json(item)
        elif type(value) is str or type(value) is int:
            return
        elif type(value) is float:
            self.assertTrue(math.isfinite(value))
        else:
            self.fail(f"非纯 Python JSON 类型: {type(value)!r}")

    def test_public_api_signature(self) -> None:
        self.assertEqual(list(inspect.signature(RUN).parameters), ["source", "out"])

    def test_metrics_calibration_and_decision_curve_match_reference(self) -> None:
        replicates, seed = 37, 17
        actual = EVALUATE(
            OUTCOME,
            PROBABILITY,
            reps=replicates,
            seed=seed,
        )
        expected = reference_audit(
            OUTCOME, PROBABILITY, replicates, seed
        )
        self.assert_plain_finite_json(actual)
        self.assertEqual(actual["summary"], expected["summary"])
        self.assertEqual(actual["bootstrap"]["replicates"], replicates)
        self.assertEqual(actual["bootstrap"]["seed"], seed)
        self.assertEqual(actual["bootstrap"]["strata"], "outcome")

        self.assertAlmostEqual(
            actual["brier"]["estimate"],
            expected["brier"]["estimate"],
            places=14,
        )
        self.assertAlmostEqual(
            actual["brier"]["lower95"],
            expected["brier"]["lower95"],
            places=14,
        )
        self.assertAlmostEqual(
            actual["brier"]["upper95"],
            expected["brier"]["upper95"],
            places=14,
        )

        self.assertEqual(len(actual["calibration"]), 10)
        for row, reference in zip(
            actual["calibration"], expected["calibration"]
        ):
            self.assertEqual(row["bin"], reference["bin"])
            self.assertEqual(row["n"], reference["n"])
            self.assertEqual(row["events"], reference["events"])
            for key in (
                "mean_probability",
                "observed_event_rate",
                "lower95",
                "upper95",
            ):
                self.assertAlmostEqual(row[key], reference[key], places=14)

        self.assertEqual(len(actual["decision_curve"]), 99)
        for row, reference in zip(
            actual["decision_curve"], expected["decision_curve"]
        ):
            for key in (
                "threshold",
                "model_net_benefit",
                "model_lower95",
                "model_upper95",
                "treat_all",
                "treat_none",
            ):
                self.assertAlmostEqual(row[key], reference[key], places=14)

    def test_probability_boundaries_and_input_invariance(self) -> None:
        outcome = np.asarray([0.0, 0.0, 1.0, 1.0])
        probability = np.asarray([0.0, 0.1, 0.9, 1.0])
        outcome_before = outcome.copy()
        probability_before = probability.copy()
        result = EVALUATE(outcome, probability, reps=23, seed=5)
        self.assertEqual(
            [row["bin"] for row in result["calibration"]],
            ["0.0-0.1", "0.1-0.2", "0.9-1.0"],
        )
        self.assertEqual(result["summary"]["events"], 2)
        self.assertEqual(result["summary"]["non_events"], 2)
        self.assertAlmostEqual(
            result["brier"]["estimate"], (0.1 ** 2 + 0.1 ** 2) / 4.0
        )
        np.testing.assert_array_equal(outcome, outcome_before)
        np.testing.assert_array_equal(probability, probability_before)

        repeated = EVALUATE(outcome, probability, reps=23, seed=5)
        self.assertEqual(result, repeated)
        different_seed = EVALUATE(
            OUTCOME, PROBABILITY, reps=23, seed=6
        )
        baseline_seed = EVALUATE(
            OUTCOME, PROBABILITY, reps=23, seed=5
        )
        self.assertNotEqual(
            baseline_seed["decision_curve"],
            different_seed["decision_curve"],
        )

    def test_run_writes_real_figures_and_json_audit(self) -> None:
        replicates, seed = 31, 9
        expected = reference_audit(
            OUTCOME, PROBABILITY, replicates, seed
        )
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "external_validation.csv"
            output = root / "audit output"
            raw = write_csv(source, OUTCOME, PROBABILITY)
            result = RUN(source, output)

            self.assertEqual(result["schema"], "prediction-audit/1.0")
            self.assertEqual(result["input"]["file"], source.name)
            self.assertEqual(
                result["input"]["sha256"],
                hashlib.sha256(raw).hexdigest(),
            )
            self.assertEqual(result["bootstrap"]["replicates"], 500)
            self.assertEqual(result["bootstrap"]["seed"], 42)
            self.assertEqual(result["summary"], expected["summary"])

            for name in (
                "figure.png",
                "figure.pdf",
                "figure.svg",
                "results.json",
            ):
                path = output / name
                self.assertTrue(path.is_file(), name)
                self.assertGreater(path.stat().st_size, 0, name)

            png_bytes = (output / "figure.png").read_bytes()
            self.assertEqual(png_bytes[:8], b"\x89PNG\r\n\x1a\n")
            width, height = struct.unpack(">II", png_bytes[16:24])
            self.assertGreaterEqual(width, 2000)
            self.assertGreaterEqual(height, 900)

            pdf_bytes = (output / "figure.pdf").read_bytes()
            self.assertTrue(pdf_bytes.startswith(b"%PDF-"))
            self.assertNotIn(b"/Subtype /Type3", pdf_bytes)

            svg_text = (output / "figure.svg").read_text(encoding="utf-8")
            self.assertIn("<svg", svg_text)
            self.assertIn("<text", svg_text)

            serialized = (output / "results.json").read_text(
                encoding="utf-8"
            )
            self.assertNotIn("NaN", serialized)
            self.assertNotIn("Infinity", serialized)
            decoded = json.loads(serialized)
            self.assertEqual(decoded, result)
            self.assert_plain_finite_json(decoded)

            direct = EVALUATE(OUTCOME, PROBABILITY)
            self.assertEqual(decoded["brier"], direct["brier"])
            self.assertEqual(
                decoded["calibration"], direct["calibration"]
            )
            self.assertEqual(
                decoded["decision_curve"],
                direct["decision_curve"],
            )

    def test_invalid_vectors_and_parameters_fail_closed(self) -> None:
        valid_outcome = np.asarray([0.0, 1.0])
        valid_probability = np.asarray([0.2, 0.8])
        vector_cases = [
            (np.empty(0), np.empty(0)),
            (np.asarray([0.0, 0.0]), valid_probability),
            (valid_outcome, np.asarray([0.2])),
            (np.asarray([0.0, 2.0]), valid_probability),
            (np.asarray([0.0, 0.5]), valid_probability),
            (np.asarray([0.0, np.nan]), valid_probability),
            (valid_outcome, np.asarray([0.2, np.inf])),
            (valid_outcome, np.asarray([-0.01, 0.8])),
            (valid_outcome, np.asarray([0.2, 1.01])),
            (
                np.asarray([[0.0, 1.0]]),
                np.asarray([[0.2, 0.8]]),
            ),
            (
                np.asarray(["0", "1"]),
                valid_probability,
            ),
        ]
        for outcome, probability in vector_cases:
            with self.subTest(outcome=outcome, probability=probability):
                with self.assertRaises(ValueError):
                    EVALUATE(
                        outcome,
                        probability,
                        reps=5,
                        seed=1,
                    )
        for replicates in (0, -1, 1.5, True, "5", None):
            with self.subTest(replicates=replicates):
                with self.assertRaises(ValueError):
                    EVALUATE(
                        valid_outcome,
                        valid_probability,
                        reps=replicates,
                        seed=1,
                    )
        for seed in (-1, 1.5, True, "42", None):
            with self.subTest(seed=seed):
                with self.assertRaises(ValueError):
                    EVALUATE(
                        valid_outcome,
                        valid_probability,
                        reps=5,
                        seed=seed,
                    )

    def test_invalid_csv_inputs_fail_before_output_creation(self) -> None:
        cases = {
            "missing_column": "outcome,prob\n0,0.2\n1,0.8\n",
            "duplicate_column": (
                "outcome,outcome,probability\n0,0,0.2\n1,1,0.8\n"
            ),
            "empty": "outcome,probability\n",
            "one_class": "outcome,probability\n0,0.2\n0,0.8\n",
            "bad_outcome": "outcome,probability\n0,0.2\n2,0.8\n",
            "bad_probability": "outcome,probability\n0,0.2\n1,1.2\n",
            "nan_probability": "outcome,probability\n0,0.2\n1,nan\n",
            "ragged_row": "outcome,probability\n0,0.2,extra\n1,0.8\n",
        }
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            for name, content in cases.items():
                with self.subTest(name=name):
                    source = root / f"{name}.csv"
                    output = root / f"{name}-out"
                    source.write_text(content, encoding="utf-8")
                    with self.assertRaises(ValueError):
                        RUN(source, output)
                    self.assertFalse(output.exists())


if __name__ == "__main__":
    unittest.main()
