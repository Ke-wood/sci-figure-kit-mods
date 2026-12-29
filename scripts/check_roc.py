"""Unit tests for the standalone ROC statistics template."""

import json
from pathlib import Path
import runpy
import unittest

import numpy as np
from scipy import stats


STATS = (
    Path(__file__).resolve().parents[1]
    / "mods/sci-figure/templates/roc_stats.py"
)
ANALYZE = runpy.run_path(str(STATS))["analyze"]
Z975 = float(stats.norm.ppf(0.975))


def placements(scores, truth):
    scores = np.asarray(scores, dtype=float)
    truth = np.asarray(truth, dtype=int)
    positive = scores[truth == 1]
    negative = scores[truth == 0]
    matrix = (positive[:, None] > negative[None, :]).astype(float)
    matrix += 0.5 * (positive[:, None] == negative[None, :])
    return matrix


def reference_auc(scores, truth):
    matrix = placements(scores, truth)
    auc = float(matrix.mean())
    v10 = matrix.mean(axis=1)
    v01 = matrix.mean(axis=0)
    variance = float(
        np.var(v10, ddof=1) / len(v10)
        + np.var(v01, ddof=1) / len(v01)
    )
    radius = Z975 * np.sqrt(variance)
    return (
        auc,
        max(0.0, auc - radius),
        min(1.0, auc + radius),
        v10,
        v01,
        variance,
    )


def reference_holm(pvalues):
    count = len(pvalues)
    order = sorted(range(count), key=lambda index: pvalues[index])
    result = [0.0] * count
    running = 0.0
    for rank, index in enumerate(order):
        running = max(running, min(1.0, (count - rank) * pvalues[index]))
        result[index] = running
    return result


def assert_json_clean(test, result):
    text = json.dumps(result, allow_nan=False)
    test.assertNotIn("NaN", text)
    test.assertNotIn("Infinity", text)


class RocStatsTests(unittest.TestCase):
    def test_auc_075_ties_curve_delong_ci_and_youden(self):
        columns = ["ID", "Truth", "ScoreA"]
        rows = [
            ["n1", "0", "1"],
            ["p1", "1", "2"],
            ["n2", "0", "3"],
            ["p2", "1", "4"],
        ]
        result = ANALYZE("roc", columns, rows)
        assert_json_clean(self, result)
        self.assertEqual(result["method"], "roc")
        self.assertIsInstance(result["note"], str)
        self.assertIn("DeLong", result["note"])

        auc_table = result["tables"]["AUC"]
        self.assertEqual(
            auc_table[0][:4], ["Score", "AUC", "lower95", "upper95"]
        )
        self.assertAlmostEqual(auc_table[1][1], 0.75, places=12)
        expected_auc, expected_low, expected_high, *_ = reference_auc(
            [1, 2, 3, 4], [0, 1, 0, 1]
        )
        self.assertAlmostEqual(auc_table[1][1], expected_auc, places=12)
        self.assertAlmostEqual(auc_table[1][2], expected_low, places=12)
        self.assertAlmostEqual(auc_table[1][3], expected_high, places=12)
        self.assertEqual(auc_table[1][6], 4.0)
        self.assertAlmostEqual(auc_table[1][7], 0.5, places=12)

        curves = result["tables"]["Curves"]
        self.assertEqual(
            curves[0], ["Score", "FPR", "TPR", "Threshold"]
        )
        expected_points = [
            ["ScoreA", 0.0, 0.0, None],
            ["ScoreA", 0.0, 0.5, 4.0],
            ["ScoreA", 0.5, 0.5, 3.0],
            ["ScoreA", 0.5, 1.0, 2.0],
            ["ScoreA", 1.0, 1.0, 1.0],
        ]
        self.assertEqual(len(curves), len(expected_points) + 1)
        for actual, expected in zip(curves[1:], expected_points):
            self.assertEqual(actual[0], expected[0])
            self.assertAlmostEqual(actual[1], expected[1], places=12)
            self.assertAlmostEqual(actual[2], expected[2], places=12)
            self.assertEqual(actual[3], expected[3])

        youden = result["tables"]["Youden"]
        self.assertEqual(
            youden[0],
            [
                "Score",
                "Threshold",
                "YoudenJ",
                "Sensitivity",
                "Specificity",
                "FPR",
                "TPR",
            ],
        )
        self.assertAlmostEqual(youden[1][1], 4.0, places=12)
        self.assertAlmostEqual(youden[1][2], 0.5, places=12)
        self.assertAlmostEqual(youden[1][3], 0.5, places=12)
        self.assertAlmostEqual(youden[1][4], 1.0, places=12)

    def test_ties_use_half_credit_and_jump_together(self):
        columns = ["ID", "Truth", "Tied"]
        rows = [
            ["n0", "0", "0"],
            ["n2", "0", "2"],
            ["p1", "1", "1"],
            ["p2", "1", "2"],
        ]
        scores = [0, 2, 1, 2]
        truth = [0, 0, 1, 1]
        result = ANALYZE("roc", columns, rows)
        assert_json_clean(self, result)

        expected_auc, expected_low, expected_high, *_ = reference_auc(
            scores, truth
        )
        row = result["tables"]["AUC"][1]
        self.assertAlmostEqual(row[1], 0.625, places=12)
        self.assertAlmostEqual(row[1], expected_auc, places=12)
        self.assertAlmostEqual(row[2], expected_low, places=12)
        self.assertAlmostEqual(row[3], expected_high, places=12)

        curves = result["tables"]["Curves"][1:]
        self.assertEqual(len(curves), 4)
        self.assertEqual(curves[0], ["Tied", 0.0, 0.0, None])
        self.assertAlmostEqual(curves[1][1], 0.5, places=12)
        self.assertAlmostEqual(curves[1][2], 0.5, places=12)
        self.assertEqual(curves[1][3], 2.0)
        self.assertAlmostEqual(curves[2][1], 0.5, places=12)
        self.assertAlmostEqual(curves[2][2], 1.0, places=12)
        self.assertEqual(curves[2][3], 1.0)
        self.assertAlmostEqual(curves[3][1], 1.0, places=12)
        self.assertAlmostEqual(curves[3][2], 1.0, places=12)
        self.assertEqual(curves[3][3], 0.0)

        youden = result["tables"]["Youden"][1]
        self.assertEqual(youden[1], 1.0)
        self.assertAlmostEqual(youden[2], 0.5, places=12)

    def test_constant_perfect_and_inverted_curves_avoid_nonfinite_output(self):
        columns = ["ID", "Truth", "Perfect", "Constant", "Inverted"]
        rows = [
            ["n1", "0", "0", "5", "2"],
            ["n2", "0", "1", "5", "3"],
            ["p1", "1", "2", "5", "0"],
            ["p2", "1", "3", "5", "1"],
        ]
        result = ANALYZE("roc", columns, rows)
        assert_json_clean(self, result)
        by_name = {
            row[0]: row for row in result["tables"]["AUC"][1:]
        }
        self.assertAlmostEqual(by_name["Perfect"][1], 1.0, places=12)
        self.assertIsNone(by_name["Perfect"][2])
        self.assertIsNone(by_name["Perfect"][3])
        self.assertAlmostEqual(by_name["Constant"][1], 0.5, places=12)
        self.assertIsNone(by_name["Constant"][2])
        self.assertIsNone(by_name["Constant"][3])
        self.assertAlmostEqual(by_name["Inverted"][1], 0.0, places=12)
        self.assertIsNone(by_name["Inverted"][2])
        self.assertIsNone(by_name["Inverted"][3])

        youden = {
            row[0]: row for row in result["tables"]["Youden"][1:]
        }
        self.assertEqual(youden["Perfect"][1], 2.0)
        self.assertAlmostEqual(youden["Perfect"][2], 1.0, places=12)
        self.assertEqual(youden["Constant"][1], 5.0)
        self.assertAlmostEqual(youden["Constant"][2], 0.0, places=12)

        delong = result["tables"]["DeLong"]
        self.assertEqual(len(delong), 4)
        for row in delong[1:]:
            self.assertIsNone(row[5])
            self.assertIsNone(row[6])
            self.assertIsNone(row[7])
        self.assertIn("常数", result["note"])
        self.assertIn("完全分离", result["note"])
        self.assertIn("零方差", result["note"])
        self.assertIn("完全确信", result["note"])

    def test_paired_delong_with_holm_matches_independent_reference(self):
        columns = ["ID", "Truth", "A", "B", "C"]
        negative = np.arange(8, dtype=float)
        positive_a = negative + 0.5
        positive_b = [0.2, 1.0, 2.4, 3.6, 4.7, 5.8, 6.1, 7.4]
        positive_c = [0.0, 0.8, 1.9, 3.0, 4.1, 5.2, 6.3, 7.0]
        rows = []
        for index in range(8):
            rows.append(
                [
                    f"n{index}",
                    "0",
                    str(negative[index]),
                    str(negative[index]),
                    str(negative[index]),
                ]
            )
        for index in range(8):
            rows.append(
                [
                    f"p{index}",
                    "1",
                    str(positive_a[index]),
                    str(positive_b[index]),
                    str(positive_c[index]),
                ]
            )
        result = ANALYZE("roc", columns, rows)
        assert_json_clean(self, result)

        scores = {
            "A": np.asarray([row[2] for row in rows], dtype=float),
            "B": np.asarray([row[3] for row in rows], dtype=float),
            "C": np.asarray([row[4] for row in rows], dtype=float),
        }
        truth = np.asarray([int(row[1]) for row in rows])
        references = {
            name: reference_auc(values, truth)
            for name, values in scores.items()
        }
        self.assertEqual(
            [row[1] for row in result["tables"]["AUC"][1:]],
            [references["A"][0], references["B"][0], references["C"][0]],
        )

        expected = []
        for name1, name2 in (("A", "B"), ("A", "C"), ("B", "C")):
            auc1, _, _, v10_1, v01_1, _ = references[name1]
            auc2, _, _, v10_2, v01_2, _ = references[name2]
            difference = auc1 - auc2
            variance = float(
                np.var(v10_1 - v10_2, ddof=1) / len(v10_1)
                + np.var(v01_1 - v01_2, ddof=1) / len(v01_1)
            )
            zvalue = difference / np.sqrt(variance)
            pvalue = float(2.0 * stats.norm.sf(abs(zvalue)))
            expected.append((name1, name2, difference, zvalue, pvalue))
        adjusted = reference_holm([item[4] for item in expected])

        table = result["tables"]["DeLong"]
        self.assertEqual(
            table[0],
            [
                "Score1",
                "Score2",
                "AUC1",
                "AUC2",
                "Difference",
                "Z",
                "p",
                "p_holm",
            ],
        )
        self.assertEqual(len(table), 4)
        for row, reference, holm in zip(table[1:], expected, adjusted):
            self.assertEqual((row[0], row[1]), reference[:2])
            self.assertAlmostEqual(row[2], references[row[0]][0], places=12)
            self.assertAlmostEqual(row[3], references[row[1]][0], places=12)
            self.assertAlmostEqual(row[4], reference[2], places=12)
            self.assertAlmostEqual(row[5], reference[3], places=12)
            self.assertAlmostEqual(row[6], reference[4], places=12)
            self.assertAlmostEqual(row[7], holm, places=12)
        self.assertTrue(
            any(abs(row[7] - row[6]) > 1e-12 for row in table[1:])
        )

    def test_holm_keeps_uncomputable_pairs_as_placeholder_ones(self):
        columns = ["ID", "Truth", "A", "Shifted", "C"]
        negative = np.arange(7, dtype=float)
        positive_a = negative + 0.5
        positive_c = [0.0, 0.8, 1.9, 3.0, 4.1, 5.2, 6.3]
        rows = []
        for index in range(7):
            rows.append(
                [
                    f"n{index}",
                    "0",
                    str(negative[index]),
                    str(negative[index]),
                    str(negative[index]),
                ]
            )
        for index in range(7):
            rows.append(
                [
                    f"p{index}",
                    "1",
                    str(positive_a[index]),
                    str(negative[index]),
                    str(positive_c[index]),
                ]
            )
        result = ANALYZE("roc", columns, rows)
        assert_json_clean(self, result)

        table = result["tables"]["DeLong"]
        self.assertEqual(len(table), 4)
        by_pair = {
            (row[0], row[1]): row for row in table[1:]
        }
        uncomputable = by_pair[("A", "Shifted")]
        self.assertIsNone(uncomputable[5])
        self.assertIsNone(uncomputable[6])
        self.assertIsNone(uncomputable[7])

        placeholders = [
            1.0 if row[6] is None else row[6] for row in table[1:]
        ]
        adjusted = reference_holm(placeholders)
        for row, value in zip(table[1:], adjusted):
            expected = None if row[6] is None else value
            if expected is None:
                self.assertIsNone(row[7])
            else:
                self.assertAlmostEqual(row[7], expected, places=12)

        testable = [row for row in table[1:] if row[6] is not None]
        without_placeholder = reference_holm([row[6] for row in testable])
        self.assertTrue(
            any(
                abs(row[7] - adjusted_value) > 1e-12
                for row, adjusted_value in zip(testable, without_placeholder)
            )
        )

    def test_single_subject_classes_report_unavailable_delong(self):
        result = ANALYZE(
            "roc",
            ["ID", "Truth", "Score"],
            [["neg", "0", "1"], ["pos", "1", "2"]],
        )
        assert_json_clean(self, result)
        auc_row = result["tables"]["AUC"][1]
        self.assertEqual(auc_row[1], 1.0)
        self.assertIsNone(auc_row[2])
        self.assertIsNone(auc_row[3])
        self.assertIn("不足 2", result["note"])

    def test_invalid_inputs_are_rejected(self):
        columns = ["ID", "Truth", "A"]
        good = [["n", "0", "1"], ["p", "1", "2"]]
        invalid_calls = [
            ("binary", columns, good),
            ("roc", ["ID", "Truth"], good),
            ("roc", ["ID", "Truth", *[f"S{i}" for i in range(9)]], good),
            ("roc", ["ID", "", "A"], good),
            ("roc", ["ID", "Truth", "A", "A"], [["n", "0", "1", "1"], ["p", "1", "2", "2"]]),
            ("roc", columns, []),
            ("roc", columns, [["n", "0", "1"]]),
            ("roc", columns, [["n", "0"], ["p", "1", "2"]]),
            ("roc", columns, [["same", "0", "1"], ["same", "1", "2"]]),
            ("roc", columns, [["n", "2", "1"], ["p", "1", "2"]]),
            ("roc", columns, [["n", "0.5", "1"], ["p", "1", "2"]]),
            ("roc", columns, [["n", "0", "1"], ["p", "0", "2"]]),
            ("roc", columns, [["n", "0", "nan"], ["p", "1", "2"]]),
            ("roc", columns, [["n", "0", "inf"], ["p", "1", "2"]]),
            ("roc", columns, [["n", "0", ""], ["p", "1", "2"]]),
            ("roc", columns, [["n", "0", True], ["p", "1", "2"]]),
            ("roc", columns, [["", "0", "1"], ["p", "1", "2"]]),
            ("roc", columns, "not rows"),
        ]
        for method, cols, rows in invalid_calls:
            with self.subTest(method=method, cols=cols, rows=rows):
                with self.assertRaises(ValueError):
                    ANALYZE(method, cols, rows)


if __name__ == "__main__":
    unittest.main(verbosity=2)
