"""Independent numerical and ordering checks for interval_display."""

import copy
import hashlib
import json
import math
from pathlib import Path
import runpy
import unittest

import numpy as np
from scipy import stats


TEMPLATE = (
    Path(__file__).resolve().parents[1]
    / "mods/sci-figure/templates/interval_display.py"
)
summarize = runpy.run_path(str(TEMPLATE))["summarize"]
KINDS = ("SD", "SEM", "95% CI", "Bootstrap")


def reference_bootstrap(values, reps, seed, name):
    payload = str(seed).encode("ascii") + b"\0" + name.encode("utf-8")
    digest = hashlib.sha256(payload).digest()
    rng = np.random.default_rng(int.from_bytes(digest[:16], "little"))
    array = np.asarray(values, dtype=np.float64)
    draws = np.empty(reps, dtype=np.float64)
    for index in range(reps):
        sample = rng.integers(0, array.size, size=array.size)
        draws[index] = array[sample].mean()
    return np.percentile(draws, (2.5, 97.5))


class IntervalDisplayTests(unittest.TestCase):
    def setUp(self):
        self.groups = [
            ["alpha", [4, 1, 3, 2], -999.0, 888.0],
            ("beta", (-4.0, -1.0, 0.0, 2.5, 7.5), 123.0, 0.5),
        ]

    def assert_plain_json(self, value):
        if type(value) is list:
            for item in value:
                self.assert_plain_json(item)
        elif type(value) is str:
            return
        elif type(value) is float:
            self.assertTrue(math.isfinite(value))
        else:
            self.fail(f"非纯 Python JSON 类型: {type(value)!r}")

    def test_sd_sem_and_t_interval_match_independent_values(self):
        expected = {
            "alpha": (2.5, 1.2909944487358056),
            "beta": (1.0, 4.315669125408017),
        }
        for kind in ("SD", "SEM", "95% CI"):
            rows = summarize(self.groups, kind)
            self.assertEqual([row[0] for row in rows], ["alpha", "beta"])
            for row in rows:
                mean, sd = expected[row[0]]
                self.assertEqual(row[2], mean)
                self.assertAlmostEqual(row[2], mean, places=15)
                if kind == "SD":
                    self.assertEqual(row[3], sd)
                    self.assertGreaterEqual(row[3], 0.0)
                elif kind == "SEM":
                    count = 4 if row[0] == "alpha" else 5
                    self.assertAlmostEqual(row[3], sd / math.sqrt(count), places=15)
                    self.assertGreaterEqual(row[3], 0.0)
                else:
                    count = 4 if row[0] == "alpha" else 5
                    half = stats.t.ppf(0.975, count - 1) * sd / math.sqrt(count)
                    self.assertEqual(len(row[3]), 2)
                    self.assertAlmostEqual(row[3][0], mean - half, places=14)
                    self.assertAlmostEqual(row[3][1], mean + half, places=14)
                self.assert_plain_json(row)

        alpha_ci = summarize(self.groups[:1], "95% CI")[0][3]
        self.assertAlmostEqual(alpha_ci[0], 0.4457397432394794, places=14)
        self.assertAlmostEqual(alpha_ci[1], 4.5542602567605206, places=14)

    def test_bootstrap_is_reproducible_ordered_by_name_and_exact(self):
        reps, seed = 300, 42
        forward = summarize(self.groups, "Bootstrap", reps=reps, seed=seed)
        again = summarize(self.groups, "Bootstrap", reps=reps, seed=seed)
        self.assertEqual(forward, again)

        reversed_groups = tuple(
            (row[0], tuple(row[1]), 999.0, -999.0)
            for row in reversed(self.groups)
        )
        backward = summarize(
            reversed_groups, "Bootstrap", reps=reps, seed=seed
        )
        self.assertEqual([row[0] for row in backward], ["beta", "alpha"])

        forward_by_name = {row[0]: row for row in forward}
        backward_by_name = {row[0]: row for row in backward}
        for name, values in (("alpha", [4, 1, 3, 2]),
                             ("beta", [-4.0, -1.0, 0.0, 2.5, 7.5])):
            reference = reference_bootstrap(values, reps, seed, name)
            actual = forward_by_name[name][3]
            self.assertEqual(actual, backward_by_name[name][3])
            np.testing.assert_allclose(actual, reference, rtol=0.0, atol=1e-14)
            self.assertLessEqual(min(values), actual[0])
            self.assertLessEqual(actual[0], actual[1])
            self.assertLessEqual(actual[1], max(values))
        other_seed = summarize(self.groups, "Bootstrap", reps=reps, seed=seed + 1)
        self.assertNotEqual(
            [row[3] for row in forward], [row[3] for row in other_seed]
        )

    def test_all_kinds_accept_tuples_json_and_leave_input_unchanged(self):
        before = copy.deepcopy(self.groups)
        tuple_groups = tuple(
            (name, tuple(values), mean, error)
            for name, values, mean, error in self.groups
        )
        for kind in KINDS:
            from_lists = summarize(self.groups, kind, reps=80, seed=7)
            from_tuples = summarize(tuple_groups, kind, reps=80, seed=7)
            self.assertEqual(from_lists, from_tuples)
            self.assertIs(type(from_lists), list)
            self.assertTrue(all(type(row) is list for row in from_lists))
            self.assertTrue(all(type(row[1]) is list for row in from_lists))
            self.assert_plain_json(from_lists)
            encoded = json.dumps(from_lists, allow_nan=False)
            self.assertEqual(json.loads(encoded), from_lists)

        self.assertEqual(self.groups, before)
        changed = summarize(self.groups, "SD")
        changed[0][1][0] = 1000.0
        self.assertEqual(self.groups, before)

    def test_rejects_small_infinite_and_nan_groups(self):
        invalid_values = ([], [1.0], [1.0, np.nan],
                          [1.0, np.inf], [1.0, -np.inf])
        for kind in KINDS:
            for values in invalid_values:
                with self.subTest(kind=kind, values=values):
                    with self.assertRaises(ValueError):
                        summarize(
                            [["bad", values, 0.0, 0.0]],
                            kind,
                            reps=10,
                        )
        for kind in ("range", "", None):
            with self.subTest(kind=kind):
                with self.assertRaises(ValueError):
                    summarize(self.groups, kind)


if __name__ == "__main__":
    unittest.main()
