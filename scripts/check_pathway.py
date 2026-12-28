"""Independent regression checks for pathway_stats.analyze."""

from __future__ import annotations

import math
import runpy
import unittest
from collections import Counter
from pathlib import Path

from scipy import stats
from statsmodels.stats.multitest import multipletests


ANALYZE = runpy.run_path(
    str(
        Path(__file__).resolve().parents[1]
        / "mods/enrichment-gseapy/templates/pathway_stats.py"
    )
)["analyze"]

ORA_KEYS = {"label", "hits", "background", "p", "q"}
GSEA_KEYS = {"label", "NES", "FDR", "ES", "p", "leading_edge", "set_size"}

EXPECTED_HITS = {
    "Up": {
        "UP_SIGNAL": 20,
        "DOWN_SIGNAL": 0,
        "ZERO_HITS": 0,
        "MIXED_DUP": 2,
    },
    "Down": {
        "UP_SIGNAL": 0,
        "DOWN_SIGNAL": 20,
        "ZERO_HITS": 0,
        "MIXED_DUP": 4,
    },
    "Both": {
        "UP_SIGNAL": 20,
        "DOWN_SIGNAL": 20,
        "ZERO_HITS": 0,
        "MIXED_DUP": 6,
    },
}


def make_fixture():
    rows = []

    for index in range(24):
        if index < 20:
            log2fc = 4.0 - 0.1 * index
            q_value = 0.001 + 0.0005 * index
        elif index == 20:
            log2fc = 1.2
            q_value = 0.04
        elif index == 21:
            log2fc = 1.0
            q_value = 0.049
        elif index == 22:
            log2fc = 0.99
            q_value = 0.01
        else:
            log2fc = 3.0
            q_value = 0.05
        rows.append(
            [
                f"G{index:03d}",
                log2fc,
                q_value,
                20.0 - 0.5 * index,
                "tested",
            ]
        )

    for index in range(24, 176):
        slot = index - 24
        rows.append(
            [
                f"G{index:03d}",
                round(-0.8 + 1.6 * (slot % 9) / 8.0, 4),
                0.2 + 0.01 * (slot % 5),
                round(4.0 - 8.0 * slot / 151.0, 6),
                "tested",
            ]
        )

    for offset in range(24):
        index = 176 + offset
        if offset == 0:
            log2fc = -0.99
            q_value = 0.01
        elif offset == 1:
            log2fc = -2.0
            q_value = 0.05
        elif offset == 2:
            log2fc = -1.0
            q_value = 0.04
        elif offset == 3:
            log2fc = -1.2
            q_value = 0.03
        else:
            log2fc = -(2.1 + 0.1 * (offset - 4))
            q_value = 0.001 + 0.0005 * (offset - 4)
        rows.append(
            [
                f"G{index:03d}",
                log2fc,
                q_value,
                -8.5 - 0.5 * offset,
                "tested",
            ]
        )

    rows.extend(
        [
            ["AZ_UP", 2.5, 0.001, 50.0, "all_zero"],
            ["AZ_DOWN", -2.5, 0.001, -50.0, "all_zero"],
        ]
    )

    sets = {
        "UP_SIGNAL": [f"G{index:03d}" for index in range(20)]
        + ["G000", "G001"],
        "DOWN_SIGNAL": [f"G{index:03d}" for index in range(180, 200)],
        "ZERO_HITS": [f"G{index:03d}" for index in range(70, 90)]
        + ["AZ_UP", "AZ_DOWN"],
        "MIXED_DUP": [
            "G020",
            "G021",
            "G022",
            "G023",
            "G178",
            "G179",
            "G180",
            "G181",
        ]
        + [f"G{index:03d}" for index in range(50, 62)]
        + ["G020", "G180"],
    }
    return rows, sets


def selected_labels(rows, direction):
    selected = set()
    for label, log2fc, q_value, _, status in rows:
        if status != "tested" or q_value >= 0.05 or abs(log2fc) < 1.0:
            continue
        if direction == "Up" and log2fc < 1.0:
            continue
        if direction == "Down" and log2fc > -1.0:
            continue
        if direction not in {"Up", "Down", "Both"}:
            raise ValueError(direction)
        selected.add(label)
    return selected


def reference_ora(rows, sets, direction):
    tested = {
        label for label, _, _, _, status in rows if status == "tested"
    }
    selected = selected_labels(rows, direction)
    expected = {}
    labels = list(sets)
    p_values = []

    for label in labels:
        members = set(sets[label]) & tested
        hits = len(selected & members)
        table = [
            [hits, len(selected) - hits],
            [len(members) - hits, len(tested) - len(members) - len(selected) + hits],
        ]
        expected[label] = {
            "hits": hits,
            "background": len(tested),
            "p": float(stats.fisher_exact(table, alternative="greater").pvalue),
        }
        p_values.append(expected[label]["p"])

    q_values = multipletests(p_values, method="fdr_bh")[1]
    for label, q_value in zip(labels, q_values):
        expected[label]["q"] = float(q_value)
    return expected


ROWS, SETS = make_fixture()


class PathwayStatsTests(unittest.TestCase):
    def test_synthetic_fixture_contract(self):
        tested = [row[0] for row in ROWS if row[4] == "tested"]
        all_zero = [row[0] for row in ROWS if row[4] == "all_zero"]
        tested_set = set(tested)

        self.assertEqual(len(tested), 200)
        self.assertEqual(len(tested_set), 200)
        self.assertEqual(len(all_zero), 2)
        self.assertEqual(len(SETS), 4)
        for members in SETS.values():
            tested_members = set(members) & tested_set
            self.assertGreaterEqual(len(tested_members), 15)
            self.assertLessEqual(len(tested_members), 40)
        self.assertGreater(Counter(SETS["UP_SIGNAL"])["G000"], 1)
        self.assertGreater(Counter(SETS["MIXED_DUP"])["G020"], 1)

    def test_ora_directions_filters_deduplicates_and_keeps_zero_hits(self):
        for direction, query_size in (("Up", 22), ("Down", 22), ("Both", 44)):
            with self.subTest(direction=direction):
                self.assertEqual(len(selected_labels(ROWS, direction)), query_size)
                expected = reference_ora(ROWS, SETS, direction)
                result = ANALYZE("ora", ROWS, SETS, direction)

                self.assertIsInstance(result, dict)
                items = result["items"]
                self.assertEqual(len(items), len(SETS))
                by_label = {item["label"]: item for item in items}
                self.assertEqual(set(by_label), set(SETS))

                for label, target in expected.items():
                    item = by_label[label]
                    self.assertTrue(ORA_KEYS.issubset(item))
                    self.assertEqual(item["label"], label)
                    self.assertEqual(item["hits"], EXPECTED_HITS[direction][label])
                    self.assertEqual(item["hits"], target["hits"])
                    self.assertEqual(item["background"], 200)
                    self.assertEqual(item["background"], target["background"])
                    self.assertTrue(
                        math.isclose(
                            float(item["p"]),
                            target["p"],
                            rel_tol=1e-12,
                            abs_tol=1e-15,
                        )
                    )
                    self.assertTrue(
                        math.isclose(
                            float(item["q"]),
                            target["q"],
                            rel_tol=1e-12,
                            abs_tol=1e-15,
                        )
                    )

    def test_gsea_signs_and_item_contract(self):
        result = ANALYZE("gsea", ROWS, SETS, "Both")
        self.assertIsInstance(result, dict)
        items = result["items"]
        self.assertEqual(len(items), len(SETS))

        by_label = {}
        for item in items:
            self.assertEqual(set(item), GSEA_KEYS)
            self.assertNotIn(item["label"], by_label)
            by_label[item["label"]] = item
            self.assertTrue(math.isfinite(float(item["NES"])))
            self.assertGreaterEqual(float(item["FDR"]), 0.0)
            self.assertLessEqual(float(item["FDR"]), 1.0)

        self.assertEqual(set(by_label), set(SETS))
        self.assertGreater(by_label["UP_SIGNAL"]["NES"], 0.0)
        self.assertLess(by_label["DOWN_SIGNAL"]["NES"], 0.0)


if __name__ == "__main__":
    unittest.main()
