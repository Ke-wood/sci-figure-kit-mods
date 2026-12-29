"""Checks for the standalone ssdtools community diversity template."""
from __future__ import annotations

import csv
import hashlib
import json
import math
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
TEMPLATE = ROOT / "mods/ssdtools/templates/ecology_diversity.py"
LEGACY_TEMPLATE = ROOT / "mods/ssdtools/templates/ssd_hc5.R"
MODULE = runpy.run_path(str(TEMPLATE))
RUN = MODULE["run"]


def write_csv(path: Path, header: list[str], rows: list[list[object]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def read_results(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def png_size(path: Path) -> tuple[int, int]:
    raw = path.read_bytes()
    if raw[:8] != b"\x89PNG\r\n\x1a\n" or raw[12:16] != b"IHDR":
        raise AssertionError("invalid PNG signature")
    return int.from_bytes(raw[16:20], "big"), int.from_bytes(raw[20:24], "big")


class EcologyDiversityTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.source = self.root / "community.csv"
        write_csv(
            self.source,
            ["sample", "taxon", "count"],
            [
                ["A", "t1", 5],
                ["A", "t2", 3],
                ["A", "t3", 2],
                ["B", "t1", 7],
            ],
        )

    def tearDown(self) -> None:
        self.temp.cleanup()

    def test_exact_metrics_outputs_and_provenance(self) -> None:
        output = self.root / "out"
        result = RUN(self.source, output)

        rows = read_results(output / "results.csv")
        self.assertEqual([row["sample"] for row in rows], ["A", "B"])
        first = rows[0]
        self.assertEqual(first["total_count"], "10")
        self.assertEqual(first["richness"], "3")

        proportions = np.array([0.5, 0.3, 0.2])
        expected_shannon = -float(np.sum(proportions * np.log(proportions)))
        expected_simpson = 1.0 - float(np.sum(proportions**2))
        self.assertAlmostEqual(float(first["shannon"]), expected_shannon, places=14)
        self.assertAlmostEqual(float(first["simpson"]), expected_simpson, places=14)

        second = rows[1]
        self.assertAlmostEqual(float(second["shannon"]), 0.0, places=14)
        self.assertAlmostEqual(float(second["simpson"]), 0.0, places=14)
        self.assertAlmostEqual(float(second["richness_ci_low"]), 1.0)
        self.assertAlmostEqual(float(second["richness_ci_high"]), 1.0)

        for row in rows:
            for metric, ceiling in (
                ("richness", 3.0),
                ("shannon", math.log(3.0)),
                ("simpson", 1.0),
            ):
                low = float(row[f"{metric}_ci_low"])
                high = float(row[f"{metric}_ci_high"])
                estimate = float(row[metric])
                self.assertTrue(math.isfinite(low) and math.isfinite(high))
                self.assertLessEqual(0.0, low)
                self.assertLessEqual(low, high)
                self.assertLessEqual(high, ceiling + 1e-12)
                self.assertGreaterEqual(estimate, 0.0)

        png = output / "figure.png"
        pdf = output / "figure.pdf"
        svg = output / "figure.svg"
        self.assertEqual(
            {path.name for path in output.iterdir()},
            {"figure.png", "figure.pdf", "figure.svg", "results.csv", "stats.json"},
        )
        for figure in (png, pdf, svg):
            self.assertTrue(figure.is_file())
            self.assertGreater(figure.stat().st_size, 1000)
        self.assertEqual(png.read_bytes()[:8], b"\x89PNG\r\n\x1a\n")
        width, height = png_size(png)
        self.assertGreaterEqual(width, 1800)
        self.assertGreaterEqual(height, 700)
        pdf_bytes = pdf.read_bytes()
        self.assertTrue(pdf_bytes.startswith(b"%PDF-"))
        self.assertNotIn(b"/Subtype /Type3", pdf_bytes)
        svg_text = svg.read_text("utf-8")
        self.assertIn("<text", svg_text)
        ET.parse(svg)
        for label in ("Richness", "Shannon", "Simpson"):
            self.assertIn(label, svg_text)

        stats = json.loads((output / "stats.json").read_text("utf-8"))
        self.assertEqual(stats, result)
        self.assertEqual(
            stats["input_sha256"],
            hashlib.sha256(self.source.read_bytes()).hexdigest(),
        )
        self.assertEqual(stats["n_samples"], 2)
        self.assertEqual(stats["n_taxa"], 3)
        self.assertEqual(stats["bootstrap"]["replicates"], 2000)
        self.assertEqual(stats["bootstrap"]["seed"], 42)
        self.assertEqual(stats["bootstrap"]["confidence"], 0.95)
        self.assertEqual(
            set(result["outputs"]),
            {
                "results_csv",
                "figure_png",
                "figure_pdf",
                "figure_svg",
                "stats_json",
            },
        )
        self.assertTrue(LEGACY_TEMPLATE.is_file())

    def test_reproducible_and_per_sample_order_independent(self) -> None:
        first_out = self.root / "first"
        second_out = self.root / "second"
        RUN(self.source, first_out)
        RUN(self.source, second_out)
        self.assertEqual(
            (first_out / "results.csv").read_bytes(),
            (second_out / "results.csv").read_bytes(),
        )

        reversed_source = self.root / "reversed.csv"
        write_csv(
            reversed_source,
            ["sample", "taxon", "count"],
            [
                ["B", "t1", 7],
                ["A", "t3", 2],
                ["A", "t2", 3],
                ["A", "t1", 5],
            ],
        )
        reversed_out = self.root / "reversed"
        RUN(reversed_source, reversed_out)
        original_rows = read_results(first_out / "results.csv")
        reversed_rows = read_results(reversed_out / "results.csv")
        self.assertEqual([row["sample"] for row in reversed_rows], ["B", "A"])
        by_sample = {row["sample"]: row for row in reversed_rows}
        for row in original_rows:
            self.assertEqual(row, by_sample[row["sample"]])

    def test_bom_extra_column_and_zero_counts(self) -> None:
        source = self.root / "bom.csv"
        source.write_text(
            "\ufeffsite,sample,taxon,count,note\r\n"
            "x,A,t0,0,ignored\r\n"
            "x,A,t1,2,ok\r\n"
            "x,A,t2,2,ok\r\n"
            "x,B,t1,4,ok\r\n",
            encoding="utf-8",
            newline="",
        )
        output = self.root / "bom-out"
        RUN(source, output)
        rows = read_results(output / "results.csv")
        first = rows[0]
        self.assertEqual(first["sample"], "A")
        self.assertEqual(first["richness"], "2")
        self.assertEqual(first["total_count"], "4")
        self.assertAlmostEqual(float(first["shannon"]), math.log(2.0), places=14)
        self.assertAlmostEqual(float(first["simpson"]), 0.5, places=14)

    def test_invalid_inputs_fail_without_output(self) -> None:
        invalid_cases = {
            "missing-column": "sample,count\nA,1\n",
            "duplicate-header": "sample,sample,count\nA,A,1\n",
            "duplicate-pair": "sample,taxon,count\nA,t1,1\nA,t1,2\n",
            "negative": "sample,taxon,count\nA,t1,-1\nA,t2,2\n",
            "fraction": "sample,taxon,count\nA,t1,1.5\n",
            "not-number": "sample,taxon,count\nA,t1,abc\n",
            "nan": "sample,taxon,count\nA,t1,NaN\n",
            "huge": "sample,taxon,count\nA,t1,1e100\n",
            "blank-sample": "sample,taxon,count\n ,t1,2\n",
            "blank-taxon": "sample,taxon,count\nA, ,2\n",
            "zero-total": "sample,taxon,count\nA,t1,0\n",
            "empty": "",
            "no-data": "sample,taxon,count\n",
            "bad-width": "sample,taxon,count\nA,t1,2,extra\n",
        }
        for name, text in invalid_cases.items():
            with self.subTest(name=name):
                source = self.root / f"{name}.csv"
                source.write_text(text, encoding="utf-8")
                output = self.root / f"{name}-out"
                with self.assertRaises(ValueError):
                    RUN(source, output)
                self.assertFalse(output.exists())

        with self.assertRaises(ValueError):
            RUN(self.root / "absent.csv", self.root / "absent-out")

        not_directory = self.root / "file-as-out"
        not_directory.write_text("occupied", encoding="utf-8")
        with self.assertRaises(ValueError):
            RUN(self.source, not_directory)

    def test_cli_and_custom_bootstrap_parameters(self) -> None:
        output = self.root / "cli-out"
        completed = subprocess.run(
            [
                sys.executable,
                str(TEMPLATE),
                "--data",
                str(self.source),
                "--out",
                str(output),
                "--boot",
                "120",
                "--seed",
                "7",
                "--confidence",
                "0.9",
            ],
            capture_output=True,
            check=False,
        )
        self.assertEqual(
            completed.returncode,
            0,
            completed.stderr.decode("utf-8", errors="replace"),
        )
        stats = json.loads((output / "stats.json").read_text("utf-8"))
        self.assertEqual(stats["bootstrap"]["replicates"], 120)
        self.assertEqual(stats["bootstrap"]["seed"], 7)
        self.assertEqual(stats["bootstrap"]["confidence"], 0.9)
        self.assertTrue((output / "figure.png").is_file())

        bad = subprocess.run(
            [
                sys.executable,
                str(TEMPLATE),
                "--data",
                str(self.source),
                "--out",
                str(self.root / "bad-cli"),
                "--boot",
                "0",
            ],
            capture_output=True,
            check=False,
        )
        self.assertNotEqual(bad.returncode, 0)


if __name__ == "__main__":
    unittest.main(verbosity=2)
