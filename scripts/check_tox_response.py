#!/usr/bin/env python
"""Numeric and artifact checks for the mixture-tox tox_response template."""
from __future__ import annotations

import csv
import json
import math
import runpy
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
TEMPLATE = ROOT / "mods/mixture-tox/templates/tox_response.py"
run = runpy.run_path(str(TEMPLATE))["run"]
Z95 = 1.959963984540054


def write_input(path: Path, rows: list[tuple[float, int, int]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["dose", "affected", "total"])
        writer.writerows(rows)


def reference_wilson(affected: int, total: int) -> tuple[float, float, float]:
    proportion = affected / total
    squared = Z95 * Z95
    denominator = 1.0 + squared / total
    center = (proportion + squared / (2.0 * total)) / denominator
    half_width = (
        Z95
        * math.sqrt(proportion * (1.0 - proportion) / total + squared / (4.0 * total * total))
        / denominator
    )
    return proportion, center - half_width, center + half_width


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def png_dimensions(path: Path) -> tuple[int, int]:
    raw = path.read_bytes()
    if raw[:8] != b"\x89PNG\r\n\x1a\n":
        raise AssertionError("figure.png does not have a PNG signature")
    return struct.unpack(">II", raw[16:24])


def main() -> int:
    fixture_rows = [
        (0.5, 5, 25),
        (1.0, 10, 30),
        (2.0, 20, 40),
        (4.0, 20, 30),
        (8.0, 20, 25),
    ]
    with tempfile.TemporaryDirectory() as temporary:
        directory = Path(temporary)
        source = directory / "dose.csv"
        output = directory / "result"
        write_input(source, fixture_rows)

        result = run(source, output)

        doses = np.asarray([row[0] for row in fixture_rows], dtype=float)
        affected = np.asarray([row[1] for row in fixture_rows], dtype=float)
        totals = np.asarray([row[2] for row in fixture_rows], dtype=float)
        log_dose = np.log(doses)
        design = np.column_stack([np.ones(doses.size), log_dose])
        probabilities = doses / (doses + 2.0)
        information_weight = totals * probabilities * (1.0 - probabilities)
        covariance = np.linalg.inv(design.T @ (information_weight[:, None] * design))
        expected_intercept = -math.log(2.0)
        expected_slope = 1.0
        log_lc50 = -expected_intercept / expected_slope
        gradient = np.array(
            [
                -1.0 / expected_slope,
                expected_intercept / (expected_slope * expected_slope),
            ]
        )
        expected_log_se = math.sqrt(float(gradient @ covariance @ gradient))
        expected_lc50 = math.exp(log_lc50)
        expected_lower = math.exp(log_lc50 - Z95 * expected_log_se)
        expected_upper = math.exp(log_lc50 + Z95 * expected_log_se)

        np.testing.assert_allclose(result["intercept"], expected_intercept, rtol=0.0, atol=1e-10)
        np.testing.assert_allclose(result["slope"], expected_slope, rtol=0.0, atol=1e-10)
        np.testing.assert_allclose(result["lc50"], expected_lc50, rtol=0.0, atol=1e-10)
        np.testing.assert_allclose(result["lc50_lower95"], expected_lower, rtol=0.0, atol=1e-10)
        np.testing.assert_allclose(result["lc50_upper95"], expected_upper, rtol=0.0, atol=1e-10)
        assert result["lc50_lower95"] < result["lc50"] < result["lc50_upper95"]
        assert result["n_rows"] == len(fixture_rows)
        assert result["affected"] == int(affected.sum())
        assert result["total"] == int(totals.sum())

        required_files = {
            "figure.png",
            "figure.pdf",
            "figure.svg",
            "results.json",
            "lc50.csv",
            "observed.csv",
            "curve.csv",
        }
        assert required_files <= {path.name for path in output.iterdir()}
        assert all((output / name).stat().st_size > 0 for name in required_files)
        assert all((output / f"figure.{extension}").stat().st_size > 1000 for extension in ("png", "pdf", "svg"))

        width, height = png_dimensions(output / "figure.png")
        assert width >= 1600 and height >= 1100
        png_bytes = (output / "figure.png").read_bytes()
        assert b"pHYs" in png_bytes
        physical_offset = png_bytes.index(b"pHYs") + 4
        pixels_per_meter_x, pixels_per_meter_y, unit = struct.unpack(
            ">IIB", png_bytes[physical_offset : physical_offset + 9]
        )
        assert unit == 1
        assert abs(pixels_per_meter_x - 11811) <= 1
        assert abs(pixels_per_meter_y - 11811) <= 1
        pdf_bytes = (output / "figure.pdf").read_bytes()
        assert pdf_bytes.startswith(b"%PDF-")
        assert b"/Type3" not in pdf_bytes
        assert b"/CIDFontType2" in pdf_bytes or b"/TrueType" in pdf_bytes
        svg = (output / "figure.svg").read_text(encoding="utf-8")
        assert "<svg" in svg
        assert "<text" in svg

        stored = json.loads((output / "results.json").read_text(encoding="utf-8"))
        np.testing.assert_allclose(stored["lc50"], expected_lc50, rtol=0.0, atol=1e-10)
        np.testing.assert_allclose(stored["lc50_lower95"], expected_lower, rtol=0.0, atol=1e-10)
        np.testing.assert_allclose(stored["lc50_upper95"], expected_upper, rtol=0.0, atol=1e-10)

        lc50_rows = read_csv(output / "lc50.csv")
        assert len(lc50_rows) == 1
        np.testing.assert_allclose(float(lc50_rows[0]["estimate"]), expected_lc50, atol=1e-10)
        np.testing.assert_allclose(float(lc50_rows[0]["lower95"]), expected_lower, atol=1e-10)
        np.testing.assert_allclose(float(lc50_rows[0]["upper95"]), expected_upper, atol=1e-10)

        observed_rows = read_csv(output / "observed.csv")
        assert len(observed_rows) == len(fixture_rows)
        for row, expected in zip(observed_rows, fixture_rows):
            proportion, lower, upper = reference_wilson(expected[1], expected[2])
            np.testing.assert_allclose(float(row["proportion"]), proportion, atol=1e-12)
            np.testing.assert_allclose(float(row["wilson_lower95"]), max(0.0, lower), atol=1e-12)
            np.testing.assert_allclose(float(row["wilson_upper95"]), min(1.0, upper), atol=1e-12)

        curve_rows = read_csv(output / "curve.csv")
        assert len(curve_rows) == 241
        for row in curve_rows:
            fitted = float(row["fitted"])
            lower = float(row["lower95"])
            upper = float(row["upper95"])
            assert 0.0 <= lower <= fitted <= upper <= 1.0
        first = curve_rows[0]
        last = curve_rows[-1]
        np.testing.assert_allclose(
            float(first["fitted"]),
            float(1.0 / (1.0 + math.exp(-(expected_intercept + expected_slope * math.log(float(first["dose"])))))),
            atol=1e-11,
        )
        np.testing.assert_allclose(
            float(last["fitted"]),
            float(1.0 / (1.0 + math.exp(-(expected_intercept + expected_slope * math.log(float(last["dose"])))))),
            atol=1e-11,
        )

        cli_output = directory / "cli"
        completed = subprocess.run(
            [
                sys.executable,
                "-X",
                "utf8",
                "-B",
                str(TEMPLATE),
                str(source),
                str(cli_output),
            ],
            capture_output=True,
            text=True,
            check=False,
        )
        assert completed.returncode == 0, completed.stderr
        assert (cli_output / "figure.png").is_file()
        assert "LC50" in completed.stdout

        invalid_cases = {
            "zero_dose": [(0.0, 1, 10), (1.0, 5, 10)],
            "affected_gt_total": [(0.5, 11, 10), (1.0, 5, 10)],
            "fractional_affected": [(0.5, 1.5, 10), (1.0, 5, 10)],
            "separation": [(1.0, 0, 20), (4.0, 20, 20)],
            "constant_response": [(1.0, 5, 20), (4.0, 5, 20)],
        }
        for name, rows in invalid_cases.items():
            bad_source = directory / f"{name}.csv"
            bad_output = directory / f"{name}_out"
            write_input(bad_source, rows)
            raised = False
            try:
                run(bad_source, bad_output)
            except ValueError:
                raised = True
            assert raised, f"{name} should be rejected"
            assert not bad_output.exists(), f"{name} created output before validation"

    print("Tox response analytic, CSV, figure, CLI, and rejection checks OK")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
