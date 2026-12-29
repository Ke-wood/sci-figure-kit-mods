"""Independent numeric and rendering checks for network_profile.py."""

from __future__ import annotations

import csv
import hashlib
import json
import math
import runpy
import struct
import tempfile
from pathlib import Path


SCRIPT_DIR = Path(__file__).resolve().parent
TEMPLATE = (
    SCRIPT_DIR.parent
    / "mods"
    / "network-tox"
    / "templates"
    / "network_profile.py"
)
SAMPLE = TEMPLATE.with_name("network_profile_sample.csv")


def _rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def _close(actual: float, expected: float, label: str) -> None:
    if not math.isclose(float(actual), float(expected), rel_tol=1e-12, abs_tol=1e-12):
        raise AssertionError(f"{label}: expected {expected!r}, got {actual!r}")


def _expect_error(function, *args) -> None:
    try:
        function(*args)
    except ValueError:
        return
    raise AssertionError(args)


def _check_png(path: Path) -> tuple[int, int]:
    raw = path.read_bytes()
    if raw[:8] != b"\x89PNG\r\n\x1a\n":
        raise AssertionError(f"{path} is not a PNG")
    width, height = struct.unpack(">II", raw[16:24])
    if width < 1800 or height < 1200:
        raise AssertionError(f"Unexpected PNG dimensions: {width}x{height}")
    return width, height


def check() -> None:
    namespace = runpy.run_path(str(TEMPLATE))
    run = namespace["run"]

    with tempfile.TemporaryDirectory() as temporary:
        root = Path(temporary)
        out = root / "profile"
        result = run(SAMPLE, out)

        expected_names = {
            "figure.png",
            "figure.pdf",
            "figure.svg",
            "nodes.csv",
            "components.csv",
            "threshold_sensitivity.csv",
            "stats.json",
        }
        actual_names = {path.name for path in out.iterdir()}
        if actual_names != expected_names:
            raise AssertionError(
                f"Output set mismatch: {sorted(actual_names ^ expected_names)}"
            )
        for name in expected_names:
            if (out / name).stat().st_size == 0:
                raise AssertionError(f"Empty output: {name}")

        width, height = _check_png(out / "figure.png")
        pdf = (out / "figure.pdf").read_bytes()
        if not pdf.startswith(b"%PDF-") or b"/Subtype /Type3" in pdf:
            raise AssertionError("PDF is invalid or contains Type 3 fonts")
        svg = (out / "figure.svg").read_text(encoding="utf-8")
        for text in (
            "<svg",
            "Weighted network",
            "Node degree and strength",
            "Threshold sensitivity",
            "Component 1",
            "A",
            "C",
        ):
            if text not in svg:
                raise AssertionError(f"SVG is missing expected text: {text}")
        if "<text" not in svg:
            raise AssertionError("SVG text was converted to paths")

        node_rows = {row["node"]: row for row in _rows(out / "nodes.csv")}
        expected_nodes = {
            "A": (1, 2, 4.0),
            "B": (1, 2, 3.0),
            "C": (1, 3, 9.0),
            "D": (1, 1, 4.0),
            "E": (2, 2, 5.75),
            "F": (2, 2, 6.5),
            "G": (2, 2, 2.25),
        }
        if set(node_rows) != set(expected_nodes):
            raise AssertionError(f"Node set mismatch: {sorted(node_rows)}")
        for node, (component_id, degree, strength) in expected_nodes.items():
            row = node_rows[node]
            if int(row["component_id"]) != component_id:
                raise AssertionError(f"{node}: wrong component")
            if int(row["degree"]) != degree:
                raise AssertionError(f"{node}: wrong degree")
            _close(row["strength"], strength, f"{node} strength")

        component_rows = {
            int(row["component_id"]): row
            for row in _rows(out / "components.csv")
        }
        expected_components = {
            1: (4, 4, 10.0, "True"),
            2: (3, 3, 7.25, "False"),
        }
        if set(component_rows) != set(expected_components):
            raise AssertionError("Component IDs do not match")
        for component_id, (size, edges, total_weight, is_largest) in (
            expected_components.items()
        ):
            row = component_rows[component_id]
            if int(row["size"]) != size or int(row["edges"]) != edges:
                raise AssertionError(f"Component {component_id} size/edge mismatch")
            _close(
                row["total_weight"],
                total_weight,
                f"Component {component_id} total weight",
            )
            if row["is_largest"] != is_largest:
                raise AssertionError(f"Component {component_id} largest flag mismatch")

        expected_sensitivity = [
            (0.75, 7, 2, 0, 4, 7 / 7, 2.0, 3, 34.5 / 7, 9.0, 17.25),
            (1.0, 6, 2, 0, 4, 6 / 7, 12 / 7, 3, 33.0 / 7, 9.0, 16.5),
            (1.5, 5, 2, 0, 4, 5 / 7, 10 / 7, 3, 31.0 / 7, 9.0, 15.5),
            (2.0, 4, 3, 1, 4, 4 / 7, 8 / 7, 3, 28.0 / 7, 9.0, 14.0),
            (3.0, 3, 4, 2, 3, 3 / 7, 6 / 7, 2, 24.0 / 7, 7.0, 12.0),
            (4.0, 2, 5, 3, 2, 2 / 7, 4 / 7, 1, 18.0 / 7, 5.0, 9.0),
            (5.0, 1, 6, 5, 2, 1 / 7, 2 / 7, 1, 10.0 / 7, 5.0, 5.0),
        ]
        sensitivity = _rows(out / "threshold_sensitivity.csv")
        if len(sensitivity) != len(expected_sensitivity):
            raise AssertionError("Unexpected threshold row count")
        for row, expected in zip(sensitivity, expected_sensitivity):
            (
                threshold,
                n_edges,
                n_components,
                n_isolated,
                largest_component,
                edge_fraction,
                mean_degree,
                max_degree,
                mean_strength,
                max_strength,
                total_weight,
            ) = expected
            _close(row["threshold"], threshold, "threshold")
            if int(row["n_edges"]) != n_edges:
                raise AssertionError(f"{threshold}: edge count mismatch")
            if int(row["n_components"]) != n_components:
                raise AssertionError(f"{threshold}: component count mismatch")
            if int(row["n_isolated"]) != n_isolated:
                raise AssertionError(f"{threshold}: isolated count mismatch")
            if int(row["largest_component"]) != largest_component:
                raise AssertionError(f"{threshold}: largest component mismatch")
            _close(row["edge_fraction"], edge_fraction, "edge fraction")
            _close(row["mean_degree"], mean_degree, "mean degree")
            if int(row["max_degree"]) != max_degree:
                raise AssertionError(f"{threshold}: max degree mismatch")
            _close(row["mean_strength"], mean_strength, "mean strength")
            _close(row["max_strength"], max_strength, "max strength")
            _close(row["total_weight"], total_weight, "total weight")

        stats = json.loads((out / "stats.json").read_text(encoding="utf-8"))
        digest = hashlib.sha256(SAMPLE.read_bytes()).hexdigest()
        if stats["input_sha256"] != digest:
            raise AssertionError("SHA-256 mismatch")
        if result["n_nodes"] != 7 or result["n_edges"] != 7:
            raise AssertionError("Returned baseline counts differ")
        if stats["n_components"] != 2 or stats["largest_component"] != 4:
            raise AssertionError("Baseline component summary differs")
        _close(stats["total_weight"], 17.25, "baseline total weight")
        _close(stats["mean_strength"], 34.5 / 7, "baseline mean strength")
        _close(stats["max_strength"], 9.0, "baseline max strength")

        try:
            run(SAMPLE, out)
        except FileExistsError:
            pass
        else:
            raise AssertionError("Existing outputs were overwritten")

        normalized_csv = root / "normalized.csv"
        normalized_csv.write_text(
            "source,target,weight\n"
            "H,H,9\n"
            "A,B,1\n"
            "B,A,2\n",
            encoding="utf-8",
        )
        normalized_out = root / "normalized"
        normalized = run(normalized_csv, normalized_out)
        if normalized["n_nodes"] != 2 or normalized["n_edges"] != 1:
            raise AssertionError("Self-loop or parallel-edge normalization failed")
        if normalized["parse"]["n_self_loops_ignored"] != 1:
            raise AssertionError("Self-loop count mismatch")
        if normalized["parse"]["n_parallel_rows_merged"] != 1:
            raise AssertionError("Parallel-edge count mismatch")
        normalized_nodes = {
            row["node"]: row for row in _rows(normalized_out / "nodes.csv")
        }
        for node in ("A", "B"):
            if int(normalized_nodes[node]["degree"]) != 1:
                raise AssertionError("Parallel edges inflated degree")
            _close(normalized_nodes[node]["strength"], 3.0, "parallel sum")

        for name, content in (
            ("missing.csv", "source,neighbor,weight\nA,B,1\n"),
            ("zero.csv", "source,target,weight\nA,B,0\n"),
            ("nan.csv", "source,target,weight\nA,B,nan\n"),
            ("blank.csv", "source,target,weight\n,B,1\n"),
        ):
            bad_path = root / name
            bad_path.write_text(content, encoding="utf-8")
            _expect_error(run, bad_path, root / f"bad_{name}")

        print(
            "OK network_profile: "
            f"{width}x{height}px, 7 nodes, 7 edges, 2 components, "
            "7 exact threshold levels, PNG/PDF/SVG and validation"
        )


if __name__ == "__main__":
    check()
