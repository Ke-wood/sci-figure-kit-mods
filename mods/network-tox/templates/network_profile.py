#!/usr/bin/env python
"""Offline weighted-network degree, strength, component and threshold profile.

Public interface:
    run(source: Path, out: Path) -> dict

Input CSV:
    source,target,weight

Outputs:
    figure.png
    figure.pdf
    figure.svg
    nodes.csv
    components.csv
    threshold_sensitivity.csv
    stats.json
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import sys
from collections import deque
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.colors import to_rgb
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator


REQUIRED_COLUMNS = ("source", "target", "weight")
MAX_THRESHOLD_LEVELS = 12
FIGURE_WIDTH_MM = 183.0
FIGURE_HEIGHT_MM = 132.0
DPI = 300

BLUE = "#0072B2"
ORANGE = "#D55E00"
TEAL = "#009E73"
PURPLE = "#CC79A7"
AXIS_COLOR = "#4B5563"
GRID_COLOR = "#E5E7EB"
EDGE_COLOR = "#7C8B99"
NODE_PALETTE = (
    "#0072B2",
    "#D55E00",
    "#009E73",
    "#CC79A7",
    "#E69F00",
    "#56B4E9",
    "#7F3C8D",
    "#8C564B",
)

OUTPUT_NAMES = (
    "figure.png",
    "figure.pdf",
    "figure.svg",
    "nodes.csv",
    "components.csv",
    "threshold_sensitivity.csv",
    "stats.json",
)


def _read_network(
    source: Path,
) -> tuple[list[str], list[tuple[str, str, float]], str, dict[str, int]]:
    if not source.exists():
        raise ValueError(f"Input file does not exist: {source}")
    if not source.is_file():
        raise ValueError(f"Input path is not a file: {source}")

    raw = source.read_bytes()
    if not raw:
        raise ValueError(f"Input CSV is empty: {source}")
    try:
        text = raw.decode("utf-8-sig")
    except UnicodeDecodeError as exc:
        raise ValueError(f"Input CSV is not valid UTF-8: {source}") from exc

    reader = csv.DictReader(io.StringIO(text), strict=True)
    if not reader.fieldnames:
        raise ValueError("CSV must contain a header with source,target,weight")

    fieldnames = [(name or "").strip() for name in reader.fieldnames]
    if len(fieldnames) != len(set(fieldnames)):
        raise ValueError("CSV header contains duplicate column names")
    reader.fieldnames = fieldnames

    missing = [name for name in REQUIRED_COLUMNS if name not in fieldnames]
    if missing:
        raise ValueError("CSV is missing required columns: " + ", ".join(missing))

    pair_weights: dict[tuple[str, str], list[float]] = {}
    input_rows = 0
    self_loops = 0
    accepted_rows = 0

    for line_number, row in enumerate(reader, start=2):
        if None in row:
            raise ValueError(f"Row {line_number} contains extra fields")
        if all(value is None for value in row.values()):
            continue
        input_rows += 1

        raw_source = "" if row.get("source") is None else str(row["source"]).strip()
        raw_target = "" if row.get("target") is None else str(row["target"]).strip()
        raw_weight = "" if row.get("weight") is None else str(row["weight"]).strip()
        if not raw_source or not raw_target:
            raise ValueError(
                f"Row {line_number} has an empty source or target node"
            )
        if not raw_weight:
            raise ValueError(f"Row {line_number} has an empty weight")
        if "_" in raw_weight:
            raise ValueError(
                f"Row {line_number} has an invalid weight: {raw_weight!r}"
            )
        try:
            weight = float(raw_weight)
        except ValueError as exc:
            raise ValueError(
                f"Row {line_number} has a non-numeric weight: {raw_weight!r}"
            ) from exc
        if not math.isfinite(weight):
            raise ValueError(
                f"Row {line_number} has a non-finite weight: {raw_weight!r}"
            )
        if weight <= 0:
            raise ValueError(
                f"Row {line_number} weight must be positive: {raw_weight!r}"
            )

        if raw_source == raw_target:
            self_loops += 1
            continue

        edge = (
            (raw_source, raw_target)
            if raw_source <= raw_target
            else (raw_target, raw_source)
        )
        pair_weights.setdefault(edge, []).append(weight)
        accepted_rows += 1

    if not pair_weights:
        raise ValueError("Input contains no usable non-self network edges")

    edges = [
        (left, right, math.fsum(weights))
        for (left, right), weights in sorted(pair_weights.items())
    ]
    nodes = sorted({node for edge in edges for node in edge[:2]})
    parse_info = {
        "n_input_rows": input_rows,
        "n_accepted_rows": accepted_rows,
        "n_self_loops_ignored": self_loops,
        "n_parallel_rows_merged": accepted_rows - len(edges),
    }
    return nodes, edges, hashlib.sha256(raw).hexdigest(), parse_info


def _analyze_graph(
    nodes: list[str],
    edges: list[tuple[str, str, float]],
) -> dict[str, Any]:
    adjacency: dict[str, list[tuple[str, float]]] = {node: [] for node in nodes}
    for left, right, weight in edges:
        adjacency[left].append((right, weight))
        adjacency[right].append((left, weight))

    degree = {node: len(adjacency[node]) for node in nodes}
    strength = {
        node: math.fsum(weight for _, weight in adjacency[node])
        for node in nodes
    }

    seen: set[str] = set()
    components: list[list[str]] = []
    for start in nodes:
        if start in seen:
            continue
        component: list[str] = []
        queue: deque[str] = deque([start])
        seen.add(start)
        while queue:
            node = queue.popleft()
            component.append(node)
            for neighbour, _ in adjacency[node]:
                if neighbour not in seen:
                    seen.add(neighbour)
                    queue.append(neighbour)
        components.append(sorted(component))
    components.sort(key=lambda members: (-len(members), members[0]))

    component_of: dict[str, int] = {}
    for component_id, members in enumerate(components, start=1):
        for node in members:
            component_of[node] = component_id

    component_rows = []
    largest_size = max(len(members) for members in components)
    for component_id, members in enumerate(components, start=1):
        component_edges = [
            weight
            for left, right, weight in edges
            if component_of[left] == component_id
            and component_of[right] == component_id
        ]
        component_rows.append(
            {
                "component_id": component_id,
                "size": len(members),
                "edges": len(component_edges),
                "total_weight": math.fsum(component_edges),
                "is_largest": len(members) == largest_size,
            }
        )

    node_rows = [
        {
            "node": node,
            "component_id": component_of[node],
            "degree": degree[node],
            "strength": strength[node],
        }
        for node in nodes
    ]
    node_rows.sort(
        key=lambda row: (-row["strength"], -row["degree"], row["node"])
    )

    n_nodes = len(nodes)
    n_edges = len(edges)
    total_weight = math.fsum(weight for _, _, weight in edges)
    n_isolated = sum(1 for node in nodes if degree[node] == 0)
    stats = {
        "n_nodes": n_nodes,
        "n_edges": n_edges,
        "n_components": len(components),
        "n_isolated": n_isolated,
        "largest_component": largest_size,
        "largest_component_fraction": largest_size / n_nodes if n_nodes else 0.0,
        "total_weight": total_weight,
        "mean_degree": (2.0 * n_edges / n_nodes) if n_nodes else 0.0,
        "max_degree": max(degree.values()) if degree else 0,
        "mean_strength": (
            math.fsum(strength.values()) / n_nodes if n_nodes else 0.0
        ),
        "max_strength": max(strength.values()) if strength else 0.0,
    }
    return {
        "stats": stats,
        "node_rows": node_rows,
        "component_rows": component_rows,
    }


def _select_thresholds(edges: list[tuple[str, str, float]]) -> tuple[list[float], str]:
    observed = sorted({weight for _, _, weight in edges})
    if len(observed) <= MAX_THRESHOLD_LEVELS:
        return observed, "all distinct observed weights"
    last = len(observed) - 1
    indices = sorted(
        {
            int(round(step * last / (MAX_THRESHOLD_LEVELS - 1)))
            for step in range(MAX_THRESHOLD_LEVELS)
        }
    )
    return (
        [observed[index] for index in indices],
        f"{MAX_THRESHOLD_LEVELS} evenly spaced distinct observed-weight ranks",
    )


def _sensitivity_rows(
    nodes: list[str],
    edges: list[tuple[str, str, float]],
    thresholds: list[float],
) -> list[dict[str, float | int]]:
    rows: list[dict[str, float | int]] = []
    for threshold in thresholds:
        active = [
            (left, right, weight)
            for left, right, weight in edges
            if weight >= threshold
        ]
        stats = _analyze_graph(nodes, active)["stats"]
        rows.append(
            {
                "threshold": threshold,
                "n_edges": stats["n_edges"],
                "edge_fraction": (
                    stats["n_edges"] / len(edges) if edges else 0.0
                ),
                "n_components": stats["n_components"],
                "n_isolated": stats["n_isolated"],
                "largest_component": stats["largest_component"],
                "largest_component_fraction": stats[
                    "largest_component_fraction"
                ],
                "mean_degree": stats["mean_degree"],
                "max_degree": stats["max_degree"],
                "mean_strength": stats["mean_strength"],
                "max_strength": stats["max_strength"],
                "total_weight": stats["total_weight"],
            }
        )
    return rows


def _component_colors(component_ids: list[int]) -> dict[int, str]:
    return {
        component_id: NODE_PALETTE[(component_id - 1) % len(NODE_PALETTE)]
        for component_id in component_ids
    }


def _layout_positions(
    nodes: list[str],
    edges: list[tuple[str, str, float]],
    node_rows: list[dict[str, Any]],
) -> dict[str, np.ndarray]:
    component_ids = sorted({row["component_id"] for row in node_rows})
    members = {
        component_id: sorted(
            row["node"] for row in node_rows if row["component_id"] == component_id
        )
        for component_id in component_ids
    }
    component_of = {
        row["node"]: row["component_id"] for row in node_rows
    }
    by_component = {
        component_id: [
            edge
            for edge in edges
            if component_of[edge[0]] == component_id
            and component_of[edge[1]] == component_id
        ]
        for component_id in component_ids
    }

    has_legend = len(component_ids) <= 8
    right_edge = 0.78 if has_legend else 1.20
    left_edge = -1.22
    bottom_edge = -0.36
    top_edge = 0.40
    n_components = len(component_ids)
    if n_components == 1:
        columns = 1
    elif n_components == 2:
        columns = 2
    else:
        columns = min(3, math.ceil(math.sqrt(n_components)))
    rows = math.ceil(n_components / columns)
    cell_width = (right_edge - left_edge) / columns
    cell_height = (top_edge - bottom_edge) / rows

    positions: dict[str, np.ndarray] = {}
    for index, component_id in enumerate(component_ids):
        group_nodes = members[component_id]
        group_edges = by_component[component_id]
        column = index % columns
        row = index // columns
        center = np.array(
            [
                left_edge + (column + 0.5) * cell_width,
                top_edge - (row + 0.5) * cell_height,
            ],
            dtype=float,
        )

        if len(group_nodes) == 1:
            positions[group_nodes[0]] = center
            continue

        if len(nodes) > 180:
            angles = np.linspace(
                0.0,
                2.0 * math.pi,
                len(group_nodes),
                endpoint=False,
                dtype=float,
            )
            radius = 0.36 * min(cell_width, cell_height)
            for node, angle in zip(group_nodes, angles):
                positions[node] = center + radius * np.array(
                    [math.cos(angle), math.sin(angle)], dtype=float
                )
            continue

        graph = nx.Graph()
        graph.add_nodes_from(group_nodes)
        graph.add_weighted_edges_from(group_edges)
        raw_positions = nx.spring_layout(
            graph,
            seed=42 + component_id,
            weight="weight",
            k=1.8 / math.sqrt(len(group_nodes)),
            iterations=220,
        )
        coordinates = np.array(
            [raw_positions[node] for node in group_nodes], dtype=float
        )
        coordinates -= coordinates.mean(axis=0)
        span = np.ptp(coordinates, axis=0)
        scale = max(float(span.max()), 1e-12)
        available = 0.82 * min(cell_width, cell_height)
        coordinates = coordinates / scale * available
        for node, offset in zip(group_nodes, coordinates):
            positions[node] = center + offset
    return positions


def _style_axes(axis: plt.Axes) -> None:
    axis.spines["top"].set_visible(False)
    axis.spines["right"].set_visible(False)
    for side in ("left", "bottom"):
        axis.spines[side].set_color(AXIS_COLOR)
        axis.spines[side].set_linewidth(0.7)
    axis.tick_params(axis="both", colors="#374151", width=0.7, length=3)
    axis.set_axisbelow(True)


def _render_figure(
    nodes: list[str],
    edges: list[tuple[str, str, float]],
    analysis: dict[str, Any],
    sensitivity: list[dict[str, float | int]],
) -> dict[str, bytes]:
    node_rows = analysis["node_rows"]
    baseline = analysis["stats"]
    by_node = {row["node"]: row for row in node_rows}
    component_ids = sorted(
        {row["component_id"] for row in node_rows}
    )
    colors = _component_colors(component_ids)
    positions = _layout_positions(nodes, edges, node_rows)

    style = {
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans"],
        "font.size": 8,
        "axes.unicode_minus": False,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "text.parse_math": False,
    }

    with plt.rc_context(style):
        figure = plt.figure(
            figsize=(FIGURE_WIDTH_MM / 25.4, FIGURE_HEIGHT_MM / 25.4),
            layout="constrained",
            facecolor="white",
        )
        grid = figure.add_gridspec(2, 2, height_ratios=(1.2, 1.0))
        network_axis = figure.add_subplot(grid[0, :])
        node_axis = figure.add_subplot(grid[1, 0])
        threshold_axis = figure.add_subplot(grid[1, 1])

        weights = np.array([weight for _, _, weight in edges], dtype=float)
        max_weight = float(weights.max())
        weight_scale = np.sqrt(weights / max_weight)
        segments = [
            [positions[left], positions[right]]
            for left, right, _ in edges
        ]
        edge_colors = [
            (*to_rgb(EDGE_COLOR), 0.35 + 0.55 * value)
            for value in weight_scale
        ]
        edge_collection = LineCollection(
            segments,
            linewidths=0.45 + 2.1 * weight_scale,
            colors=edge_colors,
            zorder=1,
        )
        network_axis.add_collection(edge_collection)

        max_strength = max(float(baseline["max_strength"]), 1e-12)
        node_sizes = {
            node: 55.0
            + 230.0
            * math.sqrt(max(by_node[node]["strength"], 0.0) / max_strength)
            for node in nodes
        }
        network_axis.scatter(
            [positions[node][0] for node in nodes],
            [positions[node][1] for node in nodes],
            s=[node_sizes[node] for node in nodes],
            c=[colors[by_node[node]["component_id"]] for node in nodes],
            edgecolors="white",
            linewidths=0.8,
            zorder=3,
        )

        if len(nodes) <= 18:
            label_nodes = nodes
        else:
            label_nodes = [
                row["node"]
                for row in sorted(
                    node_rows,
                    key=lambda row: (-row["strength"], -row["degree"], row["node"]),
                )[:14]
            ]
        for index, node in enumerate(label_nodes):
            offset = (7, 5) if index % 2 == 0 else (7, -10)
            network_axis.annotate(
                node,
                xy=positions[node],
                xytext=offset,
                textcoords="offset points",
                fontsize=6.7,
                color="#111827",
                zorder=4,
            )

        network_axis.set_xlim(-1.30, 1.30)
        network_axis.set_ylim(-0.50, 0.50)
        network_axis.set_axis_off()
        network_axis.set_title(
            "A   Weighted network",
            loc="left",
            fontsize=9,
            fontweight="bold",
            pad=7,
        )
        network_axis.text(
            -1.22,
            -0.49,
            (
                f"n = {baseline['n_nodes']}    m = {baseline['n_edges']}    "
                f"components = {baseline['n_components']}\n"
                "Node size: strength    Edge width: weight"
            ),
            ha="left",
            va="bottom",
            fontsize=6.6,
            color=AXIS_COLOR,
        )
        if len(component_ids) <= 8:
            legend_handles = [
                Line2D(
                    [],
                    [],
                    marker="o",
                    linestyle="none",
                    markersize=5,
                    markerfacecolor=colors[component_id],
                    markeredgecolor="white",
                    label=f"Component {component_id}",
                )
                for component_id in component_ids
            ]
            network_axis.legend(
                handles=legend_handles,
                loc="upper right",
                frameon=True,
                facecolor="white",
                edgecolor="none",
                framealpha=0.92,
                fontsize=6.5,
                handletextpad=0.35,
                columnspacing=0.9,
                ncol=1,
            )

        _style_axes(node_axis)
        node_axis.grid(axis="both", color=GRID_COLOR, linewidth=0.5)
        node_axis.scatter(
            [row["degree"] for row in node_rows],
            [row["strength"] for row in node_rows],
            s=[
                45.0
                + 130.0
                * math.sqrt(max(row["strength"], 0.0) / max_strength)
                for row in node_rows
            ],
            c=[colors[row["component_id"]] for row in node_rows],
            edgecolors="white",
            linewidths=0.7,
            zorder=3,
        )
        if len(node_rows) <= 12:
            scatter_labels = node_rows
        else:
            scatter_labels = sorted(
                node_rows,
                key=lambda row: (-row["strength"], -row["degree"], row["node"]),
            )[:10]
        max_node_degree = max(row["degree"] for row in node_rows)
        for index, row in enumerate(scatter_labels):
            if row["degree"] == max_node_degree:
                offset, alignment = (-6, 4), "right"
            elif index % 2 == 0:
                offset, alignment = (5, 3), "left"
            else:
                offset, alignment = (-5, 3), "right"
            node_axis.annotate(
                row["node"],
                xy=(row["degree"], row["strength"]),
                xytext=offset,
                textcoords="offset points",
                ha=alignment,
                fontsize=6.6,
                color="#111827",
                zorder=4,
            )
        node_axis.xaxis.set_major_locator(MaxNLocator(integer=True))
        node_axis.margins(x=0.16, y=0.08)
        node_axis.set_xlabel("Degree (number of neighbors)")
        node_axis.set_ylabel("Strength (sum of edge weights)")
        node_axis.set_title(
            "B   Node degree and strength",
            loc="left",
            fontsize=9,
            fontweight="bold",
            pad=7,
        )

        _style_axes(threshold_axis)
        threshold_axis.grid(axis="y", color=GRID_COLOR, linewidth=0.5)
        threshold_values = [row["threshold"] for row in sensitivity]
        edge_fraction = [row["edge_fraction"] for row in sensitivity]
        largest_fraction = [
            row["largest_component_fraction"] for row in sensitivity
        ]
        component_count = [row["n_components"] for row in sensitivity]

        largest_line = threshold_axis.plot(
            threshold_values,
            largest_fraction,
            color=BLUE,
            linewidth=1.6,
            marker="o",
            markersize=4.0,
            label="Largest component fraction",
        )[0]
        edge_line = threshold_axis.plot(
            threshold_values,
            edge_fraction,
            color=ORANGE,
            linewidth=1.5,
            linestyle="--",
            marker="s",
            markersize=3.4,
            label="Retained edge fraction",
        )[0]
        threshold_axis.set_ylim(-0.03, 1.05)
        threshold_axis.set_xlabel("Active threshold (weight >= t)")
        threshold_axis.set_ylabel("Fraction")

        count_axis = threshold_axis.twinx()
        count_axis.spines["top"].set_visible(False)
        count_axis.spines["left"].set_visible(False)
        count_axis.spines["bottom"].set_visible(False)
        count_axis.spines["right"].set_color(TEAL)
        count_axis.spines["right"].set_linewidth(0.7)
        count_axis.tick_params(
            axis="y", colors=TEAL, width=0.7, length=3
        )
        count_axis.yaxis.set_major_locator(MaxNLocator(integer=True))
        count_line = count_axis.plot(
            threshold_values,
            component_count,
            color=TEAL,
            linewidth=1.5,
            linestyle=":",
            marker="^",
            markersize=3.8,
            label="Connected components",
        )[0]
        count_axis.set_ylabel("Connected components", color=TEAL)

        low = min(threshold_values)
        high = max(threshold_values)
        if math.isclose(low, high, rel_tol=1e-12, abs_tol=1e-12):
            pad = max(abs(low) * 0.05, 0.05)
        else:
            pad = (high - low) * 0.04
        threshold_axis.set_xlim(low - pad, high + pad)
        threshold_axis.set_title(
            "C   Threshold sensitivity",
            loc="left",
            fontsize=9,
            fontweight="bold",
            pad=19,
        )
        threshold_axis.legend(
            handles=(largest_line, edge_line, count_line),
            labels=(
                "Largest comp.",
                "Edge retention",
                "Components",
            ),
            loc="lower left",
            bbox_to_anchor=(0.0, 1.0),
            ncol=3,
            frameon=False,
            fontsize=6.0,
            handlelength=1.7,
            columnspacing=0.8,
            handletextpad=0.35,
            borderaxespad=0.2,
        )

        payloads: dict[str, bytes] = {}
        for extension in ("png", "pdf", "svg"):
            buffer = io.BytesIO()
            save_options: dict[str, Any] = {
                "format": extension,
                "facecolor": "white",
            }
            if extension == "png":
                save_options["dpi"] = DPI
            figure.savefig(buffer, **save_options)
            payloads[extension] = buffer.getvalue()
        plt.close(figure)
        return payloads


def _csv_bytes(
    rows: list[dict[str, Any]],
    columns: list[str],
) -> bytes:
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(
        buffer,
        fieldnames=columns,
        lineterminator="\n",
        extrasaction="ignore",
    )
    writer.writeheader()
    writer.writerows(rows)
    return buffer.getvalue().encode("utf-8")


def _write_new_outputs(out: Path, payloads: dict[str, bytes]) -> None:
    if out.exists() and not out.is_dir():
        raise FileExistsError(f"Output path exists and is not a directory: {out}")
    existing = [
        name
        for name in OUTPUT_NAMES
        if (out / name).exists() or (out / name).is_symlink()
    ]
    if existing:
        raise FileExistsError(
            "Refusing to overwrite existing output(s): " + ", ".join(existing)
        )
    out.mkdir(parents=True, exist_ok=True)
    created: list[Path] = []
    try:
        for name in OUTPUT_NAMES:
            target = out / name
            with target.open("xb") as handle:
                created.append(target)
                handle.write(payloads[name])
    except Exception:
        for target in reversed(created):
            try:
                target.unlink()
            except OSError:
                pass
        raise


def run(source: Path, out: Path) -> dict[str, Any]:
    """Analyze one weighted edge-list CSV and write all files into out."""
    source_path = Path(source)
    out_path = Path(out)
    nodes, edges, input_sha256, parse_info = _read_network(source_path)
    analysis = _analyze_graph(nodes, edges)
    thresholds, threshold_method = _select_thresholds(edges)
    sensitivity = _sensitivity_rows(nodes, edges, thresholds)

    stats = dict(analysis["stats"])
    stats.update(
        {
            "input_sha256": input_sha256,
            "parse": parse_info,
            "definitions": {
                "network": "undirected simple weighted graph",
                "degree": "number of distinct neighbors",
                "strength": "sum of incident edge weights",
                "components": "undirected connected components including isolates",
                "threshold_rule": "retain edges with weight >= threshold",
                "parallel_edges": "unordered pairs summed",
                "self_loops": "ignored",
            },
            "threshold_method": threshold_method,
            "thresholds": thresholds,
            "outputs": {
                "figure_png": "figure.png",
                "figure_pdf": "figure.pdf",
                "figure_svg": "figure.svg",
                "nodes": "nodes.csv",
                "components": "components.csv",
                "threshold_sensitivity": "threshold_sensitivity.csv",
                "stats": "stats.json",
            },
        }
    )

    figure_payloads = _render_figure(nodes, edges, analysis, sensitivity)
    node_columns = ["node", "component_id", "degree", "strength"]
    component_columns = [
        "component_id",
        "size",
        "edges",
        "total_weight",
        "is_largest",
    ]
    sensitivity_columns = [
        "threshold",
        "n_edges",
        "edge_fraction",
        "n_components",
        "n_isolated",
        "largest_component",
        "largest_component_fraction",
        "mean_degree",
        "max_degree",
        "mean_strength",
        "max_strength",
        "total_weight",
    ]
    payloads = {
        "figure.png": figure_payloads["png"],
        "figure.pdf": figure_payloads["pdf"],
        "figure.svg": figure_payloads["svg"],
        "nodes.csv": _csv_bytes(analysis["node_rows"], node_columns),
        "components.csv": _csv_bytes(
            analysis["component_rows"], component_columns
        ),
        "threshold_sensitivity.csv": _csv_bytes(
            sensitivity, sensitivity_columns
        ),
        "stats.json": (
            json.dumps(
                stats,
                ensure_ascii=False,
                indent=2,
                allow_nan=False,
            )
            + "\n"
        ).encode("utf-8"),
    }
    _write_new_outputs(out_path, payloads)
    return stats


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    try:
        result = run(args.source, args.out)
    except (OSError, ValueError, UnicodeError, csv.Error) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
