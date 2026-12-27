"""Standalone paired before-after analysis and publication figure.

Usage:
    python paired_effect.py input.csv outdir [--labels FIRST SECOND]

Input CSV columns:
    id, before, after

Outputs:
    outdir/paired_effect.png
    outdir/paired_effect.pdf
    outdir/paired_effect.svg
    outdir/paired_differences.csv
    outdir/stats.json
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import sys
from dataclasses import dataclass
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import scipy
from matplotlib.collections import LineCollection
from scipy import stats


FIGURE_WIDTH_MM = 183.0
FIGURE_HEIGHT_MM = 104.0
DPI = 300
CI_LEVEL = 0.95
REQUIRED_COLUMNS = ("id", "before", "after")

OUTPUT_NAMES = {
    "png": "paired_effect.png",
    "pdf": "paired_effect.pdf",
    "svg": "paired_effect.svg",
    "differences": "paired_differences.csv",
    "stats": "stats.json",
}

BEFORE_COLOR = "#0072B2"
AFTER_COLOR = "#D55E00"
EFFECT_COLOR = "#009E73"
LINE_COLOR = "#4B5563"
AXIS_COLOR = "#374151"
GRID_COLOR = "#E5E7EB"
ZERO_COLOR = "#6B7280"
TEXT_COLOR = "#111827"


@dataclass(frozen=True)
class PairData:
    ids: list[str]
    before: np.ndarray
    after: np.ndarray
    input_sha256: str


@dataclass(frozen=True)
class AnalysisResult:
    n_pairs: int
    mean_before: float
    mean_after: float
    mean_difference: float
    sd_difference: float
    se_difference: float
    ci_lower: float
    ci_upper: float
    t_statistic: float
    degrees_of_freedom: int
    p_value: float


@dataclass(frozen=True)
class PlotLabels:
    first: str
    second: str
    plot_first: str
    plot_second: str
    custom: bool

    @property
    def difference_definition(self) -> str:
        if self.custom:
            return f"{self.second} - {self.first}"
        return "after - before"

    @property
    def plot_difference_definition(self) -> str:
        return f"{self.plot_second} - {self.plot_first}"


def default_labels() -> PlotLabels:
    return PlotLabels(
        first="Before",
        second="After",
        plot_first="Before",
        plot_second="After",
        custom=False,
    )


def resolve_labels(raw_labels: list[str] | None) -> PlotLabels:
    if raw_labels is None:
        return default_labels()
    if len(raw_labels) != 2:
        raise ValueError("--labels requires exactly two values: FIRST SECOND.")

    first, second = (label.strip() for label in raw_labels)
    for position, label in (("first", first), ("second", second)):
        if not label:
            raise ValueError(f"Label for {position} column must not be empty.")
        if any(not character.isprintable() for character in label):
            raise ValueError(
                f"Label for {position} column must be a single printable line."
            )

    if first.isascii() and second.isascii() and max(len(first),len(second))<=12:
        plot_first, plot_second = first, second
    else:
        plot_first, plot_second = "A", "B"

    return PlotLabels(
        first=first,
        second=second,
        plot_first=plot_first,
        plot_second=plot_second,
        custom=True,
    )


def parse_finite_value(text: str, column: str, row_number: int, identifier: str) -> float:
    token = text.strip()
    if not token:
        raise ValueError(
            f"Row {row_number} (id={identifier!r}) has a missing {column!r} value."
        )
    if "_" in token:
        raise ValueError(
            f"Row {row_number} (id={identifier!r}) has an invalid {column!r} value: {text!r}."
        )
    try:
        value = float(token)
    except ValueError as exc:
        raise ValueError(
            f"Row {row_number} (id={identifier!r}) has a non-numeric {column!r} value: {text!r}."
        ) from exc
    if not math.isfinite(value):
        raise ValueError(
            f"Row {row_number} (id={identifier!r}) has a non-finite {column!r} value: {text!r}."
        )
    return value


def read_pairs(input_path: Path) -> PairData:
    if not input_path.exists():
        raise ValueError(f"Input file does not exist: {input_path}")
    if not input_path.is_file():
        raise ValueError(f"Input path is not a CSV file: {input_path}")

    raw_bytes = input_path.read_bytes()
    if not raw_bytes:
        raise ValueError(f"Input CSV is empty: {input_path}")
    try:
        text = raw_bytes.decode("utf-8-sig")
    except UnicodeDecodeError as exc:
        raise ValueError(f"Input CSV is not valid UTF-8: {input_path}") from exc
    if "\x00" in text:
        raise ValueError("Input CSV contains null bytes and is not valid text.")
    if not text.strip():
        raise ValueError(f"Input CSV is empty: {input_path}")

    reader = csv.reader(io.StringIO(text, newline=""), strict=True)
    try:
        header_row = next(reader)
    except StopIteration as exc:
        raise ValueError(f"Input CSV is empty: {input_path}") from exc
    except csv.Error as exc:
        raise ValueError(f"Could not parse input CSV: {exc}") from exc

    headers = [name.strip() for name in header_row]
    if any(not name for name in headers):
        raise ValueError("Input CSV contains an empty column name.")
    seen_headers: set[str] = set()
    for name in headers:
        if name in seen_headers:
            raise ValueError(f"Input CSV has a duplicate column name: {name!r}.")
        seen_headers.add(name)

    missing_columns = [name for name in REQUIRED_COLUMNS if name not in seen_headers]
    if missing_columns:
        raise ValueError(
            "Input CSV is missing required column(s): " + ", ".join(missing_columns) + "."
        )

    column_index = {name: headers.index(name) for name in REQUIRED_COLUMNS}
    ids: list[str] = []
    before_values: list[float] = []
    after_values: list[float] = []
    seen_ids: dict[str, int] = {}

    while True:
        try:
            row = next(reader)
        except StopIteration:
            break
        except csv.Error as exc:
            raise ValueError(f"Could not parse input CSV near row {reader.line_num}: {exc}") from exc

        row_number = reader.line_num
        if not row:
            raise ValueError(f"Input CSV contains a blank row at row {row_number}.")
        if len(row) != len(headers):
            raise ValueError(
                f"CSV row {row_number} has {len(row)} fields; expected {len(headers)}."
            )

        identifier = row[column_index["id"]].strip()
        if not identifier:
            raise ValueError(f"Row {row_number} has a missing or empty 'id' value.")
        if identifier in seen_ids:
            raise ValueError(
                f"Duplicate 'id' value {identifier!r} at rows "
                f"{seen_ids[identifier]} and {row_number}."
            )
        seen_ids[identifier] = row_number

        before_value = parse_finite_value(
            row[column_index["before"]], "before", row_number, identifier
        )
        after_value = parse_finite_value(
            row[column_index["after"]], "after", row_number, identifier
        )

        ids.append(identifier)
        before_values.append(before_value)
        after_values.append(after_value)

    if not ids:
        raise ValueError("Input CSV contains a header but no data rows.")

    return PairData(
        ids=ids,
        before=np.asarray(before_values, dtype=float),
        after=np.asarray(after_values, dtype=float),
        input_sha256=hashlib.sha256(raw_bytes).hexdigest(),
    )


def analyze_pairs(data: PairData) -> AnalysisResult:
    n_pairs = len(data.ids)
    if n_pairs < 2:
        raise ValueError("At least two complete pairs are required for a paired t-test.")

    difference = data.after - data.before
    if not np.isfinite(difference).all():
        raise ValueError("Paired differences are not finite; check for numeric overflow.")

    variance = float(np.var(difference, ddof=1))
    standard_deviation = float(np.std(difference, ddof=1))
    if (
        float(np.ptp(difference)) == 0.0
        or not math.isfinite(variance)
        or variance <= 0.0
        or not math.isfinite(standard_deviation)
        or standard_deviation <= 0.0
    ):
        raise ValueError(
            "Paired differences have zero or non-finite variance; "
            "the paired t-test and t interval are undefined."
        )

    mean_before = float(np.mean(data.before))
    mean_after = float(np.mean(data.after))
    mean_difference = float(np.mean(difference))
    standard_error = standard_deviation / math.sqrt(n_pairs)
    degrees_of_freedom = n_pairs - 1
    t_critical = float(stats.t.ppf(0.5 + CI_LEVEL / 2.0, degrees_of_freedom))
    ci_lower = mean_difference - t_critical * standard_error
    ci_upper = mean_difference + t_critical * standard_error

    test_result = stats.ttest_rel(data.after, data.before, alternative="two-sided")
    t_statistic = float(test_result.statistic)
    p_value = float(test_result.pvalue)

    numeric_results = (
        mean_before,
        mean_after,
        mean_difference,
        standard_deviation,
        standard_error,
        ci_lower,
        ci_upper,
        t_statistic,
        p_value,
    )
    if not all(math.isfinite(value) for value in numeric_results):
        raise ValueError("Paired t-test returned non-finite statistics.")

    return AnalysisResult(
        n_pairs=n_pairs,
        mean_before=mean_before,
        mean_after=mean_after,
        mean_difference=mean_difference,
        sd_difference=standard_deviation,
        se_difference=standard_error,
        ci_lower=ci_lower,
        ci_upper=ci_upper,
        t_statistic=t_statistic,
        degrees_of_freedom=degrees_of_freedom,
        p_value=p_value,
    )


def format_number(value: float, digits: int = 3) -> str:
    if value == 0.0:
        value = 0.0
    return format(value, f".{digits}g")


def format_p_value(p_value: float) -> str:
    if p_value < 0.001:
        return "p < 0.001"
    return f"p = {p_value:.3f}"


def equal_value_offsets(values: np.ndarray, max_half_span: float = 0.12) -> np.ndarray:
    groups: dict[float, list[int]] = {}
    for index, value in enumerate(values):
        groups.setdefault(float(value), []).append(index)

    offsets = np.zeros(len(values), dtype=float)
    for indices in groups.values():
        if len(indices) < 2:
            continue
        half_span = min(max_half_span, 0.024 * (len(indices) - 1))
        offsets[indices] = np.linspace(-half_span, half_span, len(indices))
    return offsets


def render_figure(
    data: PairData,
    result: AnalysisResult,
    labels: PlotLabels | None = None,
) -> dict[str, bytes]:
    if labels is None:
        labels = default_labels()

    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
            "font.size": 8.0,
            "axes.labelsize": 8.5,
            "axes.titlesize": 9.0,
            "xtick.labelsize": 8.0,
            "ytick.labelsize": 8.0,
            "axes.edgecolor": AXIS_COLOR,
            "axes.labelcolor": TEXT_COLOR,
            "text.color": TEXT_COLOR,
            "xtick.color": AXIS_COLOR,
            "ytick.color": AXIS_COLOR,
            "axes.linewidth": 0.8,
            "xtick.major.width": 0.8,
            "ytick.major.width": 0.8,
            "xtick.major.size": 2.8,
            "ytick.major.size": 2.8,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "axes.unicode_minus": False,
            "text.parse_math": False,
        }
    )

    figure, (pairs_axis, effect_axis) = plt.subplots(
        1,
        2,
        figsize=(FIGURE_WIDTH_MM / 25.4, FIGURE_HEIGHT_MM / 25.4),
        dpi=DPI,
        gridspec_kw={"width_ratios": [1.12, 1.0]},
    )
    figure.patch.set_facecolor("white")
    figure.subplots_adjust(
        left=0.075,
        right=0.98,
        top=0.90,
        bottom=0.255,
        wspace=0.28,
    )

    try:
        before_offsets = equal_value_offsets(data.before)
        after_offsets = equal_value_offsets(data.after)
        pair_segments = [
            [
                (float(before_offsets[index]), float(data.before[index])),
                (1.0 + float(after_offsets[index]), float(data.after[index])),
            ]
            for index in range(result.n_pairs)
        ]
        pairs_axis.add_collection(
            LineCollection(
                pair_segments,
                colors=LINE_COLOR,
                linewidths=0.65,
                alpha=0.48,
                zorder=1,
            )
        )
        pairs_axis.scatter(
            before_offsets,
            data.before,
            s=24,
            marker="o",
            facecolors=BEFORE_COLOR,
            edgecolors="white",
            linewidths=0.45,
            zorder=3,
        )
        pairs_axis.scatter(
            1.0 + after_offsets,
            data.after,
            s=24,
            marker="o",
            facecolors=AFTER_COLOR,
            edgecolors="white",
            linewidths=0.45,
            zorder=3,
        )

        combined_values = np.concatenate((data.before, data.after))
        combined_span = float(np.ptp(combined_values))
        if not math.isfinite(combined_span) or combined_span <= 0.0:
            raise ValueError("Cannot draw paired trajectories because their combined range is zero.")
        combined_scale = max(1.0, float(np.max(np.abs(combined_values))))
        combined_padding = max(
            combined_span * 0.08,
            np.finfo(float).eps * combined_scale,
        )

        pairs_axis.set_xlim(-0.28, 1.28)
        pairs_axis.set_ylim(
            float(np.min(combined_values)) - combined_padding,
            float(np.max(combined_values)) + combined_padding,
        )
        pairs_axis.set_xticks(
            [0.0, 1.0],
            [labels.plot_first, labels.plot_second],
        )
        pairs_axis.set_ylabel("Measured value")
        pairs_axis.set_title(
            "A  Within-ID paired observations",
            loc="left",
            fontsize=9.0,
            fontweight="bold",
            pad=6.0,
        )
        pairs_axis.set_axisbelow(True)
        pairs_axis.grid(axis="y", color=GRID_COLOR, linewidth=0.45)
        pairs_axis.spines["top"].set_visible(False)
        pairs_axis.spines["right"].set_visible(False)

        effect_axis.set_axisbelow(True)
        effect_axis.grid(axis="y", color=GRID_COLOR, linewidth=0.45)
        effect_axis.axhline(0.0, color=ZERO_COLOR, linestyle="--", linewidth=0.85, zorder=1)
        effect_axis.errorbar(
            [1.0],
            [result.mean_difference],
            yerr=[
                [result.mean_difference - result.ci_lower],
                [result.ci_upper - result.mean_difference],
            ],
            fmt="D",
            color=EFFECT_COLOR,
            ecolor=EFFECT_COLOR,
            elinewidth=1.45,
            capsize=4.0,
            capthick=1.45,
            markersize=6.2,
            markerfacecolor=EFFECT_COLOR,
            markeredgecolor="white",
            markeredgewidth=0.65,
            zorder=4,
        )

        effect_values = np.asarray(
            [0.0, result.mean_difference, result.ci_lower, result.ci_upper],
            dtype=float,
        )
        effect_span = float(np.ptp(effect_values))
        if not math.isfinite(effect_span) or effect_span <= 0.0:
            raise ValueError("Cannot draw the mean difference because its interval has zero range.")
        effect_scale = max(1.0, float(np.max(np.abs(effect_values))))
        effect_padding = max(
            effect_span * 0.14,
            np.finfo(float).eps * effect_scale,
        )
        effect_axis.set_xlim(0.55, 1.45)
        effect_axis.set_ylim(
            float(np.min(effect_values)) - effect_padding,
            float(np.max(effect_values)) + effect_padding,
        )
        effect_axis.set_xticks([1.0], [labels.plot_difference_definition])
        effect_axis.set_ylabel(
            f"Difference ({labels.plot_difference_definition})"
        )
        effect_axis.set_title(
            "B  Mean paired difference",
            loc="left",
            fontsize=9.0,
            fontweight="bold",
            pad=6.0,
        )
        effect_axis.spines["top"].set_visible(False)
        effect_axis.spines["right"].set_visible(False)

        mean_label = format_number(result.mean_difference, 4)
        lower_label = format_number(result.ci_lower, 4)
        upper_label = format_number(result.ci_upper, 4)
        t_label = format_number(result.t_statistic, 3)
        p_label = format_p_value(result.p_value)

        figure.text(
            0.012,
            0.150,
            f"n = {result.n_pairs} pairs; lines connect the same ID; "
            f"difference = {labels.plot_difference_definition}.",
            ha="left",
            va="bottom",
            fontsize=7.2,
            color=AXIS_COLOR,
        )
        figure.text(
            0.012,
            0.099,
            f"Mean difference = {mean_label} "
            f"(95% t CI {lower_label} to {upper_label}).",
            ha="left",
            va="bottom",
            fontsize=7.2,
            color=TEXT_COLOR,
        )
        figure.text(
            0.012,
            0.048,
            f"Paired t-test: t({result.degrees_of_freedom}) = {t_label}, {p_label}.",
            ha="left",
            va="bottom",
            fontsize=7.2,
            color=TEXT_COLOR,
        )

        rendered: dict[str, bytes] = {}
        for extension, options in (
            ("png", {"format": "png", "dpi": DPI}),
            ("pdf", {"format": "pdf"}),
            ("svg", {"format": "svg"}),
        ):
            buffer = io.BytesIO()
            figure.savefig(
                buffer,
                facecolor="white",
                transparent=False,
                **options,
            )
            rendered[extension] = buffer.getvalue()
        return rendered
    finally:
        plt.close(figure)


def build_difference_csv(data: PairData) -> bytes:
    buffer = io.StringIO(newline="")
    writer = csv.writer(buffer, lineterminator="\n")
    writer.writerow(["id", "before", "after", "difference"])
    for identifier, before_value, after_value in zip(data.ids, data.before, data.after):
        writer.writerow(
            [
                identifier,
                repr(float(before_value)),
                repr(float(after_value)),
                repr(float(after_value - before_value)),
            ]
        )
    return buffer.getvalue().encode("utf-8")


def build_stats_json(
    input_path: Path,
    data: PairData,
    result: AnalysisResult,
    labels: PlotLabels | None = None,
) -> bytes:
    if labels is None:
        labels = default_labels()

    payload = {
        "n": result.n_pairs,
        "mean_before": result.mean_before,
        "mean_after": result.mean_after,
        "mean_difference": result.mean_difference,
        "sd_difference": result.sd_difference,
        "se_difference": result.se_difference,
        "ci_level": CI_LEVEL,
        "ci_lower": result.ci_lower,
        "ci_upper": result.ci_upper,
        "t_statistic": result.t_statistic,
        "df": result.degrees_of_freedom,
        "p_value": result.p_value,
        "alternative": "two-sided",
        "test": "paired t-test",
        "difference_definition": labels.difference_definition,
        "first_label": labels.first,
        "second_label": labels.second,
        "plot_first_label": labels.plot_first,
        "plot_second_label": labels.plot_second,
        "plot_difference_definition": labels.plot_difference_definition,
        "input_file": input_path.name,
        "input_sha256": data.input_sha256,
        "numpy_version": np.__version__,
        "scipy_version": scipy.__version__,
        "matplotlib_version": matplotlib.__version__,
        "outputs": OUTPUT_NAMES,
    }
    return (
        json.dumps(payload, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
    ).encode("utf-8")


def write_outputs_no_overwrite(
    outdir: Path,
    outputs: list[tuple[str, bytes]],
) -> list[Path]:
    if outdir.exists() and not outdir.is_dir():
        raise OSError(f"Output path exists and is not a directory: {outdir}")

    target_paths = [outdir / name for name, _ in outputs]
    existing = [
        path.name
        for path in target_paths
        if path.exists() or path.is_symlink()
    ]
    if existing:
        raise FileExistsError(
            "Refusing to overwrite existing output(s): " + ", ".join(existing)
        )

    outdir.mkdir(parents=True, exist_ok=True)
    created_paths: list[Path] = []
    try:
        for target_path, (_, content) in zip(target_paths, outputs):
            with target_path.open("xb") as handle:
                created_paths.append(target_path)
                handle.write(content)
    except FileExistsError as exc:
        for created_path in reversed(created_paths):
            try:
                created_path.unlink()
            except OSError:
                pass
        raise FileExistsError(
            f"Refusing to overwrite existing output: {exc.filename or target_path}"
        ) from exc
    except Exception:
        for created_path in reversed(created_paths):
            try:
                created_path.unlink()
            except OSError:
                pass
        raise
    return target_paths


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("input_csv", help="CSV file with columns id,before,after")
    parser.add_argument("outdir", help="Output directory; existing outputs are never overwritten")
    parser.add_argument(
        "--labels",
        nargs=2,
        metavar=("FIRST", "SECOND"),
        help=(
            "Labels for the first and second input columns. "
            "Non-ASCII labels are drawn as A and B so PNG/PDF fonts remain "
            "portable; full labels are recorded in stats.json."
        ),
    )
    args = parser.parse_args(argv)

    try:
        if not args.input_csv.strip():
            raise ValueError("Input CSV path must not be empty.")
        if not args.outdir.strip():
            raise ValueError("Output directory path must not be empty.")

        input_path = Path(args.input_csv)
        outdir = Path(args.outdir)
        labels = resolve_labels(args.labels)
        data = read_pairs(input_path)
        result = analyze_pairs(data)
        rendered = render_figure(data, result, labels)
        differences_csv = build_difference_csv(data)
        stats_json = build_stats_json(input_path, data, result, labels)
        outputs = [
            (OUTPUT_NAMES["png"], rendered["png"]),
            (OUTPUT_NAMES["pdf"], rendered["pdf"]),
            (OUTPUT_NAMES["svg"], rendered["svg"]),
            (OUTPUT_NAMES["differences"], differences_csv),
            (OUTPUT_NAMES["stats"], stats_json),
        ]
        written_paths = write_outputs_no_overwrite(outdir, outputs)
    except (OSError, ValueError, UnicodeError, csv.Error) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2

    print(
        f"n = {result.n_pairs} pairs; mean difference = "
        f"{format_number(result.mean_difference, 6)} "
        f"(95% t CI {format_number(result.ci_lower, 6)} to "
        f"{format_number(result.ci_upper, 6)})"
    )
    print(
        f"Paired t-test: t({result.degrees_of_freedom}) = "
        f"{format_number(result.t_statistic, 6)}, "
        f"{format_p_value(result.p_value)}"
    )
    print("Outputs:")
    for written_path in written_paths:
        print(f"  {written_path.resolve()}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
