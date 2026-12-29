"""External binary-prediction audit with a publication-ready figure.

Input CSV columns:
    outcome,probability

Outputs in the requested directory:
    figure.png
    figure.pdf
    figure.svg
    results.json
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np


BOOTSTRAP_REPLICATES = 500
BOOTSTRAP_SEED = 42
CI_PERCENTILES = (2.5, 97.5)
FIGURE_WIDTH_MM = 183.0
FIGURE_HEIGHT_MM = 86.0
FIGURE_DPI = 300

REQUIRED_COLUMNS = ("outcome", "probability")
BIN_CUTS = np.arange(1, 10, dtype=float) / 10.0
BIN_LABELS = tuple(
    f"{index / 10.0:.1f}-{(index + 1) / 10.0:.1f}" for index in range(10)
)
THRESHOLDS = np.arange(1, 100, dtype=float) / 100.0

MODEL_COLOR = "#0072B2"
OBSERVED_COLOR = "#D55E00"
REFERENCE_COLOR = "#4B5563"
TREAT_NONE_COLOR = "#9CA3AF"
GRID_COLOR = "#E5E7EB"
AXIS_COLOR = "#374151"
INK_COLOR = "#111827"


def _clean_float(value: float) -> float:
    number = float(value)
    if not math.isfinite(number):
        raise ValueError("计算结果不是有限数值")
    return 0.0 if number == 0.0 else number


def _validate_integer(value: int, name: str, minimum: int) -> int:
    if (
        isinstance(value, (bool, np.bool_))
        or not isinstance(value, (int, np.integer))
        or int(value) < minimum
    ):
        qualifier = "正" if minimum == 1 else "非负"
        raise ValueError(f"{name} 必须为{qualifier}整数")
    return int(value)


def _as_vector(value, name: str) -> np.ndarray:
    if isinstance(value, (str, bytes)):
        raise ValueError(f"{name} 必须是一维数值向量")
    try:
        array = np.asarray(value)
    except (TypeError, ValueError, OverflowError):
        raise ValueError(f"{name} 必须是一维数值向量") from None
    if array.ndim != 1 or array.size == 0:
        raise ValueError(f"{name} 必须是非空一维数值向量")
    if array.dtype.kind not in ("i", "u", "f"):
        raise ValueError(f"{name} 必须是实数数值向量")
    return array.astype(np.float64, copy=False)


def _validated_arrays(outcome, probability) -> tuple[np.ndarray, np.ndarray]:
    outcome_values = _as_vector(outcome, "outcome")
    probability_values = _as_vector(probability, "probability")
    if outcome_values.size != probability_values.size:
        raise ValueError("outcome 与 probability 的长度必须一致")
    if not np.isfinite(outcome_values).all():
        raise ValueError("outcome 只能包含有限的 0 或 1")
    if not np.all((outcome_values == 0.0) | (outcome_values == 1.0)):
        raise ValueError("outcome 只能包含 0 或 1")
    if not np.isfinite(probability_values).all():
        raise ValueError("probability 只能包含有限数值")
    if np.any((probability_values < 0.0) | (probability_values > 1.0)):
        raise ValueError("probability 必须位于 [0, 1]")
    if not np.any(outcome_values == 0.0) or not np.any(outcome_values == 1.0):
        raise ValueError("outcome 必须同时包含 0 和 1 两类")
    return outcome_values, probability_values


def _parse_binary_outcome(text: str, row_number: int) -> int:
    candidate = text.strip()
    if not candidate or "_" in candidate:
        raise ValueError(f"行 {row_number} 的 outcome 必须为 0 或 1")
    try:
        number = float(candidate)
    except (TypeError, ValueError, OverflowError):
        raise ValueError(f"行 {row_number} 的 outcome 必须为 0 或 1") from None
    if not math.isfinite(number) or number not in (0.0, 1.0):
        raise ValueError(f"行 {row_number} 的 outcome 必须为 0 或 1")
    return int(number)


def _parse_probability(text: str, row_number: int) -> float:
    candidate = text.strip()
    if not candidate or "_" in candidate:
        raise ValueError(f"行 {row_number} 的 probability 不是有效概率")
    try:
        number = float(candidate)
    except (TypeError, ValueError, OverflowError):
        raise ValueError(f"行 {row_number} 的 probability 不是有效概率") from None
    if not math.isfinite(number) or not 0.0 <= number <= 1.0:
        raise ValueError(
            f"行 {row_number} 的 probability 必须是 [0, 1] 内的有限数值"
        )
    return float(number)


def load_csv(source: Path) -> tuple[np.ndarray, np.ndarray, str]:
    """Read and validate an external-validation CSV."""
    path = Path(source)
    if not path.is_file():
        raise ValueError(f"输入文件不存在：{path}")
    try:
        raw = path.read_bytes()
    except OSError as exc:
        raise ValueError(f"无法读取输入文件：{path}") from exc
    try:
        text = raw.decode("utf-8-sig")
    except UnicodeDecodeError as exc:
        raise ValueError("输入 CSV 必须为 UTF-8 编码") from exc

    reader = csv.reader(io.StringIO(text, newline=""))
    try:
        header = next(reader)
    except StopIteration:
        raise ValueError("输入 CSV 为空") from None
    names = [name.strip() for name in header]
    indices = {}
    for required in REQUIRED_COLUMNS:
        matches = [index for index, name in enumerate(names) if name == required]
        if len(matches) != 1:
            raise ValueError(
                f"输入 CSV 必须恰好包含一个 {required} 列"
            )
        indices[required] = matches[0]

    outcomes: list[int] = []
    probabilities: list[float] = []
    for row_number, row in enumerate(reader, start=2):
        if len(row) != len(names):
            raise ValueError(f"行 {row_number} 的列数与表头不符")
        outcomes.append(
            _parse_binary_outcome(row[indices["outcome"]], row_number)
        )
        probabilities.append(
            _parse_probability(row[indices["probability"]], row_number)
        )
    if not outcomes:
        raise ValueError("输入 CSV 没有数据行")

    return (
        np.asarray(outcomes, dtype=np.float64),
        np.asarray(probabilities, dtype=np.float64),
        hashlib.sha256(raw).hexdigest(),
    )


def _net_benefit_curve(
    outcome: np.ndarray, probability: np.ndarray, thresholds: np.ndarray
) -> np.ndarray:
    order = np.argsort(probability, kind="mergesort")
    sorted_probability = probability[order]
    sorted_outcome = outcome[order]
    cumulative_events = np.concatenate(
        ([0.0], np.cumsum(sorted_outcome, dtype=np.float64))
    )
    total_events = cumulative_events[-1]
    selected_start = np.searchsorted(
        sorted_probability, thresholds, side="left"
    )
    selected_count = outcome.size - selected_start
    true_positive = total_events - cumulative_events[selected_start]
    false_positive = selected_count - true_positive
    odds = thresholds / (1.0 - thresholds)
    return true_positive / outcome.size - false_positive / outcome.size * odds


def _bootstrap_distributions(
    outcome: np.ndarray,
    probability: np.ndarray,
    replicates: int,
    seed: int,
    thresholds: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    rng = np.random.default_rng(seed)
    negative = np.flatnonzero(outcome == 0.0)
    positive = np.flatnonzero(outcome == 1.0)
    brier_draws = np.empty(replicates, dtype=np.float64)
    calibration_rates = np.full((replicates, 10), np.nan, dtype=np.float64)
    decision_draws = np.empty(
        (replicates, thresholds.size), dtype=np.float64
    )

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

        brier_draws[replicate] = np.mean(
            (sampled_probability - sampled_outcome) ** 2
        )
        bin_ids = np.digitize(
            sampled_probability, BIN_CUTS, right=False
        )
        counts = np.bincount(bin_ids, minlength=10)
        event_counts = np.bincount(
            bin_ids, weights=sampled_outcome, minlength=10
        )
        nonempty = counts > 0
        calibration_rates[replicate, nonempty] = (
            event_counts[nonempty] / counts[nonempty]
        )
        decision_draws[replicate] = _net_benefit_curve(
            sampled_outcome, sampled_probability, thresholds
        )

    return brier_draws, calibration_rates, decision_draws


def evaluate(
    outcome,
    probability,
    reps: int = BOOTSTRAP_REPLICATES,
    seed: int = BOOTSTRAP_SEED,
) -> dict:
    """Evaluate fixed binary predictions with stratified percentile bootstrap CIs."""
    outcome_values, probability_values = _validated_arrays(
        outcome, probability
    )
    replicates = _validate_integer(reps, "reps", 1)
    random_seed = _validate_integer(seed, "seed", 0)
    thresholds = THRESHOLDS.copy()

    brier_draws, calibration_rates, decision_draws = (
        _bootstrap_distributions(
            outcome_values,
            probability_values,
            replicates,
            random_seed,
            thresholds,
        )
    )

    brier_estimate = float(
        np.mean((probability_values - outcome_values) ** 2)
    )
    brier_lower, brier_upper = np.percentile(
        brier_draws, CI_PERCENTILES
    )

    bin_ids = np.digitize(
        probability_values, BIN_CUTS, right=False
    )
    calibration = []
    for index, label in enumerate(BIN_LABELS):
        mask = bin_ids == index
        count = int(np.count_nonzero(mask))
        if count == 0:
            continue
        event_count = int(np.sum(outcome_values[mask]))
        observed_rate = event_count / count
        replicate_rates = calibration_rates[:, index]
        replicate_rates = replicate_rates[np.isfinite(replicate_rates)]
        if replicate_rates.size:
            lower, upper = np.percentile(
                replicate_rates, CI_PERCENTILES
            )
        else:
            lower = upper = observed_rate
        calibration.append(
            {
                "bin": label,
                "lower_bound": _clean_float(index / 10.0),
                "upper_bound": _clean_float((index + 1) / 10.0),
                "n": count,
                "events": event_count,
                "mean_probability": _clean_float(
                    np.mean(probability_values[mask])
                ),
                "observed_event_rate": _clean_float(observed_rate),
                "lower95": _clean_float(min(1.0, max(0.0, lower))),
                "upper95": _clean_float(min(1.0, max(0.0, upper))),
            }
        )

    prevalence = float(np.mean(outcome_values))
    model_net_benefit = _net_benefit_curve(
        outcome_values, probability_values, thresholds
    )
    decision_lower, decision_upper = np.percentile(
        decision_draws, CI_PERCENTILES, axis=0
    )
    odds = thresholds / (1.0 - thresholds)
    treat_all = prevalence - (1.0 - prevalence) * odds
    decision_curve = [
        {
            "threshold": _clean_float(threshold),
            "model_net_benefit": _clean_float(model),
            "model_lower95": _clean_float(lower),
            "model_upper95": _clean_float(upper),
            "treat_all": _clean_float(reference),
            "treat_none": 0.0,
        }
        for threshold, model, lower, upper, reference in zip(
            thresholds,
            model_net_benefit,
            decision_lower,
            decision_upper,
            treat_all,
        )
    ]

    events = int(np.sum(outcome_values))
    return {
        "summary": {
            "n": int(outcome_values.size),
            "events": events,
            "non_events": int(outcome_values.size - events),
            "prevalence": _clean_float(prevalence),
        },
        "bootstrap": {
            "replicates": replicates,
            "seed": random_seed,
            "strata": "outcome",
            "interval": "percentile 95%",
        },
        "brier": {
            "estimate": _clean_float(brier_estimate),
            "lower95": _clean_float(brier_lower),
            "upper95": _clean_float(brier_upper),
        },
        "calibration": calibration,
        "decision_curve": decision_curve,
    }


def _style_axis(ax, *, grid_axis: str | None = "y") -> None:
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(AXIS_COLOR)
    ax.spines[["left", "bottom"]].set_linewidth(0.7)
    ax.tick_params(
        axis="both",
        which="major",
        labelsize=7,
        width=0.7,
        length=3,
        color=AXIS_COLOR,
        labelcolor=INK_COLOR,
    )
    ax.set_axisbelow(True)
    if grid_axis:
        ax.grid(
            axis=grid_axis,
            color=GRID_COLOR,
            linewidth=0.55,
            linestyle="-",
        )


def _draw_interval(
    ax,
    x: float,
    lower: float,
    upper: float,
    *,
    color: str,
    cap_half_width: float = 0.012,
    line_width: float = 1.15,
) -> None:
    ax.vlines(
        x,
        lower,
        upper,
        color=color,
        linewidth=line_width,
        zorder=2,
    )
    ax.hlines(
        [lower, upper],
        x - cap_half_width,
        x + cap_half_width,
        color=color,
        linewidth=line_width,
        zorder=2,
    )


def plot(result: dict, out: Path) -> None:
    """Render the saved audit estimates as PNG, PDF, and SVG."""
    out = Path(out)
    summary = result["summary"]
    brier = result["brier"]
    calibration = result["calibration"]
    curve = result["decision_curve"]
    bootstrap = result["bootstrap"]

    style = {
        "font.family": "DejaVu Sans",
        "font.size": 7.5,
        "axes.titlesize": 8.5,
        "axes.labelsize": 7.5,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "axes.unicode_minus": False,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    }

    with plt.rc_context(style):
        fig = plt.figure(
            figsize=(
                FIGURE_WIDTH_MM / 25.4,
                FIGURE_HEIGHT_MM / 25.4,
            ),
            layout="constrained",
            facecolor="white",
        )
        grid = fig.add_gridspec(1, 3, width_ratios=(1.08, 0.86, 1.28))
        ax_calibration = fig.add_subplot(grid[0, 0])
        ax_brier = fig.add_subplot(grid[0, 1])
        ax_decision = fig.add_subplot(grid[0, 2])

        try:
            _style_axis(ax_calibration, grid_axis="both")
            ax_calibration.plot(
                [0.0, 1.0],
                [0.0, 1.0],
                linestyle=(0, (4, 3)),
                linewidth=0.9,
                color="#6B7280",
                zorder=1,
            )
            for row in calibration:
                x_value = row["mean_probability"]
                observed = row["observed_event_rate"]
                lower = row["lower95"]
                upper = row["upper95"]
                _draw_interval(
                    ax_calibration,
                    x_value,
                    lower,
                    upper,
                    color=OBSERVED_COLOR,
                )
                ax_calibration.scatter(
                    [x_value],
                    [observed],
                    s=23,
                    facecolor=OBSERVED_COLOR,
                    edgecolor="white",
                    linewidth=0.55,
                    zorder=4,
                )
            ax_calibration.set_xlim(-0.02, 1.02)
            ax_calibration.set_ylim(-0.02, 1.02)
            ax_calibration.set_aspect("equal", adjustable="box")
            ax_calibration.set_xticks(np.linspace(0.0, 1.0, 6))
            ax_calibration.set_yticks(np.linspace(0.0, 1.0, 6))
            ax_calibration.set_xlabel("Mean predicted probability")
            ax_calibration.set_ylabel("Observed event proportion")
            ax_calibration.set_title(
                "A  Calibration",
                loc="left",
                fontweight="bold",
                pad=7,
            )
            ax_calibration.text(
                0.02,
                0.98,
                (
                    f"n = {summary['n']}\n"
                    f"events = {summary['events']}"
                ),
                transform=ax_calibration.transAxes,
                ha="left",
                va="top",
                fontsize=6.7,
                color=AXIS_COLOR,
            )

            _style_axis(ax_brier, grid_axis="x")
            ax_brier.spines[["left", "top", "right"]].set_visible(False)
            ax_brier.tick_params(
                axis="y", left=False, labelleft=False
            )
            estimate = brier["estimate"]
            lower = brier["lower95"]
            upper = brier["upper95"]
            upper_limit = min(
                1.0, max(0.25, upper * 1.25 + 0.05)
            )
            ax_brier.hlines(
                0.44,
                lower,
                upper,
                color=MODEL_COLOR,
                linewidth=2.0,
                zorder=2,
            )
            ax_brier.vlines(
                [lower, upper],
                0.36,
                0.52,
                color=MODEL_COLOR,
                linewidth=1.15,
                zorder=2,
            )
            ax_brier.scatter(
                [estimate],
                [0.44],
                s=48,
                facecolor=MODEL_COLOR,
                edgecolor="white",
                linewidth=0.7,
                zorder=4,
            )
            ax_brier.text(
                0.5,
                0.75,
                (
                    f"{estimate:.3f}\n"
                    f"95% CI {lower:.3f}-{upper:.3f}\n"
                    f"B = {bootstrap['replicates']}"
                ),
                transform=ax_brier.transAxes,
                ha="center",
                va="center",
                fontsize=7,
                color=INK_COLOR,
                linespacing=1.35,
            )
            ax_brier.set_xlim(0.0, upper_limit)
            ax_brier.set_ylim(0.0, 1.0)
            ax_brier.set_xlabel("Brier score (lower is better)")
            ax_brier.set_title(
                "B  Brier score",
                loc="left",
                fontweight="bold",
                pad=7,
            )

            _style_axis(ax_decision, grid_axis="both")
            thresholds = np.asarray(
                [row["threshold"] for row in curve], dtype=float
            )
            model = np.asarray(
                [row["model_net_benefit"] for row in curve], dtype=float
            )
            lower_band = np.asarray(
                [row["model_lower95"] for row in curve], dtype=float
            )
            upper_band = np.asarray(
                [row["model_upper95"] for row in curve], dtype=float
            )
            treat_all = np.asarray(
                [row["treat_all"] for row in curve], dtype=float
            )
            ax_decision.fill_between(
                thresholds,
                lower_band,
                upper_band,
                color=MODEL_COLOR,
                alpha=0.16,
                linewidth=0.0,
                zorder=1,
            )
            ax_decision.plot(
                thresholds,
                treat_all,
                color=REFERENCE_COLOR,
                linestyle=(0, (5, 2)),
                linewidth=0.95,
                label="Treat all",
                zorder=2,
            )
            ax_decision.axhline(
                0.0,
                color=TREAT_NONE_COLOR,
                linestyle=(0, (1.5, 2.5)),
                linewidth=0.95,
                label="Treat none",
                zorder=2,
            )
            ax_decision.plot(
                thresholds,
                model,
                color=MODEL_COLOR,
                linewidth=1.6,
                label="Model",
                zorder=3,
            )
            y_upper = max(0.08, summary["prevalence"] * 1.18)
            ax_decision.set_xlim(0.0, 1.0)
            ax_decision.set_ylim(-0.05, y_upper)
            ax_decision.set_xticks(np.linspace(0.0, 1.0, 6))
            ax_decision.set_xlabel("Threshold probability")
            ax_decision.set_ylabel("Net benefit")
            ax_decision.set_title(
                "C  Decision curve",
                loc="left",
                fontweight="bold",
                pad=7,
            )
            ax_decision.legend(
                loc="upper right",
                frameon=False,
                fontsize=6.6,
                handlelength=2.0,
                borderaxespad=0.25,
            )

            fig.supxlabel(
                (
                    "Calibration intervals and decision-curve bands: "
                    f"outcome-stratified percentile bootstrap 95% CI "
                    f"(B = {bootstrap['replicates']}, "
                    f"seed = {bootstrap['seed']})"
                ),
                fontsize=6.2,
                color=AXIS_COLOR,
            )
            fig.savefig(out / "figure.png", dpi=FIGURE_DPI)
            fig.savefig(out / "figure.pdf")
            fig.savefig(out / "figure.svg")
        finally:
            plt.close(fig)


def run(source: Path, out: Path) -> dict:
    """Run an external prediction audit and write figure files and results."""
    source_path = Path(source)
    output_directory = Path(out)
    outcome, probability, digest = load_csv(source_path)
    statistics = evaluate(outcome, probability)

    result = {
        "schema": "prediction-audit/1.0",
        "input": {
            "file": source_path.name,
            "sha256": digest,
        },
        **statistics,
        "methods": {
            "probability_role": "fixed externally supplied predictions",
            "brier": "mean squared error of supplied probabilities",
            "calibration": (
                "equal-width deciles [0,0.1) through [0.9,1], "
                "non-empty bins only"
            ),
            "decision_curve": (
                "net benefit at thresholds 0.01-0.99 in 0.01 steps"
            ),
            "refitting": "none; confidence intervals exclude model-development uncertainty",
        },
        "figure": {
            "width_mm": FIGURE_WIDTH_MM,
            "height_mm": FIGURE_HEIGHT_MM,
            "dpi": FIGURE_DPI,
            "pdf_fonttype": 42,
            "svg_fonttype": "none",
            "files": ["figure.png", "figure.pdf", "figure.svg"],
        },
        "outputs": {
            "results": "results.json",
        },
    }

    output_directory.mkdir(parents=True, exist_ok=True)
    plot(result, output_directory)
    (output_directory / "results.json").write_text(
        json.dumps(
            result,
            ensure_ascii=False,
            indent=2,
            allow_nan=False,
        )
        + "\n",
        encoding="utf-8",
    )
    return result


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Audit fixed binary predictions on an external validation set."
        )
    )
    parser.add_argument("source", type=Path, help="CSV with outcome,probability")
    parser.add_argument("out", type=Path, help="Output directory")
    args = parser.parse_args(argv)
    result = run(args.source, args.out)
    print(
        json.dumps(
            {
                "output": str(args.out),
                "brier": result["brier"],
                "files": [
                    *result["figure"]["files"],
                    result["outputs"]["results"],
                ],
            },
            ensure_ascii=False,
            allow_nan=False,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
