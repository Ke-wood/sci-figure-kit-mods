#!/usr/bin/env python
"""Independent binomial concentration-response logistic curve and LC50.

Usage:
  python tox_response.py dose.csv results

Input columns:
  dose,affected,total

The fitted model is logit(p) = intercept + slope * ln(dose). The program writes
figure.png, figure.pdf, figure.svg, results.json, lc50.csv, observed.csv, and
curve.csv to the output directory.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter
import numpy as np
from scipy.special import expit
from scipy.stats import norm


Z95 = float(norm.ppf(0.975))
REQUIRED_COLUMNS = {"dose", "affected", "total"}
INTERVAL_METHOD = "95% log-Wald CI via delta method from the binomial GLM covariance"


def _wilson(affected: int, total: int) -> tuple[float, float, float]:
    proportion = affected / total
    z2 = Z95 * Z95
    denominator = 1.0 + z2 / total
    center = (proportion + z2 / (2.0 * total)) / denominator
    half_width = (
        Z95
        * math.sqrt(proportion * (1.0 - proportion) / total + z2 / (4.0 * total * total))
        / denominator
    )
    return (
        proportion,
        max(0.0, center - half_width),
        min(1.0, center + half_width),
    )


def _read_source(source: Path) -> tuple[bytes, np.ndarray, np.ndarray, np.ndarray]:
    raw = source.read_bytes()
    try:
        text = raw.decode("utf-8-sig")
    except UnicodeDecodeError as exc:
        raise ValueError("Input CSV must be UTF-8 encoded") from exc

    reader = csv.reader(io.StringIO(text), strict=True)
    try:
        header = next(reader)
    except StopIteration as exc:
        raise ValueError("Input CSV is empty") from exc
    names = [name.strip() for name in header]
    if len(names) != 3 or len(set(names)) != 3 or set(names) != REQUIRED_COLUMNS:
        raise ValueError("CSV header must contain exactly dose,affected,total")
    positions = {name: names.index(name) for name in REQUIRED_COLUMNS}

    doses: list[float] = []
    affected_values: list[int] = []
    total_values: list[int] = []
    for line_number, row in enumerate(reader, start=2):
        if len(row) != 3:
            raise ValueError(f"CSV row {line_number} must contain exactly three values")
        try:
            dose = float(row[positions["dose"]])
            affected_number = float(row[positions["affected"]])
            total_number = float(row[positions["total"]])
        except ValueError as exc:
            raise ValueError(f"CSV row {line_number} contains a non-numeric value") from exc

        if not all(math.isfinite(value) for value in (dose, affected_number, total_number)):
            raise ValueError(f"CSV row {line_number} contains a non-finite value")
        if dose <= 0.0:
            raise ValueError(f"CSV row {line_number} dose must be positive")
        if not math.isclose(affected_number, round(affected_number), rel_tol=0.0, abs_tol=1e-9):
            raise ValueError(f"CSV row {line_number} affected must be an integer")
        if not math.isclose(total_number, round(total_number), rel_tol=0.0, abs_tol=1e-9):
            raise ValueError(f"CSV row {line_number} total must be an integer")

        affected = int(round(affected_number))
        total = int(round(total_number))
        if total <= 0:
            raise ValueError(f"CSV row {line_number} total must be positive")
        if affected < 0 or affected > total:
            raise ValueError(f"CSV row {line_number} requires 0 <= affected <= total")

        doses.append(dose)
        affected_values.append(affected)
        total_values.append(total)

    if len(doses) < 2:
        raise ValueError("At least two independent binomial observations are required")

    dose_array = np.asarray(doses, dtype=float)
    affected_array = np.asarray(affected_values, dtype=np.int64)
    total_array = np.asarray(total_values, dtype=np.int64)
    if np.unique(dose_array).size < 2:
        raise ValueError("At least two distinct positive doses are required")
    return raw, dose_array, affected_array, total_array


def _fit_binomial_logistic(
    dose: np.ndarray, affected: np.ndarray, total: np.ndarray
) -> tuple[float, float, np.ndarray, object]:
    log_dose = np.log(dose)
    event_log_dose = log_dose[affected > 0]
    non_event_log_dose = log_dose[affected < total]
    if event_log_dose.size == 0 or non_event_log_dose.size == 0:
        raise ValueError("Input must contain both affected and unaffected observations")
    if float(np.max(non_event_log_dose)) <= float(np.min(event_log_dose)):
        raise ValueError("Complete or quasi-complete separation prevents a finite logistic fit")
    if float(np.max(event_log_dose)) <= float(np.min(non_event_log_dose)):
        raise ValueError("Affected proportion decreases with dose; monotone increasing response is required")

    import statsmodels.api as sm
    from statsmodels.tools.sm_exceptions import (
        HessianInversionWarning,
        PerfectSeparationError,
        PerfectSeparationWarning,
    )

    center = float(np.mean(log_dose))
    design_centered = np.column_stack([np.ones(len(dose)), log_dose - center])
    binomial_response = np.column_stack([affected, total - affected])

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", PerfectSeparationWarning)
        warnings.simplefilter("ignore", RuntimeWarning)
        warnings.simplefilter("error", HessianInversionWarning)
        try:
            fit = sm.GLM(
                binomial_response,
                design_centered,
                family=sm.families.Binomial(),
            ).fit(scale=1.0, maxiter=200, tol=1e-12)
        except (
            PerfectSeparationError,
            PerfectSeparationWarning,
            HessianInversionWarning,
            np.linalg.LinAlgError,
            ValueError,
        ) as exc:
            raise ValueError("Binomial logistic model could not be estimated without separation") from exc

    if not bool(fit.converged):
        raise ValueError("Binomial logistic model did not converge")

    centered_intercept, slope = (float(value) for value in fit.params)
    covariance_centered = np.asarray(fit.cov_params(), dtype=float)
    if (
        not all(math.isfinite(value) for value in (centered_intercept, slope))
        or covariance_centered.shape != (2, 2)
        or not np.isfinite(covariance_centered).all()
    ):
        raise ValueError("Logistic model produced non-finite parameters or covariance")
    if slope <= 0.0:
        raise ValueError("Affected proportion must increase with dose")

    eigenvalues = np.linalg.eigvalsh((covariance_centered + covariance_centered.T) / 2.0)
    if float(np.min(eigenvalues)) <= 0.0:
        raise ValueError("Logistic model covariance is not positive definite")

    transform = np.array([[1.0, -center], [0.0, 1.0]], dtype=float)
    intercept = centered_intercept - slope * center
    covariance = transform @ covariance_centered @ transform.T
    return intercept, slope, covariance, fit


def _write_csv(path: Path, header: list[str], rows: list[list[object]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def _render_figure(
    path: Path,
    dose: np.ndarray,
    affected: np.ndarray,
    total: np.ndarray,
    observed: list[dict[str, object]],
    grid: np.ndarray,
    fitted: np.ndarray,
    lower: np.ndarray,
    upper: np.ndarray,
    lc50: float,
    lc50_lower: float,
    lc50_upper: float,
) -> None:
    curve_color = "#116E6E"
    observed_color = "#1B4965"
    lc50_color = "#C8553D"
    grid_color = "#E3E8EC"

    rc = {
        "font.size": 8.5,
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
        "axes.titlesize": 10.5,
        "axes.labelsize": 8.5,
        "legend.fontsize": 7.3,
        "xtick.labelsize": 7.5,
        "ytick.labelsize": 7.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.unicode_minus": False,
        "text.parse_math": False,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
    }

    with plt.rc_context(rc):
        fig, ax = plt.subplots(figsize=(140.0 / 25.4, 100.0 / 25.4), layout="constrained")
        ax.set_axisbelow(True)
        ax.grid(which="major", axis="both", color=grid_color, linewidth=0.55)
        ax.set_xscale("log")
        ax.xaxis.set_major_locator(LogLocator(base=10.0, subs=(1.0, 2.0, 5.0), numticks=9))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda value, _position: f"{value:g}"))
        ax.xaxis.set_minor_formatter(NullFormatter())

        proportions = np.asarray([float(row["proportion"]) for row in observed])
        wilson_lower = np.asarray([float(row["wilson_lower95"]) for row in observed])
        wilson_upper = np.asarray([float(row["wilson_upper95"]) for row in observed])
        observed_artist = ax.errorbar(
            dose,
            proportions,
            yerr=np.vstack([proportions - wilson_lower, wilson_upper - proportions]),
            fmt="o",
            markersize=4.5,
            markerfacecolor=observed_color,
            markeredgecolor="white",
            markeredgewidth=0.45,
            ecolor=observed_color,
            elinewidth=0.9,
            capsize=2.0,
            capthick=0.9,
            alpha=0.9,
            label="Observed (Wilson 95% CI)",
            zorder=4,
        )
        band_artist = ax.fill_between(
            grid,
            lower,
            upper,
            color=curve_color,
            alpha=0.17,
            linewidth=0.0,
            label="95% pointwise band",
            zorder=2,
        )
        (curve_artist,) = ax.plot(
            grid,
            fitted,
            color=curve_color,
            linewidth=1.8,
            label="Binomial logistic fit",
            zorder=3,
        )
        ax.axhline(0.5, color="#7A8790", linewidth=0.75, linestyle=(0, (3, 2)), zorder=1)
        lc50_artist = ax.errorbar(
            [lc50],
            [0.5],
            xerr=[[lc50 - lc50_lower], [lc50_upper - lc50]],
            fmt="D",
            markersize=6.0,
            markerfacecolor=lc50_color,
            markeredgecolor="white",
            markeredgewidth=0.55,
            ecolor=lc50_color,
            elinewidth=1.3,
            capsize=3.0,
            capthick=1.1,
            label="LC50 (95% CI)",
            zorder=5,
        )

        plot_low = min(float(dose.min()), lc50_lower)
        plot_high = max(float(dose.max()), lc50_upper)
        ax.set_xlim(plot_low / 1.18, plot_high * 1.18)
        ax.set_ylim(-0.035, 1.035)
        ax.set_yticks(np.linspace(0.0, 1.0, 6))
        ax.set_xlabel("Concentration (log scale)")
        ax.set_ylabel("Affected proportion")
        ax.set_title("Binomial concentration–response", loc="left", fontweight="bold", pad=9.0)

        annotation = (
            f"LC50 = {lc50:.4g}\n"
            f"95% CI {lc50_lower:.4g}–{lc50_upper:.4g}\n"
            f"n = {int(total.sum())} across {int(dose.size)} observations"
        )
        ax.text(
            0.025,
            0.97,
            annotation,
            transform=ax.transAxes,
            ha="left",
            va="top",
            fontsize=7.6,
            color="#263845",
            linespacing=1.25,
            bbox={"boxstyle": "round,pad=0.35", "facecolor": "white", "edgecolor": "#D8E0E5", "alpha": 0.94},
            zorder=6,
        )
        ax.legend(
            handles=[observed_artist, curve_artist, band_artist, lc50_artist],
            loc="lower right",
            frameon=False,
            handlelength=2.2,
            borderaxespad=0.4,
        )
        fig.supxlabel(
            "Independent binomial likelihood · Wilson 95% intervals · "
            "LC50 95% log-Wald interval · pointwise fit band",
            x=0.012,
            ha="left",
            fontsize=6.9,
            color="#4B5A65",
        )

        try:
            for extension in ("png", "pdf", "svg"):
                fig.savefig(path / f"figure.{extension}", dpi=300)
        finally:
            plt.close(fig)


def run(source: Path, out: Path) -> dict[str, object]:
    """Fit the model, write publication artifacts, and return the numeric result."""
    source = Path(source)
    out = Path(out)
    raw, dose, affected, total = _read_source(source)
    intercept, slope, covariance, fit = _fit_binomial_logistic(dose, affected, total)

    log_lc50 = -intercept / slope
    gradient = np.array(
        [
            -1.0 / slope,
            intercept / (slope * slope),
        ],
        dtype=float,
    )
    variance_log_lc50 = float(gradient @ covariance @ gradient)
    if not math.isfinite(variance_log_lc50) or variance_log_lc50 <= 0.0:
        raise ValueError("LC50 uncertainty could not be estimated")
    standard_error_log_lc50 = math.sqrt(variance_log_lc50)
    lc50 = float(math.exp(log_lc50))
    lc50_lower = float(math.exp(log_lc50 - Z95 * standard_error_log_lc50))
    lc50_upper = float(math.exp(log_lc50 + Z95 * standard_error_log_lc50))
    if (
        not all(math.isfinite(value) for value in (lc50, lc50_lower, lc50_upper))
        or lc50_lower <= 0.0
        or lc50_lower > lc50
        or lc50 > lc50_upper
    ):
        raise ValueError("LC50 or its 95% interval is outside the representable positive range")

    observed: list[dict[str, object]] = []
    for dose_value, affected_value, total_value in zip(dose, affected, total):
        proportion, lower, upper = _wilson(int(affected_value), int(total_value))
        observed.append(
            {
                "dose": float(dose_value),
                "affected": int(affected_value),
                "total": int(total_value),
                "proportion": proportion,
                "wilson_lower95": lower,
                "wilson_upper95": upper,
            }
        )

    plot_low = min(float(dose.min()), lc50_lower)
    plot_high = max(float(dose.max()), lc50_upper)
    grid = np.geomspace(plot_low, plot_high, 241)
    grid_log_dose = np.log(grid)
    linear_predictor = intercept + slope * grid_log_dose
    fitted = expit(linear_predictor)
    design_grid = np.column_stack([np.ones(grid.size), grid_log_dose])
    variance_eta = np.einsum("ij,jk,ik->i", design_grid, covariance, design_grid)
    if not np.isfinite(variance_eta).all() or np.any(variance_eta < 0.0):
        raise ValueError("Curve uncertainty could not be estimated")
    standard_error_eta = np.sqrt(variance_eta)
    lower = expit(linear_predictor - Z95 * standard_error_eta)
    upper = expit(linear_predictor + Z95 * standard_error_eta)
    if not all(np.isfinite(values).all() for values in (fitted, lower, upper)):
        raise ValueError("Fitted curve contains non-finite values")

    out.mkdir(parents=True, exist_ok=True)
    _render_figure(
        out,
        dose,
        affected,
        total,
        observed,
        grid,
        fitted,
        lower,
        upper,
        lc50,
        lc50_lower,
        lc50_upper,
    )
    _write_csv(
        out / "lc50.csv",
        ["estimate", "lower95", "upper95", "interval"],
        [[lc50, lc50_lower, lc50_upper, INTERVAL_METHOD]],
    )
    _write_csv(
        out / "observed.csv",
        ["dose", "affected", "total", "proportion", "wilson_lower95", "wilson_upper95"],
        [
            [
                row["dose"],
                row["affected"],
                row["total"],
                row["proportion"],
                row["wilson_lower95"],
                row["wilson_upper95"],
            ]
            for row in observed
        ],
    )
    _write_csv(
        out / "curve.csv",
        ["dose", "fitted", "lower95", "upper95"],
        [
            [float(dose_value), float(fit_value), float(low_value), float(high_value)]
            for dose_value, fit_value, low_value, high_value in zip(grid, fitted, lower, upper)
        ],
    )

    results: dict[str, object] = {
        "schema": 1,
        "analysis": "independent binomial concentration-response logistic regression",
        "input": str(source.resolve()),
        "input_sha256": hashlib.sha256(raw).hexdigest(),
        "n_rows": int(dose.size),
        "n_distinct_doses": int(np.unique(dose).size),
        "affected": int(affected.sum()),
        "total": int(total.sum()),
        "model": "logit(p) = intercept + slope * ln(dose)",
        "intercept": intercept,
        "intercept_se": float(math.sqrt(covariance[0, 0])),
        "slope": slope,
        "slope_se": float(math.sqrt(covariance[1, 1])),
        "log_lc50": float(log_lc50),
        "log_lc50_se": float(standard_error_log_lc50),
        "lc50": lc50,
        "lc50_lower95": lc50_lower,
        "lc50_upper95": lc50_upper,
        "lc50_interval": INTERVAL_METHOD,
        "converged": bool(fit.converged),
        "log_likelihood": float(fit.llf),
        "deviance": float(fit.deviance),
        "aic": float(fit.aic),
        "curve_band": "95% pointwise Wald band on the probability scale",
        "wilson_interval": "Wilson score 95% interval without continuity correction",
        "observed": observed,
        "outputs": {
            "figure_png": str((out / "figure.png").resolve()),
            "figure_pdf": str((out / "figure.pdf").resolve()),
            "figure_svg": str((out / "figure.svg").resolve()),
            "results_json": str((out / "results.json").resolve()),
            "lc50_csv": str((out / "lc50.csv").resolve()),
            "observed_csv": str((out / "observed.csv").resolve()),
            "curve_csv": str((out / "curve.csv").resolve()),
        },
    }
    (out / "results.json").write_text(
        json.dumps(results, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    return results


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    result = run(args.source, args.out)
    print(
        f"LC50 = {result['lc50']:.6g} "
        f"(95% CI {result['lc50_lower95']:.6g} to {result['lc50_upper95']:.6g})"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
