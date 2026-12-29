#!/usr/bin/env python
"""独立生态群落的 alpha 多样性及 bootstrap 区间。

用法：
  python ecology_diversity.py --data community.csv --out results

输入 CSV 必须包含 sample、taxon、count 三列；count 为非负整数。每个
sample-taxon 组合只能出现一次，允许零计数行，但每个样本的总计数必须大于零。

输出：
  results/results.csv       每个样本的丰富度、Shannon、Simpson 及 bootstrap 区间
  results/figure.png        300 dpi 出版图
  results/figure.pdf        矢量 PDF
  results/figure.svg        可编辑文字 SVG
  results/stats.json        输入哈希、参数和计算定义

Shannon 指数使用自然对数；Simpson 为 Gini-Simpson 多样性 1 - sum(p^2)。
每个样本独立地按总计数做有放回多项重采样，默认 2000 次，报告 95% 百分位
bootstrap 区间。
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import sys
from decimal import Decimal, InvalidOperation
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np


REQUIRED_COLUMNS = ("sample", "taxon", "count")
DEFAULT_BOOTSTRAP_REPS = 2000
DEFAULT_SEED = 42
DEFAULT_CONFIDENCE = 0.95
MAX_COUNT = int(np.iinfo(np.int64).max)

RESULT_FIELDS = (
    "sample",
    "total_count",
    "richness",
    "richness_ci_low",
    "richness_ci_high",
    "shannon",
    "shannon_ci_low",
    "shannon_ci_high",
    "simpson",
    "simpson_ci_low",
    "simpson_ci_high",
)

METRIC_DEFINITIONS = {
    "richness": "number of taxa with count > 0",
    "shannon": "-sum(p * ln(p)), natural logarithm",
    "simpson": "Gini-Simpson diversity: 1 - sum(p^2)",
}


def _clean_float(value: float) -> float:
    number = float(value)
    if not math.isfinite(number):
        raise ValueError("计算结果不是有限数值")
    return 0.0 if number == 0.0 else number


def _validate_parameters(
    n_boot: int, seed: int, confidence: float
) -> tuple[int, int, float]:
    if (
        isinstance(n_boot, (bool, np.bool_))
        or not isinstance(n_boot, (int, np.integer))
        or int(n_boot) < 1
    ):
        raise ValueError("bootstrap 次数必须为正整数")
    if (
        isinstance(seed, (bool, np.bool_))
        or not isinstance(seed, (int, np.integer))
        or int(seed) < 0
    ):
        raise ValueError("seed 必须为非负整数")
    if (
        isinstance(confidence, (bool, np.bool_))
        or not isinstance(confidence, (int, float, np.integer, np.floating))
    ):
        raise ValueError("置信水平必须为 0 到 1 之间的有限数值")
    level = float(confidence)
    if not math.isfinite(level) or not 0.0 < level < 1.0:
        raise ValueError("置信水平必须严格位于 0 和 1 之间")
    return int(n_boot), int(seed), level


def _parse_count(text: str, line_number: int) -> int:
    stripped = text.strip()
    if not stripped:
        raise ValueError(f"第 {line_number} 行的 count 为空")
    try:
        value = Decimal(stripped)
    except (InvalidOperation, ValueError):
        raise ValueError(
            f"第 {line_number} 行的 count 不是有效数字：{text!r}"
        ) from None
    if not value.is_finite():
        raise ValueError(f"第 {line_number} 行的 count 必须为有限数值")
    if value < 0:
        raise ValueError(f"第 {line_number} 行的 count 不能为负数")
    if value != value.to_integral_value():
        raise ValueError(f"第 {line_number} 行的 count 必须为整数")
    if value > MAX_COUNT:
        raise ValueError(f"第 {line_number} 行的 count 超出支持范围")
    return int(value)


def _read_input(source: Path) -> tuple[dict[str, dict[str, int]], str, int]:
    if not source.exists():
        raise ValueError(f"输入文件不存在：{source}")
    if not source.is_file():
        raise ValueError(f"输入路径不是文件：{source}")

    raw = source.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    try:
        text = raw.decode("utf-8-sig")
    except UnicodeDecodeError:
        raise ValueError("输入 CSV 必须使用 UTF-8 编码") from None

    reader = csv.reader(io.StringIO(text, newline=""), strict=True)
    header: list[str] | None = None
    try:
        for row in reader:
            if not row or all(not cell.strip() for cell in row):
                continue
            header = [cell.strip() for cell in row]
            break
    except csv.Error as exc:
        raise ValueError(f"CSV 表头格式错误：{exc}") from None

    if header is None:
        raise ValueError("输入 CSV 为空")
    if any(not name for name in header):
        raise ValueError("CSV 表头包含空列名")
    if len(set(header)) != len(header):
        raise ValueError("CSV 表头包含重复列名")
    missing = [name for name in REQUIRED_COLUMNS if name not in header]
    if missing:
        raise ValueError(
            f"CSV 缺少必需列 {missing}；需要 sample,taxon,count"
        )

    positions = {name: header.index(name) for name in REQUIRED_COLUMNS}
    samples: dict[str, dict[str, int]] = {}
    row_count = 0

    try:
        for row in reader:
            if not row or all(not cell.strip() for cell in row):
                continue
            line_number = reader.line_num
            if len(row) != len(header):
                raise ValueError(
                    f"第 {line_number} 行有 {len(row)} 列，应为 {len(header)} 列"
                )
            sample = row[positions["sample"]].strip()
            taxon = row[positions["taxon"]].strip()
            if not sample:
                raise ValueError(f"第 {line_number} 行的 sample 为空")
            if not taxon:
                raise ValueError(f"第 {line_number} 行的 taxon 为空")
            count = _parse_count(row[positions["count"]], line_number)
            sample_counts = samples.setdefault(sample, {})
            if taxon in sample_counts:
                raise ValueError(
                    f"第 {line_number} 行重复 sample-taxon：({sample}, {taxon})"
                )
            sample_counts[taxon] = count
            row_count += 1
    except csv.Error as exc:
        raise ValueError(f"CSV 格式错误：{exc}") from None

    if row_count == 0:
        raise ValueError("输入 CSV 至少需要一行数据")
    for sample, counts in samples.items():
        total = sum(counts.values())
        if total <= 0:
            raise ValueError(f"样本 {sample!r} 的总计数必须大于零")
        if total > MAX_COUNT:
            raise ValueError(f"样本 {sample!r} 的总计数超出支持范围")
    return samples, digest, row_count


def _sample_rng(seed: int, sample: str) -> np.random.Generator:
    payload = str(seed).encode("ascii") + b"\0" + sample.encode("utf-8")
    entropy = int.from_bytes(hashlib.sha256(payload).digest()[:16], "little")
    return np.random.default_rng(entropy)


def _observed_metrics(total: int, counts: np.ndarray) -> tuple[int, float, float]:
    present = counts[counts > 0].astype(np.float64, copy=False)
    richness = int(present.size)
    proportions = present / float(total)
    shannon = -float(np.sum(proportions * np.log(proportions)))
    simpson = 1.0 - float(np.sum(proportions * proportions))
    shannon = max(0.0, _clean_float(shannon))
    simpson = min(1.0, max(0.0, _clean_float(simpson)))
    return richness, shannon, simpson


def _bootstrap_sample(
    total: int,
    counts: np.ndarray,
    n_boot: int,
    seed: int,
    sample: str,
    confidence: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    # Sort abundances so bootstrap draws are invariant to taxon row order.
    present = np.sort(counts[counts > 0].astype(np.int64, copy=False))
    probabilities = present.astype(np.float64, copy=False)
    probabilities /= probabilities.sum()
    taxa_count = present.size
    rng = _sample_rng(seed, sample)

    estimates = np.empty((n_boot, 3), dtype=np.float64)
    batch_size = max(1, min(256, 1_000_000 // max(taxa_count, 1)))
    for start in range(0, n_boot, batch_size):
        size = min(batch_size, n_boot - start)
        draws = rng.multinomial(total, probabilities, size=size)
        positive = draws > 0
        estimates[start : start + size, 0] = positive.sum(axis=1)

        proportions = draws.astype(np.float64, copy=False) / float(total)
        log_terms = np.zeros_like(proportions)
        nonzero = proportions > 0
        log_terms[nonzero] = proportions[nonzero] * np.log(proportions[nonzero])
        estimates[start : start + size, 1] = -log_terms.sum(axis=1)

        dominance = (proportions * proportions).sum(axis=1)
        estimates[start : start + size, 2] = 1.0 - dominance

    estimates[:, 1] = np.maximum(0.0, estimates[:, 1])
    estimates[:, 2] = np.clip(estimates[:, 2], 0.0, 1.0)
    tail = (1.0 - confidence) / 2.0
    low = np.quantile(estimates, tail, axis=0)
    high = np.quantile(estimates, 1.0 - tail, axis=0)
    return low, high, estimates


def _summarize(
    samples: dict[str, dict[str, int]],
    n_boot: int,
    seed: int,
    confidence: float,
) -> list[dict[str, int | float | str]]:
    rows: list[dict[str, int | float | str]] = []
    for sample, taxon_counts in samples.items():
        total = sum(taxon_counts.values())
        counts = np.fromiter(
            (count for count in taxon_counts.values() if count > 0),
            dtype=np.int64,
        )
        richness, shannon, simpson = _observed_metrics(total, counts)
        low, high, _ = _bootstrap_sample(
            total, counts, n_boot, seed, sample, confidence
        )
        rows.append(
            {
                "sample": sample,
                "total_count": int(total),
                "richness": richness,
                "richness_ci_low": _clean_float(low[0]),
                "richness_ci_high": _clean_float(high[0]),
                "shannon": shannon,
                "shannon_ci_low": _clean_float(low[1]),
                "shannon_ci_high": _clean_float(high[1]),
                "simpson": simpson,
                "simpson_ci_low": _clean_float(low[2]),
                "simpson_ci_high": _clean_float(high[2]),
            }
        )
    return rows


def _plot_rows(
    rows: list[dict[str, int | float | str]],
    out_dir: Path,
    n_boot: int,
    confidence: float,
) -> list[Path]:
    sample_count = len(rows)
    longest_label = max(len(str(row["sample"])) for row in rows)
    width_mm = max(183.0, 183.0 + max(0, longest_label - 18) * 1.7)
    height_mm = max(72.0, 34.0 + sample_count * 7.2)
    width_in = width_mm / 25.4
    height_in = height_mm / 25.4

    rc = {
        "font.family": "sans-serif",
        "font.sans-serif": [
            "Microsoft YaHei",
            "Noto Sans CJK SC",
            "Arial",
            "DejaVu Sans",
        ],
        "font.size": 8.0,
        "axes.titlesize": 8.6,
        "axes.labelsize": 8.0,
        "xtick.labelsize": 7.4,
        "ytick.labelsize": 7.4,
        "axes.edgecolor": "#37474F",
        "axes.labelcolor": "#253238",
        "axes.linewidth": 0.7,
        "xtick.color": "#37474F",
        "ytick.color": "#37474F",
        "text.color": "#253238",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "figure.facecolor": "white",
        "savefig.facecolor": "white",
    }
    specs = (
        ("A  Richness", "richness", "#0072B2", "Observed taxa", True),
        ("B  Shannon", "shannon", "#D55E00", "Shannon index (natural log)", False),
        (
            "C  Simpson",
            "simpson",
            "#009E73",
            r"Gini–Simpson ($1-\sum p_i^2$)",
            False,
        ),
    )

    with plt.rc_context(rc):
        fig, axes = plt.subplots(
            1,
            3,
            figsize=(width_in, height_in),
            sharey=True,
            layout="constrained",
        )
        y_positions = np.arange(sample_count, dtype=np.float64)

        for panel_index, (ax, spec) in enumerate(zip(axes, specs)):
            title, key, color, x_label, integer_axis = spec
            estimates = np.array(
                [float(row[key]) for row in rows], dtype=np.float64
            )
            lows = np.array(
                [float(row[f"{key}_ci_low"]) for row in rows],
                dtype=np.float64,
            )
            highs = np.array(
                [float(row[f"{key}_ci_high"]) for row in rows],
                dtype=np.float64,
            )

            for y_value, estimate, low, high in zip(
                y_positions, estimates, lows, highs
            ):
                ax.hlines(
                    y_value,
                    low,
                    high,
                    color=color,
                    linewidth=1.65,
                    alpha=0.95,
                    zorder=2,
                )
                cap = 0.12
                ax.vlines(
                    [low, high],
                    y_value - cap,
                    y_value + cap,
                    color=color,
                    linewidth=1.25,
                    zorder=2,
                )
                ax.plot(
                    estimate,
                    y_value,
                    marker="o",
                    markersize=4.8,
                    markerfacecolor=color,
                    markeredgecolor="white",
                    markeredgewidth=0.65,
                    linestyle="none",
                    zorder=3,
                )

            upper = max(
                0.0,
                float(np.max(np.concatenate((estimates, highs)))),
            )
            if integer_axis:
                left = 0.0
                right = max(1.0, float(math.ceil(upper * 1.12)))
                if right <= upper:
                    right = upper + 0.5
                ax.xaxis.set_major_locator(
                    MaxNLocator(integer=True, nbins=4, min_n_ticks=3)
                )
            elif key == "shannon":
                left = 0.0
                right = max(0.1, upper * 1.15)
            else:
                left = 0.0
                right = min(1.05, max(0.1, upper * 1.15))

            ax.set_xlim(left, right)
            ax.set_title(title, loc="left", fontweight="bold", pad=8)
            ax.set_xlabel(x_label)
            ax.grid(axis="x", color="#E3E8EC", linewidth=0.55, zorder=0)
            ax.set_axisbelow(True)
            ax.tick_params(axis="x", width=0.65, length=3.0)
            ax.tick_params(axis="y", width=0.65, length=3.0)

            if panel_index == 0:
                ax.set_yticks(
                    y_positions,
                    [str(row["sample"]) for row in rows],
                )
                ax.set_ylim(sample_count - 0.5, -0.5)
            else:
                ax.tick_params(axis="y", left=False, labelleft=False)
                ax.spines["left"].set_visible(False)

        percent = f"{confidence * 100:g}%"
        caption = (
            f"Points show observed diversity; horizontal whiskers show {percent} "
            f"percentile bootstrap intervals (B = {n_boot:,}; counts resampled "
            "independently within each sample).\n"
            r"Richness = taxa with count $>0$; Shannon $H'=-\sum p\ln p$; "
            r"Simpson $=1-\sum p^2$."
        )
        fig.supxlabel(caption, fontsize=6.4, color="#4A565E")

        written: list[Path] = []
        base = out_dir / "figure"
        for extension in ("png", "pdf", "svg"):
            target = base.with_suffix(f".{extension}")
            fig.savefig(
                target,
                dpi=300,
                bbox_inches="tight",
                pad_inches=0.04,
            )
            written.append(target)
        plt.close(fig)
    return written


def _run(
    source: Path,
    out: Path,
    n_boot: int,
    seed: int,
    confidence: float,
) -> dict[str, Any]:
    n_boot, seed, confidence = _validate_parameters(n_boot, seed, confidence)
    source = Path(source)
    out = Path(out)
    if out.exists() and not out.is_dir():
        raise ValueError(f"输出路径已存在且不是目录：{out}")

    samples, digest, row_count = _read_input(source)
    rows = _summarize(samples, n_boot, seed, confidence)
    output_names = (
        "results.csv",
        "figure.png",
        "figure.pdf",
        "figure.svg",
        "stats.json",
    )
    if any((out / name).resolve() == source.resolve() for name in output_names):
        raise ValueError("输出文件会覆盖输入文件，请更换输出目录")
    out.mkdir(parents=True, exist_ok=True)

    results_path = out / "results.csv"
    with results_path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(
            stream,
            fieldnames=RESULT_FIELDS,
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)

    _plot_rows(rows, out, n_boot, confidence)
    all_taxa = {
        taxon
        for taxon_counts in samples.values()
        for taxon, count in taxon_counts.items()
        if count > 0
    }
    stats = {
        "analysis": "independent community alpha diversity",
        "input_sha256": digest,
        "n_rows": row_count,
        "n_samples": len(rows),
        "n_taxa": len(all_taxa),
        "total_count": int(sum(int(row["total_count"]) for row in rows)),
        "metrics": METRIC_DEFINITIONS,
        "bootstrap": {
            "replicates": n_boot,
            "seed": seed,
            "confidence": confidence,
            "interval": "percentile",
            "resampling": (
                "individual counts with replacement, conditional on sample "
                "total; independent per sample"
            ),
        },
        "outputs": {
            "results_csv": "results.csv",
            "figure_png": "figure.png",
            "figure_pdf": "figure.pdf",
            "figure_svg": "figure.svg",
            "stats_json": "stats.json",
        },
    }
    stats_path = out / "stats.json"
    stats_path.write_text(
        json.dumps(stats, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )

    return stats


def run(source: Path, out: Path) -> dict[str, Any]:
    """分析一个 sample,taxon,count CSV，输出出版图和结果文件。"""
    return _run(
        source,
        out,
        DEFAULT_BOOTSTRAP_REPS,
        DEFAULT_SEED,
        DEFAULT_CONFIDENCE,
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="独立生态群落 alpha 多样性、bootstrap 区间和出版图"
    )
    parser.add_argument(
        "--data",
        "--input",
        "--source",
        dest="source",
        required=True,
        type=Path,
        help="输入 CSV：sample,taxon,count",
    )
    parser.add_argument("--out", required=True, type=Path, help="输出目录")
    parser.add_argument(
        "--boot",
        type=int,
        default=DEFAULT_BOOTSTRAP_REPS,
        help=f"bootstrap 次数（默认 {DEFAULT_BOOTSTRAP_REPS}）",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=DEFAULT_SEED,
        help=f"随机种子（默认 {DEFAULT_SEED}）",
    )
    parser.add_argument(
        "--confidence",
        type=float,
        default=DEFAULT_CONFIDENCE,
        help=f"区间置信水平（默认 {DEFAULT_CONFIDENCE}）",
    )
    arguments = parser.parse_args(argv)
    try:
        result = _run(
            arguments.source,
            arguments.out,
            arguments.boot,
            arguments.seed,
            arguments.confidence,
        )
    except (OSError, ValueError) as exc:
        print(f"ecology_diversity.py: error: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
