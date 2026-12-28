"""Render precomputed study-design estimates without further inference."""

from __future__ import annotations

import math
import numbers
from collections.abc import Mapping

import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.colors import is_color_like
from matplotlib.figure import Figure
from matplotlib.font_manager import fontManager
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, MaxNLocator


_METHODS = {"rm", "mixed", "two_post", "three"}
_MARKERS = ("o", "s", "^", "D", "v", "P", "X", "<", ">", "h")
_FONTS = (
    "Microsoft YaHei",
    "SimHei",
    "Noto Sans SC",
    "Noto Sans CJK SC",
    "Source Han Sans SC",
    "Arial Unicode MS",
    "DejaVu Sans",
)
_THEMES = {
    "color": {
        "palette": (
            "#0072B2",
            "#D55E00",
            "#009E73",
            "#CC79A7",
            "#E69F00",
            "#56B4E9",
            "#332288",
            "#882255",
            "#5C6773",
        ),
        "trajectory": "#667784",
        "mean_line": "#39434B",
        "text": "#1D2328",
        "secondary_text": "#4A555E",
        "spine": "#5C6872",
        "grid": "#E5EAEE",
    },
    "muted": {
        "palette": (
            "#3D6A84",
            "#A85D4B",
            "#4E8570",
            "#8C6D91",
            "#9A7B42",
            "#5A7C86",
            "#6D665A",
            "#80667B",
            "#7B858C",
        ),
        "trajectory": "#7A878F",
        "mean_line": "#4B555D",
        "text": "#2B3034",
        "secondary_text": "#5D666D",
        "spine": "#737D84",
        "grid": "#E9ECEE",
    },
    "mono": {
        "palette": (
            "#111111",
            "#454545",
            "#666666",
            "#2F2F2F",
            "#595959",
            "#7A7A7A",
            "#3A3A3A",
            "#606060",
            "#858585",
        ),
        "trajectory": "#858585",
        "mean_line": "#333333",
        "text": "#111111",
        "secondary_text": "#4D4D4D",
        "spine": "#555555",
        "grid": "#E8E8E8",
    },
}


def _font_family() -> str:
    available = {font.name for font in fontManager.ttflist}
    for name in _FONTS:
        if name in available:
            return name
    return "DejaVu Sans"


def _finite_float(value, label: str) -> float:
    if isinstance(value, bool) or not isinstance(value, numbers.Real):
        raise ValueError(f"{label} must be a finite number")
    number = float(value)
    if not math.isfinite(number):
        raise ValueError(f"{label} must be a finite number")
    return number


def _sample_size(value, label: str) -> int:
    if isinstance(value, bool) or not isinstance(value, numbers.Real):
        raise ValueError(f"{label} must be a non-negative integer")
    number = float(value)
    if not math.isfinite(number) or number < 0 or not number.is_integer():
        raise ValueError(f"{label} must be a non-negative integer")
    return int(number)


def _validated_colors(colors) -> dict[str, str]:
    if colors is None:
        return {}
    if not isinstance(colors, Mapping):
        raise ValueError("colors must be a mapping from group labels to hex colors")
    result: dict[str, str] = {}
    for key, value in colors.items():
        if (
            not isinstance(key, str)
            or not isinstance(value, str)
            or not value.startswith("#")
            or not is_color_like(value)
        ):
            raise ValueError(
                "colors must use group-label keys and valid #hex color values"
            )
        result[key] = value
    return result


def _normalize_stats(stats):
    if not isinstance(stats, Mapping):
        raise ValueError("stats must be a mapping")
    method = stats.get("method")
    if method not in _METHODS:
        raise ValueError("method must be rm, mixed, two_post, or three")

    raw_groups = stats.get("groups")
    if not isinstance(raw_groups, (list, tuple)) or not raw_groups:
        raise ValueError("groups must be a non-empty sequence")

    groups = []
    for index, item in enumerate(raw_groups):
        if not isinstance(item, Mapping):
            raise ValueError(f"groups[{index}] must be a mapping")
        group = item.get("group")
        if not isinstance(group, str) or not group:
            raise ValueError(f"groups[{index}].group must be a non-empty string")
        mean = _finite_float(item.get("mean"), f"groups[{index}].mean")
        low = _finite_float(item.get("low"), f"groups[{index}].low")
        high = _finite_float(item.get("high"), f"groups[{index}].high")
        if not low <= mean <= high:
            raise ValueError(
                f"groups[{index}] must satisfy low <= mean <= high"
            )
        groups.append(
            {
                "group": group,
                "mean": mean,
                "low": low,
                "high": high,
                "n": _sample_size(item.get("n"), f"groups[{index}].n"),
                "a": str(item.get("a", "")),
                "b": str(item.get("b", "")),
                "c": str(item.get("c", "")),
            }
        )

    raw_subjects = stats.get("subjects", [])
    if raw_subjects is None:
        raw_subjects = []
    if not isinstance(raw_subjects, (list, tuple)):
        raise ValueError("subjects must be a sequence of rows")

    subjects = []
    group_count = len(groups)
    for row_index, row in enumerate(raw_subjects):
        if not isinstance(row, (list, tuple)) or len(row) != group_count:
            raise ValueError(
                f"subjects[{row_index}] must contain one value per group"
            )
        values = []
        for value_index, value in enumerate(row):
            if value is None:
                values.append(np.nan)
                continue
            if isinstance(value, bool) or not isinstance(value, numbers.Real):
                raise ValueError(
                    f"subjects[{row_index}][{value_index}] must be a number or None"
                )
            number = float(value)
            if math.isnan(number):
                values.append(np.nan)
            elif math.isfinite(number):
                values.append(number)
            else:
                raise ValueError(
                    f"subjects[{row_index}][{value_index}] must be finite or None"
                )
        subjects.append(np.asarray(values, dtype=float))

    title = stats.get("title", "")
    if not isinstance(title, str):
        raise ValueError("title must be a string")
    return method, groups, subjects, title


def _text_weight(value: str) -> int:
    return sum(2 if ord(character) > 127 else 1 for character in value)


def _ordered_unique(values) -> list[str]:
    return list(dict.fromkeys(values))


def _style_text(
    text,
    family: str,
    *,
    size: float | None = None,
    color: str | None = None,
    weight: str | None = None,
):
    text.set_fontfamily(family)
    if hasattr(text, "set_parse_math"):
        text.set_parse_math(False)
    if size is not None:
        text.set_fontsize(size)
    if color is not None:
        text.set_color(color)
    if weight is not None:
        text.set_fontweight(weight)
    return text


def _style_axis(axis, style, family: str) -> None:
    axis.set_facecolor("white")
    axis.set_axisbelow(True)
    axis.grid(axis="y", color=style["grid"], linewidth=0.55, alpha=0.9)
    axis.spines["top"].set_visible(False)
    axis.spines["right"].set_visible(False)
    for name in ("left", "bottom"):
        axis.spines[name].set_color(style["spine"])
        axis.spines[name].set_linewidth(0.8)
    axis.tick_params(
        axis="both",
        which="major",
        direction="out",
        length=3.0,
        width=0.8,
        color=style["spine"],
        pad=4.0,
    )
    axis.tick_params(axis="both", which="minor", length=0, width=0)
    axis.yaxis.set_major_locator(MaxNLocator(nbins=5))
    axis.yaxis.set_major_formatter(
        FuncFormatter(lambda value, position: format(float(value), ".5g"))
    )
    axis.yaxis.get_offset_text().set_visible(False)


def _style_tick_labels(
    axis,
    family: str,
    style,
    *,
    label_y: bool = True,
    rotation: float = 0.0,
) -> None:
    for label in axis.get_xticklabels():
        _style_text(label, family, size=8.0, color=style["text"])
        if rotation:
            label.set_rotation(rotation)
            label.set_ha("right")
            label.set_rotation_mode("anchor")
        else:
            label.set_ha("center")
    if label_y:
        for label in axis.get_yticklabels():
            _style_text(label, family, size=8.0, color=style["text"])


def _set_y_limits(axis, values, *, padding_fraction: float = 0.08) -> None:
    finite = np.asarray(
        [value for value in values if math.isfinite(float(value))], dtype=float
    )
    if finite.size == 0:
        return
    lower = float(np.min(finite))
    upper = float(np.max(finite))
    if upper > lower:
        padding = (upper - lower) * padding_fraction
    elif lower != 0:
        padding = abs(lower) * 0.06
    else:
        padding = 0.5
    axis.set_ylim(lower - padding, upper + padding)


def _finish_figure(
    figure: Figure,
    title: str,
    note: str,
    style,
    family: str,
) -> Figure:
    figure.patch.set_facecolor("white")
    if title:
        _style_text(
            figure.suptitle(
                title,
                x=0.012,
                ha="left",
                va="top",
                fontsize=11.0,
            ),
            family,
            size=11.0,
            color=style["text"],
            weight="bold",
        )
    _style_text(
        figure.supxlabel(
            note,
            x=0.012,
            ha="left",
            va="bottom",
            fontsize=8.0,
        ),
        family,
        size=8.0,
        color=style["secondary_text"],
    )
    return figure


def _plot_repeated(
    method: str,
    groups: list[dict],
    subjects: list[np.ndarray],
    title: str,
    theme: str,
    overrides: dict[str, str],
) -> Figure:
    style = _THEMES[theme]
    family = _font_family()
    palette = style["palette"]
    group_count = len(groups)
    labels = [group["group"] for group in groups]
    max_weight = max(_text_weight(label) for label in labels)
    rotate = group_count > 5 or max_weight > 16

    width = min(13., max(6.4, 3.2 + 0.95 * group_count, 3.8 + 0.115 * max_weight))
    height = 5.1 if rotate and max_weight > 22 else (4.75 if rotate else 4.55)
    figure = Figure(
        figsize=(width, height),
        dpi=300,
        facecolor="white",
        layout="constrained",
    )
    FigureCanvasAgg(figure)
    if figure.get_layout_engine() is not None:
        figure.get_layout_engine().set(
            w_pad=0.12, h_pad=0.08, wspace=0.08, hspace=0.08
        )
    axis = figure.subplots(1, 1)
    _style_axis(axis, style, family)

    positions = np.arange(group_count, dtype=float)
    for subject in subjects:
        if np.all(np.isnan(subject)):
            continue
        axis.plot(
            positions,
            subject,
            color=style["trajectory"],
            alpha=0.27,
            linewidth=0.72,
            marker="o",
            markersize=2.5,
            markerfacecolor=style["trajectory"],
            markeredgewidth=0,
            zorder=1,
        )

    means = np.asarray([group["mean"] for group in groups], dtype=float)
    if group_count > 1:
        axis.plot(
            positions,
            means,
            color=style["mean_line"],
            linewidth=1.2,
            zorder=4,
        )

    group_colors = []
    for index, group in enumerate(groups):
        color = overrides.get(group["group"], palette[index % len(palette)])
        group_colors.append(color)
        marker = _MARKERS[index % len(_MARKERS)]
        marker_line = axis.errorbar(
            [positions[index]],
            [group["mean"]],
            yerr=[
                [group["mean"] - group["low"]],
                [group["high"] - group["mean"]],
            ],
            fmt=marker,
            color=color,
            ecolor=color,
            elinewidth=1.4,
            capsize=4.0,
            capthick=1.4,
            markersize=6.3,
            markerfacecolor=color,
            markeredgecolor="white",
            markeredgewidth=0.7,
            zorder=5,
        )

        marker_line.lines[0].design_name = group["group"]
    figure.design_colors = dict(zip(labels,group_colors))
    axis.set_xticks(positions)
    axis.set_xticklabels(
        [f"{group['group']}\n(n={group['n']})" for group in groups]
    )
    axis.set_xlim(-0.35 if group_count == 1 else -0.3, group_count - 0.7)
    axis.set_xlabel("Condition")
    axis.set_ylabel("Mean (95% CI)")
    _style_text(axis.xaxis.label, family, size=8.5, color=style["text"])
    _style_text(
        axis.yaxis.label, family, size=8.5, color=style["text"]
    )

    values = [group["low"] for group in groups] + [
        group["high"] for group in groups
    ]
    for subject in subjects:
        values.extend(subject[np.isfinite(subject)].tolist())
    _set_y_limits(axis, values, padding_fraction=0.09)
    _style_tick_labels(
        axis,
        family,
        style,
        rotation=24.0 if rotate else 0.0,
    )

    note = "Subject trajectories  /  "+("REML means · Wald 95% CI" if method=="mixed" else "Means · 95% t CI")
    return _finish_figure(figure, title, note, style, family)


def _series_linestyle(theme: str, index: int) -> str:
    if theme != "mono":
        return "-"
    return ("-", "--", ":", "-.")[index % 4]


def _plot_factorial(
    groups: list[dict],
    title: str,
    theme: str,
    overrides: dict[str, str],
) -> Figure:
    style = _THEMES[theme]
    family = _font_family()
    palette = style["palette"]

    c_levels = _ordered_unique([group["c"] for group in groups])
    a_levels = _ordered_unique([group["a"] for group in groups])
    b_levels = _ordered_unique([group["b"] for group in groups])

    cell_map = {}
    for group in groups:
        key = (group["c"], group["a"], group["b"])
        if key in cell_map:
            raise ValueError(
                "Each combination of a, b, and c must appear once in groups"
            )
        cell_map[key] = group

    n_by_a: dict[str, set[int]] = {level: set() for level in a_levels}
    for group in groups:
        n_by_a[group["a"]].add(group["n"])
    a_labels = []
    for level in a_levels:
        sizes = n_by_a[level]
        if len(sizes) == 1:
            a_labels.append(f"{level}\n(n={next(iter(sizes))})")
        else:
            a_labels.append(level)

    max_a_weight = max(_text_weight(level) for level in a_levels)
    max_b_weight = max(_text_weight(level) for level in b_levels)
    rotate = len(a_levels) > 5 or max_a_weight > 15
    legend_columns = 1 if len(b_levels) <= 8 else 2
    facet_count = len(c_levels)
    legend_width = 0.115 * max_b_weight * legend_columns + 0.55 * legend_columns
    width = max(
        6.9,
        2.25 * facet_count + 1.0 + legend_width,
        3.4 + 0.13 * max_a_weight + 1.5 * facet_count,
    )
    width = min(14.,width)
    height = 5.0 if rotate and max_a_weight > 20 else (4.75 if rotate else 4.65)

    figure = Figure(
        figsize=(width, height),
        dpi=300,
        facecolor="white",
        layout="constrained",
    )
    FigureCanvasAgg(figure)
    if figure.get_layout_engine() is not None:
        figure.get_layout_engine().set(
            w_pad=0.12, h_pad=0.08, wspace=0.08, hspace=0.08
        )
    axes = figure.subplots(
        1,
        facet_count,
        squeeze=False,
        sharey=True,
    )[0]

    positions = np.arange(len(a_levels), dtype=float)
    all_values = [group["low"] for group in groups] + [
        group["high"] for group in groups
    ]
    handles = []

    figure.design_colors = {}
    for facet_index, c_level in enumerate(c_levels):
        axis = axes[facet_index]
        _style_axis(axis, style, family)
        axis.set_xlim(-0.35 if len(a_levels) == 1 else -0.3, len(a_levels) - 0.7)
        axis.set_xticks(positions)
        axis.set_xticklabels(a_labels)
        axis.set_xlabel("a")
        _style_text(axis.xaxis.label, family, size=8.5, color=style["text"])
        if facet_index == 0:
            axis.set_ylabel("Mean (95% CI)")
            _style_text(
                axis.yaxis.label, family, size=8.5, color=style["text"]
            )
        else:
            axis.tick_params(axis="y", labelleft=False)
        if c_level != "" or len(c_levels) > 1:
            _style_text(
                axis.set_title(
                    f"c = {c_level}",
                    fontsize=9.0,
                    pad=8.0,
                ),
                family,
                size=9.0,
                color=style["text"],
                weight="bold",
            )

        step = min(.15,.38/max(1,len(b_levels)-1))
        for b_index, b_level in enumerate(b_levels):
            series_x = positions+(b_index-(len(b_levels)-1)/2)*step
            entries = []
            for a_index, a_level in enumerate(a_levels):
                group = cell_map.get((c_level, a_level, b_level))
                if group is not None:
                    entries.append((a_index, group))
            if not entries:
                continue

            matching_overrides = {
                overrides[group["group"]]
                for _, group in entries
                if group["group"] in overrides
            }
            if len(matching_overrides) == 1 and all(g["group"] in overrides for _,g in entries):
                series_color = next(iter(matching_overrides))
            elif b_level in overrides:
                series_color = overrides[b_level]
            else:
                series_color = palette[b_index % len(palette)]

            figure.design_colors[b_level] = series_color
            marker = _MARKERS[b_index % len(_MARKERS)]
            linestyle = _series_linestyle(theme, b_index)
            series_y = np.full(len(a_levels), np.nan, dtype=float)
            for a_index, group in entries:
                series_y[a_index] = group["mean"]
            if len(entries) > 1:
                axis.plot(
                    series_x,
                    series_y,
                    color=series_color,
                    linestyle=linestyle,
                    linewidth=1.5,
                    alpha=0.95,
                    zorder=2,
                    solid_capstyle="round",
                    dash_capstyle="round",
                )

            for a_index, group in entries:
                point_color = overrides.get(group["group"], series_color)
                marker_line = axis.errorbar(
                    [series_x[a_index]],
                    [group["mean"]],
                    yerr=[
                        [group["mean"] - group["low"]],
                        [group["high"] - group["mean"]],
                    ],
                    fmt=marker,
                    color=point_color,
                    ecolor=point_color,
                    elinewidth=1.35,
                    capsize=3.5,
                    capthick=1.35,
                    markersize=6.1,
                    markerfacecolor=point_color,
                    markeredgecolor="white",
                    markeredgewidth=0.65,
                    zorder=5,
                )

                marker_line.lines[0].design_name = b_level
            if facet_index == 0:
                handles.append(
                    Line2D(
                        [0],
                        [0],
                        color=series_color,
                        linestyle=linestyle,
                        linewidth=1.5,
                        marker=marker,
                        markersize=6.0,
                        markerfacecolor=series_color,
                        markeredgecolor="white",
                        markeredgewidth=0.6,
                    )
                )

        _style_tick_labels(
            axis,
            family,
            style,
            label_y=facet_index == 0,
            rotation=22.0 if rotate else 0.0,
        )

    _set_y_limits(axes[0], all_values, padding_fraction=0.1)

    if handles:
        legend = figure.legend(
            handles,
            b_levels,
            title="b",
            loc="outside right center",
            ncol=legend_columns,
            frameon=False,
            borderaxespad=0.35,
            handlelength=2.4,
            handletextpad=0.7,
            columnspacing=1.1,
            labelspacing=0.65,
        )
        _style_text(
            legend.get_title(),
            family,
            size=9.0,
            color=style["text"],
            weight="bold",
        )
        for text in legend.get_texts():
            _style_text(text, family, size=8.2, color=style["text"])

    note = "Cell means · pooled 95% t CI  /  n per cell"
    return _finish_figure(figure, title, note, style, family)


def plot(stats, theme="color", colors=None):
    """Return a Matplotlib Figure drawn from precomputed design statistics."""
    if theme not in _THEMES:
        raise ValueError("theme must be color, muted, or mono")
    method, groups, subjects, title = _normalize_stats(stats)
    overrides = _validated_colors(colors)
    if method in {"rm", "mixed"}:
        return _plot_repeated(method, groups, subjects, title, theme, overrides)
    figure = _plot_factorial(groups, title, theme, overrides)
    a,b,c = stats.get("factors",["Factor A","Factor B","Factor C"])
    for axis in figure.axes:
        axis.xaxis.label.set_text(a)
        if axis.get_title():
            level = axis.get_title().removeprefix("c = ")
            axis.title.set_text(level if level.startswith(c+" ") else c+" = "+level)
    for legend in figure.legends:
        legend.get_title().set_text(b)
    return figure


__all__ = ["plot"]
