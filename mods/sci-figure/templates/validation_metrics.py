"""Binary prediction validation with stratified paired bootstrap intervals."""

from math import isfinite

import numpy as np
from scipy import stats


_EPSILON = float(np.finfo(np.float64).eps)
_BIN_LABELS = tuple(
    f"{index / 10.0:.1f}-{(index + 1) / 10.0:.1f}"
    for index in range(10)
)
_BIN_CUTS = np.arange(1, 10, dtype=float) / 10.0


def _vector(value, name):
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


def _parameters(reps, seed):
    if (
        isinstance(reps, (bool, np.bool_))
        or not isinstance(reps, (int, np.integer))
        or int(reps) < 1
    ):
        raise ValueError("reps 必须为正整数")
    if (
        isinstance(seed, (bool, np.bool_))
        or not isinstance(seed, (int, np.integer))
        or int(seed) < 0
    ):
        raise ValueError("seed 必须为非负整数")
    return int(reps), int(seed)


def _validated_arrays(y, prob):
    y_values = _vector(y, "y")
    prob_values = _vector(prob, "prob")
    if y_values.size != prob_values.size:
        raise ValueError("y 与 prob 的长度必须一致")
    if not np.isfinite(y_values).all():
        raise ValueError("y 只能包含有限的 0 或 1")
    if not np.isfinite(prob_values).all():
        raise ValueError("prob 只能包含有限数值")
    if not np.all((y_values == 0.0) | (y_values == 1.0)):
        raise ValueError("y 只能包含 0 或 1")
    if np.any((prob_values < 0.0) | (prob_values > 1.0)):
        raise ValueError("prob 必须位于 [0, 1]")
    if not np.any(y_values == 0.0) or not np.any(y_values == 1.0):
        raise ValueError("y 必须同时包含 0 和 1 两类")
    return y_values, prob_values


def _clean_float(value):
    number = float(value)
    if not isfinite(number):
        raise ValueError("计算结果不是有限数值")
    return 0.0 if number == 0.0 else number


def _auc(y, prob):
    positive = y == 1.0
    n_positive = int(np.count_nonzero(positive))
    n_negative = int(y.size - n_positive)
    ranks = stats.rankdata(prob, method="average")
    statistic = (
        float(ranks[positive].sum()) - n_positive * (n_positive + 1) / 2.0
    ) / (n_positive * n_negative)
    return min(1.0, max(0.0, float(statistic)))


def _brier(y, prob):
    return float(np.mean((prob - y) ** 2))


def _log_loss(y, prob):
    losses = np.empty(y.size, dtype=np.float64)
    positive = y == 1.0
    if np.any(positive):
        positive_prob = np.maximum(prob[positive], _EPSILON)
        losses[positive] = -np.log(positive_prob)
    negative = ~positive
    if np.any(negative):
        negative_prob = np.minimum(prob[negative], 1.0 - _EPSILON)
        losses[negative] = -np.log1p(-negative_prob)
    return float(np.mean(losses))


def _bootstrap(y, prob, reps, seed):
    rng = np.random.default_rng(seed)
    negative_indices = np.flatnonzero(y == 0.0)
    positive_indices = np.flatnonzero(y == 1.0)
    estimates = np.empty((reps, 3), dtype=np.float64)

    for replicate in range(reps):
        sampled_negative = rng.choice(
            negative_indices, size=negative_indices.size, replace=True
        )
        sampled_positive = rng.choice(
            positive_indices, size=positive_indices.size, replace=True
        )
        indices = np.concatenate((sampled_negative, sampled_positive))
        sampled_y = y[indices]
        sampled_prob = prob[indices]
        estimates[replicate] = (
            _auc(sampled_y, sampled_prob),
            _brier(sampled_y, sampled_prob),
            _log_loss(sampled_y, sampled_prob),
        )

    lower, upper = np.percentile(estimates, [2.5, 97.5], axis=0)
    return lower, upper


def _calibration_rows(y, prob):
    rows = [
        ["Bin", "N", "Mean probability", "Observed", "lower95", "upper95"]
    ]
    bin_indices = np.digitize(prob, _BIN_CUTS, right=False)
    for index, label in enumerate(_BIN_LABELS):
        mask = bin_indices == index
        count = int(np.count_nonzero(mask))
        if count == 0:
            continue
        successes = int(np.sum(y[mask]))
        interval = stats.binomtest(successes, count).proportion_ci(
            confidence_level=0.95, method="wilson"
        )
        rows.append(
            [
                label,
                count,
                _clean_float(np.mean(prob[mask])),
                _clean_float(successes / count),
                _clean_float(interval.low),
                _clean_float(interval.high),
            ]
        )
    return rows


def evaluate(y, prob, reps=500, seed=42):
    """Return validation metrics and decile calibration with 95% intervals."""
    y_values, prob_values = _validated_arrays(y, prob)
    reps, seed = _parameters(reps, seed)
    lower, upper = _bootstrap(y_values, prob_values, reps, seed)
    estimates = (
        ("AUC", _auc(y_values, prob_values)),
        ("Brier", _brier(y_values, prob_values)),
        ("Log loss", _log_loss(y_values, prob_values)),
    )
    validation = [["Metric", "Estimate", "lower95", "upper95"]]
    for index, (name, estimate) in enumerate(estimates):
        validation.append(
            [
                name,
                _clean_float(estimate),
                _clean_float(lower[index]),
                _clean_float(upper[index]),
            ]
        )
    return {
        "Validation": validation,
        "Calibration": _calibration_rows(y_values, prob_values),
    }
