"""Recalculate group means and display intervals from independent observations."""

import hashlib
import math

import numpy as np
from scipy import stats


KINDS = ("SD", "SEM", "95% CI", "Bootstrap")
_BOOTSTRAP_BATCH_ELEMENTS = 1_000_000


def _finite_vector(value, label):
    if isinstance(value, (str, bytes, bytearray)):
        raise ValueError(f"{label} 必须是一维数值序列")
    try:
        array = np.asarray(value)
    except (TypeError, ValueError, OverflowError):
        raise ValueError(f"{label} 必须是一维数值序列") from None
    if array.ndim != 1:
        raise ValueError(f"{label} 必须是一维数值序列")
    if array.size < 2:
        raise ValueError(f"{label} 至少需要 2 个独立数值")
    if array.dtype.kind not in ("i", "u", "f"):
        raise ValueError(f"{label} 只能包含有限实数")
    array = array.astype(np.float64, copy=False)
    if not np.isfinite(array).all():
        raise ValueError(f"{label} 不能包含 NaN 或 Inf")
    return array


def _validated_groups(groups):
    if not isinstance(groups, (list, tuple)):
        raise ValueError("groups 必须为 list 或 tuple")
    parsed = []
    for index, group in enumerate(groups):
        if not isinstance(group, (list, tuple)) or len(group) != 4:
            raise ValueError(f"第 {index + 1} 组必须为 [组名, 原始数值, 原均值, 原误差]")
        name, values, _, _ = group
        if not isinstance(name, str):
            raise ValueError(f"第 {index + 1} 组组名必须为字符串")
        parsed.append((str(name), _finite_vector(values, f"组 {name}")))
    return parsed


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


def _clean_float(value):
    number = float(value)
    if not math.isfinite(number):
        raise ValueError("计算结果不是有限数值")
    return 0.0 if number == 0.0 else number


def _group_seed(seed, name):
    payload = str(seed).encode("ascii") + b"\0" + name.encode("utf-8")
    digest = hashlib.sha256(payload).digest()
    return int.from_bytes(digest[:16], "little")


def _bootstrap_interval(values, reps, seed, name):
    count = values.size
    rng = np.random.default_rng(_group_seed(seed, name))
    batch_size = max(1, min(256, _BOOTSTRAP_BATCH_ELEMENTS // count))
    means = np.empty(reps, dtype=np.float64)
    with np.errstate(over="ignore", invalid="ignore"):
        for start in range(0, reps, batch_size):
            size = min(batch_size, reps - start)
            indices = rng.integers(0, count, size=(size, count))
            batch_means = values[indices].mean(axis=1)
            if not np.isfinite(batch_means).all():
                raise ValueError(f"组 {name} 的 Bootstrap 均值不是有限数值")
            means[start : start + size] = batch_means
    low, high = np.percentile(means, (2.5, 97.5))
    return [_clean_float(low), _clean_float(high)]


def summarize(groups, kind, reps=2000, seed=42):
    """Return group rows with recalculated means and the requested uncertainty."""
    if not isinstance(kind, str) or kind not in KINDS:
        raise ValueError(f"kind 必须为 {KINDS} 之一")
    parsed = _validated_groups(groups)
    if kind == "Bootstrap":
        reps, seed = _parameters(reps, seed)

    result = []
    for name, values in parsed:
        count = values.size
        with np.errstate(over="ignore", invalid="ignore"):
            mean = _clean_float(values.mean(dtype=np.float64))
            sd = _clean_float(values.std(ddof=1))
            sem = _clean_float(sd / math.sqrt(count))
        if kind == "SD":
            uncertainty = sd
        elif kind == "SEM":
            uncertainty = sem
        elif kind == "95% CI":
            half = _clean_float(stats.t.ppf(0.975, count - 1) * sem)
            uncertainty = [
                _clean_float(mean - half),
                _clean_float(mean + half),
            ]
        else:
            uncertainty = _bootstrap_interval(values, reps, seed, name)
        result.append(
            [name, [_clean_float(item) for item in values], mean, uncertainty]
        )
    return result
