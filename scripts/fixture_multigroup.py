"""Deterministic synthetic multi-group expression counts for statistical tests."""

import math
import random


_HEADERS = (
    "Feature",
    "S01",
    "S02",
    "S03",
    "S04",
    "S05",
    "S06",
    "S07",
    "S08",
    "S09",
    "S10",
    "S11",
    "S12",
    "S13",
    "S14",
    "S15",
    "S16",
    "S17",
    "S18",
)
_METADATA_HEADERS = ("Sample", "Group", "Subject", "Batch", "AgeScore")
_GROUPS = ("Control", "Low", "High")
_SUBJECTS = ("P1", "P2", "P3", "P4", "P5", "P6")
_BATCHES_BY_SUBJECT = {
    "P1": ("B1", "B1", "B2"),
    "P2": ("B1", "B2", "B1"),
    "P3": ("B2", "B1", "B1"),
    "P4": ("B1", "B2", "B2"),
    "P5": ("B2", "B1", "B2"),
    "P6": ("B2", "B2", "B1"),
}
_SEED = 20261226
_DISPERSION_SHAPE = 20.0
_POISSON_CHUNK = 32.0
_SAMPLES_PER_GROUP = len(_SUBJECTS)


def _poisson(rng, mean):
    if mean <= 0.0:
        return 0

    chunks = max(1, math.ceil(mean / _POISSON_CHUNK))
    chunk_mean = mean / chunks
    threshold = math.exp(-chunk_mean)
    total = 0
    for _ in range(chunks):
        probability = 1.0
        count = 0
        while probability > threshold:
            count += 1
            probability *= rng.random()
        total += count - 1
    return total


def _negative_binomial(rng, mean):
    if mean <= 0.0:
        return 0
    rate = rng.gammavariate(_DISPERSION_SHAPE, mean / _DISPERSION_SHAPE)
    return _poisson(rng, rate)


def _age_scores(rng):
    standardized = [
        [rng.gauss(0.0, 1.0) for _ in _GROUPS] for _ in _SUBJECTS
    ]
    grand_mean = sum(
        value for row in standardized for value in row
    ) / len(_HEADERS[1:])
    subject_means = [sum(row) / len(row) for row in standardized]
    group_means = [
        sum(standardized[subject][group] for subject in range(len(_SUBJECTS)))
        / len(_SUBJECTS)
        for group in range(len(_GROUPS))
    ]
    residuals = [
        [
            standardized[subject][group]
            - subject_means[subject]
            - group_means[group]
            + grand_mean
            for group in range(len(_GROUPS))
        ]
        for subject in range(len(_SUBJECTS))
    ]
    scale = math.sqrt(
        sum(value * value for row in residuals for value in row)
        / len(_HEADERS[1:])
    )
    return [
        [f"{50.0 + 8.0 * value / scale:.6f}" for value in row]
        for row in residuals
    ]


def _metadata_rows(rng):
    ages = _age_scores(rng)
    rows = []
    for group_index, group in enumerate(_GROUPS):
        for subject_index, subject in enumerate(_SUBJECTS):
            sample_index = group_index * _SAMPLES_PER_GROUP + subject_index
            rows.append(
                [
                    f"S{sample_index + 1:02d}",
                    group,
                    subject,
                    _BATCHES_BY_SUBJECT[subject][group_index],
                    ages[subject_index][group_index],
                ]
            )
    rng.shuffle(rows)
    return [list(_METADATA_HEADERS), *rows]


def _background_means(rng, count):
    log_low = math.log(40.0)
    log_high = math.log(1200.0)
    span = log_high - log_low
    means = [
        math.exp(log_low + span * index / (count - 1))
        for index in range(count)
    ]
    rng.shuffle(means)
    return means


def sample(n=400):
    """Return deterministic synthetic counts and sample metadata."""
    if isinstance(n, bool) or not isinstance(n, int):
        raise TypeError("n must be an integer")
    if n < 52:
        raise ValueError("n must be at least 52")

    rng = random.Random(_SEED)
    metadata = _metadata_rows(rng)
    active_count = n - 2
    background_means = _background_means(rng, active_count)

    rows = []
    for index, background_mean in enumerate(background_means):
        if index < 25:
            group_factors = (1.0, 2.5, 4.0)
        elif index < 50:
            group_factors = (1.0, 0.4, 0.2)
        else:
            group_factors = (1.0, 1.0, 1.0)

        counts = []
        for factor in group_factors:
            mean = background_mean * factor
            counts.extend(
                str(_negative_binomial(rng, mean))
                for _ in range(_SAMPLES_PER_GROUP)
            )
        rows.append([f"Gene_{index + 1:04d}", *counts])

    for offset in range(2):
        rows.append(
            [f"Gene_{active_count + offset + 1:04d}"] + ["0"] * (len(_HEADERS) - 1)
        )

    return list(_HEADERS), rows, metadata
