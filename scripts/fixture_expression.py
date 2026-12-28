"""Deterministic synthetic RNA-seq counts for engine regression tests."""

import math
import random


_HEADERS = [
    "Feature",
    "Control:C1",
    "Control:C2",
    "Control:C3",
    "Control:C4",
    "Treated:T1",
    "Treated:T2",
    "Treated:T3",
    "Treated:T4",
]
_SEED = 20261228
_DISPERSION_SHAPE = 10.0
_POISSON_CHUNK = 32.0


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
    rate = rng.gammavariate(_DISPERSION_SHAPE, mean / _DISPERSION_SHAPE)
    return _poisson(rng, rate)


def sample(n=600):
    """Return deterministic synthetic count data as ``(headers, rows)``."""
    if isinstance(n, bool) or not isinstance(n, int):
        raise TypeError("n must be an integer")
    if n < 62:
        raise ValueError("n must be at least 62")

    rng = random.Random(_SEED)
    active_count = n - 2
    low_abundance = math.log(20.0)
    high_abundance = math.log(800.0)
    abundances = [
        math.exp(
            low_abundance
            + (high_abundance - low_abundance) * index / (active_count - 1)
        )
        for index in range(active_count)
    ]
    rng.shuffle(abundances)

    rows = []
    for index, abundance in enumerate(abundances):
        if index < 30:
            treated_mean = abundance * 6.0
        elif index < 60:
            treated_mean = abundance * 0.2
        else:
            treated_mean = abundance

        counts = [
            *(_negative_binomial(rng, abundance) for _ in range(4)),
            *(_negative_binomial(rng, treated_mean) for _ in range(4)),
        ]
        rows.append(
            [f"Gene_{index + 1:04d}", *(str(count) for count in counts)]
        )

    for offset in range(2):
        rows.append([f"Gene_{active_count + offset + 1:04d}"] + ["0"] * 8)

    return list(_HEADERS), rows
