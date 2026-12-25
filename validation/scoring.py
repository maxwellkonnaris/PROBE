"""Pure arithmetic for the optional checks. No FASTQ or tool access."""

from collections import Counter
from itertools import combinations

import numpy as np


def noise(values, halves, outcome):
    x, h = (np.asarray(v, dtype=float) for v in (values, halves))
    if len(x) < 10 or len(h) != 2 or x.shape[1:] != h.shape[1:]:
        raise ValueError("Need at least ten equal-coordinate sets and two halves.")
    if outcome == "composition":
        for arr in (x, h):
            if np.any(arr.sum(axis=1) == 0):
                raise ValueError("Empty composition.")
        x = x / x.sum(axis=1, keepdims=True)
        h = h / h.sum(axis=1, keepdims=True) / 2
    observed = float(
        np.mean([np.mean((a - b) ** 2) / 2 for a, b in combinations(x, 2)])
    )
    estimate = float(np.mean((h[0] - h[1]) ** 2))
    ratio = estimate / observed if observed else None
    return dict(
        real_noise=observed,
        estimate=estimate,
        ratio=ratio if ratio is not None else "",
        status="unavailable"
        if ratio is None
        else "pass"
        if 0.8 <= ratio <= 1.25
        else "warn",
    )


def typical_length(profiles):
    lengths = Counter()
    for row in profiles:
        for seq, n in row.items():
            lengths[len(seq)] += n
    total = sum(lengths.values())
    seen = 0
    for length in sorted(lengths):
        seen += lengths[length]
        if 2 * seen >= total:
            return length
    return None


def damage(kept, overlaps, cut, other):
    """A collapse is a loss of at least 90% from the last feasible cut."""
    crossing = next((i for i, n in enumerate(overlaps) if n < 12), None)
    if not crossing or kept[crossing - 1] <= 0:
        return False
    return cut > other and max(kept[crossing:]) <= 0.1 * kept[crossing - 1]
