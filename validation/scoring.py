"""Pure arithmetic for the optional checks. No FASTQ or tool access."""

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


def damage(kept, cut, other):
    return cut > other and all(a > b for a, b in zip(kept, kept[1:]))
