"""Descriptive comparisons across the observed samples and finished main runs."""

from collections import Counter, defaultdict

import numpy as np

from . import spread


def components(x, samples, pipelines):
    """Weighted two-way population variances, including the interaction residual."""
    rows = x @ pipelines
    cols = samples @ x
    mean = float(samples @ rows)
    # Constant marginal means can differ by a few rounding units after weighting.
    tol = 8 * np.finfo(float).eps * x.max()
    sample = 0.0 if np.ptp(rows) <= tol else float(samples @ (rows - mean) ** 2)
    shared = 0.0 if np.ptp(cols) <= tol else float((cols - mean) ** 2 @ pipelines)
    residual = x - rows[:, None] - cols + mean
    uneven = (
        0.0
        if np.max(abs(residual)) <= tol
        else float(samples @ (residual**2) @ pipelines)
    )
    return dict(
        mean=mean,
        sample_variance=sample,
        shared_shift=shared,
        uneven_shift=uneven,
        processing_to_sample_ratio=(shared + uneven) / sample if sample else "",
    )


def main_runs(design, status):
    finished = {r["run"] for r in status if r["status"] == "finished"}
    runs = defaultdict(list)
    for row in design:
        if row["role"] == "choice" and row["run"] in finished:
            runs[row["dataset"]].append(row)
    return runs


def weights(labels):
    sizes = Counter(labels)
    return np.array([1 / len(sizes) / sizes[u] for u in labels])


def sources(design, status, matrices, blocks, depth_only):
    for d, runs in main_runs(design, status).items():
        full = [matrices[r["run"]]["final"] for r in runs]
        names = sorted(full[0])
        if (
            d in depth_only
            or len(names) < 2
            or len(full) < 2
            or any(sorted(a) != names for a in full)
        ):
            continue
        sw = weights([blocks.get((d, s), s) for s in names])
        pw = weights([r.get("workflow", "") for r in runs])
        features = sorted(
            {
                f
                for a in full
                for row in a.values()
                for f, v in row.items()
                if v and f not in spread.RESERVED
            }
        )
        depths = np.array(
            [
                [
                    sum(v for f, v in a[s].items() if f not in spread.RESERVED)
                    for a in full
                ]
                for s in names
            ],
            dtype=float,
        )
        for f in features:
            x = np.array([[a[s].get(f, 0) for a in full] for s in names], dtype=float)
            detected = int((x > 0).any(axis=0).sum())
            for outcome, values in (("composition", x / depths), ("counts", x)):
                yield dict(
                    dataset=d,
                    outcome=outcome,
                    feature=f,
                    **components(values, sw, pw),
                    detected_runs=detected,
                )


def headlines(rows):
    by = defaultdict(list)
    for row in rows:
        if row["outcome"] == "composition":
            by[row["dataset"]].append(row)
    result = {}
    for d, items in by.items():
        n = sum(
            v > 0 and v >= r["sample_variance"]
            for r in items
            for v in [r["shared_shift"] + r["uneven_shift"]]
        )
        result[d] = (
            f"For {n} of {len(items)} taxa, processing changes relative abundance "
            "at least as much as samples differ from each other."
        )
    return result
