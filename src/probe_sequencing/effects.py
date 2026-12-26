"""Observed differences on the relative-abundance scale, in percent."""

from collections import Counter, defaultdict
from itertools import combinations
from math import fsum, sqrt
from statistics import fmean

import numpy as np

from . import study


def distance(a, b):
    return 50 * float(np.abs(a - b).sum())


def proportions(row, features):
    x = np.array([row.get(f, 0) for f in features], dtype=float)
    return x / x.sum()


def pair_sum(x):
    """Sum all distinct pair distances by rank, without storing a pair matrix."""
    n = len(x)
    coeff = 2 * np.arange(n) - n + 1
    return 50 * float((coeff @ np.sort(x, axis=0)).sum())


def points(
    dataset, names, groups, full, units, labels, pairs, halves, unsupported, blocked
):
    """Average comparisons within each sample or sample pair before plotting."""

    def point(panel, comparison, sample, value, weight, workflow="", other=""):
        return dict(
            dataset=dataset,
            panel=panel,
            comparison=comparison,
            workflow=workflow,
            sample=sample,
            other_sample=other,
            difference_pct=value,
            weight=weight,
        )

    weights = study.weights(units)
    for s, weight in zip(names, weights):
        features = sorted({f for run in full for f in run[s]})
        x = np.stack([proportions(run[s], features) for run in full])
        totals = {w: pair_sum(x[idx]) for w, idx in groups.items()}
        between = []
        for a, b in combinations(groups, 2):
            left, right = groups[a], groups[b]
            # Remove the two within-workflow sums before averaging cross pairs.
            cross = pair_sum(x[[*left, *right]]) - totals[a] - totals[b]
            between.append(max(0.0, cross) / (len(left) * len(right)))
        if between:
            yield point("a", "workflows", s, fmean(between), weight)
        within = [
            totals[w] / (len(idx) * (len(idx) - 1) / 2)
            for w, idx in groups.items()
            if len(idx) > 1
        ]
        if within:
            yield point("a", "settings", s, fmean(within), weight)
        for (w, k), matches in pairs.items():
            yield point(
                "b", k, s, fmean(distance(x[i], x[j]) for i, j in matches), weight, w
            )
        if halves and not unsupported:

            def split(i):
                a, b = [half[i][s] for half in halves]
                fs = sorted(a.keys() | b.keys())
                return distance(proportions(a, fs), proportions(b, fs)) / sqrt(2)

            yield point(
                "a",
                "reads",
                s,
                fmean(fmean(split(i) for i in idx) for idx in groups.values()),
                weight,
            )

    sizes = Counter(units)
    for i, j in combinations(range(len(names)), 2):
        s, t = names[i], names[j]
        a, b = units[i], units[j]
        if blocked:
            comparison = "same" if a == b else "blocks"
        elif labels:
            if (
                (dataset, s) not in labels
                or (dataset, t) not in labels
                or labels[dataset, s] == labels[dataset, t]
            ):
                continue
            comparison = "groups"
        else:
            comparison = "samples"
        weight = (
            2 / (sizes[a] * (sizes[a] - 1)) if a == b else 1 / (sizes[a] * sizes[b])
        )

        def across(run):
            left, right = run[s], run[t]
            fs = sorted(left.keys() | right.keys())
            return distance(proportions(left, fs), proportions(right, fs))

        value = fmean(fmean(across(full[k]) for k in idx) for idx in groups.values())
        yield point("a", comparison, s, value, weight, other=t)


def summary(rows, sources, conclusions, missing=()):
    by = defaultdict(list)
    for r in rows:
        by[r["dataset"], r["panel"], r["workflow"], r["comparison"]].append(r)
    result = defaultdict(lambda: dict(points=[], categories=[], findings={}))
    for (d, panel, w, key), values in by.items():
        pts = [v["difference_pct"] for v in values]
        avg = np.average(pts, weights=[v["weight"] for v in values])
        result[d]["points"].append(
            dict(
                panel=panel,
                workflow=w,
                key=key,
                mean=float(avg),
                values=[round(v, 5) for v in pts],
                members=[
                    (v["sample"], v["other_sample"], v["difference_pct"])
                    for v in values
                ],
            )
        )
    categories = defaultdict(lambda: [[], [], []])
    absent = defaultdict(set)
    for r in missing:
        absent[r["dataset"], r["feature"]].add(r["status"] == "not found")
    counts = defaultdict(Counter)
    for r in sources:
        if r["outcome"] != "composition":
            continue
        d = r["dataset"]
        gap = r["detected_runs"] < r["main_runs"]
        category = 2 if study.depends(r) else int(gap)
        categories[d][category].append(r["mean"])
        if gap:
            statuses = absent[d, r["feature"]]
            if statuses:
                counts[d]["not_found" if True in statuses else "merged"] += 1
        if not gap:
            counts[d]["every"] += 1
            counts[d]["every_pct"] += r["mean"] * 100
        if not (r["sample_variance"] or r["shared_shift"] or r["uneven_shift"]):
            counts[d]["constant"] += 1
    for d, bins in categories.items():
        result[d]["categories"] = [dict(n=len(b), pct=100 * fsum(b)) for b in bins]
        result[d]["coverage"] = dict(counts[d])
    for r in conclusions:
        key = (
            "incomplete"
            if r["unavailable"]
            else "none"
            if not r["significant"]
            else "all"
            if r["conclusion"] == "Direction and BH significance retained"
            else "reversed"
            if r["conclusion"] == "Direction reverses"
            else "some"
        )
        hits = result[r["dataset"]]["findings"]
        hits[key] = hits.get(key, 0) + 1
    return dict(result)


def retention(runs, samples, sections):
    """Use the recorded input of each operation. Branches can reuse earlier reads."""
    owners = {r["run"]: r["workflow"] for r in runs}
    inputs = {}
    losses = defaultdict(list)
    for row in sections.get("step_reads", []):
        run, sample = row["run"], row["sample"]
        if run not in owners or sample not in samples or not row["reads_in"]:
            continue
        inputs[run, sample] = max(inputs.get((run, sample), 0), row["reads_in"])
        losses[owners[run], row["step"]].append(100 * row["lost"] / row["reads_in"])
    kept = defaultdict(list)
    for r in sections["sample_metrics"]:
        run, sample = r["run"], r["sample"]
        if run not in owners or sample not in samples or r["stage"] != "final":
            continue
        depth = r["depth"]
        total = inputs.get((run, sample))
        if r["lost"] != "":
            total = depth + r["lost"] + (r["unassigned"] or 0)
        if total and depth <= total:
            kept[owners[run]].append(100 * depth / total)
    return [
        [
            w,
            [[k, fmean(v)] for (owner, k), v in losses.items() if owner == w],
            fmean(kept[w]) if kept[w] else None,
        ]
        for w in dict.fromkeys(owners.values())
    ]


def rank_agreement(values):
    """Spearman correlations with average ranks for ties and undefined constants."""
    ranks = []
    for row in values:
        _, inverse, sizes = np.unique(row, return_inverse=True, return_counts=True)
        x = (sizes.cumsum() - (sizes - 1) / 2)[inverse]
        x -= x.mean()
        ranks.append(x)
    ranks = np.array(ranks)
    norms = np.linalg.norm(ranks, axis=1)
    scaled = ranks / np.where(norms, norms, 1)[:, None]
    correlations = np.clip(scaled @ scaled.T, -1, 1)
    return [
        [float(v) if norms[i] and norms[j] else None for j, v in enumerate(row)]
        for i, row in enumerate(correlations)
    ]


def ordination(distances, landmarks):
    """Classical PCoA with out-of-sample projection for large comparisons."""
    squared = distances**2
    centered = squared - squared.mean(axis=1, keepdims=True)
    gram = -0.5 * (centered - centered[landmarks].mean(axis=0))
    vals, vecs = np.linalg.eigh(gram[landmarks])
    positive = np.flatnonzero(vals > max(1e-14, vals[-1] * 1e-10))
    axes = positive[::-1][:2]
    xy = np.zeros((len(distances), 2))
    xy[:, : len(axes)] = gram @ vecs[:, axes] / np.sqrt(vals[axes])
    return dict(
        xy=xy.tolist(),
        axes=len(axes),
        landmarks=len(landmarks),
        fractions=(100 * vals[axes] / vals[positive].sum()).tolist()
        if len(axes)
        else [],
    )


def diversity(runs, samples, counts):
    """Unrarefied diversity and Bray-Curtis on normalized final counts."""
    names = list(samples)
    n, total = len(names), len(names) * len(runs)
    landmarks = np.linspace(0, total - 1, min(total, 256), dtype=int)
    features = sorted({f for r in runs for s in names for f in counts[r["run"]][s]})

    def profile(i):
        run, sample = divmod(int(i), n)
        return proportions(counts[runs[run]["run"]][names[sample]], features)

    reference = np.stack([profile(i) for i in landmarks])
    d = np.empty((total, len(landmarks)))
    observed, shannon, pairs = [], [], []
    for i, r in enumerate(runs):
        a = np.stack([profile(i * n + j) for j in range(n)])
        observed.append((a > 0).sum(axis=1).tolist())
        shannon.append(
            (-a * np.log(a, where=a > 0, out=np.zeros_like(a))).sum(axis=1).tolist()
        )
        for j, row in enumerate(a):
            d[i * n + j] = 0.5 * np.abs(reference - row).sum(axis=1)
        if n >= 5 and len(runs) > 1:
            pairs.append(
                np.concatenate(
                    [
                        0.5 * np.abs(a[j + 1 :] - row).sum(axis=1)
                        for j, row in enumerate(a[:-1])
                    ]
                )
            )
    agreement = [rank_agreement(x) for x in (observed, shannon, pairs)] if pairs else []
    return dict(
        samples=names,
        runs=[[r["run"], r["workflow"]] for r in runs],
        observed=observed,
        shannon=shannon,
        agreement=agreement,
        distances=np.array(pairs).T.tolist() if pairs else [],
        ordination=ordination(d, landmarks),
    )
