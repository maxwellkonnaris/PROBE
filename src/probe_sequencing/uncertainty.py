"""Variance components and per-feature interval envelopes for finished pipelines."""

import math
from collections import Counter, defaultdict
from itertools import chain
from statistics import fmean, median

from . import presence, spread, study, tables

PARTS = ("samples", "counts", "scale", "workflows", "settings")


def wilson(p, depth):
    z = 1.959963984540054
    offset = z * z / depth
    center = p + offset / 2
    radius = z * math.sqrt((p * (1 - p) + offset / 4) / depth)
    return (
        0 if p == 0 else (center - radius) / (1 + offset),
        1 if p == 1 else (center + radius) / (1 + offset),
    )


def average(values):
    return values[0] if min(values) == max(values) else fmean(values)


def combine(workflows, observations, abundance=False):
    """Each observation is (estimate, low, high, samples, counts, scale) or None."""
    groups = defaultdict(list)
    for w, point in zip(workflows, observations, strict=True):
        if point is not None:
            groups[w].append(point)
    valid = [x for x in observations if x is not None]
    n = len(valid)
    complete = n == len(workflows)
    label = "complete" if complete else "incomplete"
    result = dict(
        pipelines_estimated=n,
        pipelines_finished=len(workflows),
        range_status=label,
        shares_status=label
        if n >= 2
        else ("incomplete" if not complete else "insufficient"),
    )
    mean = low = high = total = combined_low = combined_high = ratio = ""
    parts = dict.fromkeys(PARTS, "")
    if n:
        low = min(x[1] for x in valid)
        high = max(x[2] for x in valid)
        means = [average([x[0] for x in group]) for group in groups.values()]
        mean = average(means)
        for i, part in enumerate(PARTS[:3], 3):
            parts[part] = average(
                [average([x[i] for x in group]) for group in groups.values()]
            )
        parts["workflows"] = fmean((v - mean) ** 2 for v in means)
        parts["settings"] = fmean(
            fmean((x[0] - mu) ** 2 for x in group)
            for group, mu in zip(groups.values(), means)
        )
        total = math.fsum(parts.values())
        if n >= 2:
            margin = 1.96 * math.sqrt(total)
            combined_low, combined_high = mean - margin, mean + margin
            if not total and complete:
                result["shares_status"] = "no variation"
    pre = parts["workflows"] + parts["settings"] if n else ""
    if pre:
        ratio = (parts["samples"] + parts["counts"]) / pre
    result.update(
        mean=mean,
        range_low=low,
        range_high=high,
        intervals_excluding_zero=sum(x[1] > 0 or x[2] < 0 for x in valid),
        range_excludes_zero=("yes" if low > 0 or high < 0 else "no")
        if complete and n
        else "",
        total_variance=total,
        approximate_lower_95=combined_low,
        approximate_upper_95=combined_high,
    )
    result["depth_multiplier" if abundance else "sample_multiplier"] = ratio
    for k, v in {**parts, "preprocessing": pre}.items():
        if abundance and k in ("scale", "samples"):
            continue
        key = "read_sampling" if abundance and k == "counts" else k
        result["var_" + key] = v
        result["pct_" + key] = 100 * v / total if n >= 2 and total else ""
    compact = [mean, low, high, *parts.values(), n, result["intervals_excluding_zero"]]
    return result, compact


def write_rows(path, rows):
    first = next(rows, None)
    if first is not None:
        tables.write_rows(path, chain([first], rows))


def panel(features, stats, values, n, abundance=None):
    """Summarize the full population before selecting rows for the browser."""
    complete = [s for s in stats if s[8] == n]
    shares = []
    for s in complete:
        total = sum(s[3:8])
        if n >= 2 and total:
            shares.append([100 * v / total for v in s[3:8]])
    summary = dict(
        total=len(features),
        complete=len(complete),
        valid=len(shares),
        medians=[median(col) for col in zip(*shares)],
    )
    if abundance is None:
        summary["found"] = sum(len(hits) == 2 * n for hits in values)
        indices = sorted(range(len(stats)), key=lambda i: -stats[i][0])[:100]
        key = "counts"
    else:
        summary["exclude"] = sum(s[1] > 0 or s[2] < 0 for s in complete)
        ranked = sorted(range(len(stats)), key=lambda i: -abundance[i])
        mixed = [i for i in ranked[300:] if 0 < stats[i][9] < stats[i][8]]
        indices = ranked[:300] + mixed[:200]
        key = "estimates"
    return {
        "summary": summary,
        "features": [features[i] for i in indices],
        "stats": [stats[i] for i in indices],
        key: [values[i] for i in indices],
    }


def shared_shift(workflows, estimates, stats):
    complete = [i for i, s in enumerate(stats) if s[8] == len(workflows)]
    info = dict(common=len(complete), percent="", workflows=[])
    if len(complete) < 10:
        return None, info
    shifts = [
        fmean(estimates[i][j][0] - stats[i][0] for i in complete)
        for j in range(len(workflows))
    ]
    by_workflow = defaultdict(list)
    for w, v in zip(workflows, shifts):
        by_workflow[w].append(v)
    info["workflows"] = [[w, fmean(values)] for w, values in by_workflow.items()]
    denominator = fmean(stats[i][6] + stats[i][7] for i in complete)
    if denominator:
        means = [v for _, v in info["workflows"]]
        center = fmean(means)
        variance = fmean(
            fmean((v - center) ** 2 for v in values) for values in by_workflow.values()
        )
        info["percent"] = 100 * variance / denominator
    return shifts, info


def adjusted(workflows, raw, shifts):
    between = within = total = ""
    groups = defaultdict(list)
    if shifts is not None:
        for w, x, shift in zip(workflows, raw, shifts, strict=True):
            if isinstance(x, list):
                groups[w].append(x[0] - shift)
    if groups:
        means = [average(values) for values in groups.values()]
        center = average(means)
        between = fmean((mu - center) ** 2 for mu in means)
        within = fmean(
            fmean((v - mu) ** 2 for v in values)
            for values, mu in zip(groups.values(), means)
        )
        total = between + within
    return dict(
        var_preprocessing_after_shift=total,
        var_workflows_after_shift=between,
        var_settings_after_shift=within,
    )


def build(root, design, matrices, status, depth_only, prefix=""):
    panels = study.main_runs(design, status)
    views, abundance = {}, {}
    names = list(dict.fromkeys(r["workflow"] for r in design if r["role"] == "choice"))
    planned = Counter(
        (r["dataset"], r["workflow"])
        for r in design
        if r["role"] in ("choice", "matched")
    )
    for d, runs in panels.items():
        if d in depth_only:
            continue
        full = [matrices[r["run"]]["final"] for r in runs]
        features = sorted(
            {
                f
                for cols in full
                for counts in cols.values()
                for f, n in counts.items()
                if n and f not in spread.RESERVED
            }
        )
        if not features:
            continue
        labels = [
            [
                r["run"],
                r["workflow"],
                presence.standard(r) or planned[d, r["workflow"]] == 1,
            ]
            for r in runs
        ]
        views[d] = dict(
            runs=labels, features=features, samples={}, sampleTotal=len(full[0])
        )
        abundance[d] = [0.0] * len(features)

    def abundances():
        for d, view in views.items():
            runs = view["runs"]
            workflows = [r[1] for r in runs]
            full = [matrices[r[0]]["final"] for r in runs]
            for sample in sorted(full[0]):
                columns = [x[sample] for x in full]
                depths = [
                    sum(n for f, n in counts.items() if f not in spread.RESERVED)
                    for counts in columns
                ]
                sparse, stats = [], []
                for j, f in enumerate(view["features"]):
                    points = []
                    hits = []
                    for i, (counts, depth) in enumerate(zip(columns, depths)):
                        count = counts.get(f, 0)
                        if count:
                            hits.extend([i, count])
                        p = count / depth
                        points.append((p, *wilson(p, depth), 0, p * (1 - p) / depth, 0))
                    row, compact = combine(workflows, points, True)
                    abundance[d][j] += compact[0]
                    sparse.append(hits)
                    stats.append(compact)
                    yield dict(dataset=d, sample=sample, feature=f, **row)

                view["samples"][sample] = dict(
                    depths=depths, **panel(view["features"], stats, sparse, len(runs))
                )

    write_rows(root / (prefix + "abundance_uncertainty.tsv"), abundances())

    shift_rows = []

    def effects():
        lookup = defaultdict(dict)
        settings = {}
        for row in tables.rows(root / (prefix + "effect_estimates.tsv")):
            settings[row["run"]] = row["settings"]
            key = row["dataset"], row["feature"]
            lookup[key][row["run"]] = (
                [
                    float(row[k])
                    for k in (
                        "effect",
                        "lower_95",
                        "upper_95",
                        "var_samples",
                        "var_counts",
                        "var_scale",
                    )
                ]
                if row["status"] == "estimated"
                else row["status"]
            )
        for d, view in views.items():
            workflows = [r[1] for r in view["runs"]]
            estimates, stats, rows = [], [], []
            for f in view["features"]:
                raw = [lookup[d, f][r[0]] for r in view["runs"]]
                points = [x if isinstance(x, list) else None for x in raw]
                row, compact = combine(workflows, points)
                coverage = {}
                for name in names:
                    coverage[name + "_estimated"] = sum(
                        w == name and x is not None for w, x in zip(workflows, points)
                    )
                    coverage[name + "_finished"] = workflows.count(name)
                estimates.append(raw)
                stats.append(compact)
                rows.append(dict(dataset=d, feature=f, **coverage, **row))
            shifts, info = shared_shift(workflows, estimates, stats)
            for j, (run, workflow, _) in enumerate(view["runs"]):
                shift_rows.append(
                    dict(
                        dataset=d,
                        pipeline=run,
                        workflow=workflow,
                        settings=settings[run],
                        features=sum(v[j] != "not detected" for v in estimates),
                        shift=shifts[j] if shifts is not None else "",
                        common_features=info["common"],
                        shift_share_pct=info["percent"],
                    )
                )
            for row, raw, compact in zip(rows, estimates, stats):
                extra = adjusted(workflows, raw, shifts)
                compact.append(extra["var_preprocessing_after_shift"])
                yield {**row, **extra}
            view["effects"] = dict(
                shift=info,
                **panel(
                    view["features"], stats, estimates, len(workflows), abundance[d]
                ),
            )

    if (root / (prefix + "effect_estimates.tsv")).is_file():
        write_rows(root / (prefix + "effect_uncertainty.tsv"), effects())
        write_rows(root / (prefix + "effect_shift.tsv"), iter(shift_rows))
    for view in views.values():
        del view["features"]
    return views
