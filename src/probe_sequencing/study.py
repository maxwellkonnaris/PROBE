"""Descriptive comparisons across the observed samples and finished main runs."""

from collections import Counter, defaultdict
from math import fsum, isclose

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


def sources(design, status, matrices, blocks, depth_only, examples=None):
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
        best = -1
        for f in features:
            x = np.array([[a[s].get(f, 0) for a in full] for s in names], dtype=float)
            detected = int((x > 0).any(axis=0).sum())
            for outcome, values in (("composition", x / depths), ("counts", x)):
                row = dict(
                    dataset=d,
                    outcome=outcome,
                    feature=f,
                    **components(values, sw, pw),
                    detected_runs=detected,
                    main_runs=len(full),
                )

                yield row
                if (
                    examples is not None
                    and outcome == "composition"
                    and depends(row)
                    and row["mean"] > best
                ):
                    best = row["mean"]
                    leader = f
                    means = sw @ values
        if best >= 0:
            by = defaultdict(list)
            for r, value in zip(runs, means):
                by[r.get("workflow") or "All pipelines"].append(value)
            examples.extend(
                dict(
                    dataset=d,
                    feature=leader,
                    workflow=w,
                    relative_abundance=float(np.mean(v)),
                )
                for w, v in by.items()
            )


def depends(row):
    processing = row["shared_shift"] + row["uneven_shift"]
    sample = row["sample_variance"]
    return processing > 0 and (
        processing >= sample or isclose(processing, sample, rel_tol=1e-12)
    )


def overview(rows, missing=(), clustered=False):
    by = defaultdict(list)
    absent = defaultdict(set)
    for r in rows:
        if r["outcome"] == "composition":
            by[r["dataset"]].append(r)
    for r in missing:
        absent[r["dataset"], r["feature"]].add(r["status"] == "not found")

    def share(items):
        value = 100 * fsum(r["mean"] for r in items)
        return f"{value:.2g}" if 0 < value < 0.1 else f"{value:.1f}".removesuffix(".0")

    for d, items in by.items():
        stable = [r for r in items if r["detected_runs"] == r["main_runs"]]
        affected = [r for r in items if depends(r)]
        gaps = [r["feature"] for r in affected if r["detected_runs"] < r["main_runs"]]
        text = (
            f"{len(stable)} of {len(items)} taxa were found by every pipeline. "
            f"They hold {share(stable)}% of reads. "
            f"{len(affected)} {'taxon' if len(affected) == 1 else 'taxa'} ({share(affected)}% of reads) "
            f"{'depends' if len(affected) == 1 else 'depend'} on the pipeline at least as much as on the sample."
        )
        if clustered:
            text += f" Of these, {len(gaps)} clusters were absent from at least one pipeline."
        elif all((d, f) in absent for f in gaps):
            merged = sum(True not in absent[d, f] for f in gaps)
            text += (
                f" Of these, {merged} were merged wherever missing and "
                f"{len(gaps) - merged} were not found in at least one pipeline."
            )
        else:
            text += f" Of these, {len(gaps)} were missed by at least one pipeline. Merging could not be assessed."
        yield dict(dataset=d, headline=text)


def headlines(rows):
    by = defaultdict(list)
    for row in rows:
        if row["outcome"] == "composition":
            by[row["dataset"]].append(row)
    result = {}
    for d, items in by.items():
        counted = [r for r in items if depends(r)]
        every = sum(r["detected_runs"] == r["main_runs"] for r in counted)
        missed = len(counted) - every
        percent = 100 * fsum(r["mean"] for r in counted)
        share = (
            f"{percent:.2g}"
            if 0 < percent < 0.1
            else f"{percent:.1f}".removesuffix(".0")
        )
        result[d] = (
            f"For {len(counted)} of {len(items)} taxa, holding {share}% of reads, "
            "processing changes relative abundance at least as much as samples differ from each other. "
            f"{every} of these {'was' if every == 1 else 'were'} found by every pipeline. "
            f"{missed} {'was' if missed == 1 else 'were'} missed by at least one."
        )
    return result


def describe(sections, grouped, case, control, blocks=None):
    studies = {}
    for suffix, status, metrics in [
        ("", "run_status", "sample_metrics"),
        (" · genus", "genus_status", "genus_coverage"),
    ]:
        if status not in sections:
            continue
        runs = main_runs(sections["design"], sections[status])
        depths = defaultdict(dict)
        for row in sections[metrics]:
            if row["stage"] == "final":
                depths[row["run"]][row["sample"]] = row["depth"]
        for d, rows in runs.items():
            data = [depths[r["run"]] for r in rows]
            if any(x.keys() != data[0].keys() for x in data):
                studies[d + suffix] = dict(
                    text="Sample sets differ across pipelines. A per-taxon comparison requires the same samples."
                )
                continue
            n, p = len(data[0]), len(rows)
            labels = [r.get("workflow", "") for r in rows]
            w = len(set(labels))
            text = f"We processed the same {n} sample{'s' if n != 1 else ''} {p} way{'s' if p != 1 else ''}"
            text += (
                f", using {w} workflow{'s' if w != 1 else ''}." if any(labels) else "."
            )
            if n == 1:
                text += " With one sample, we cannot compare samples with each other."
            elif p == 1:
                text += " Comparing processing choices requires two finished main pipelines."
            if not grouped:
                text += " No groups supplied. This report covers sampled counts, relative abundances and detection."
            elif not case:
                text += " Groups supplied. Findings were not tested. Add --case NAME --control NAME to test them with ALDEx3."
            else:
                tested = sum(
                    r["dataset"] == d + suffix
                    and r["role"] == "choice"
                    and r["status"] == "tested"
                    for r in sections.get("conclusion_runs", [])
                )
                text += f" ALDEx3 tested {case} versus {control} in {tested} of {p} finished main runs."
            names = sorted(data[0])
            sw = weights([(blocks or {}).get((d, s), s) for s in names])
            depth = float(
                sw @ np.array([[x[s] for x in data] for s in names]) @ weights(labels)
            )
            studies[d + suffix] = dict(text=text, depth=depth)
    return studies
