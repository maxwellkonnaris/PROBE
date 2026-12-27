"""Seeded workflow designs and their pre-run inventory."""

import json
import math
import random
import sys
from collections import Counter, defaultdict
from itertools import combinations

from .settings import CLEANUP


def _draw(menu, rng):
    """Balance each marginal while splitting duplicate prefixes as evenly as possible."""
    n = min(16, math.prod(map(len, menu.values())))
    rows = [{} for _ in range(n)]
    keys = list(menu)
    rng.shuffle(keys)
    groups = [list(range(n))]
    for key in keys:
        values = list(menu[key])
        rng.shuffle(values)
        rng.shuffle(groups)
        offset = 0
        children = []
        for group in groups:
            rng.shuffle(group)
            buckets = defaultdict(list)
            for i in group:
                value = values[offset % len(values)]
                offset += 1
                rows[i][key] = value
                buckets[value].append(i)
            children.extend(buckets.values())
        groups = children
    # The maximum prefix multiplicity after each step is ceil(previous / levels).
    return [tuple(row[k] for k in menu) for row in rows]


def linkage(rows):
    """Largest uncorrected Cramér's V over pairs of nonconstant settings."""
    columns = [(x, Counter(x)) for x in zip(*rows) if len(set(x)) > 1]
    worst = 0.0
    for (x, a), (y, b) in combinations(columns, 2):
        joint = Counter(zip(x, y))
        phi2 = math.fsum(n * n / (a[i] * b[j]) for (i, j), n in joint.items()) - 1
        worst = max(worst, phi2 / (min(len(a), len(b)) - 1))
    return math.sqrt(min(1.0, worst))


def mixed(menu, seed, workflow):
    rng = random.Random(f"{seed}:{workflow}")
    # Every draw of a complete product differs only in row order.
    n = 1 if math.prod(map(len, menu.values())) <= 16 else 500
    return min((_draw(menu, rng) for _ in range(n)), key=linkage)


def schedule(menu, seed, workflow):
    standard = tuple(v[0] for v in menu.values())
    contrasts = {standard: "standard"}
    for i, (key, values) in enumerate(menu.items()):
        for value in values[1:]:
            contrasts[standard[:i] + (value,) + standard[i + 1 :]] = key
    for values in mixed(menu, seed, workflow):
        yield dict(zip(menu, values)), "choice", contrasts.pop(values, "")
    for values, key in contrasts.items():
        yield dict(zip(menu, values)), "matched", key


def native_key(row):
    config = json.loads(row["configuration"])
    return (
        row["workflow"],
        row["role"] if row["role"].startswith("half") else "full",
        tuple(sorted((k, v[1]) for k, v in config.items() if k not in CLEANUP)),
    )


def inventory(design, levels, names, options, reads):
    missing = dict(
        primers="no primers supplied",
        merged_length="no length range",
        non_target="no taxonomy supplied",
        decontam="no negative controls",
        uncross2="no index design",
    )
    menu = defaultdict(list)
    reasons = {}
    for r in levels:
        if r["tier"] == "main":
            key = r["workflow"], r["setting"]
            menu[key].append(r["value"])
            reasons[key] = r["reason"]
    workflows = list(dict.fromkeys(r["workflow"] for r in design))

    def cell(w, step):
        if w not in workflows:
            return "not varied: workflow not selected"
        values = menu.get((w, step), [])
        if not values:
            return "not varied: " + missing.get(step, "not applicable")
        if step == "lulu":
            return (
                "not varied: separate standard comparison"
                if not options.get("baseline_only")
                else "not varied: baseline only"
            )
        if len(values) > 1:
            return " / ".join(values)
        reason = reasons[w, step]
        if reason.startswith("not varied:"):
            return f"{values[0]} ({reason})"
        why = "baseline only" if options.get("baseline_only") else "one eligible level"
        return f"{values[0]} (not varied: {why})"

    steps = sorted(set(missing) | {k for _, k in menu})
    coverage = [dict(step=k, **{w: cell(w, k) for w in names}) for k in steps]
    totals = []
    for w in workflows:
        rows = [r for r in design if r["workflow"] == w]
        n = len(rows)
        overlap = sum(bool(r["comparison"]) and r["role"] == "choice" for r in rows)
        native = len({native_key(r) for r in rows})
        # A transparent planning budget, independent of hardware and of run timing.
        seconds = math.ceil(native * (10 + reads / 10000) + n * 2)
        configs = [
            json.loads(r["configuration"]) for r in rows if r["role"] == "choice"
        ]
        score = linkage([tuple(cfg[k][1] for k in sorted(cfg)) for cfg in configs])
        disk = math.ceil(reads * (native * 512 + n * 128) / 2**20)
        totals.append(
            dict(
                workflow=w,
                mixed=sum(r["role"] == "choice" for r in rows),
                standard=1,
                max_cramers_v=score,
                estimated_disk_mib=disk,
                lulu=sum(r["role"] == "lulu" for r in rows),
                alternatives=sum(
                    r["comparison"] not in ("", "standard", "lulu") for r in rows
                ),
                reused=overlap,
                halves=sum(r["role"].startswith("half") for r in rows),
                stress=sum(r["role"] == "stress" for r in rows),
                planned=n,
                native_reused=n - native,
                estimated_seconds=seconds,
                seed=options["seed"],
            )
        )
        print(
            f"{w}: {n} runs, {overlap} shared between comparisons and mixed set, "
            f"{n - native} native results reused, estimated {seconds}s.",
            file=sys.stderr,
        )
    print(
        f"Planned: {len(design)} runs. Estimated working disk: {sum(r['estimated_disk_mib'] for r in totals)} MiB (rough, excludes reference files). Rough serial estimate: "
        f"{sum(r['estimated_seconds'] for r in totals)}s "
        "(budget of 10s + 1s/10k fragments per native run, 2s per output, uncalibrated).",
        file=sys.stderr,
    )
    return dict(coverage=coverage, workflow_plan=totals)


def common_samples(design, matrices, errors):
    """Drop catastrophic runs first, then form a common, dataset-specific panel."""
    from .spread import RESERVED

    excluded, audit, warnings = set(), [], []
    for d in sorted({r["dataset"] for r in design}):
        rows = [r for r in design if r["dataset"] == d]
        panel = {
            r["run"]: matrices[r["run"]]["final"]
            for r in rows
            if r["role"] in ("choice", "matched")
            and r["run"] in matrices
            and not errors.get(r["run"])
        }
        names = set().union(*(set(x) for x in panel.values()))
        lost = defaultdict(list)
        for run, data in panel.items():
            missing = sorted(
                s
                for s in names
                if not any(n and f not in RESERVED for f, n in data.get(s, {}).items())
            )
            if len(missing) * 2 > len(names):
                errors[run] = (
                    f"PROBE rule: {run} lost {len(missing)} of {len(names)} samples. Pipeline excluded."
                )
                warnings.append(f"{d} · " + errors[run])
                audit.append(
                    dict(
                        dataset=d,
                        excluded="pipeline",
                        sample="",
                        run=run,
                        lost_samples=len(missing),
                        lost_pipelines="",
                        members=";".join(missing),
                        rule="PROBE rule",
                    )
                )
                continue
            for s in missing:
                lost[s].append(run)
        for s, runs in sorted(lost.items()):
            excluded.add((d, s))
            warnings.append(
                f"{d} · PROBE rule: {len(runs)} pipelines lost {s}. Sample excluded from all comparisons."
            )
            audit.append(
                dict(
                    dataset=d,
                    excluded="sample",
                    sample=s,
                    run="",
                    lost_samples="",
                    lost_pipelines=len(runs),
                    members=";".join(runs),
                    rule="PROBE rule",
                )
            )
        for r in rows:
            run = r["run"]
            if errors.get(run):
                matrices.pop(run, None)
            for cols in matrices.get(run, {}).values():
                for s in lost:
                    cols.pop(s, None)
        if names and not names - set(lost):
            warnings.append(f"{d} · No common samples remain for comparison.")
    return excluded, audit, warnings


def lulu_results(design, matrices, errors):
    from .spread import RESERVED

    standards = {
        (r["dataset"], r["workflow"]): r["run"]
        for r in design
        if r.get("comparison") == "standard"
    }
    for r in design:
        if r["role"] != "lulu":
            continue
        d, w, run = r["dataset"], r["workflow"], r["run"]
        base = standards[d, w]
        a, b = [matrices.get(i, {}).get("final", {}) for i in (base, run)]
        for s in sorted(set(a) | set(b)) or [""]:
            x, y = [
                {f: n for f, n in data.get(s, {}).items() if n and f not in RESERVED}
                for data in (a, b)
            ]
            nx, ny = sum(x.values()), sum(y.values())
            yield dict(
                dataset=d,
                workflow=w,
                standard=base,
                run=run,
                sample=s,
                status=errors.get(run)
                or errors.get(base)
                or ("finished" if nx and ny else "can't be compared"),
                before=len(x) if s in a else "",
                after=len(y) if s in b else "",
                change_pct=50
                * math.fsum(
                    abs(x.get(f, 0) / nx - y.get(f, 0) / ny)
                    for f in sorted(x.keys() | y.keys())
                )
                if nx and ny
                else "",
            )
